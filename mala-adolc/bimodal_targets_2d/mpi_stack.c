/////////////////////////////////////////////////////
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi.h"

#include "alloc.h"

extern int N_parm;
extern char *results_dir;
extern int N_swap;
extern int Swapmode;




int max(int a, int b);
int min(int a, int b);

// uniform int between a and b
int i4_unif_ab(int a, int b);
// uniform int between 0 and a
int i4_unif_0a( int a );


// save the Beta values
int save_debug_Beta_Values(double *running_Beta_Values, int n_ranks);

int logll_beta_grad(double *ptr_one_chain, int nline_data,
                    double *data_NlineNdim, double beta_one,
                    double *logll_tempered, double *grad);
double log_prior(double *ptr_one_chain);

int attempt_replica_swaps(double **transit_BetaParm_root,
                          double *logpost_allranks_root,
                          double **transit_BetaParmdx_root,
                          double *running_Beta_Values,
                          int n_ranks, int nline_data,
                          double *data_NlineNdim,
                          unsigned iteration);
int save_swap_event(unsigned iteration, int rank_i, int rank_j,
                    double beta_i, double beta_j, double log_alpha,
                    int accepted);


// declaration of the mpi_batch function
int mpi_run_a_batch(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, int slavereturn_tag, double **transit_BetaParm_root, int n_iter_a_batch, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *logpost_allranks_root, double *running_Beta_Values, double **transit_BetaParmdx_root);


int mpi_static_sigma_stack(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, int slavereturn_tag, double **transit_BetaParm_root, int n_iter_a_stack, int n_iter_a_batch_base, int n_iter_a_batch_rand, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *logpost_allranks_root, double *running_Beta_Values, double **transit_BetaParmdx_root)
{    
    //
    int i_tmp = 0; 
    int i_next = 0; 
    //
    int n_iter_a_batch_adjust;
    int n_iter_a_batch = 0;
    //
    //
    while ( i_next < n_iter_a_stack )
    {
        /////////////////////////////////////////////
        //
        // Calc n_iter_a_batch, i_next
        if (my_rank == root_rank)
        {
            //
            n_iter_a_batch_adjust = i4_unif_ab(-n_iter_a_batch_rand, n_iter_a_batch_rand);
            n_iter_a_batch = n_iter_a_batch_base + n_iter_a_batch_adjust;
            if (n_iter_a_batch < 1)
            {
                n_iter_a_batch = 1;
            }
            //
            // new i_next
            i_next = i_tmp + n_iter_a_batch;
            if ( i_next > n_iter_a_stack )
            {
                n_iter_a_batch = n_iter_a_stack - i_tmp;
                i_next = n_iter_a_stack;
            }
            //
            // Tell slaves the i_next and n_iter_a_batch
            for(int i_rank = 0; i_rank < n_ranks; i_rank++)
            {
                if (i_rank != root_rank)
                {
                    //...tell a slave process i_next
                    MPI_Send(&i_next, 1 , MPI_INT, i_rank, rootsent_tag, MPI_COMM_WORLD);
                    //...tell a slave process how many iterations in a sampling model
                    MPI_Send(&n_iter_a_batch, 1 , MPI_INT, i_rank, rootsent_tag+1, MPI_COMM_WORLD);
                }
            }
        }
        else
        {
            // Receive the i_next
            MPI_Recv(&i_next, 1, MPI_INT, root_rank, rootsent_tag, MPI_COMM_WORLD, &status);
            // Receive the n_iter_a_batch
            MPI_Recv(&n_iter_a_batch, 1, MPI_INT, root_rank, rootsent_tag+1, MPI_COMM_WORLD, &status);
        }
        //
        // 
        // sync
        MPI_Barrier(MPI_COMM_WORLD);
        //
        //
        ////////////////////////////////////////////////////
        //
        // Run a batch
        mpi_run_a_batch(status, my_rank, n_ranks, root_rank, rootsent_tag, slavereturn_tag, transit_BetaParm_root, n_iter_a_batch, i_save_begin, nline_data, data_NlineNdim, ptr_sigma_prop, ptr_i_accumul, ptr_i_accumul_accept, logpost_allranks_root, running_Beta_Values, transit_BetaParmdx_root);
        //
        // sync since we need to pass logpost to the ranks in mpi_batch
        MPI_Barrier(MPI_COMM_WORLD);
        //
        // Root owns every final state after the batch, so replica exchange
        // can update states, tempered log posteriors and gradients together.
        if (my_rank == root_rank && N_swap > 0)
        {
            attempt_replica_swaps(transit_BetaParm_root,
                                  logpost_allranks_root,
                                  transit_BetaParmdx_root,
                                  running_Beta_Values,
                                  n_ranks, nline_data,
                                  data_NlineNdim,
                                  *ptr_i_accumul);
        }
        //
        //
        ///////////////////////////////////////////////
        //
        //
        // sync since we need to pass logpost to the ranks in mpi_batch
        MPI_Barrier(MPI_COMM_WORLD);
        //
        //
        // Update i_tmp
        i_tmp = i_next;
    }
    //
    //
    return 0;
}



int attempt_replica_swaps(double **transit_BetaParm_root,
                          double *logpost_allranks_root,
                          double **transit_BetaParmdx_root,
                          double *running_Beta_Values,
                          int n_ranks, int nline_data,
                          double *data_NlineNdim,
                          unsigned iteration)
{
    if (n_ranks < 2)
    {
        return 0;
    }

    double *state_i = alloc_1d_double(N_parm);
    double *state_j = alloc_1d_double(N_parm);
    double *grad_i_new = alloc_1d_double(N_parm);
    double *grad_j_new = alloc_1d_double(N_parm);

    for (int i_swap = 0; i_swap < N_swap; i_swap++)
    {
        int rank_i;
        int rank_j;

        if (Swapmode == 0)
        {
            rank_i = i4_unif_0a(n_ranks - 1);
            rank_j = rank_i + 1;
        }
        else
        {
            rank_i = i4_unif_0a(n_ranks);
            do
            {
                rank_j = i4_unif_0a(n_ranks);
            }
            while (rank_j == rank_i);
        }

        for (int i = 0; i < N_parm; i++)
        {
            state_i[i] = transit_BetaParm_root[rank_i][i];
            state_j[i] = transit_BetaParm_root[rank_j][i];
        }

        double logll_i_new;
        double logll_j_new;
        logll_beta_grad(state_j, nline_data, data_NlineNdim,
                        running_Beta_Values[rank_i],
                        &logll_i_new, grad_i_new);
        logll_beta_grad(state_i, nline_data, data_NlineNdim,
                        running_Beta_Values[rank_j],
                        &logll_j_new, grad_j_new);

        double logpost_i_new = logll_i_new + log_prior(state_j);
        double logpost_j_new = logll_j_new + log_prior(state_i);
        double log_alpha = logpost_i_new + logpost_j_new
                         - logpost_allranks_root[rank_i]
                         - logpost_allranks_root[rank_j];
        int accepted = (log_alpha >= 0.0 || log(drand48()) < log_alpha);

        if (accepted)
        {
            for (int i = 0; i < N_parm; i++)
            {
                transit_BetaParm_root[rank_i][i] = state_j[i];
                transit_BetaParm_root[rank_j][i] = state_i[i];
                transit_BetaParmdx_root[rank_i][i] = grad_i_new[i];
                transit_BetaParmdx_root[rank_j][i] = grad_j_new[i];
            }
            logpost_allranks_root[rank_i] = logpost_i_new;
            logpost_allranks_root[rank_j] = logpost_j_new;
        }

        save_swap_event(iteration, rank_i, rank_j,
                        running_Beta_Values[rank_i],
                        running_Beta_Values[rank_j],
                        log_alpha, accepted);
    }

    free_1d_double(state_i);
    free_1d_double(state_j);
    free_1d_double(grad_i_new);
    free_1d_double(grad_j_new);
    return 0;
}


int save_swap_event(unsigned iteration, int rank_i, int rank_j,
                    double beta_i, double beta_j, double log_alpha,
                    int accepted)
{
    char fname[256];
    snprintf(fname, sizeof fname, "%s/swap_events.dat", results_dir);

    FILE *out = fopen(fname, "a");
    if (out == NULL)
    {
        fprintf(stderr, "Cannot create swap event file!\n");
        return 1;
    }

    fprintf(out, "%u %d %d %.12e %.12e %.12e %d\n",
            iteration, rank_i, rank_j, beta_i, beta_j,
            log_alpha, accepted);
    fclose(out);
    return 0;
}


//////////////////////////
// Find maximum between two numbers.
int max(int a, int b)
{
    return ( a > b ) ? a : b;
}


//////////////////////////
// Find minimum between two numbers.
int min(int a, int b)
{
    return ( a > b ) ? b : a;
}





int save_debug_stack_sequence(unsigned *ptr_i_accumul, int i_swap)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s", results_dir, "/", "swap_sequence.dat");
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    fprintf(out, "%u", *ptr_i_accumul);
    fprintf(out, "   ");
    fprintf(out, "%d", i_swap);
    fprintf(out, "\n");
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}
//
//
//


int save_debug_Beta_Values(double *Beta_Values, int n_ranks)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s", results_dir, "/", "Beta_Values_in_stack.dat");
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    //
    for(int i = 0; i < n_ranks; i++)                                                                                             
    {                                                                                                                            
        fprintf(out, "%lf ", Beta_Values[i]);                                                                         
    }                                                                                                                        
    fprintf(out, "\n");                                                                                                      
    //
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}


