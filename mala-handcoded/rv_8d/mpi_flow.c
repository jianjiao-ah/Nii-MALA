/////////////////////////////////////////////////////
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi.h"

#include "alloc.h"

extern char *results_dir;

extern int N_parm;
extern int N_begintune;
extern int N_stoptune;
extern double ar_best;
extern double *sigma_parm_min;
extern double *sigma_parm_max;
extern double sigma_scale_half_ratio;

int save_ar_stack(int i_next_stack, int n_iter_a_stack, double accept_rate_a_stack, int my_rank);
int mpi_gather_sigma_prop_root(MPI_Status status, int my_rank, int n_ranks, int root_rank, int slavereturn_tag, double **sigma_RanksParm_root, double *ptr_sigma_prop);
int mpi_distribute_sigma_prop_root(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, double **sigma_RanksParm_root, double *ptr_sigma_prop);
int save_sigma_gauss_prop(double *ptr_sigma_prop, int i_rank);
int tune_window_is_active(unsigned i_accumul);
double calc_sigma_scale_factor(double accept_rate_a_stack);
int adapt_sigma_from_accept_rate(double *ptr_sigma_prop, double accept_rate_a_stack);
int distribute_initial_local_state(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, double *theta_local, double *grad_local, double *logpost_local);
int local_static_sigma_stack(MPI_Status status, int my_rank, int n_ranks, int root_rank, int n_iter_a_stack, int n_iter_a_batch_base, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *running_Beta_Values, double *theta_local, double *grad_local, double *logpost_local);

int mpi_entire_flow(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, int slavereturn_tag, double **transit_BetaParm_root, int n_iter_a_stack, int n_iter_a_batch_base, int n_iter_a_batch_rand, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *logpost_allranks_root, int N_iter, int n_iter_in_tune, double ar_ok_lower, double ar_ok_upper, double **sigma_RanksParm_root, double *running_Beta_Values, double **transit_BetaParmdx_root)
{    
    (void)slavereturn_tag;
    (void)n_iter_a_batch_rand;
    (void)n_iter_in_tune;
    (void)ar_ok_lower;
    (void)ar_ok_upper;

    int save_debug = 0;
    int processing_debug = 1;
    unsigned n_accept_old = 0;
    unsigned n_accept_now = 0;
    double accept_rate_a_stack = 0.0;

    double *theta_local = alloc_1d_double(N_parm);
    double *grad_local = alloc_1d_double(N_parm);
    double logpost_local = 0.0;

    distribute_initial_local_state(status, my_rank, n_ranks, root_rank, rootsent_tag,
                                   transit_BetaParm_root, logpost_allranks_root,
                                   transit_BetaParmdx_root, theta_local, grad_local,
                                   &logpost_local);

    int i_tmp_stack = 0;
    int i_next_stack = 0;
    while (i_next_stack < N_iter)
    {
        i_next_stack = i_tmp_stack + n_iter_a_stack;
        if (i_next_stack > N_iter)
        {
            n_iter_a_stack = N_iter - i_tmp_stack;
            i_next_stack = N_iter;
        }

        mpi_distribute_sigma_prop_root(status, my_rank, n_ranks, root_rank, rootsent_tag,
                                       sigma_RanksParm_root, ptr_sigma_prop);
        MPI_Barrier(MPI_COMM_WORLD);

        n_accept_old = *ptr_i_accumul_accept;
        save_sigma_gauss_prop(ptr_sigma_prop, my_rank);

        local_static_sigma_stack(status, my_rank, n_ranks, root_rank, n_iter_a_stack,
                                 n_iter_a_batch_base, i_save_begin, nline_data,
                                 data_NlineNdim, ptr_sigma_prop, ptr_i_accumul,
                                 ptr_i_accumul_accept, running_Beta_Values,
                                 theta_local, grad_local, &logpost_local);

        if ((processing_debug) && (my_rank == root_rank))
        {
            printf("%9d out of total %d iterations have completed.\n", i_next_stack, N_iter);
        }

        n_accept_now = *ptr_i_accumul_accept;
        accept_rate_a_stack = (double)(n_accept_now - n_accept_old) / (double)(n_iter_a_stack);
        if (save_debug)
        {
            save_ar_stack(i_next_stack, n_iter_a_stack, accept_rate_a_stack, my_rank);
        }

        if (tune_window_is_active(*ptr_i_accumul))
        {
            adapt_sigma_from_accept_rate(ptr_sigma_prop, accept_rate_a_stack);
        }

        MPI_Barrier(MPI_COMM_WORLD);
        mpi_gather_sigma_prop_root(status, my_rank, n_ranks, root_rank, slavereturn_tag,
                                   sigma_RanksParm_root, ptr_sigma_prop);
        MPI_Barrier(MPI_COMM_WORLD);

        i_tmp_stack = i_next_stack;
    }

    free_1d_double(theta_local);
    theta_local = NULL;
    free_1d_double(grad_local);
    grad_local = NULL;

    return 0;
}


int tune_window_is_active(unsigned i_accumul)
{
    return (N_stoptune > N_begintune &&
            i_accumul >= (unsigned)N_begintune &&
            i_accumul < (unsigned)N_stoptune);
}


double calc_sigma_scale_factor(double accept_rate_a_stack)
{
    if (accept_rate_a_stack <= 0.0) return 0.10;
    if (accept_rate_a_stack < 0.01) return 0.20;
    if (accept_rate_a_stack < 0.05) return 0.35;
    if (accept_rate_a_stack < ar_best * 0.5) return 0.50;
    if (accept_rate_a_stack < ar_best) return 0.75;
    if (accept_rate_a_stack > 0.995) return 5.00;
    if (accept_rate_a_stack > 0.98) return 3.00;
    if (accept_rate_a_stack > 0.90) return 2.00;
    if (accept_rate_a_stack > 0.60) return 1.50;
    if (accept_rate_a_stack > ar_best * 1.5) return 1.20;
    return 1.00;
}


int adapt_sigma_from_accept_rate(double *ptr_sigma_prop, double accept_rate_a_stack)
{
    double sigma_scale = calc_sigma_scale_factor(accept_rate_a_stack);

    if (sigma_scale == 1.0)
    {
        return 0;
    }

    for (int i = 0; i < N_parm; i++)
    {
        double sigma_new = ptr_sigma_prop[i] * sigma_scale;

        if (sigma_parm_min != NULL)
        {
            sigma_new = fmax(sigma_new, sigma_parm_min[i]);
        }
        if (sigma_parm_max != NULL)
        {
            sigma_new = fmin(sigma_new, sigma_parm_max[i]);
        }

        ptr_sigma_prop[i] = sigma_new;
    }

    return 0;
}





int mpi_gather_sigma_prop_root(MPI_Status status, int my_rank, int n_ranks, int root_rank, int slavereturn_tag, double **sigma_RanksParm_root, double *ptr_sigma_prop) 
{
    int debug = 0;

    if( my_rank == root_rank )
    {
        // Copy *ptr_sigma_prop of root 
        for(int i = 0; i < N_parm; i++)
        {
            sigma_RanksParm_root[root_rank][i] = *(ptr_sigma_prop+i);
        }
        //
        // Collect the *ptr_sigma_prop of slaves
        for(int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                MPI_Recv(&sigma_RanksParm_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, slavereturn_tag, MPI_COMM_WORLD, &status);
            }
        }
        //
        // print debug
        if (debug)
        {
            for(int i_rank = 0; i_rank < n_ranks; i_rank++)
            {
                printf("i_rank: "); 
                for(int i = 0; i < N_parm; i++)
                {
                    printf("%lf ", sigma_RanksParm_root[i_rank][i]);
                }
                printf("\n"); 
            }
        }
        //
    } 
    else  
    {
    // Work for slave_rank
        // ... Send root_rank the *ptr_sigma_prop
        MPI_Send(ptr_sigma_prop, N_parm, MPI_DOUBLE, root_rank, slavereturn_tag, MPI_COMM_WORLD); 
    }
    //
    return 0;
}





int mpi_distribute_sigma_prop_root(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, double **sigma_RanksParm_root, double *ptr_sigma_prop) 
{
    int debug = 0;

    if( my_rank == root_rank )
    {
        // Copy *ptr_sigma_prop of root 
        for(int i = 0; i < N_parm; i++)
        {
            *(ptr_sigma_prop+i) = sigma_RanksParm_root[root_rank][i]; 
        }
        //
        // Send new values of sigma_prop to *ptr_sigma_prop of slaves
        for(int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                MPI_Send(&sigma_RanksParm_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, rootsent_tag, MPI_COMM_WORLD);
            }
        }
        //
    } 
    else  
    {
    // Work for slave_rank
        // ... Send root_rank the *ptr_sigma_prop
        MPI_Recv(ptr_sigma_prop, N_parm, MPI_DOUBLE, root_rank, rootsent_tag, MPI_COMM_WORLD, &status);
        //
        // print debug
        if (debug)
        {
            for(int i = 0; i < N_parm; i++)
            {
                printf("%lf ", *(ptr_sigma_prop+i));
            }
            printf("\n"); 
        }
        //
    }
    //
    return 0;
}





int distribute_initial_local_state(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, double *theta_local, double *grad_local, double *logpost_local)
{
    int state_msg_len = 2 * N_parm + 1;
    if (my_rank == root_rank)
    {
        double *state_msg = alloc_1d_double(state_msg_len);
        for (int i = 0; i < N_parm; i++)
        {
            theta_local[i] = transit_BetaParm_root[root_rank][i];
            grad_local[i] = transit_BetaParmdx_root[root_rank][i];
        }
        *logpost_local = logpost_allranks_root[root_rank];

        for (int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                for (int i = 0; i < N_parm; i++)
                {
                    state_msg[i] = transit_BetaParm_root[i_rank][i];
                    state_msg[N_parm + 1 + i] = transit_BetaParmdx_root[i_rank][i];
                }
                state_msg[N_parm] = logpost_allranks_root[i_rank];
                MPI_Send(state_msg, state_msg_len, MPI_DOUBLE, i_rank, rootsent_tag + 30, MPI_COMM_WORLD);
            }
        }
        free_1d_double(state_msg);
        state_msg = NULL;
    }
    else
    {
        double *state_msg = alloc_1d_double(state_msg_len);
        MPI_Recv(state_msg, state_msg_len, MPI_DOUBLE, root_rank, rootsent_tag + 30, MPI_COMM_WORLD, &status);
        for (int i = 0; i < N_parm; i++)
        {
            theta_local[i] = state_msg[i];
            grad_local[i] = state_msg[N_parm + 1 + i];
        }
        *logpost_local = state_msg[N_parm];
        free_1d_double(state_msg);
        state_msg = NULL;
    }
    return 0;
}




int save_ar_stack(int i_next_stack, int n_iter_a_stack, double accept_rate_a_stack, int my_rank)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s%d", results_dir, "/", "accept_rate_stacks.chain", my_rank);
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    fprintf(out, "%d", i_next_stack);
    fprintf(out, "   ");
    fprintf(out, "%d", n_iter_a_stack);
    fprintf(out, "   ");
    fprintf(out, "%lf", accept_rate_a_stack);
    fprintf(out, "\n");
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}




int save_sigma_gauss_prop(double *ptr_sigma_prop, int i_rank)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s%d", results_dir, "/", "gaussian_prop.chain", i_rank);
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    for (int i = 0; i < N_parm; i++)
    {
        fprintf(out, "%.12e", *(ptr_sigma_prop+i));
        fprintf(out, "   ");
    }
    fprintf(out, "\n");
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}


