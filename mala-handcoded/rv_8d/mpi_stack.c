/////////////////////////////////////////////////////
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi.h"

#include "alloc.h"

extern int N_parm;
extern char *results_dir;




int max(int a, int b);
int min(int a, int b);

// uniform int between a and b
int i4_unif_ab(int a, int b);
// uniform int between 0 and a
int i4_unif_0a( int a );


// save the Beta values
int save_debug_Beta_Values(double *running_Beta_Values, int n_ranks);

extern int N_swap;
extern double *Beta_Values;
extern int Fout_Len;
extern char *FoutPre;
extern char *FoutSuf;

char *read_onepara(char *path, char *para_name);
double log_prior(double *ptr_one_chain);
void log_prior_grad(double *ptr_one_chain, double *grad);
int logll_beta_grad(double *ptr_one_chain, int nline_data, double *data_NlineNdim, double beta_one, double *y_logll, double *grad_dydx);

int read_optional_int_stack(const char *name, int fallback);
double safe_log_unif_stack(void);
int save_swap_stack(unsigned iter, int left_rank, int accepted);
int eval_swapped_rank_state(int i_rank, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, int nline_data, double *data_NlineNdim, double *running_Beta_Values);
int attempt_neighbor_swap_stack(int my_rank, int root_rank, int n_ranks, unsigned iter, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, int nline_data, double *data_NlineNdim, double *running_Beta_Values);

int save_one_stack_state(char *path, int i_rank, double *theta, double logpost, unsigned iter, unsigned accept);
int save_boundary_state_after_swap(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, unsigned iter, unsigned accept, double **transit_BetaParm_root, double *logpost_allranks_root);
double iter_batch_mala(double **chain_IterParm, double *ptr_sigma_prop, int n_iter_a_batch, int nline_data, double *data_NlineNdim, int i_rank, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, unsigned i_save_begin, double logpost_old, double *running_Beta_Values, double *chain_Parmdx);
int local_neighbor_swap(MPI_Status status, int my_rank, int n_ranks, int root_rank, unsigned iter, int nline_data, double *data_NlineNdim, double *theta_local, double *grad_local, double *logpost_local, double *running_Beta_Values);
int local_static_sigma_stack(MPI_Status status, int my_rank, int n_ranks, int root_rank, int n_iter_a_stack, int n_iter_a_batch_base, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *running_Beta_Values, double *theta_local, double *grad_local, double *logpost_local);

int local_neighbor_swap(MPI_Status status, int my_rank, int n_ranks, int root_rank, unsigned iter, int nline_data, double *data_NlineNdim, double *theta_local, double *grad_local, double *logpost_local, double *running_Beta_Values)
{
    (void)status;
    if (n_ranks < 2)
    {
        return 0;
    }

    int left_rank = -1;
    if (my_rank == root_rank)
    {
        left_rank = (int)floor(drand48() * (double)(n_ranks - 1));
        if (left_rank < 0) left_rank = 0;
        if (left_rank > n_ranks - 2) left_rank = n_ranks - 2;
        (void)drand48();
        (void)drand48();
    }
    MPI_Bcast(&left_rank, 1, MPI_INT, root_rank, MPI_COMM_WORLD);
    int right_rank = left_rank + 1;

    double logL_local = 0.0;
    int bad_local = 1;
    if (my_rank == left_rank || my_rank == right_rank)
    {
        double *tmp_grad = alloc_1d_double(N_parm);
        double logprior = 0.0;
        bad_local = logll_beta_grad(theta_local, nline_data, data_NlineNdim, 1.0, &logL_local, tmp_grad);
        logprior = log_prior(theta_local);
        if ((!isfinite(logL_local)) || (!isfinite(logprior)))
        {
            bad_local = 1;
        }
        free_1d_double(tmp_grad);
        tmp_grad = NULL;
    }

    double *logL_all = alloc_1d_double(n_ranks);
    int *bad_all = (int *)malloc((size_t)n_ranks * sizeof(int));
    if (bad_all == NULL)
    {
        fprintf(stderr, "Cannot allocate bad_all in local_neighbor_swap.\n");
        exit(3);
    }
    MPI_Gather(&logL_local, 1, MPI_DOUBLE, logL_all, 1, MPI_DOUBLE, root_rank, MPI_COMM_WORLD);
    MPI_Gather(&bad_local, 1, MPI_INT, bad_all, 1, MPI_INT, root_rank, MPI_COMM_WORLD);

    int accepted = 0;
    int need_logu = 0;
    double loga = -INFINITY;
    double logu = 0.0;
    if (my_rank == root_rank)
    {
        if (!bad_all[left_rank] && !bad_all[right_rank])
        {
            loga = (running_Beta_Values[left_rank] - running_Beta_Values[right_rank]) * (logL_all[right_rank] - logL_all[left_rank]);
            if (loga >= 0.0)
            {
                accepted = 1;
            }
            else
            {
                need_logu = 1;
            }
        }
    }
    free_1d_double(logL_all);
    logL_all = NULL;
    free(bad_all);
    bad_all = NULL;

    MPI_Bcast(&need_logu, 1, MPI_INT, root_rank, MPI_COMM_WORLD);
    if (need_logu)
    {
        if (my_rank == left_rank)
        {
            double u = drand48();
            if (u <= 0.0) u = 1.0e-300;
            logu = log(u);
        }
        MPI_Bcast(&logu, 1, MPI_DOUBLE, left_rank, MPI_COMM_WORLD);
        if (my_rank == root_rank)
        {
            accepted = (logu < loga) ? 1 : 0;
        }
    }
    MPI_Bcast(&accepted, 1, MPI_INT, root_rank, MPI_COMM_WORLD);

    if (accepted && (my_rank == left_rank || my_rank == right_rank))
    {
        int peer = (my_rank == left_rank) ? right_rank : left_rank;
        double *theta_recv = alloc_1d_double(N_parm);
        MPI_Sendrecv(theta_local, N_parm, MPI_DOUBLE, peer, 601,
                     theta_recv, N_parm, MPI_DOUBLE, peer, 601,
                     MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        for (int i = 0; i < N_parm; i++)
        {
            theta_local[i] = theta_recv[i];
        }
        free_1d_double(theta_recv);
        theta_recv = NULL;

        double logll_tempered = 0.0;
        double logprior = 0.0;
        if (logll_beta_grad(theta_local, nline_data, data_NlineNdim, running_Beta_Values[my_rank], &logll_tempered, grad_local) != 0)
        {
            *logpost_local = -INFINITY;
            for (int i = 0; i < N_parm; i++) grad_local[i] = 0.0;
        }
        else
        {
            logprior = log_prior(theta_local);
            if ((!isfinite(logll_tempered)) || (!isfinite(logprior)))
            {
                *logpost_local = -INFINITY;
                for (int i = 0; i < N_parm; i++) grad_local[i] = 0.0;
            }
            else
            {
                log_prior_grad(theta_local, grad_local);
                *logpost_local = logll_tempered + logprior;
            }
        }
    }

    if (my_rank == root_rank)
    {
        save_swap_stack(iter, left_rank, accepted);
    }
    return accepted;
}


int local_static_sigma_stack(MPI_Status status, int my_rank, int n_ranks, int root_rank, int n_iter_a_stack, int n_iter_a_batch_base, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *running_Beta_Values, double *theta_local, double *grad_local, double *logpost_local)
{
    (void)status;
    (void)root_rank;
    int i_tmp = 0;
    int i_next = 0;
    int swap_every = (n_ranks > 1) ? read_optional_int_stack("SwapEvery", 0) : 0;
    int do_swap = (swap_every > 0);

    while (i_next < n_iter_a_stack)
    {
        int n_iter_a_batch = n_iter_a_batch_base;
        if (do_swap)
        {
            n_iter_a_batch = swap_every - (i_tmp % swap_every);
            if (n_iter_a_batch <= 0) n_iter_a_batch = swap_every;
        }
        if (i_tmp + n_iter_a_batch > n_iter_a_stack)
        {
            n_iter_a_batch = n_iter_a_stack - i_tmp;
        }
        i_next = i_tmp + n_iter_a_batch;

        double **chain_IterParm = alloc_2d_double(n_iter_a_batch, N_parm);
        for (int i = 0; i < N_parm; i++)
        {
            chain_IterParm[0][i] = theta_local[i];
        }
        *logpost_local = iter_batch_mala(chain_IterParm, ptr_sigma_prop, n_iter_a_batch,
                                         nline_data, data_NlineNdim, my_rank,
                                         ptr_i_accumul, ptr_i_accumul_accept,
                                         i_save_begin, *logpost_local,
                                         running_Beta_Values, grad_local);
        for (int i = 0; i < N_parm; i++)
        {
            theta_local[i] = chain_IterParm[n_iter_a_batch - 1][i];
        }
        free_2d_double(chain_IterParm);
        chain_IterParm = NULL;

        if (do_swap && ((*ptr_i_accumul % (unsigned)swap_every) == 0))
        {
            local_neighbor_swap(status, my_rank, n_ranks, root_rank, *ptr_i_accumul,
                                nline_data, data_NlineNdim, theta_local, grad_local,
                                logpost_local, running_Beta_Values);
            if (*ptr_i_accumul >= i_save_begin)
            {
                save_one_stack_state(results_dir, my_rank, theta_local, *logpost_local,
                                     *ptr_i_accumul, *ptr_i_accumul_accept);
            }
        }

        i_tmp = i_next;
    }
    return 0;
}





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
    int swap_every = (N_swap > 0) ? read_optional_int_stack("SwapEvery", 0) : 0;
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
            if ((N_swap > 0) && (swap_every > 0))
            {
                n_iter_a_batch = swap_every - (i_tmp % swap_every);
                if (n_iter_a_batch <= 0)
                {
                    n_iter_a_batch = swap_every;
                }
            }
            else
            {
                n_iter_a_batch_adjust = i4_unif_ab(-n_iter_a_batch_rand, n_iter_a_batch_rand);
                n_iter_a_batch = n_iter_a_batch_base + n_iter_a_batch_adjust;
                if (n_iter_a_batch < 1)
                {
                    n_iter_a_batch = 1;
                }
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
        ////////////////////////////////////////////////////
        //
        // Run a batch
        mpi_run_a_batch(status, my_rank, n_ranks, root_rank, rootsent_tag, slavereturn_tag, transit_BetaParm_root, n_iter_a_batch, i_save_begin, nline_data, data_NlineNdim, ptr_sigma_prop, ptr_i_accumul, ptr_i_accumul_accept, logpost_allranks_root, running_Beta_Values, transit_BetaParmdx_root);
        if (N_swap > 0)
        {
            if ((swap_every > 0) && (((*ptr_i_accumul) % (unsigned)swap_every) == 0))
            {
                attempt_neighbor_swap_stack(my_rank, root_rank, n_ranks, *ptr_i_accumul, transit_BetaParm_root, logpost_allranks_root, transit_BetaParmdx_root, nline_data, data_NlineNdim, running_Beta_Values);
                if (*ptr_i_accumul >= i_save_begin)
                {
                    save_boundary_state_after_swap(status, my_rank, n_ranks, root_rank, rootsent_tag, *ptr_i_accumul, *ptr_i_accumul_accept, transit_BetaParm_root, logpost_allranks_root);
                }
            }
        }
        //
        // sync since we need to pass logpost to the ranks in mpi_batch
        MPI_Barrier(MPI_COMM_WORLD);        //
        // Update i_tmp
        i_tmp = i_next;
    }
    //
    //
    return 0;
}





int save_one_stack_state(char *path, int i_rank, double *theta, double logpost, unsigned iter, unsigned accept)
{
    FILE *out;
    char fname[Fout_Len];

    snprintf(fname, sizeof fname, "%s%s%s%d%s", path, "/", FoutPre, i_rank, FoutSuf);
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can not create output file!\n");
        return 1;
    }

    for (int j = 0; j < N_parm; j++)
    {
        fprintf(out, "%.12e  ", theta[j]);
    }
    fprintf(out, "%.12f  %u  %u  \n", logpost, iter, accept);

    if (fclose(out) != 0)
    {
        fprintf(stderr, "Error in closing file!\n");
        return 1;
    }

    return 0;
}


int save_boundary_state_after_swap(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, unsigned iter, unsigned accept, double **transit_BetaParm_root, double *logpost_allranks_root)
{

    if (my_rank == root_rank)
    {
        save_one_stack_state(results_dir, root_rank, &transit_BetaParm_root[root_rank][0], logpost_allranks_root[root_rank], iter, accept);
        for (int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                MPI_Send(&transit_BetaParm_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, rootsent_tag + 20, MPI_COMM_WORLD);
                MPI_Send(&logpost_allranks_root[i_rank], 1, MPI_DOUBLE, i_rank, rootsent_tag + 21, MPI_COMM_WORLD);
            }
        }
    }
    else
    {
        double *theta = alloc_1d_double(N_parm);
        double logpost = 0.0;
        MPI_Recv(theta, N_parm, MPI_DOUBLE, root_rank, rootsent_tag + 20, MPI_COMM_WORLD, &status);
        MPI_Recv(&logpost, 1, MPI_DOUBLE, root_rank, rootsent_tag + 21, MPI_COMM_WORLD, &status);
        save_one_stack_state(results_dir, my_rank, theta, logpost, iter, accept);
        free_1d_double(theta);
        theta = NULL;
    }

    return 0;
}


int read_optional_int_stack(const char *name, int fallback)
{
    char *line = read_onepara("input.ini", (char *)name);
    if (line == NULL)
    {
        return fallback;
    }

    char dummy[128] = {0};
    int value = fallback;
    sscanf(line, "%[^:]:%d", dummy, &value);
    free(line);

    return value;
}


double safe_log_unif_stack(void)
{
    double u = drand48();
    if (u <= 0.0)
    {
        u = 1.0e-300;
    }

    return log(u);
}


int save_swap_stack(unsigned iter, int left_rank, int accepted)
{
    static FILE *out = NULL;
    static unsigned n_written = 0;
    char fname[100];

    if (out == NULL)
    {
        snprintf(fname, sizeof fname, "%s%s%s", results_dir, "/", "swap_stats.dat");
        if ((out = fopen(fname, "a")) == NULL)
        {
            fprintf(stderr, "Cannot create swap_stats.dat!\n");
            return 1;
        }
    }

    fprintf(out, "%u  %d  %d\n", iter, left_rank, accepted);
    n_written++;
    if ((n_written % 1000U) == 0U)
    {
        fflush(out);
    }

    return 0;
}


int eval_swapped_rank_state(int i_rank, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, int nline_data, double *data_NlineNdim, double *running_Beta_Values)
{
    double logll_tempered = 0.0;
    double logprior = 0.0;

    if (logll_beta_grad(&transit_BetaParm_root[i_rank][0], nline_data, data_NlineNdim, running_Beta_Values[i_rank], &logll_tempered, &transit_BetaParmdx_root[i_rank][0]) != 0)
    {
        logpost_allranks_root[i_rank] = -INFINITY;
        for (int i = 0; i < N_parm; i++)
        {
            transit_BetaParmdx_root[i_rank][i] = 0.0;
        }
        return 1;
    }

    logprior = log_prior(&transit_BetaParm_root[i_rank][0]);
    if ((!isfinite(logll_tempered)) || (!isfinite(logprior)))
    {
        logpost_allranks_root[i_rank] = -INFINITY;
        for (int i = 0; i < N_parm; i++)
        {
            transit_BetaParmdx_root[i_rank][i] = 0.0;
        }
        return 1;
    }

    log_prior_grad(&transit_BetaParm_root[i_rank][0], &transit_BetaParmdx_root[i_rank][0]);
    logpost_allranks_root[i_rank] = logll_tempered + logprior;

    return 0;
}


int attempt_neighbor_swap_stack(int my_rank, int root_rank, int n_ranks, unsigned iter, double **transit_BetaParm_root, double *logpost_allranks_root, double **transit_BetaParmdx_root, int nline_data, double *data_NlineNdim, double *running_Beta_Values)
{
    if (n_ranks < 2)
    {
        return 0;
    }

    int left_rank = -1;
    if (my_rank == root_rank)
    {
        left_rank = (int)floor(drand48() * (double)(n_ranks - 1));
        if (left_rank < 0)
        {
            left_rank = 0;
        }
        if (left_rank > n_ranks - 2)
        {
            left_rank = n_ranks - 2;
        }
        (void)drand48();
        (void)drand48();
    }
    MPI_Bcast(&left_rank, 1, MPI_INT, root_rank, MPI_COMM_WORLD);

    int right_rank = left_rank + 1;
    int accepted = 0;
    int need_logu = 0;
    double loga = -INFINITY;
    double logu = 0.0;
    double *tmp_grad = NULL;

    if (my_rank == root_rank)
    {
        double logL_left = 0.0;
        double logL_right = 0.0;
        tmp_grad = alloc_1d_double(N_parm);

        int bad_left = logll_beta_grad(&transit_BetaParm_root[left_rank][0], nline_data, data_NlineNdim, 1.0, &logL_left, tmp_grad);
        int bad_right = logll_beta_grad(&transit_BetaParm_root[right_rank][0], nline_data, data_NlineNdim, 1.0, &logL_right, tmp_grad);

        if ((bad_left == 0) && (bad_right == 0) && isfinite(logL_left) && isfinite(logL_right) && isfinite(log_prior(&transit_BetaParm_root[left_rank][0])) && isfinite(log_prior(&transit_BetaParm_root[right_rank][0])))
        {
            loga = (running_Beta_Values[left_rank] - running_Beta_Values[right_rank]) * (logL_right - logL_left);
            if (loga >= 0.0)
            {
                accepted = 1;
            }
            else
            {
                need_logu = 1;
            }
        }
    }

    MPI_Bcast(&need_logu, 1, MPI_INT, root_rank, MPI_COMM_WORLD);
    if (need_logu)
    {
        if (my_rank == left_rank)
        {
            logu = safe_log_unif_stack();
        }
        MPI_Bcast(&logu, 1, MPI_DOUBLE, left_rank, MPI_COMM_WORLD);
        if (my_rank == root_rank)
        {
            accepted = (logu < loga) ? 1 : 0;
        }
    }

    if (my_rank == root_rank)
    {

        if (accepted)
        {
            for (int i = 0; i < N_parm; i++)
            {
                double tmp = transit_BetaParm_root[left_rank][i];
                transit_BetaParm_root[left_rank][i] = transit_BetaParm_root[right_rank][i];
                transit_BetaParm_root[right_rank][i] = tmp;
            }

            eval_swapped_rank_state(left_rank, transit_BetaParm_root, logpost_allranks_root, transit_BetaParmdx_root, nline_data, data_NlineNdim, running_Beta_Values);
            eval_swapped_rank_state(right_rank, transit_BetaParm_root, logpost_allranks_root, transit_BetaParmdx_root, nline_data, data_NlineNdim, running_Beta_Values);
        }

        free_1d_double(tmp_grad);
        tmp_grad = NULL;
        save_swap_stack(iter, left_rank, accepted);
    }

    return accepted;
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


