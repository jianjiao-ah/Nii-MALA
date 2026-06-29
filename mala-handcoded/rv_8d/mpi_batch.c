/////////////////////////////////////////////////////
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "mpi.h"
#include "alloc.h"

extern int N_parm; // N_para of model parameters in each chain.
extern  double step_size; // step size
extern int Fout_Len;   // length of filename to save chains
extern char *FoutPre; //prefix of output chains_files
extern char *FoutSuf; //suffix of output chains_files
extern char *results_dir; //dir to save outputs
extern int N_swap;
extern double r8_normal_01();  //  rand_func.c 

// ...iter the batch, main work done here
double iter_batch_mala(double **chain_IterParm, double *ptr_sigma_prop, int n_iter_a_batch, int nline_data, double *data_NlineNdim, int i_rank, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, unsigned i_save_begin, double logpost_old, double *running_Beta_Values, double *chain_Parmdx);
//
// ...save the batch: save the chain selected (original chain file)
int save_the_batch(double **chain_IterParm, int n_iter_a_batch, char *path, int i_rank, double *logpost, int *accumul, int *accumul_accept);
// ...save gradients for each sampled state into a separate file
int save_grad_batch(double **grad_chain_IterParmdx, int n_iter_a_batch, char *path, int i_rank);
//
// ...save the details of the all the sampled chain(including abandoned ones), logll, logpri.
int save_log_posterior(double *ptr_one_chain, double logll_tempered, double logprior,char *path, int i_rank);
//
// ...to check and bounce the parms in the allowed range
int para_boundary(double *ptr_one_chain_new);
char *read_onepara(char *path, char *para_name);
int read_optional_int_batch(const char *name, int fallback);

// ...make a gaussian_pro
double do_gaussian_propose(double *ptr_one_chain, double *ptr_one_chain_new, double *ptr_sigma_prop);
// save debug in do_gaussian_propose
int save_debug_gaussian_proposal(double *ptr_one_chain_new, double *ptr_sigma_prop);

//double do_mala_propose(double *ptr_one_chain, double *ptr_one_chain_new, double *ptr_sigma_prop, double *grad_old);
int do_mala_propose(double *ptr_one_chain_old, double *ptr_one_chain_new, double *ptr_sigma_prop, double *grad_old, double logpost_old);
// double q_factor in mala propose
double calc_mala_H(double *ptr_one_chain_old, double *ptr_one_chain_new, double logpost_old, double logpost_new, double *grad_old, double *grad_new, double *ptr_sigma_prop);

// returns a unit pseudonormal R8 useing the Box Muller method.
double r8_normal_01();


int logll_beta_grad(double *ptr_one_chain, int nline_data, double *data_NlineNdim, double beta_one, double *y_logll, double *grad_dydx);

// log prior
double log_prior(double *ptr_one_chain);
void log_prior_grad(double *ptr_one_chain, double *grad);



int mpi_run_a_batch(MPI_Status status, int my_rank, int n_ranks, int root_rank, int rootsent_tag, int slavereturn_tag, double **transit_BetaParm_root, int n_iter_a_batch, unsigned i_save_begin, int nline_data, double *data_NlineNdim, double *ptr_sigma_prop, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, double *logpost_allranks_root, double *running_Beta_Values, double **transit_BetaParmdx_root)
{    
    //
    if( my_rank == root_rank )
    {
    // Work for root_rank
        //
        for(int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                //...tell a slave the init_of_batch parm 
                MPI_Send(&transit_BetaParm_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, rootsent_tag+2, MPI_COMM_WORLD);
                //...tell a slave the logpost
                MPI_Send(&logpost_allranks_root[i_rank], 1, MPI_DOUBLE, i_rank, rootsent_tag+3, MPI_COMM_WORLD);
                //...tell a slave the BetaParmdx
                MPI_Send(&transit_BetaParmdx_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, rootsent_tag+4, MPI_COMM_WORLD);
            }
        }
        //
        // Run the batch for root
        double **chain_IterParm_root;
        chain_IterParm_root = alloc_2d_double(n_iter_a_batch, N_parm);
	// dx
        double *chain_Parmdx_root;
        chain_Parmdx_root = alloc_1d_double(N_parm);
        // ...copy the first parm_set from tranist_B.P. array
        for(int i = 0; i < N_parm; i++)
	{
            chain_IterParm_root[0][i] = transit_BetaParm_root[root_rank][i];
            chain_Parmdx_root[i] = transit_BetaParmdx_root[root_rank][i];
        }
        // ...copy the logpost_old for root
        double logpost_old_root;
        logpost_old_root = logpost_allranks_root[root_rank];
        //
        // Iterate array : chain, n_iter_a_batch, beta
        //    chain_IterParm filled, logpost_allranks_root, chain_Parmdx_root updated         
	//
        logpost_allranks_root[root_rank] = iter_batch_mala(chain_IterParm_root, ptr_sigma_prop, n_iter_a_batch, nline_data, data_NlineNdim, root_rank, ptr_i_accumul, ptr_i_accumul_accept, i_save_begin, logpost_old_root, running_Beta_Values, chain_Parmdx_root);
        // ...copy the final parm_set and dx_at_parm to tranist_B.P. and transit_B.P.dx array
        for(int i = 0; i < N_parm; i++)
	{
 	    transit_BetaParm_root[root_rank][i] = chain_IterParm_root[n_iter_a_batch-1][i];
 	    transit_BetaParmdx_root[root_rank][i] = chain_Parmdx_root[i];
	}
	//
        for(int i_rank = 0; i_rank < n_ranks; i_rank++)
        {
            if (i_rank != root_rank)
            {
                // Collect the final iteration parmES from the slave processes. 
                MPI_Recv(&transit_BetaParm_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, slavereturn_tag, MPI_COMM_WORLD, &status);
                // Collect logpost_allranks_root[i_rank]s from slaves
                MPI_Recv(&logpost_allranks_root[i_rank], 1, MPI_DOUBLE, i_rank, slavereturn_tag+1, MPI_COMM_WORLD, &status);
                // Collect the final parm.dx from the slave processes. 
                MPI_Recv(&transit_BetaParmdx_root[i_rank][0], N_parm, MPI_DOUBLE, i_rank, slavereturn_tag+2, MPI_COMM_WORLD, &status);
            }
        }
        //
        // Free temporary memory alloc.ed
        free_2d_double(chain_IterParm_root);
        chain_IterParm_root = NULL;
        free_1d_double(chain_Parmdx_root);
        chain_Parmdx_root = NULL;
        //
    } 
    else  
    {
    // Work for slave_rank
        // I must be a slave process, so I must receive my array segment. storing it in a "local" array.
        //
        // Receive the first parm_set (in tranist_B.P. array) from root
        double **chain_IterParm_slave;
        chain_IterParm_slave = alloc_2d_double(n_iter_a_batch, N_parm);
        MPI_Recv(&chain_IterParm_slave[0][0], N_parm, MPI_DOUBLE, root_rank, rootsent_tag+2, MPI_COMM_WORLD, &status);
        // Receive the logpost_old
        double logpost_old_slave;
        MPI_Recv(&logpost_old_slave, 1, MPI_DOUBLE, root_rank, rootsent_tag+3, MPI_COMM_WORLD, &status);
        // Receive the BetaParmdx 
        double *chain_Parmdx_slave;
        chain_Parmdx_slave = alloc_1d_double(N_parm);
        MPI_Recv(&chain_Parmdx_slave[0], N_parm, MPI_DOUBLE, root_rank, rootsent_tag+4, MPI_COMM_WORLD, &status);
        // Iter the chains
        double logpost_final_slave;
        logpost_final_slave = iter_batch_mala(chain_IterParm_slave, ptr_sigma_prop,  n_iter_a_batch, nline_data, data_NlineNdim, my_rank, ptr_i_accumul, ptr_i_accumul_accept, i_save_begin, logpost_old_slave, running_Beta_Values, chain_Parmdx_slave);
        //
        // Send root_rank the final parm set, logpost, parm.dx
        MPI_Send(&chain_IterParm_slave[n_iter_a_batch-1][0], N_parm, MPI_DOUBLE, root_rank, slavereturn_tag, MPI_COMM_WORLD); 
        MPI_Send(&logpost_final_slave, 1, MPI_DOUBLE, root_rank, slavereturn_tag+1, MPI_COMM_WORLD); 
        MPI_Send(&chain_Parmdx_slave[0], N_parm, MPI_DOUBLE, root_rank, slavereturn_tag+2, MPI_COMM_WORLD);
	//
        //
        // Free temporary memory alloc.ed
        free_2d_double(chain_IterParm_slave);
        chain_IterParm_slave = NULL;
        free_1d_double(chain_Parmdx_slave);
        chain_Parmdx_slave = NULL;
    }
    //
    return 0;
}


double iter_batch_mala(double **chain_IterParm, double *ptr_sigma_prop, int n_iter_a_batch, int nline_data, double *data_NlineNdim, int i_rank, unsigned *ptr_i_accumul, unsigned *ptr_i_accumul_accept, unsigned i_save_begin, double logpost_old, double *running_Beta_Values, double *chain_Parmdx)
{
    //
    int *accumul_accept;
    int *accumul;
    accumul_accept = alloc_1d_int(n_iter_a_batch);
    accumul = alloc_1d_int(n_iter_a_batch);
    //
    double *logpost;
    logpost = alloc_1d_double(n_iter_a_batch);
    //
    // gradient of log posterior for each saved chain in this batch
    double **grad_chain_IterParmdx;
    grad_chain_IterParmdx = alloc_2d_double(n_iter_a_batch, N_parm);
    //
    // the logpost of the final chain to pass out
    double logpost_final;
    //
    double logll_tempered_new;
    double logprior_new;
    double logpost_new;
    //
    double H;
    double rand_unif;
    //
    // redundant poiterS to make the code clear
    double *ptr_one_chain_old;
    double *ptr_one_chain_new;
    double *ptr_one_chain_toset;
    // the old chain for i=0, here the parms are directly passed by mpi_ (transit_2d)
    ptr_one_chain_old = &chain_IterParm[0][0];
    // chain new is a seperate memory alloc, free_ed in the ends
    ptr_one_chain_new = alloc_1d_double(N_parm);

    //debug int used to turn on int save_log_posterior
    int save_allch_ll = 0; 
    
    // set the initial first logpost 
    *(logpost+0) = logpost_old;
    //
    double *grad_old;
    grad_old = alloc_1d_double(N_parm);
    for (int i=0; i<N_parm; i++)
    {
        grad_old[i] = chain_Parmdx[i];
    }
    //
    //
    double *grad_new;
    grad_new = alloc_1d_double(N_parm);
    //
    //
    int i = 0;
    //
    while  (i<n_iter_a_batch)
    { 

        // check if copy old chain to ptr_one_chain is needed
        int copy_old = 1;
        //
        ////////////////////////////
        if (i>0)
        {
            // set the old logpost
            logpost_old = *(logpost+i-1);
            // set the address of of ptr_one_chain to the (i-1)_th set of chains
            ptr_one_chain_old = &chain_IterParm[i-1][0];
        }
        ptr_one_chain_toset = &chain_IterParm[i][0];
	

        // ...propose new chain using MALA propose
	//      this function has been extensively tested
        do_mala_propose(ptr_one_chain_old, ptr_one_chain_new, ptr_sigma_prop, grad_old, logpost_old);
	//
	// ...check and bounce the parms in range
	para_boundary(ptr_one_chain_new);

	
        /////////////////////////
	// passive y, the logll_tempered in this case
	//  NOTE: in this test logll is just a test function(not loglikelihood)
        double *ptr_logll_tempered_new;
        ptr_logll_tempered_new = &logll_tempered_new;
        //
        logll_beta_grad(ptr_one_chain_new, nline_data, data_NlineNdim, running_Beta_Values[i_rank], ptr_logll_tempered_new, grad_new);
        //
        //  printf("mpi batch logll_temped %.15f\n", logll_tempered_new);
        
	// Current RV target uses both log-prior and its gradient.
	logprior_new = log_prior(ptr_one_chain_new);
	log_prior_grad(ptr_one_chain_new, grad_new);
	logpost_new = logll_tempered_new + logprior_new;
       

        // calc H
	H = calc_mala_H(ptr_one_chain_old, ptr_one_chain_new, logpost_old, logpost_new, grad_old, grad_new, ptr_sigma_prop);


        /////////// MH-algorithm ///////////
        // NOTE: not compute Hastings ratio in the 1st_criterion to avoid overflow of exp function
        //
        //
        if ( H >= 1 )
        {
            for (int j=0; j<N_parm; j++)
            {
                *(ptr_one_chain_toset + j) = *(ptr_one_chain_new+j); // 1st setting, total 3
            }
            //
            *(logpost+i) = logpost_new; // 1st setting, total 3
            (*ptr_i_accumul_accept)++;
            copy_old = 0;
        }
        else
        {
            rand_unif = drand48( );
            if (rand_unif < H)
            {
                for (int j=0; j<N_parm; j++)
                {
                    *(ptr_one_chain_toset + j) = *(ptr_one_chain_new+j); // 2nd setting, total 3
                }
                //
                *(logpost+i) = logpost_new; // 2nd setting, total 3
                (*ptr_i_accumul_accept)++;
                copy_old = 0;
            }
        }
        //
        //// copy old values to ptr_one_chain if no jump made, 0th direct passed thus no need
        if ( (copy_old) && (i>0) )
        {
            for (int j=0; j<N_parm; j++)
            {
                *(ptr_one_chain_toset + j) = chain_IterParm[i-1][j]; // 3rd setting, total 3
            }
            //
            // set i_th logpost to old value if not updated in the MH part
            *(logpost+i) = logpost_old;  // 3rd setting, total 3
        }
        //
        // keep grad_old in sync with the current chain state when jumped
        if (copy_old == 0)
        {
            for (int j=0; j<N_parm; j++)
            {
                grad_old[j] = grad_new[j];
            }
        }
        // store gradient for current chain state
        for (int j=0; j<N_parm; j++)
        {
            grad_chain_IterParmdx[i][j] = grad_old[j];
        }
        // 
        ///////////////////////////////
        // ...save all the proposaed chains (including abandaned)
        if (save_allch_ll)
        {
            save_log_posterior(ptr_one_chain_new, logll_tempered_new, logprior_new, results_dir, i_rank);
        }
        /////////////////////////////
        //
        ////// update i_*s ////
        (*ptr_i_accumul)++;
        *(accumul+i) = *ptr_i_accumul;
        //
        *(accumul_accept+i) = *ptr_i_accumul_accept;
        //
        i++;
    //
    }
    //
    //////// save chain stuff or not ////
    if (*ptr_i_accumul >= i_save_begin)
    {
       
        save_the_batch(chain_IterParm, n_iter_a_batch, results_dir, i_rank, logpost, accumul, accumul_accept);
        
        /* save_grad_batch(grad_chain_IterParmdx, n_iter_a_batch, results_dir, i_rank); */
    }
    //
    ///////////////////
    //
    // pass out logpost final
    logpost_final = logpost[n_iter_a_batch-1];
    //
    // pass out grad_new (final)
    for (int i=0; i<N_parm; i++)
    {
        chain_Parmdx[i] = grad_old[i];
    }
    //
    //
    free_1d_double(grad_new);
    grad_new = NULL;
    //////////////////
    free_1d_double(ptr_one_chain_new);
    ptr_one_chain_new = NULL;
    //
    free_1d_double(logpost);
    logpost = NULL;
    //
    free_2d_double(grad_chain_IterParmdx);
    grad_chain_IterParmdx = NULL;
    //
    free_1d_int(accumul_accept);
    accumul_accept = NULL;
    //
    free_1d_int(accumul);
    accumul_accept = NULL;
    //
    //////////////////
    return logpost_final;
}


double do_gaussian_propose(double *ptr_one_chain, double *ptr_one_chain_new, double *ptr_sigma_prop)
{

    //
    double x;
    double dx;
    double sigma_prop_x;
    //
    double q_factor;
    //
    int debug = 0;
    //
    for (int i = 0; i < N_parm; i++)
    {
        x = *(ptr_one_chain+i);
        //
        sigma_prop_x = *(ptr_sigma_prop+i);
        dx = r8_normal_01()*sigma_prop_x;
        // 
        // prop new parm chain
        *(ptr_one_chain_new+i) = x + dx;
        //
    }
    //
    if (debug)
    {
        save_debug_gaussian_proposal(ptr_one_chain_new, ptr_sigma_prop);
    }
        //
    //
    //proposal ratio factor is 1 since jump is symmetric
    q_factor = 1;
    return q_factor;
}



int save_debug_gaussian_proposal(double *ptr_one_chain, double *ptr_sigma_prop)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s", results_dir, "/", "debug_gaussian_prop");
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
        fprintf(out, "%.12e", *(ptr_one_chain+i));
        fprintf(out, "   ");
        fprintf(out, "%lf", *(ptr_sigma_prop+i));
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





int save_log_posterior(double *ptr_one_chain, double logll_tempered_new, double logprior_new, char *path, int i_rank)
{
    FILE *out;
    //
    // set fnames
    char fname[Fout_Len];
    snprintf(fname, sizeof fname, "%s%s%s%d%s%s", path, "/",  FoutPre, i_rank, FoutSuf, ".all.ll");
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    // save the parm and ll whether the chain jumps or not
    for (int i=0; i<N_parm; i++)
    {
        fprintf(out, "%.12e", *(ptr_one_chain+i));
        fprintf(out, "  ");
    }
    fprintf(out, "%lf", logll_tempered_new);
    fprintf(out, "  ");
    // logprior_new inf debuging
    fprintf(out, "%lf", logprior_new);
    fprintf(out, "  ");
    fprintf(out, "%lf", logprior_new + logll_tempered_new);
    fprintf(out, "\n");
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}


int read_optional_int_batch(const char *name, int fallback)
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


int save_the_batch(double **chain_IterParm, int n_iter_a_batch, char *path, int i_rank, double *logpost, int *accumul,  int *accumul_accept)
{
    FILE *out;
    char fname[Fout_Len];
    snprintf(fname, sizeof fname, "%s%s%s%d%s", path, "/",  FoutPre, i_rank, FoutSuf);
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can not create output file!\n");
        exit(3);
    }

    // save chains. When swap is active, swap-boundary rows are saved after swap in mpi_stack.c.
    static int cached_swap_every = -1;
    if (cached_swap_every < 0)
    {
        cached_swap_every = (N_swap > 0) ? read_optional_int_batch("SwapEvery", 0) : 0;
    }
    int swap_every = cached_swap_every;
    for (int i=0; i<n_iter_a_batch; i++)
    {
        if ((swap_every > 0) && ((accumul[i] % swap_every) == 0))
        {
            continue;
        }
        for (int j=0; j<N_parm; j++)
        {
            fprintf(out, "%.12e  ",  chain_IterParm[i][j]);
        }
        fprintf(out, "%.12f  %d  %d  \n",  logpost[i], accumul[i], accumul_accept[i]);
    }

    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    return 0;
}


int save_grad_batch(double **grad_chain_IterParmdx, int n_iter_a_batch, char *path, int i_rank)
{
    FILE *out;
    //
    // set fnames for gradient file, e.g. results_dir/grad_chain0.dat
    char fname[Fout_Len];
    snprintf(fname, sizeof fname, "%s%s%s%s%d%s", path, "/", "grad_", FoutPre, i_rank, FoutSuf);
    //
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create gradient output file!\n");
        exit(3);
    }
    //
    for (int i = 0; i < n_iter_a_batch; i++)
    {
        for (int j = 0; j < N_parm; j++)
        {
            fprintf(out, "%.12e", grad_chain_IterParmdx[i][j]);
            fprintf(out, "  ");
        }
        fprintf(out, "\n");
    }
    //
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing gradient file!\n");
    //
    return 0;
}

int do_mala_propose(double *ptr_one_chain_old, double *ptr_one_chain_new, double *ptr_sigma_prop, double *grad_old, double logpost_old)
{

    //
    (void)logpost_old;
    double x;
    double dx;
    double sigma_prop_x;
    double sqrt_sigma_prop_x;
    //
    int debug = 0;
    //
    for (int i = 0; i < N_parm; i++)
    {
        x = *(ptr_one_chain_old+i);
        //
        sigma_prop_x = *(ptr_sigma_prop+i);
        //
        sqrt_sigma_prop_x = sqrt(2.0*sigma_prop_x);
	//
        dx =  sigma_prop_x  * grad_old[i] + sqrt_sigma_prop_x * r8_normal_01();
        // 
        // prop new parm chain
        *(ptr_one_chain_new+i) = x + dx;
        //
	//
    }
    //
    if (debug)
    {
        save_debug_gaussian_proposal(ptr_one_chain_new, ptr_sigma_prop);
    }
        //
    //
    return 0;
}


double calc_mala_H(double *ptr_one_chain_old, double *ptr_one_chain_new,
                   double logpost_old, double logpost_new,
                   double *grad_old, double *grad_new,
                   double *ptr_sigma_prop)
{
    double r_o_n;
    double r_n_o;
    double log_qfactor_o_n;
    double log_qfactor_n_o;
    double logH;
    double H;

 
    log_qfactor_o_n = 0.0;  // log q(x | x')
    log_qfactor_n_o = 0.0;  // log q(x'|x)

  
    for (int i = 0; i < N_parm; i++)
    {
        double sigma_prop_x;
        sigma_prop_x = *(ptr_sigma_prop + i);

        // r_n_o = x' - x - sigma * grad_old (forward: old to new)
        r_n_o = (*(ptr_one_chain_new + i)
               - *(ptr_one_chain_old + i)
               - sigma_prop_x * grad_old[i]);

        // r_o_n = x - x' - sigma * grad_new (reverse: new to old)
        r_o_n = (*(ptr_one_chain_old + i)
               - *(ptr_one_chain_new + i)
               - sigma_prop_x * grad_new[i]);
        // log q(x'|x) ∝ - r_n_o^2 / (4 * sigma)
        log_qfactor_n_o = log_qfactor_n_o - (r_n_o * r_n_o) / (4.0 * sigma_prop_x);

        // log q(x|x') ∝ - r_o_n^2 / (4 * sigma)
        log_qfactor_o_n = log_qfactor_o_n - (r_o_n * r_o_n) / (4.0 * sigma_prop_x);
    }

    // logH = [logπ(new) - logπ(old)] + [log q(old|new) - log q(new|old)]
    logH = (logpost_new - logpost_old) + (log_qfactor_o_n - log_qfactor_n_o);

    
    if (logH >= 0.0)
    {
        H = 1.0;
    }
    else
    {
        H = exp(logH);
    }
   
    if (H > 1.0)
    {
        H = 1.0;
    }
    if (H < 0.0)
    {
        H = 0.0;
    }

    return H;
}

