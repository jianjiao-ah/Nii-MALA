//////////////////////////////////
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define DEST_SIZE 100

// NOTE: the description of all parameters starts from line 714

//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
////// Part 0
////// General part, no need to change in most cases
//////////////////////////////////////////////////////////////////////////////
//
// Number of parameters
extern int N_parm;
//
// Gaussian proposal array
double *sigma_parm_min = NULL;
double *sigma_parm_max = NULL;
//
// Range to scale gaussian proposal
extern double sigma_scale_min;
extern double sigma_scale_max;
//
// initial gaussian proposal ratio to the paramter range
extern double init_gp_ratio;
//
// Define results directory
extern char *results_dir; //dir to save outputs
//
/////////////////////////////////////
//NOTE: change log_prior in mpi_batch/init if func_prototype is changed
double log_prior(double *ptr_one_chain);
//
////////////////////
//calc sigma scale boundary (function in user_prior.c)
int calc_sigma_scale_boundary(double sigma_scale_min, double sigma_scale_max, double *sigma_parm_min, double *sigma_parm_max);
//
//
// useful random number genetors
double r8_normal_ab ( double a, double b );
double r8_unif_ab ( double a, double b );
double r8_logunif_ab ( double a, double b );
double normal_pdf(double x, double mean, double sd);
//
//
///////////////////
// prototype no need to chaneg, contents need change
void read_parm_range(char *path);
//
//
///////////////////////////////////////////////
// check if modification is needed or not
///////////////////
int save_debug_para_boundary(char *p_s, double p, double p_min, double p_max);
//
//

double bounce_inside(double para, double para_min, double para_max)
{
//
    if (para > para_max)
    {
        para = para_max - (para - para_max);
        para = fmax(para, para_min);
    }
    if (para < para_min)
    {
        para = para_min + (para_min - para);
        para = fmin(para, para_max);
    }
    //
    return para;
}


//////////////////////////////////////////////////////////////////////////////
////// Part 1
////// define how many parameters in the model
////// their values are read from input files by read_parm_range(char *path)
//
double *para_min = NULL;
double *para_max = NULL;
static int parm_range_loaded = 0;

//
/////// Part 2: read prior range
///////   NOTE: Input Min and Max in default.
///////   NOTE: Add your own control para (mean, std, etc) in case of needed.
////////////////////////////////////////////
//
void read_parm_range(char *path)
{
    if (parm_range_loaded)
    {
        return;
    }

    char *para_line = NULL;
    char para_name[DEST_SIZE];
    //
    char *read_onepara(char *path, char *para_name);
    //
    char dummy[DEST_SIZE] = {0};
    //
    
    // Only allocate memory if it hasn't been allocated yet
    if (para_min == NULL) {
        para_min = (double *) malloc(sizeof(double)*N_parm);
    }
    if (para_max == NULL) {
        para_max = (double *) malloc(sizeof(double)*N_parm);
    }
    //
    for (int i=0; i<N_parm; i++)
    {
        //
        sprintf(para_name, "para%d_max", i);
        para_line = read_onepara(path, para_name);
        if (para_line != NULL) {
            sscanf(para_line, "%[^:]:%lf", dummy, &para_max[i]);
            free(para_line);
            para_line = NULL;
        }
        
        //
        sprintf(para_name, "para%d_min", i);
        para_line = read_onepara(path, para_name);
        if (para_line != NULL) {
            sscanf(para_line, "%[^:]:%lf", dummy, &para_min[i]);
            free(para_line);
            para_line = NULL;
        }
        //
    }
    
    parm_range_loaded = 1;
    //  
}

///////////////////////////////////////////////////////////////////////////////
///////   Part 3: initialize prior, part 1 
///////   NOTE: uniform initialization in default.
///////   NOTE: Specify your own init function in case of needed.
////////////////////////////////////////////
//
// set init parameter at N_ITER = 0
double para_init(double p_min, double p_max)
{
    double para;
    para = r8_unif_ab(p_min, p_max);
    return para;
}
//

//////////////////////////////////
//////////////////////////////////
//////////////////////////////////
///////   Part 4 initialize, part 2
///////   NOTE: uniform initialization in default.
///////   NOTE: Specify your own init function in case of needed.
//
// set init parameter at N_ITER = 0
void init_parm_set(int seed, double* chain_parm)
{
    // rand seed
    srand48(seed);
    //
    char *input_file; 
    input_file = "input.ini";
    // read the range
    read_parm_range(input_file);
    //
    for (int i=0; i<N_parm; i++)
    {
        chain_parm[i] = para_init(para_min[i], para_max[i]);
    }
    if (N_parm == 8)
    {
        while (chain_parm[3] * chain_parm[3] + chain_parm[4] * chain_parm[4] > 1.0)
        {
            chain_parm[3] = para_init(para_min[3], para_max[3]);
            chain_parm[4] = para_init(para_min[4], para_max[4]);
        }
    }
    //
    ////// set sigma tuning range of parms
    //
    
    // Only allocate memory if it hasn't been allocated yet
    if (sigma_parm_min == NULL) {
        sigma_parm_min = (double *) malloc(sizeof(double)*N_parm);
    }
    if (sigma_parm_max == NULL) {
        sigma_parm_max = (double *) malloc(sizeof(double)*N_parm);
    }
    //
    // initilize
    for (int i=0; i<N_parm; i++)
    {
       sigma_parm_min[i] = 0;
       sigma_parm_max[i] = 0;
    }
    //
    calc_sigma_scale_boundary(sigma_scale_min, sigma_scale_max, sigma_parm_min, sigma_parm_max);
}

//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
///////   Part 5: calc the scaling boundary of each para
////////////////////////////////////////////
////////////////////////////////////////////
////////////////////////////////////////////
int calc_sigma_scale_boundary(double sigma_scale_min, double sigma_scale_max, double *sigma_parm_min, double *sigma_parm_max)
{
    //
    int sigma_bound_ok = 0;
    //
    for (int i=0; i<N_parm; i++)
    {
        sigma_parm_min[i]= sigma_scale_min * (para_max[i] - para_min[i]);
        sigma_parm_max[i]= sigma_scale_max * (para_max[i] - para_min[i]);
    }

    //
    for (int i=0; i<N_parm; i++)
    {
        // each of the following case is a error, sum how many bad sigma
        if (sigma_parm_min[i] < 0)
        {
            sigma_bound_ok++;
        }
        //
        if (sigma_parm_max[i] < 0)
        {
            sigma_bound_ok++;
        }
        if ((sigma_parm_max[i] - sigma_parm_min[i]) < 0)
        {
            sigma_bound_ok++;
        }
    }
    //
    ///////
    //
    if (sigma_bound_ok > 0)
    {
        printf("ERR: bad sigma_parm_min/max TIMES!\n");
        return 1;
    }
    else
    {
        return 0;
    }
}


//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
///////   Part 6: init gaussian proposal
///////
////////////////////////////////////////////
////////////////////////////////////////////
////////////////////////////////////////////
//
// set init gaussian proposal for the sampling

int init_gaussian_proposal(double *ptr_sigma_prop, double init_gp_ratio, double *init_step_para, double *scale_step_beta, int my_rank)
{
    //
    // PingPong outilers inside the allowed prior range
    //
    double para_gp;
    //
    for (int i=0; i<N_parm; i++)
    {
        para_gp = (para_max[i] - para_min[i]) * init_gp_ratio * init_step_para[i] * scale_step_beta[my_rank];
        *(ptr_sigma_prop+i) = para_gp;
    }

    //
    return 0; 
    //
}
   
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
///////   Part 6: check if a proposed point is within the range
///////
////////////////////////////////////////////
////////////////////////////////////////////
//
// TODO: add a new function for this ugly long boring function.
//
int para_boundary(double *ptr_one_chain_new)
{
    //
    // PingPong outilers inside the allowed prior range
    //
    double para_tmp;
    //
    for (int i=0; i<N_parm; i++)
    {
        para_tmp = *(ptr_one_chain_new+i);
        if (N_parm == 8 && i == 2)
        {
            const double width = para_max[i] - para_min[i];
            while (para_tmp < para_min[i]) para_tmp += width;
            while (para_tmp > para_max[i]) para_tmp -= width;
            *(ptr_one_chain_new+i) = para_tmp;
        }
        else
        {
            *(ptr_one_chain_new+i) = bounce_inside(para_tmp, para_min[i], para_max[i]);
        }
    }
    //

    //
    return 0;
}
       
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
///////   Part 7: log prior
///////   NOTE: Write your own prior function of all parameters
///////
////////////////////////////////////////////
////////////////////////////////////////////
//
// NOTE: para_boundary ensures: ((a<=a_max) && (a>=a_min))
//
////////////////////////////////////////////
//

/////////////////////////
double prior_para(double p_min, double p_max)
{
    return 1.0/(p_max-p_min);
}
//

//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////
/////// Part 8: Combine all prior distributions 
///////
////////////////////////////////////////////
//
static double normal_cdf_local(double x, double mu, double sd)
{
    return 0.5 * (1.0 + erf((x - mu) / (sd * sqrt(2.0))));
}

double log_prior(double *ptr_one_chain)
{
    if (N_parm == 8)
    {
        const double ecc_sin = ptr_one_chain[3];
        const double ecc_cos = ptr_one_chain[4];
        const double jitter = ptr_one_chain[7];
        const double ecc = ecc_sin * ecc_sin + ecc_cos * ecc_cos;
        read_parm_range("input.ini");
        for (int i = 0; i < N_parm; i++)
        {
            if (ptr_one_chain[i] < para_min[i] || ptr_one_chain[i] > para_max[i])
            {
                return -INFINITY;
            }
        }
        if (ecc > 1.0)
        {
            return -INFINITY;
        }

        const double pi = 3.14159265358979323846;
        const double jitter_mu = 5.0;
        const double jitter_sd = 5.0;
        const double jitter_z = normal_cdf_local(para_max[7], jitter_mu, jitter_sd)
                              - normal_cdf_local(para_min[7], jitter_mu, jitter_sd);
        if (jitter_z <= 0.0)
        {
            return -INFINITY;
        }
        const double z = (jitter - jitter_mu) / jitter_sd;

        double lp = 0.0;
        for (int i = 0; i < 7; i++)
        {
            const double width = para_max[i] - para_min[i];
            if (width <= 0.0)
            {
                return -INFINITY;
            }
            lp += -log(width);
        }
        lp += -0.5 * z * z - log(jitter_sd * sqrt(2.0 * pi)) - log(jitter_z);
        return lp;
    }

    return 0.0;
}


void log_prior_grad(double *ptr_one_chain, double *grad)
{
    if (N_parm == 8)
    {
        const double jitter_mu = 5.0;
        const double jitter_sd = 5.0;
        grad[7] += -(ptr_one_chain[7] - jitter_mu) / (jitter_sd * jitter_sd);
    }
}

////////////////////////////////////////////
////////////////////////////////////////////
/////  Save para debug
/////  NO need to change
////////////////////////////////////////////
////////////////////////////////////////////
//
//
int save_debug_para_boundary(char *p_s, double p, double p_min, double p_max)
{
    FILE *out;
    //
    // set fnames
    char fname[100];

    snprintf(fname, sizeof fname, "%s%s%s%s", results_dir, "/", p_s, ".debug_para_boundary");
    //printf("%s\n", fname);
    //
    // open files
    if ((out = fopen(fname, "a")) == NULL)
    {
        fprintf(stderr, "Can't create output file!\n");
        exit(3);
    }
    //
    fprintf(out, "%f", p);
    fprintf(out, "  ");
    fprintf(out, "%f", p_min);
    fprintf(out, "  ");
    fprintf(out, "%f", p_max);
    fprintf(out, "\n");
    //
    // close files
    if (fclose(out) != 0)
        fprintf(stderr, "Error in closing file!\n");
    //
    return 0;
}
