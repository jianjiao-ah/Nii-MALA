////////////
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <sys/stat.h>
#include <errno.h>


#define DEST_SIZE 100


int N_parm; // N parameters of a sampling model
int N_iter; // N iterations of each chain
           
//double step_size;  // for Langevin dynamics only
	    
int N_stoptune; // stop tuning after N_stoptune
int N_begintune; // stop tuning after N_stoptune
                 //
int Tune_Ladder; // tune the ladder (1, before N_begintune) or not (0).
int N_stopTuneLadder; // tune the ladder (1, before N_begintune) or not (0).
//double trigger_tune_devi; //trigger 1 of ladder tuning: devi of mean (swap acceptance rates)
//double trigger_tune_sum; //trigger 2 of ladder tuning: sum of two neighbouring swap acceptance rates
double scale_tune_ladder; // a scale ratio in the simple ladder tuning algorithm.
double zero_stretch;     // how to adjust the ladder when swap acceptance ratio = 0
                 //
int N_beta; // N beta for N_beta parallel tempering chains
double *Beta_Values;
//
int n_iter_a_stack;      // 
int n_iter_a_batch_base; // 
int n_iter_a_batch_rand; //
int N_swap;              // 
int Swapmode;            // 
//
int n_iter_in_tune;      // 
//
double ar_ok_lower; 
double ar_ok_upper; 
double ar_best; 
double ar_accept_diff;
//
double sigma_scale_min;
double sigma_scale_max;
double sigma_scale_half_ratio;
//
double sigma_jumpin_ratio;
//
unsigned i_save_begin; // burning

double init_gp_ratio; // init_gp_sigma / prior_range
//
double *init_step_para;
int read_step_values(char *path);
//
double *scale_step_beta;
int read_scale_step_beta(char *path);






unsigned init_rand_seed; // init_random seed

int Fout_Len;
char *FoutPre; //prefix of output chains_files
char *FoutSuf; //suffix of output chains_files
char *results_dir;  //dir to save outputs

// user data file
char *Data_file;  
char *Delimiter; 
int ndim_data; 

// read the line containing a specific para_name
char *read_onepara(char *path, char *para_name)
{
    char *line_buf = NULL;
    size_t line_buf_size = 0;
    char *para_line = NULL;
    FILE *fp = fopen(path, "r");
    int found = 0;

    if (fp == NULL)
    {
        fprintf(stderr, "Error opening file '%s'\n", path);
        return NULL;
    }

    while (getline(&line_buf, &line_buf_size, fp) >= 0)
    {
        char *p = line_buf;
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '#' || *p == '\0' || *p == '\n')
            continue;

        char *colon = strchr(p, ':');
        if (colon == NULL)
            continue;

        char *end_key = colon - 1;
        while (end_key >= p && (*end_key == ' ' || *end_key == '\t')) end_key--;
        const size_t key_len = (size_t)(end_key - p + 1);

        if (strlen(para_name) == key_len && strncmp(p, para_name, key_len) == 0)
        {
            free(para_line);
            para_line = (char *)malloc(strlen(line_buf) + 1);
            if (para_line == NULL)
            {
                fprintf(stderr, "Error(readin.c): cannot allocate line for '%s'\n", para_name);
                fclose(fp);
                free(line_buf);
                return NULL;
            }
            strcpy(para_line, line_buf);
            found++;
        }
    }

    fclose(fp);
    free(line_buf);

    if (found > 1)
    {
        fprintf(stderr, "Error(readin.c): duplicate defination of '%s'!\n", para_name);
        free(para_line);
        return NULL;
    }
    if (found == 0)
    {
        fprintf(stderr, "Error: '%s' not found!\n", para_name);
        return NULL;
    }

    return para_line;
}

/*******************************************/

void read_chains_grid(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char dummy[DEST_SIZE] = {0};
    //
    para_name = "N_parm";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_parm);
    //
    para_name = "N_iter";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_iter);
    //
    para_name = "N_stoptune";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_stoptune);
    //
    para_name = "N_begintune";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_begintune);
    //
    //
    para_name = "Tune_Ladder";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &Tune_Ladder);
    //
    para_name = "N_stopTuneLadder";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_stopTuneLadder);
    //
    para_name = "scale_tune_ladder";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &scale_tune_ladder);
    //
    para_name = "zero_stretch";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &zero_stretch);
    //
    para_name = "N_beta";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_beta);
    //
    free(para_line);
    para_line = NULL;
}

void read_chain_out_name(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char dummy[DEST_SIZE] = {0};
    //
    FoutPre = (char*)malloc(DEST_SIZE);
    FoutSuf = (char*)malloc(DEST_SIZE);
    results_dir = (char*)malloc(DEST_SIZE);
    //
    para_name = "Fout_Len";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &Fout_Len);
    //
    para_name = "FoutPre";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%s", dummy, FoutPre);
    //
    para_name = "FoutSuf";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%s", dummy, FoutSuf);
    //
    para_name = "results_dir";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%s", dummy, results_dir);
    //
    free(para_line);
    para_line = NULL;
}



/*******************************************/

void read_data_desc(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char dummy[DEST_SIZE] = {0};
    //
    Data_file = (char*)malloc(DEST_SIZE);
    Delimiter = (char*)malloc(DEST_SIZE);
    //
    para_name = "Data_file";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%s", dummy, Data_file);
    //
    para_name = "ndim_data";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &ndim_data);
    //
    para_name = "Delimiter";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%s", dummy, Delimiter);
    if (strcmp(Delimiter, "blank")==0)
    {
        Delimiter = " ";
    }
    //
    free(para_line);
    para_line = NULL;
}



int read_beta_values(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char* token;
    //
    int found = 0;
    //
    Beta_Values = (double *) malloc(sizeof(double)*N_beta);
    //
    para_name = "Beta_Values";
    para_line = read_onepara(path, para_name);
    //
    token = strtok(para_line, ":");
 
    while ((token = strtok(NULL, ",")))
    {
	Beta_Values[found] = atof(token);
	found++;
    }
    //
    free(para_line);
    para_line = NULL;
    //
    // check number of found and number of N_beta
    if (found == N_beta)
    {
        return EXIT_SUCCESS; 
    } 
    else 
    {
	Beta_Values = NULL;
        return EXIT_FAILURE; 
    }
}


void read_sampling_para(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char dummy[DEST_SIZE] = {0};
    //
    para_name = "init_gp_ratio";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &init_gp_ratio);
    //
    para_name = "init_rand_seed";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%u", dummy, &init_rand_seed);
    //
    para_name = "i_save_begin";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%u", dummy, &i_save_begin);
    //
    para_name = "n_iter_a_stack";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &n_iter_a_stack);
    //
    para_name = "n_iter_a_batch_base";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &n_iter_a_batch_base);
    //
    para_name = "n_iter_a_batch_rand";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &n_iter_a_batch_rand);
    //
    para_name = "n_iter_in_tune";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &n_iter_in_tune);
    //
    para_name = "ar_ok_lower";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &ar_ok_lower);
    //
    para_name = "ar_ok_upper";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &ar_ok_upper);
    //
    para_name = "ar_best";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &ar_best);
    //
    para_name = "ar_accept_diff";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &ar_accept_diff);
    //
    para_name = "sigma_scale_half_ratio";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &sigma_scale_half_ratio);
    //
    para_name = "sigma_scale_min";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &sigma_scale_min);
    //
    para_name = "sigma_scale_max";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &sigma_scale_max);
    //
    para_name = "sigma_jumpin_ratio";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &sigma_jumpin_ratio);
    //
    para_name = "N_swap";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &N_swap);
    //
    para_name = "Swapmode";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%d", dummy, &Swapmode);
    //
    free(para_line);
    para_line = NULL;
}



int  make_dir(char *path)
{
    if (mkdir(path, 0755) == -1)
    {
        if (errno == EEXIST)
        {
            fprintf(stderr,
                    "ERROR: results_dir '%s' already exists; refusing to append "
                    "to a previous run.\n",
                    path);
        }
        else
        {
            fprintf(stderr, "ERROR: cannot create results_dir '%s': %s\n",
                    path, strerror(errno));
        }
        return 1;
    }
    return 0;
}


/*
void read_langevin(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char dummy[DEST_SIZE] = {0};
    //
    para_name = "step_size";
    para_line = read_onepara(path, para_name);
    sscanf(para_line, "%[^:]:%lf", dummy, &step_size);
    //
    //
    free(para_line);
    para_line = NULL;
}
*/



int read_step_values(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char* token;
    //
    int found = 0;
    //
    init_step_para = (double *) malloc(sizeof(double)*N_parm);
    //
    para_name = "init_step_para";
    para_line = read_onepara(path, para_name);
    //
    token = strtok(para_line, ":");
 
    while ((token = strtok(NULL, ",")))
    {
	init_step_para[found] = atof(token);
	found++;
    }
    //
    free(para_line);
    para_line = NULL;
    //
    // check number of found and number of N_beta
    if (found == N_parm)
    {
        return EXIT_SUCCESS; 
    } 
    else 
    {
	init_step_para = NULL;
        return EXIT_FAILURE; 
    }
}


int read_scale_step_beta(char *path)
{
    char *para_line; 
    //
    char *read_onepara(char *path, char *para_name);
    //
    char *para_name;
    //
    char* token;
    //
    int found = 0;
    //
    scale_step_beta = (double *) malloc(sizeof(double)*N_beta);
    //
    para_name = "scale_step_beta";
    para_line = read_onepara(path, para_name);
    //
    token = strtok(para_line, ":");
 
    while ((token = strtok(NULL, ",")))
    {
	scale_step_beta[found] = atof(token);
	found++;
    }
    //
    free(para_line);
    para_line = NULL;
    //
    // check number of found and number of N_beta
    if (found == N_beta)
    {
        return EXIT_SUCCESS; 
    } 
    else 
    {
	scale_step_beta = NULL;
        return EXIT_FAILURE; 
    }
}




// wraper: read all the input parameters
int read_input_ini(char *path)
{
    read_chains_grid(path);
    read_chain_out_name(path);
    // make sure read_chains_grid is called before read_beta_values.
    read_beta_values(path);
    // read Langevin paras
    //read_langevin(path);
    // read  describtion of user Data file
    read_data_desc(path);
    // read control parms of bayes sampling
    read_sampling_para(path);
    //
    read_step_values(path);
    read_scale_step_beta(path);


/*
    for (int i=0; i<N_parm; i++)
    {
        printf("%lf ", init_step_para[i]);
    }
    printf("\n");
    for (int i=0; i<N_beta; i++)
    {
        printf("%lf ", scale_step_beta[i]);
    }
    printf("\n");
*/



    return 0;
}









