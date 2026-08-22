
#include <stdio.h>
#include <math.h>
#include <iostream>
#include <adolc/adolc.h>


extern int N_parm; 

// "logll_tempered" and "grad" are passed in as pointers and their values are updated inside the logll_beta_grad function.
extern "C" {
    int  logll_beta_grad(double *ptr_one_chain, int nline_data, double *data_NlineNdim, double beta_one, double *logll_tempered, double *grad)
    {
    (void)nline_data;
    (void)data_NlineNdim;
    // ptr_one_chain is the passive x (independant variables).
    // grad_dydx is the gradient.
    
    // tag_ID
    int tag = 0;
    trace_on(tag);

    // alloc new active x 
    adouble *x;
    x = new adouble[N_parm];
     for (int k = 0; k < N_parm; ++k) x[k] <<= ptr_one_chain[k];
    adouble y;

/*
    if (beta_one == 1.0)
    {
        printf("%.15f   %.15f\n", *ptr_one_chain, *(ptr_one_chain+1));
    }
*/
   
    adouble ll;
   ll =  pow((x[0]-1),2) + 2*pow((x[1]+2),2) + 3*pow((x[2]-2),2) + 2*pow((x[3]-3),2) + 5*pow((x[4]+3),2) + pow((x[5]-1),2) + 2*pow((x[6]+2),2) + 3*pow((x[7]-2),2) + 2*pow((x[8]-3),2) + 5*pow((x[9]+3),2) + pow((x[10]-1),2) + 2*pow((x[11]+2),2) + 3*pow((x[12]-2),2) + 2*pow((x[13]-3),2) + 5*pow((x[14]+3),2);
  // ll = exp(-pow(x[0],2) - pow((9+4*pow(x[0],2) + 9*x[1]),2)) + 0.5 * exp(-8*pow(x[0],2)-8*pow((x[1]-1),2));
    //exp(-pow(a,2) - pow((9+4*pow(a,2) + 9*b),2)) + 0.5 * exp(-8*pow(a,2)-8*pow((b-2),2));
   //ll = //exp(-pow(x[0],2) - pow((9+4*pow(x[0],2) + 9*x[1]),2)); // + 
  // 0.5 * exp(-8*pow(x[0],2)-8*pow((x[1]-2),2));
    //printf("0_logll, beta: %.15f %.15f", ll.value(), beta_one);
    //ll = log(ll);
  //ll = exp(-0.6*pow(x[0],2) - 0.6*pow((5 + 4*pow(x[0],2) + 9*x[1]),2)) + 0.5 * exp(-4*pow(x[0],2) - 4*pow((x[1]-1.0),2));

//    ll = ll + 1e-300; 
    y = (-ll * beta_one);

    y >>= *logll_tempered;
    //printf("1_logll: %.15f %.15f \n", y.value(), *logll_tempered);

    delete[] x;


    trace_off();
    
    gradient(tag, N_parm, ptr_one_chain, grad);


   
    return 0;
    //
    }
}

    
        
        
        
    
    






    






