
#include <stdio.h>
#include <math.h>
#include <iostream>
#include <adolc/adolc.h>


extern int N_parm;

// "logll_tempered" and "grad" are passed in as pointers and their values are updated inside the logll_beta_grad function.
extern "C" {
    int logll_beta_grad(double *ptr_one_chain, int nline_data, double *data_NlineNdim, double beta_one, double *logll_tempered, double *grad)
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

    adouble ll;
    ll = pow((x[0]-1),2) + 2*pow((x[1]+2),2) + 3*pow((x[2]-2),2) + 2*pow((x[3]-3),2) + 5*pow((x[4]+3),2)
       + pow((x[5]-1),2) + 2*pow((x[6]+2),2) + 3*pow((x[7]-2),2) + 2*pow((x[8]-3),2) + 5*pow((x[9]+3),2)
       + pow((x[10]-1),2) + 2*pow((x[11]+2),2) + 3*pow((x[12]-2),2) + 2*pow((x[13]-3),2) + 5*pow((x[14]+3),2)
       + pow((x[15]-1),2) + 2*pow((x[16]+2),2) + 3*pow((x[17]-2),2) + 2*pow((x[18]-3),2) + 5*pow((x[19]+3),2)
       + pow((x[20]-1),2) + 2*pow((x[21]+2),2) + 3*pow((x[22]-2),2) + 2*pow((x[23]-3),2) + 5*pow((x[24]+3),2)
       + pow((x[25]-1),2) + 2*pow((x[26]+2),2) + 3*pow((x[27]-2),2) + 2*pow((x[28]-3),2) + 5*pow((x[29]+3),2);

    y = (-ll * beta_one);

    y >>= *logll_tempered;

    delete[] x;

    trace_off();

    gradient(tag, N_parm, ptr_one_chain, grad);

    return 0;
    }
}
