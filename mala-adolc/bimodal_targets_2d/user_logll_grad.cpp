#include <stdio.h>
#include <math.h>
#include <iostream>
#include <adolc/adolc.h>

extern int N_parm;   //2 

extern "C" {
    int logll_beta_grad(double *ptr_one_chain,
                      int nline_data,       // Not in use, but the interface is preserved
                        double *data_NlineNdim,
                        double beta_one,
                        double *logll_tempered,   // y = log π^β(θ)
                        double *grad)             // grad = ∇ log π^β(θ)
    {

        (void)nline_data;
        (void)data_NlineNdim;
        // ADOL-C tag
        const short tag = 0;
        trace_on(tag);

        // ==== 1.  = (a, b) ====
        adouble x[2];
        x[0] <<= ptr_one_chain[0];   // a
        x[1] <<= ptr_one_chain[1];   // b

        adouble a = x[0];
        adouble b = x[1];

        const double sa = 1.2;
        const double sb = 0.35;
        adouble t  = b + 1.0 + (4.0/9.0)*a*a;
        adouble V1 = (a/sa)*(a/sa) + (t/sb)*(t/sb);
        adouble L1 = -V1;   // 

        const double s  = 0.25;
        const double s2 = s*s;
        adouble L2 = -0.5 * ( (a*a + (b-2.0)*(b-2.0)) / s2 );  // 

        //  π(θ)
        adouble pi = 0.5*exp(L1) + 0.5*exp(L2);

        //y(θ) = log π^β(θ) = β log π(θ) =====
        adouble logpi = log(pi);
        adouble y     = adouble(beta_one) * logpi;

        y >>= *logll_tempered;

        trace_off();

        // grad = ∇ log π^β(θ) =====
        gradient(tag, N_parm, ptr_one_chain, grad);
      
              return 0;
    }
}

