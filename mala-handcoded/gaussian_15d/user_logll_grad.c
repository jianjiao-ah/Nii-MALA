#include <stdio.h>
#include <math.h>

extern int N_parm;

/*
 * Pure C version
 * Return:
 *   *logll_tempered = tempered log target
 *   grad[i]         = d/dx_i log target
 *
 * Current target:
 * ll = (x0-1)^2 + 2(x1+2)^2 + 3(x2-2)^2 + 2(x3-3)^2 + 5(x4+3)^2
 *    + (x5-1)^2 + 2(x6+2)^2 + 3(x7-2)^2 + 2(x8-3)^2 + 5(x9+3)^2
 *    + (x10-1)^2 + 2(x11+2)^2 + 3(x12-2)^2 + 2(x13-3)^2 + 5(x14+3)^2
 *
 * y = -beta_one * ll
 * grad = ∇y
 */

int logll_beta_grad(double *ptr_one_chain,
                    int nline_data,
                    double *data_NlineNdim,
                    double beta_one,
                    double *logll_tempered,
                    double *grad)
{
    (void)nline_data;
    (void)data_NlineNdim;

    const double centers[5] = { 1.0, -2.0,  2.0,  3.0, -3.0 };
    const double weights[5] = { 1.0,  2.0,  3.0,  2.0,  5.0 };

    double ll = 0.0;

    for (int i = 0; i < N_parm; i++)
    {
        int j = i % 5;   /* pattern repeats every 5 dimensions */

        double dx = ptr_one_chain[i] - centers[j];

        ll += weights[j] * dx * dx;

        /* grad = d(-beta*ll)/dx = -2*beta*w*(x-c) */
        grad[i] = -2.0 * beta_one * weights[j] * dx;
    }

    *logll_tempered = -beta_one * ll;

    return 0;
}
