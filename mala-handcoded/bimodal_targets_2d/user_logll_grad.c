#include <stdio.h>
#include <math.h>

extern int N_parm;   // should be 2

int logll_beta_grad(double *ptr_one_chain,
                    int nline_data,
                    double *data_NlineNdim,
                    double beta_one,
                    double *logll_tempered,
                    double *grad)
{
    (void)nline_data;
    (void)data_NlineNdim;

    /* current parameters */
    double a = ptr_one_chain[0];
    double b = ptr_one_chain[1];

    /* constants */
    const double sa = 1.2;
    const double sb = 0.35;
    const double s  = 0.25;
    const double s2 = s * s;

    /* ----- component 1 ----- */
    double t  = b + 1.0 + (4.0 / 9.0) * a * a;
    double V1 = (a / sa) * (a / sa) + (t / sb) * (t / sb);
    double L1 = -V1;

    /* grad L1 */
    double dL1_da = -( 2.0 * a / (sa * sa)
                     + 2.0 * t / (sb * sb) * (8.0 / 9.0) * a );
    double dL1_db = -( 2.0 * t / (sb * sb) );

    /* ----- component 2 ----- */
    double L2 = -0.5 * ( a * a + (b - 2.0) * (b - 2.0) ) / s2;

    /* grad L2 */
    double dL2_da = -a / s2;
    double dL2_db = -(b - 2.0) / s2;

    /* ----- stable log-sum-exp for log pi ----- */
    double m = (L1 > L2) ? L1 : L2;
    double e1 = exp(L1 - m);
    double e2 = exp(L2 - m);
    double sum_e = e1 + e2;

    /* pi = 0.5*exp(L1) + 0.5*exp(L2)
       logpi = m + log(0.5*(e1+e2)) */
    double logpi = m + log(0.5 * sum_e);

    /* y = beta * logpi */
    *logll_tempered = beta_one * logpi;

    /* ----- gradient of log pi ----- */
    double dlogpi_da = (e1 * dL1_da + e2 * dL2_da) / sum_e;
    double dlogpi_db = (e1 * dL1_db + e2 * dL2_db) / sum_e;

    /* grad of beta * logpi */
    grad[0] = beta_one * dlogpi_da;
    grad[1] = beta_one * dlogpi_db;

    return 0;
}
