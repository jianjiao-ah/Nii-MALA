#include <stdio.h>
#include <math.h>

extern int N_parm;

int enzyme_dup;
int enzyme_const;

template<typename ReturnType, typename... Args>
ReturnType __enzyme_autodiff(void *function, Args... args);

namespace {

void gaussian_logll(double *x, double beta_one, double *y)
{
    double ll;

    ll =
        pow(x[0] - 1.0, 2) +
        2.0 * pow(x[1] + 2.0, 2) +
        3.0 * pow(x[2] - 2.0, 2) +
        2.0 * pow(x[3] - 3.0, 2) +
        5.0 * pow(x[4] + 3.0, 2) +
        pow(x[5] - 1.0, 2) +
        2.0 * pow(x[6] + 2.0, 2) +
        3.0 * pow(x[7] - 2.0, 2) +
        2.0 * pow(x[8] - 3.0, 2) +
        5.0 * pow(x[9] + 3.0, 2) +
        pow(x[10] - 1.0, 2) +
        2.0 * pow(x[11] + 2.0, 2) +
        3.0 * pow(x[12] - 2.0, 2) +
        2.0 * pow(x[13] - 3.0, 2) +
        5.0 * pow(x[14] + 3.0, 2)+
        pow(x[15] - 1.0, 2) +
        2.0 * pow(x[16] + 2.0, 2) +
        3.0 * pow(x[17] - 2.0, 2) +
        2.0 * pow(x[18] - 3.0, 2) +
        5.0 * pow(x[19] + 3.0, 2) +
        pow(x[20] - 1.0, 2) +
        2.0 * pow(x[21] + 2.0, 2) +
        3.0 * pow(x[22] - 2.0, 2) +
        2.0 * pow(x[23] - 3.0, 2) +
        5.0 * pow(x[24] + 3.0, 2) +
         pow(x[25] - 1.0, 2) +
        2.0 * pow(x[26] + 2.0, 2) +
        3.0 * pow(x[27] - 2.0, 2) +
        2.0 * pow(x[28] - 3.0, 2) +
        5.0 * pow(x[29] + 3.0, 2);
    *y = -ll * beta_one;
}

}

extern "C" {

int logll_beta_grad(
    double *ptr_one_chain,
    int nline_data,
    double *data_NlineNdim,
    double beta_one,
    double *logll_tempered,
    double *grad)
{
    (void)nline_data;
    (void)data_NlineNdim;

    double *x = ptr_one_chain;
    double y = 0.0;
    double dy = 1.0;

    for (int k = 0; k < N_parm; ++k) {
        grad[k] = 0.0;
    }

    __enzyme_autodiff<void>(
        (void *)gaussian_logll,
        enzyme_dup, x, grad,
        enzyme_const, beta_one,
        enzyme_dup, &y, &dy
    );

    *logll_tempered = y;

    return 0;
}

}
