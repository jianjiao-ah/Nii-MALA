#include <math.h>

extern int N_parm;

int enzyme_dup;
int enzyme_const;

template<typename ReturnType, typename... Args>
ReturnType __enzyme_autodiff(void *function, Args... args);

namespace {

void bimodal_logll(double *x, double beta_one, double *y)
{
    double a = x[0];
    double b = x[1];

    const double sa = 1.2;
    const double sb = 0.35;
    const double s = 0.25;
    const double s2 = s * s;

    double t = b + 1.0 + (4.0 / 9.0) * a * a;
    double L1 = -(a / sa) * (a / sa) - (t / sb) * (t / sb);
    double L2 = -0.5 * (a * a + (b - 2.0) * (b - 2.0)) / s2;

    double larger_lobe = L1 > L2 ? L1 : L2;

    double ll = larger_lobe +
        log(0.5 * exp(L1 - larger_lobe) +
            0.5 * exp(L2 - larger_lobe));
    *y = beta_one * ll;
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
        (void *)bimodal_logll,
        enzyme_dup, x, grad,
        enzyme_const, beta_one,
        enzyme_dup, &y, &dy
    );

    *logll_tempered = y;

    return 0;
}

}
