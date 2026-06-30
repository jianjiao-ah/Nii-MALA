#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <unistd.h>

#define PI 3.14159265358979323846
#define TWO_PI 6.28318530717958647692
extern int ndim_data;   // 51 Peg data: BJD, RV, RV_err
extern int N_parm;      // P, K, lambda, h=sqrt(e)sin(omega), k=sqrt(e)cos(omega), gamma_dot, gamma, jitter
extern int g_mpi_rank;

double newton_solver(double M, double e)
{
    double E = M;

    for (int it = 0; it < 64; ++it)
    {
        const double f = E - e * sin(E) - M;
        const double fp = 1.0 - e * cos(E);
        const double step = f / fp;
        E -= step;
        if (fabs(step) < 1.0e-12)
            break;
    }
    return E;
}

static double centered_rv(double rv, int nline_data, double *data_NlineNdim)
{
    static const double *cached_ptr = NULL;
    static int cached_nline = -1;
    static int cached_ndim = -1;
    static double rv_mean = 0.0;

    if (cached_ptr != data_NlineNdim ||
        cached_nline != nline_data ||
        cached_ndim != ndim_data)
    {
        rv_mean = 0.0;
        for (int i = 0; i < nline_data; ++i)
            rv_mean += data_NlineNdim[i * ndim_data + 1];
        rv_mean /= (double)nline_data;

        cached_ptr = data_NlineNdim;
        cached_nline = nline_data;
        cached_ndim = ndim_data;
    }

    return rv - rv_mean;
}

int logll_beta_grad(double *ptr_one_chain,
                    int nline_data,
                    double *data_NlineNdim,
                    double beta_one,
                    double *logll_tempered,
                    double *grad)
{
    if (!ptr_one_chain || !data_NlineNdim || !logll_tempered || !grad)
        return -1;

    if (N_parm != 8 || ndim_data < 3 || nline_data <= 0)
    {
        *logll_tempered = -1.0e300;
        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;
        return -2;
    }

    const double period_days = ptr_one_chain[0];
    const double K = ptr_one_chain[1];
    const double lambda = ptr_one_chain[2];
    const double h = ptr_one_chain[3];
    const double k = ptr_one_chain[4];
    const double gamma_dot = ptr_one_chain[5]; // m/s/day
    const double gamma = ptr_one_chain[6];     // m/s
    const double jitter = ptr_one_chain[7];    // m/s
    const double ecc = h * h + k * k;
    double omega = 0.0;
    if (ecc >= 1.0e-6)
    {
        omega = atan2(h, k);
        if (omega < 0.0)
            omega += TWO_PI;
    }

    for (int i = 0; i < N_parm; ++i)
        grad[i] = 0.0;

    if (period_days <= 0.0 || K <= 0.0 || ecc < 0.0 || ecc >= 1.0 ||
        jitter <= 0.0)
    {
        *logll_tempered = -1.0e300;
        return -3;
    }

    double logll = 0.0;

    for (int i = 0; i < nline_data; ++i)
    {
        const double t_raw = data_NlineNdim[i * ndim_data + 0];
        const double t_ref = data_NlineNdim[0];
        const double t = t_raw - t_ref;
        const double rv_obs = centered_rv(data_NlineNdim[i * ndim_data + 1],
                                          nline_data, data_NlineNdim);
        const double rv_err = data_NlineNdim[i * ndim_data + 2];
        const double sigma2 = rv_err * rv_err + jitter * jitter;

        double M = TWO_PI * t / period_days + lambda - omega;
        M = fmod(M, TWO_PI);
        if (M < 0.0)
            M += TWO_PI;

        const double E = newton_solver(M, ecc);
        const double nv = 2.0 * atan2(sqrt(1.0 + ecc) * sin(E / 2.0),
                                      sqrt(1.0 - ecc) * cos(E / 2.0));

        const double cos_nu_omega = cos(nv + omega);
        const double sin_nu_omega = sin(nv + omega);
        const double cos_omega = cos(omega);
        const double sin_omega = sin(omega);

        const double kep = K * (cos_nu_omega + ecc * cos_omega);
        const double trend = gamma_dot * t;
        const double model_rv = kep + trend + gamma;
        const double diff = rv_obs - model_rv;

        logll += -0.5 * (log(TWO_PI * sigma2) + diff * diff / sigma2);

        const double one_minus_e2 = 1.0 - ecc * ecc;
        double dnu_dM = pow(1.0 + ecc * cos(nv), 2.0)
                      / pow(one_minus_e2, 1.5);
        double dnu_de = sin(nv) * (2.0 + ecc * cos(nv)) / one_minus_e2;

        if (!isfinite(dnu_dM) || !isfinite(dnu_de))
        {
            const double cosE = cos(E);
            const double denom = 1.0 - ecc * cosE;
            dnu_dM = sqrt(one_minus_e2) / (denom * denom);
            dnu_de = sin(nv) * (2.0 + ecc * cos(nv)) / one_minus_e2;
        }

        const double dM_dP = -TWO_PI * t / (period_days * period_days);
        const double dM_dlambda = 1.0;
        const double common = -K * sin_nu_omega;
        const double inv_sigma2 = 1.0 / sigma2;

        const double dmodel_dP = common * dnu_dM * dM_dP;
        const double dmodel_dK = cos_nu_omega + ecc * cos_omega;
        const double dmodel_dphase = common * dnu_dM * dM_dlambda;
        const double dmodel_de = K * (-sin_nu_omega * dnu_de + cos_omega);
        const double dmodel_domega = K * (-sin_nu_omega - ecc * sin_omega);
        const double dmodel_dgammadot = t;

        grad[0] += diff * inv_sigma2 * dmodel_dP;
        grad[1] += diff * inv_sigma2 * dmodel_dK;
        grad[2] += diff * inv_sigma2 * dmodel_dphase;

        double dmodel_dh = 2.0 * h * dmodel_de;
        double dmodel_dk = 2.0 * k * dmodel_de;
        if (ecc >= 1.0e-12)
        {
            dmodel_dh += (k / ecc) * (dmodel_domega - dmodel_dphase);
            dmodel_dk += (-h / ecc) * (dmodel_domega - dmodel_dphase);
        }

        grad[3] += diff * inv_sigma2 * dmodel_dh;
        grad[4] += diff * inv_sigma2 * dmodel_dk;
        grad[5] += diff * inv_sigma2 * dmodel_dgammadot;
        grad[6] += diff * inv_sigma2;
        grad[7] += jitter * (diff * diff * inv_sigma2 * inv_sigma2 - inv_sigma2);
    }

    *logll_tempered = beta_one * logll;
    for (int i = 0; i < N_parm; ++i)
        grad[i] *= beta_one;

    return 0;
}
