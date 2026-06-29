#include <cmath>
#include <cstdio>
#include <adolc/adolc.h>
#include <adolc/externfcts.h>
#include <adolc/taping.h>

#define TWO_PI 6.28318530717958647692
#define KEPLER_NEWTON_ITER 16

extern int ndim_data;   // 51 Peg data: BJD, RV, RV_err
extern int N_parm;      // P, K, phase, e_sin, e_cos, gamma_dot, gamma, jitter
extern int g_mpi_rank;

static inline double normalize_mean_anomaly(double mean_anomaly)
{
    mean_anomaly = std::fmod(mean_anomaly, TWO_PI);
    if (mean_anomaly < 0.0) mean_anomaly += TWO_PI;
    return mean_anomaly;
}

static inline double solve_kepler_value(double mean_anomaly,
                                        double eccentricity)
{
    mean_anomaly = normalize_mean_anomaly(mean_anomaly);
    double eccentric_anomaly = mean_anomaly;
    for (int iteration = 0; iteration < KEPLER_NEWTON_ITER; ++iteration)
    {
        const double residual = eccentric_anomaly
                              - eccentricity * std::sin(eccentric_anomaly)
                              - mean_anomaly;
        const double denominator = 1.0
                                 - eccentricity * std::cos(eccentric_anomaly);
        eccentric_anomaly -= residual / denominator;
    }
    return eccentric_anomaly;
}


struct KeplerResult
{
    double eccentric_anomaly;
    double d_mean_anomaly;
    double d_eccentricity;
};

/* Differentiate the same fixed 16 Newton steps as the original tape. */
static inline KeplerResult solve_kepler_with_derivatives(double mean_anomaly,
                                                          double eccentricity)
{
    mean_anomaly = normalize_mean_anomaly(mean_anomaly);
    double eccentric_anomaly = mean_anomaly;
    double d_mean_anomaly = 1.0;
    double d_eccentricity = 0.0;

    for (int iteration = 0; iteration < KEPLER_NEWTON_ITER; ++iteration)
    {
        const double sin_e = std::sin(eccentric_anomaly);
        const double cos_e = std::cos(eccentric_anomaly);
        const double residual =
            eccentric_anomaly - eccentricity * sin_e - mean_anomaly;
        const double denominator = 1.0 - eccentricity * cos_e;
        const double denominator_sq = denominator * denominator;

        const double residual_d_mean = denominator * d_mean_anomaly - 1.0;
        const double denominator_d_mean = eccentricity * sin_e * d_mean_anomaly;
        const double residual_d_ecc = denominator * d_eccentricity - sin_e;
        const double denominator_d_ecc =
            -cos_e + eccentricity * sin_e * d_eccentricity;

        d_mean_anomaly -=
            (residual_d_mean * denominator - residual * denominator_d_mean) /
            denominator_sq;
        d_eccentricity -=
            (residual_d_ecc * denominator - residual * denominator_d_ecc) /
            denominator_sq;
        eccentric_anomaly -= residual / denominator;
    }

    return {eccentric_anomaly, d_mean_anomaly, d_eccentricity};
}

class KeplerExternalFunction final : public EDFobject
{
public:
    KeplerExternalFunction()
    {
        edf->nestedAdolc = 0;
    }

    int function(int n, double *x, int m, double *y) override
    {
        return evaluate(n, x, m, y);
    }

    int zos_forward(int n, double *x, int m, double *y) override
    {
        return evaluate(n, x, m, y);
    }

    int fos_forward(int n, double *x, double *direction, int m,
                    double *y, double *result_direction) override
    {
        if (n != 2 || m != 1) return -1;
        const KeplerResult result = solve_kepler_with_derivatives(x[0], x[1]);
        y[0] = result.eccentric_anomaly;
        result_direction[0] = result.d_mean_anomaly * direction[0] +
                              result.d_eccentricity * direction[1];
        return finite(result) ? 0 : -1;
    }

    int fov_forward(int n, double *x, int p, double **directions, int m,
                    double *y, double **result_directions) override
    {
        if (n != 2 || m != 1) return -1;
        const KeplerResult result = solve_kepler_with_derivatives(x[0], x[1]);
        y[0] = result.eccentric_anomaly;
        for (int direction = 0; direction < p; ++direction)
            result_directions[0][direction] =
                result.d_mean_anomaly * directions[0][direction] +
                result.d_eccentricity * directions[1][direction];
        return finite(result) ? 0 : -1;
    }

    int fos_reverse(int m, double *weight, int n, double *adjoint,
                    double *x, double *) override
    {
        if (n != 2 || m != 1) return -1;
        const KeplerResult result = solve_kepler_with_derivatives(x[0], x[1]);
        adjoint[0] = weight[0] * result.d_mean_anomaly;
        adjoint[1] = weight[0] * result.d_eccentricity;
        return finite(result) ? 0 : -1;
    }

    int fov_reverse(int m, int p, double **weights, int n, double **adjoints,
                    double *x, double *) override
    {
        if (n != 2 || m != 1) return -1;
        const KeplerResult result = solve_kepler_with_derivatives(x[0], x[1]);
        for (int direction = 0; direction < p; ++direction)
        {
            adjoints[direction][0] = weights[direction][0] * result.d_mean_anomaly;
            adjoints[direction][1] = weights[direction][0] * result.d_eccentricity;
        }
        return finite(result) ? 0 : -1;
    }

private:
    static bool finite(const KeplerResult &result)
    {
        return std::isfinite(result.eccentric_anomaly) &&
               std::isfinite(result.d_mean_anomaly) &&
               std::isfinite(result.d_eccentricity);
    }

    static int evaluate(int n, double *x, int m, double *y)
    {
        if (n != 2 || m != 1) return -1;
        y[0] = solve_kepler_value(x[0], x[1]);
        return std::isfinite(y[0]) ? 0 : -1;
    }
};

class OmegaExternalFunction final : public EDFobject
{
public:
    OmegaExternalFunction()
    {
        edf->nestedAdolc = 0;
    }

    int function(int n, double *x, int m, double *y) override
    {
        return evaluate(n, x, m, y);
    }

    int zos_forward(int n, double *x, int m, double *y) override
    {
        return evaluate(n, x, m, y);
    }

    int fos_forward(int n, double *x, double *direction, int m,
                    double *y, double *result_direction) override
    {
        if (n != 2 || m != 1) return -1;
        double d_h = 0.0;
        double d_k = 0.0;
        derivatives(x, y[0], d_h, d_k);
        result_direction[0] = d_h * direction[0] + d_k * direction[1];
        return std::isfinite(y[0]) ? 0 : -1;
    }

    int fov_forward(int n, double *x, int p, double **directions, int m,
                    double *y, double **result_directions) override
    {
        if (n != 2 || m != 1) return -1;
        double d_h = 0.0;
        double d_k = 0.0;
        derivatives(x, y[0], d_h, d_k);
        for (int direction = 0; direction < p; ++direction)
            result_directions[0][direction] =
                d_h * directions[0][direction] +
                d_k * directions[1][direction];
        return std::isfinite(y[0]) ? 0 : -1;
    }

    int fos_reverse(int m, double *weight, int n, double *adjoint,
                    double *x, double *) override
    {
        if (n != 2 || m != 1) return -1;
        double omega = 0.0;
        double d_h = 0.0;
        double d_k = 0.0;
        derivatives(x, omega, d_h, d_k);
        adjoint[0] = weight[0] * d_h;
        adjoint[1] = weight[0] * d_k;
        return std::isfinite(omega) ? 0 : -1;
    }

    int fov_reverse(int m, int p, double **weights, int n, double **adjoints,
                    double *x, double *) override
    {
        if (n != 2 || m != 1) return -1;
        double omega = 0.0;
        double d_h = 0.0;
        double d_k = 0.0;
        derivatives(x, omega, d_h, d_k);
        for (int direction = 0; direction < p; ++direction)
        {
            adjoints[direction][0] = weights[direction][0] * d_h;
            adjoints[direction][1] = weights[direction][0] * d_k;
        }
        return std::isfinite(omega) ? 0 : -1;
    }

private:
    static void derivatives(double *x, double &omega, double &d_h, double &d_k)
    {
        const double eccentricity = x[0] * x[0] + x[1] * x[1];
        if (eccentricity >= 1.0e-6)
        {
            omega = std::atan2(x[0], x[1]);
            if (omega < 0.0) omega += TWO_PI;
            d_h = x[1] / eccentricity;
            d_k = -x[0] / eccentricity;
        }
        else
        {
            omega = 0.0;
            d_h = 0.0;
            d_k = 0.0;
        }
    }

    static int evaluate(int n, double *x, int m, double *y)
    {
        if (n != 2 || m != 1) return -1;
        double d_h = 0.0;
        double d_k = 0.0;
        derivatives(x, y[0], d_h, d_k);
        return std::isfinite(y[0]) ? 0 : -1;
    }
};

static inline adouble calculate_omega_ad(const adouble &ecc_sin,
                                         const adouble &ecc_cos)
{
    static OmegaExternalFunction *omega = new OmegaExternalFunction();
    ensureContiguousLocations(3);
    adouble input[2] = {ecc_sin, ecc_cos};
    adouble output[1];
    omega->call(2, input, 1, output);
    return output[0];
}


static inline adouble solve_kepler_ad(const adouble &mean_anomaly,
                                      const adouble &eccentricity)
{
    /* Keep the callback registration alive for the lifetime of every tape. */
    static KeplerExternalFunction *kepler = new KeplerExternalFunction();
    ensureContiguousLocations(3);
    adouble input[2] = {mean_anomaly, eccentricity};
    adouble output[1];
    kepler->call(2, input, 1, output);
    return output[0];
}

static double calculate_rv_mean(int nline_data, const double *data)
{
    double sum = 0.0;

    for (int i = 0; i < nline_data; ++i)
        sum += data[i * ndim_data + 1];

    return sum / static_cast<double>(nline_data);
}

extern "C"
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
    const double ecc_sin = ptr_one_chain[3];
    const double ecc_cos = ptr_one_chain[4];
    const double jitter = ptr_one_chain[7];

    const double eccentricity = ecc_sin * ecc_sin + ecc_cos * ecc_cos;

    if (period_days <= 0.0 || K <= 0.0 ||
        eccentricity >= 1.0 || jitter <= 0.0)
    {
        *logll_tempered = -1.0e300;

        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;

        return -3;
    }

    /*
       One rank-specific tape per MPI process.

       The tape records only the untempered log likelihood log L(theta).
       Temperature beta is applied after replay, so the same tape can be used
       for all beta values.
    */
    const short tag = static_cast<short>(1000 + g_mpi_rank);

    static bool taped = false;
    static int taped_nline_data = -1;
    static int taped_ndim_data = -1;
    static const double *taped_data = NULL;

    const bool need_retrace = !taped ||
                              taped_nline_data != nline_data ||
                              taped_ndim_data != ndim_data ||
                              taped_data != data_NlineNdim;

    if (need_retrace)
    {
        trace_on(tag);

        adouble theta[8];

        for (int i = 0; i < N_parm; ++i)
            theta[i] <<= ptr_one_chain[i];

        const adouble period_ad = theta[0];
        const adouble K_ad = theta[1];
        const adouble phase_ad = theta[2];
        const adouble ecc_sin_ad = theta[3];
        const adouble ecc_cos_ad = theta[4];
        const adouble gamma_dot_ad = theta[5];
        const adouble gamma_ad = theta[6];
        const adouble jitter_ad = theta[7];

        const adouble eccentricity_ad =
            ecc_sin_ad * ecc_sin_ad + ecc_cos_ad * ecc_cos_ad;

        const adouble omega_ad = calculate_omega_ad(ecc_sin_ad, ecc_cos_ad);

        const double mean_rv =
            calculate_rv_mean(nline_data, data_NlineNdim);

        const double t_reference = data_NlineNdim[0];

        adouble log_likelihood = 0.0;

        for (int i = 0; i < nline_data; ++i)
        {
            const double t =
                data_NlineNdim[i * ndim_data] - t_reference;

            const double observed_rv =
                data_NlineNdim[i * ndim_data + 1] - mean_rv;

            const double rv_error =
                data_NlineNdim[i * ndim_data + 2];

            const adouble variance =
                rv_error * rv_error + jitter_ad * jitter_ad;

            const adouble mean_anomaly =
                TWO_PI * t / period_ad + phase_ad - omega_ad;

            const adouble eccentric_anomaly =
                solve_kepler_ad(mean_anomaly, eccentricity_ad);

            const adouble true_anomaly =
                2.0 * atan2(
                    sqrt(1.0 + eccentricity_ad)
                    * sin(eccentric_anomaly / 2.0),
                    sqrt(1.0 - eccentricity_ad)
                    * cos(eccentric_anomaly / 2.0)
                );

            const adouble kepler_rv =
                K_ad * (
                    cos(true_anomaly + omega_ad)
                    + eccentricity_ad * cos(omega_ad)
                );

            const adouble model_rv =
                kepler_rv + gamma_dot_ad * t + gamma_ad;

            const adouble residual =
                observed_rv - model_rv;

            log_likelihood +=
                -0.5 * (
                    log(TWO_PI * variance)
                    + residual * residual / variance
                );
        }

        double taped_value = 0.0;
        log_likelihood >>= taped_value;

        trace_off();

        taped = true;
        taped_nline_data = nline_data;
        taped_ndim_data = ndim_data;
        taped_data = data_NlineNdim;
    }

    /*
       Replay the existing tape.

       zos_forward:
           evaluates the scalar log likelihood at ptr_one_chain.

       fos_reverse:
           computes the gradient of that scalar output.
    */
    double y[1] = {0.0};
    double seed[1] = {1.0};

    const int function_status =
        zos_forward(tag, 1, N_parm, 1, ptr_one_chain, y);

    const int gradient_status =
        fos_reverse(tag, 1, N_parm, seed, grad);

    const double untempered_logll = y[0];

    if (function_status < 0 || gradient_status < 0 ||
        !std::isfinite(untempered_logll))
    {
        *logll_tempered = -1.0e300;

        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;

        return -4;
    }

    *logll_tempered = beta_one * untempered_logll;

    for (int i = 0; i < N_parm; ++i)
    {
        grad[i] *= beta_one;

        if (!std::isfinite(grad[i]))
        {
            *logll_tempered = -1.0e300;

            for (int j = 0; j < N_parm; ++j)
                grad[j] = 0.0;

            return -4;
        }
    }

    return 0;
}
