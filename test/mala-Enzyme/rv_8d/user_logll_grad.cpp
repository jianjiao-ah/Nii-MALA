#include <cmath>
#include <cstdio>

#define TWO_PI 6.28318530717958647692
#define KEPLER_NEWTON_MAX_ITER 64
#define KEPLER_NEWTON_TOLERANCE 1.0e-12

extern int ndim_data;   // 51 Peg data: BJD, RV, RV_err
extern int N_parm;      // P, K, phase, e_sin, e_cos, gamma_dot, gamma, jitter

/* Enzyme activity markers and reverse-mode entry point. */
int enzyme_const;
int enzyme_dup;

template<typename ReturnType, typename... Args>
ReturnType __enzyme_autodiff(void *function, Args... args);

static double normalize_mean_anomaly(double mean_anomaly)
{
    const long long complete_turns =
        static_cast<long long>(mean_anomaly / TWO_PI);

    mean_anomaly -= static_cast<double>(complete_turns) * TWO_PI;

    if (mean_anomaly < 0.0)
        mean_anomaly += TWO_PI;

    return mean_anomaly;
}

/*
   Pointer arguments give Enzyme a simple custom reverse rule. The physical
   calculation is unchanged from the optimized Clad and ADOL-C versions.
*/
__attribute__((noinline))
static void solve_kepler(const double *mean_anomaly_input,
                         const double *eccentricity_input,
                         double *eccentric_anomaly_output)
{
    const double eccentricity = *eccentricity_input;
    const double mean_anomaly =
        normalize_mean_anomaly(*mean_anomaly_input);

    double eccentric_anomaly = mean_anomaly;

    for (int iteration = 0;
         iteration < KEPLER_NEWTON_MAX_ITER;
         ++iteration)
    {
        const double residual =
            eccentric_anomaly
            - eccentricity * std::sin(eccentric_anomaly)
            - mean_anomaly;

        const double denominator =
            1.0 - eccentricity * std::cos(eccentric_anomaly);

        const double step = residual / denominator;
        eccentric_anomaly -= step;

        if (std::fabs(step) < KEPLER_NEWTON_TOLERANCE)
            break;
    }

    *eccentric_anomaly_output = eccentric_anomaly;
}

/* Compute E once and keep its value as a small per-observation tape. */
static double solve_kepler_augmented(
    const double *mean_anomaly,
    const double *mean_anomaly_shadow,
    const double *eccentricity,
    const double *eccentricity_shadow,
    double *eccentric_anomaly,
    double *eccentric_anomaly_shadow)
{
    (void)mean_anomaly_shadow;
    (void)eccentricity_shadow;
    (void)eccentric_anomaly_shadow;

    solve_kepler(mean_anomaly, eccentricity, eccentric_anomaly);
    return *eccentric_anomaly;
}

/* Use the implicit derivatives of E - e sin(E) = M. */
static void solve_kepler_reverse(
    const double *mean_anomaly,
    double *mean_anomaly_adjoint,
    const double *eccentricity,
    double *eccentricity_adjoint,
    const double *eccentric_anomaly,
    const double *eccentric_anomaly_adjoint,
    double tape)
{
    (void)mean_anomaly;
    (void)eccentric_anomaly;

    const double denominator =
        1.0 - *eccentricity * std::cos(tape);

    const double output_adjoint = *eccentric_anomaly_adjoint;

    *mean_anomaly_adjoint += output_adjoint / denominator;
    *eccentricity_adjoint +=
        output_adjoint * std::sin(tape) / denominator;
}

/* Register the primal, augmented-forward, and reverse functions with Enzyme. */
void *__enzyme_register_gradient_solve_kepler[] = {
    (void *)solve_kepler,
    (void *)solve_kepler_augmented,
    (void *)solve_kepler_reverse
};

static double calculate_omega(double ecc_sin, double ecc_cos)
{
    const double eccentricity =
        ecc_sin * ecc_sin + ecc_cos * ecc_cos;

    if (eccentricity >= 1.0e-6)
    {
        double omega = std::atan2(ecc_sin, ecc_cos);

        if (omega < 0.0)
            omega += TWO_PI;

        return omega;
    }

    return 0.0;
}

static double calculate_rv_mean(int nline_data,
                                int data_dimension,
                                const double *data)
{
    static const double *cached_data = nullptr;
    static int cached_nline_data = -1;
    static int cached_data_dimension = -1;
    static double cached_mean = 0.0;

    if (cached_data == data &&
        cached_nline_data == nline_data &&
        cached_data_dimension == data_dimension)
        return cached_mean;

    cached_mean = 0.0;

    for (int i = 0; i < nline_data; ++i)
        cached_mean += data[i * data_dimension + 1];

    cached_mean /= static_cast<double>(nline_data);
    cached_data = data;
    cached_nline_data = nline_data;
    cached_data_dimension = data_dimension;

    return cached_mean;
}

/*
   Log-likelihood contribution from one observation.

   Keeping one observation in a separate function makes the physical formula
   easy to inspect and gives Enzyme a clear calculation to differentiate.
*/
static double calculate_one_log_likelihood(
    double period_days,
    double K,
    double phase,
    double eccentricity,
    double omega,
    double gamma_dot,
    double gamma,
    double jitter,
    double t,
    double observed_rv,
    double rv_error)
{
    const double variance =
        rv_error * rv_error + jitter * jitter;

    const double mean_anomaly =
        TWO_PI * t / period_days + phase - omega;

    double eccentric_anomaly = 0.0;
    solve_kepler(&mean_anomaly, &eccentricity, &eccentric_anomaly);

    const double true_anomaly =
        2.0 * std::atan2(
            std::sqrt(1.0 + eccentricity)
                * std::sin(eccentric_anomaly / 2.0),
            std::sqrt(1.0 - eccentricity)
                * std::cos(eccentric_anomaly / 2.0)
        );

    const double kepler_rv =
        K * (
            std::cos(true_anomaly + omega)
            + eccentricity * std::cos(omega)
        );

    const double model_rv =
        kepler_rv + gamma_dot * t + gamma;

    const double residual =
        observed_rv - model_rv;

    return -0.5 * (
        std::log(TWO_PI * variance)
        + residual * residual / variance
    );
}

/*
   Untempered radial-velocity log likelihood. The eight parameters are one
   active array so Enzyme can return all derivatives in one reverse call.
*/
static void calculate_log_likelihood(
    double *x,
    int nline_data,
    int data_dimension,
    const double *data,
    double mean_rv,
    double t_reference,
    double *y)
{
    const double period_days = x[0];
    const double K = x[1];
    const double phase = x[2];
    const double ecc_sin = x[3];
    const double ecc_cos = x[4];
    const double gamma_dot = x[5];
    const double gamma = x[6];
    const double jitter = x[7];
    const double eccentricity =
        ecc_sin * ecc_sin + ecc_cos * ecc_cos;

    const double omega =
        calculate_omega(ecc_sin, ecc_cos);

    double log_likelihood = 0.0;

    for (int i = 0; i < nline_data; ++i)
    {
        const double t =
            data[i * data_dimension] - t_reference;

        const double observed_rv =
            data[i * data_dimension + 1] - mean_rv;

        const double rv_error =
            data[i * data_dimension + 2];

        log_likelihood += calculate_one_log_likelihood(
            period_days,
            K,
            phase,
            eccentricity,
            omega,
            gamma_dot,
            gamma,
            jitter,
            t,
            observed_rv,
            rv_error
        );
    }

    *y = log_likelihood;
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

    const double eccentricity =
        ecc_sin * ecc_sin + ecc_cos * ecc_cos;

    if (period_days <= 0.0 || K <= 0.0 ||
        eccentricity >= 1.0 || jitter <= 0.0)
    {
        *logll_tempered = -1.0e300;

        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;

        return -3;
    }

    if (beta_one == 0.0)
    {
        *logll_tempered = 0.0;

        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;

        return 0;
    }

    /* Enzyme reverse mode accumulates adjoints, so clear them first. */
    for (int i = 0; i < N_parm; ++i)
        grad[i] = 0.0;

    double *x = ptr_one_chain;
    const double mean_rv =
        calculate_rv_mean(nline_data, ndim_data, data_NlineNdim);
    const double t_reference = data_NlineNdim[0];
    double y = 0.0;
    double dy = 1.0;

    __enzyme_autodiff<void>(
        (void *)calculate_log_likelihood,
        enzyme_dup, x, grad,
        enzyme_const, nline_data,
        enzyme_const, ndim_data,
        enzyme_const, data_NlineNdim,
        enzyme_const, mean_rv,
        enzyme_const, t_reference,
        enzyme_dup, &y, &dy
    );

    if (!std::isfinite(y))
    {
        *logll_tempered = -1.0e300;

        for (int i = 0; i < N_parm; ++i)
            grad[i] = 0.0;

        return -4;
    }

    *logll_tempered = beta_one * y;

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
