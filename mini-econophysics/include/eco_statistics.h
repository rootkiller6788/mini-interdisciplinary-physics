#ifndef ECO_STATISTICS_H
#define ECO_STATISTICS_H

/**
 * eco_statistics.h ? Statistical Analysis for Econophysics
 *
 * L1: Pareto distribution, Hurst exponent, power law
 * L2: Scaling laws, long-range dependence, volatility clustering, fat tails, Zipf
 * L3: MLE, KS test, Generalized CLT (Levy stable)
 * L4: Pareto principle (80-20), Zipf law, Hurst phenomenon
 */

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------- Pareto / Power Law --------------------- */

/** Pareto PDF: f(x) = (alpha/x_min)*(x_min/x)^(alpha+1) for x>=x_min */
double eco_pareto_pdf(double x, double x_min, double alpha);
/** Pareto CDF: F(x) = 1 - (x_min/x)^alpha */
double eco_pareto_cdf(double x, double x_min, double alpha);
/** Pareto quantile: x_q = x_min * (1-q)^(-1/alpha) */
double eco_pareto_quantile(double q, double x_min, double alpha);

/**
 * MLE of power law exponent.
 * alpha_hat = 1 + n / sum_i ln(x_i/x_min)
 * Reference: Clauset, Shalizi, Newman (2009), SIAM Review
 */
double eco_powerlaw_mle(const double *x, int n, double x_min);

/** Log-log OLS fit for power law exponent (alternative to MLE) */
double eco_powerlaw_loglog_fit(const double *x, int n, double x_min);

/** Estimate x_min by minimizing KS distance (Clauset et al. 2009) */
double eco_powerlaw_xmin_estimate(const double *x, int n, double *alpha_out);

/** One-sample KS test statistic for power law */
double eco_ks_test_powerlaw(const double *x, int n, double x_min, double alpha);

/* --------------------- Wealth Distribution --------------------- */

/** Gini coefficient from sorted data. G in [0,1] */
double eco_gini_coefficient(const double *x_sorted, int n);

/** Lorenz curve points for wealth inequality visualization */
void eco_lorenz_curve(const double *x_sorted, int n, double *lorenz, int m);

/* --------------------- Zipf Law --------------------- */

/** Generate data following Zipf law: frequency ~ 1/rank^s */
void eco_zipf_generate(EcoRNG *rng, int n, double s, double total,
                       double *data_out);

/* --------------------- Hurst Exponent --------------------- */

/**
 * R/S (Rescaled Range) analysis.
 * H=0.5: random walk, H>0.5: persistent, H<0.5: anti-persistent
 * Reference: Hurst (1951), Mandelbrot & Wallis (1969)
 */
void eco_hurst_rs(const double *series, int T, int min_n, int max_n,
                  double *H_out, double *R2_out);

/**
 * Detrended Fluctuation Analysis (DFA).
 * More robust than R/S for non-stationary data.
 * Reference: Peng et al. (1994), "Mosaic organization of DNA"
 */
void eco_hurst_dfa(const double *series, int T, int min_n, int max_n,
                   double *H_out, double *R2_out);

/** Variance-time method: Var(X^(n)) ~ n^(2H-2) */
void eco_hurst_variance(const double *series, int T, int min_agg, int max_agg,
                        double *H_out, double *R2_out);

/** Generate fBM via Davies-Harte method. O(N log N) using circulant embedding */
void eco_fbm_generate(EcoRNG *rng, double *fbm, int N, double H, double T);

/** Bootstrap 95% CI half-width for Hurst exponent */
double eco_hurst_bootstrap_ci(const double *series, int T, int B,
                              double *H_est);

/* --------------------- General Statistics --------------------- */

double eco_sample_mean(const double *x, int n);
double eco_sample_variance(const double *x, int n, double mean);
double eco_sample_skewness(const double *x, int n, double mean, double std);
double eco_sample_kurtosis(const double *x, int n, double mean, double std);
double eco_linear_regression(const double *x, const double *y, int n, double *a);

#ifdef __cplusplus
}
#endif

#endif /* ECO_STATISTICS_H */

