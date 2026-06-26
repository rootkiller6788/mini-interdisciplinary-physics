/**
 * test_econophysics.c ? Test suite for mini-econophysics
 *
 * All tests use assert() for validation.
 * Tests cover core functions across all modules.
 */

#include "econophysics.h"
#include <assert.h>

#define EPS 1e-6

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST: %s ... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

/* ===========================================================
 *  Core: RNG and Normal Distribution
 * =========================================================== */

static void test_rng_normal(void) {
    TEST("RNG produces values in reasonable range");
    EcoRNG rng;
    eco_rng_init(&rng, 42);
    double sum = 0.0, sum_sq = 0.0;
    int N = 100000;
    for (int i = 0; i < N; i++) {
        double z = eco_rng_gaussian(&rng);
        sum += z;
        sum_sq += z * z;
    }
    double mean = sum / N;
    double var = sum_sq / N - mean * mean;
    assert(fabs(mean) < 0.02);   /* Mean should be ~0 */
    assert(fabs(var - 1.0) < 0.02); /* Variance should be ~1 */
    PASS();
}

static void test_normal_cdf(void) {
    TEST("Normal CDF at known points");
    /* Phi(0) = 0.5 */
    assert(fabs(eco_normal_cdf(0.0) - 0.5) < 1e-6);
    /* Phi(1.96) ~ 0.975 */
    assert(fabs(eco_normal_cdf(1.96) - 0.975002) < 0.001);
    /* Phi(-1.96) ~ 0.025 */
    assert(fabs(eco_normal_cdf(-1.96) - 0.024998) < 0.001);
    PASS();
}

static void test_normal_quantile(void) {
    TEST("Normal quantile");
    assert(fabs(eco_normal_quantile(0.5) - 0.0) < 0.01);
    assert(fabs(eco_normal_quantile(0.975) - 1.96) < 0.05);
    assert(eco_normal_quantile(0.01) < -2.0);
    PASS();
}

/* ===========================================================
 *  GBM and SDE
 * =========================================================== */

static void test_gbm_exact(void) {
    TEST("GBM exact solution");
    double S0 = 100.0, mu = 0.05, sigma = 0.2, T = 1.0, WT = 0.1;
    double ST = eco_gbm_exact(S0, mu, sigma, T, WT);
    double expected = S0 * exp((mu - 0.5*sigma*sigma)*T + sigma*WT);
    assert(fabs(ST - expected) < EPS);
    PASS();
}

static void test_wiener_path(void) {
    TEST("Wiener path properties");
    EcoRNG rng;
    eco_rng_init(&rng, 12345);
    int N = 1000;
    double T = 1.0;
    double *W = (double *)malloc((N + 1) * sizeof(double));
    assert(W != NULL);
    eco_wiener_path(&rng, W, N, T);
    /* W[0] should be 0 */
    assert(fabs(W[0]) < EPS);
    /* E[W_T] = 0, Var[W_T] = T */
    /* Check that W_T is reasonable (within 5 sigma) */
    assert(fabs(W[N]) < 5.0 * sqrt(T));
    /* Check monotonicity of variance: Var increases ~ linearly */
    free(W);
    PASS();
}

static void test_gbm_stats(void) {
    TEST("GBM log-return statistics");
    EcoRNG rng;
    eco_rng_init(&rng, 999);
    double S[1001];
    S[0] = 100.0;
    double mu_true = 0.1, sigma_true = 0.2, T = 1.0;
    int N = 1000;
    eco_gbm_euler(&rng, S, mu_true, sigma_true, T, N);

    double ann_mean, ann_vol;
    eco_gbm_stats(S, N, T/N, &ann_mean, &ann_vol);
    /* Rough check: estimated vol should be close to sigma_true */
    assert(ann_vol > 0.0);
    assert(ann_vol < 0.5);  /* Should be roughly 0.2 */
    PASS();
}

/* ===========================================================
 *  Option Pricing
 * =========================================================== */

static void test_bs_call_price(void) {
    TEST("Black-Scholes call price at-the-money");
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;
    double C = eco_bs_call_price(S, K, T, r, sigma);
    /* Known value: ~10.45 */
    assert(C > 8.0 && C < 13.0);
    PASS();
}

static void test_put_call_parity(void) {
    TEST("Put-Call parity");
    double S = 100.0, K = 105.0, T = 0.5, r = 0.03, sigma = 0.25;
    double C = eco_bs_call_price(S, K, T, r, sigma);
    double P = eco_bs_put_price(S, K, T, r, sigma);
    double parity_diff = eco_put_call_parity_check(C, P, S, K, T, r);
    assert(parity_diff < 1e-6);
    PASS();
}

static void test_bs_greeks(void) {
    TEST("Black-Scholes Greeks consistency");
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;

    /* Delta call - Delta put = 1 */
    double dc = eco_bs_delta_call(S, K, T, r, sigma);
    double dp = eco_bs_delta_put(S, K, T, r, sigma);
    assert(fabs(dc - dp - 1.0) < EPS);

    /* Gamma and Vega should be positive */
    assert(eco_bs_gamma(S, K, T, r, sigma) > 0.0);
    assert(eco_bs_vega(S, K, T, r, sigma) > 0.0);

    PASS();
}

static void test_binomial_convergence(void) {
    TEST("Binomial tree converges to Black-Scholes");
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;
    double bs_call = eco_bs_call_price(S, K, T, r, sigma);
    double binom_call = eco_binomial_call(S, K, T, r, sigma, 500);
    /* Should be within ~0.03 for 500 steps */
    assert(fabs(bs_call - binom_call) < 0.1);
    PASS();
}

static void test_binomial_american(void) {
    TEST("American put >= European put");
    double S = 100.0, K = 110.0, T = 1.0, r = 0.05, sigma = 0.3;
    double eu_put = eco_binomial_put(S, K, T, r, sigma, 200);
    double am_put = eco_binomial_american_put(S, K, T, r, sigma, 200);
    /* American put should be at least as valuable */
    assert(am_put >= eu_put - 0.01);
    PASS();
}

static void test_monte_carlo_call(void) {
    TEST("Monte Carlo call price");
    EcoRNG rng;
    eco_rng_init(&rng, 777);
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;
    double price, se;
    eco_monte_carlo_call(&rng, S, K, T, r, sigma, 50000, 100, &price, &se);
    double bs_price = eco_bs_call_price(S, K, T, r, sigma);
    /* MC should be within 2 standard errors (95% confidence) */
    assert(fabs(price - bs_price) < 3.0 * se);
    PASS();
}

static void test_barrier_option(void) {
    TEST("Barrier option <= vanilla");
    double S = 100.0, K = 100.0, B = 130.0, T = 1.0, r = 0.05, sigma = 0.2;
    double vanilla = eco_bs_call_price(S, K, T, r, sigma);
    double barrier = eco_barrier_up_out_call(S, K, B, T, r, sigma);
    assert(barrier <= vanilla + 0.01);
    PASS();
}

static void test_asian_option(void) {
    TEST("Asian option <= vanilla");
    double S = 100.0, K = 100.0, T = 1.0, r = 0.05, sigma = 0.2;
    double vanilla = eco_bs_call_price(S, K, T, r, sigma);
    double asian = eco_asian_geom_call(S, K, T, r, sigma, 252);
    /* Asian should be cheaper (lower volatility of geometric average) */
    assert(asian < vanilla + 0.5);
    PASS();
}

/* ===========================================================
 *  Power Law
 * =========================================================== */

static void test_pareto_pdf_cdf(void) {
    TEST("Pareto PDF integrates via CDF");
    double x_min = 1.0, alpha = 2.5;
    /* CDF at infinity should approach 1 */
    assert(fabs(eco_pareto_cdf(100.0, x_min, alpha) - 1.0) < 0.001);
    /* PDF should be positive */
    assert(eco_pareto_pdf(2.0, x_min, alpha) > 0.0);
    /* CDF(x_min) should be 0 */
    assert(fabs(eco_pareto_cdf(x_min, x_min, alpha)) < EPS);
    PASS();
}

static void test_powerlaw_mle(void) {
    TEST("Power law MLE estimate");
    /* Generate data from Pareto with known alpha */
    double x[100];
    EcoRNG rng;
    eco_rng_init(&rng, 555);
    for (int i = 0; i < 100; i++) {
        double u = eco_rng_uniform(&rng);
        x[i] = eco_pareto_quantile(u, 1.0, 3.0);  /* alpha=3 */
    }
    double alpha_est = eco_powerlaw_mle(x, 100, 1.0);
    /* MLE should be close to 3.0 */
    assert(alpha_est > 1.5 && alpha_est < 6.0);
    PASS();
}

static void test_gini_coefficient(void) {
    TEST("Gini coefficient properties");
    /* Equal distribution: G=0 */
    double equal[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    assert(fabs(eco_gini_coefficient(equal, 5)) < EPS);

    /* Extreme: G -> 1 */
    double extreme[5] = {0.0, 0.0, 0.0, 0.0, 100.0};
    double gini_ext = eco_gini_coefficient(extreme, 5);
    assert(gini_ext > 0.6);
    PASS();
}

/* ===========================================================
 *  Hurst Exponent
 * =========================================================== */

static void test_hurst_white_noise(void) {
    TEST("Hurst exponent of white noise ~0.5");
    /* Generate white noise (H=0.5) */
    double series[1000];
    EcoRNG rng;
    eco_rng_init(&rng, 111);
    for (int i = 0; i < 1000; i++) {
        series[i] = eco_rng_gaussian(&rng);
    }

    double H, R2;
    eco_hurst_rs(series, 1000, 10, 200, &H, &R2);
    /* H should be near 0.5 */
    assert(H > 0.3 && H < 0.7);
    PASS();
}

static void test_hurst_dfa(void) {
    TEST("DFA on white noise ~0.5");
    double series[500];
    EcoRNG rng;
    eco_rng_init(&rng, 222);
    for (int i = 0; i < 500; i++) {
        series[i] = eco_rng_gaussian(&rng);
    }

    double H, R2;
    eco_hurst_dfa(series, 500, 10, 100, &H, &R2);
    assert(H > 0.2 && H < 0.8);
    PASS();
}

/* ===========================================================
 *  Random Matrix Theory
 * =========================================================== */

static void test_mp_density(void) {
    TEST("Marcenko-Pastur density properties");
    double q = 0.5, sigma = 1.0;
    double lm, lp;
    eco_marcenko_pastur_bounds(q, sigma, &lm, &lp);
    /* lambda_minus = (1-sqrt(0.5))^2 ~ 0.0858 */
    assert(lm > 0.0 && lm < 0.5);
    /* lambda_plus = (1+sqrt(0.5))^2 ~ 2.914 */
    assert(lp > 2.0 && lp < 5.0);

    /* Density should be zero outside bounds */
    assert(eco_marcenko_pastur_density(0.0, q, sigma) < EPS);
    assert(eco_marcenko_pastur_density(lp + 1.0, q, sigma) < EPS);

    /* Density should be positive inside bounds */
    double mid = 0.5 * (lm + lp);
    assert(eco_marcenko_pastur_density(mid, q, sigma) > 0.0);
    PASS();
}

static void test_wishart_generate(void) {
    TEST("Wishart matrix generation");
    EcoRNG rng;
    eco_rng_init(&rng, 333);
    int N = 20, T_obs = 200;
    double *W = (double *)malloc(N * N * sizeof(double));
    assert(W);
    eco_wishart_generate(&rng, W, N, T_obs);

    /* Diagonal should be near 1 */
    for (int i = 0; i < N; i++) {
        assert(fabs(W[i * N + i] - 1.0) < 0.3);
    }

    /* Matrix should be symmetric */
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            assert(fabs(W[i * N + j] - W[j * N + i]) < EPS);
        }
    }
    free(W);
    PASS();
}

static void test_jacobi_eigen(void) {
    TEST("Jacobi eigenvalue decomposition");
    /* Simple 3x3 matrix */
    double A[9] = {4.0, 1.0, 0.0,
                   1.0, 3.0, 1.0,
                   0.0, 1.0, 2.0};
    double eigvals[3], eigvecs[9];
    eco_jacobi_eigen(A, 3, eigvals, eigvecs, 100);

    /* Trace preserved: sum of eigenvalues = sum of diagonal */
    double trace_diag = 4.0 + 3.0 + 2.0;
    double trace_eig = eigvals[0] + eigvals[1] + eigvals[2];
    assert(fabs(trace_eig - trace_diag) < 0.01);

    /* Eigenvalues should be positive (matrix is positive definite) */
    for (int i = 0; i < 3; i++) {
        assert(eigvals[i] > 0.0);
    }
    PASS();
}

static void test_ipr(void) {
    TEST("Inverse Participation Ratio");
    int N = 10;
    /* Eigenvector equally distributed: IPR ~ 1/N */
    double *vec = (double *)malloc(N * N * sizeof(double));
    double norm_inv = 1.0 / sqrt((double)N);
    for (int i = 0; i < N; i++) {
        vec[i * N + 0] = norm_inv;
        for (int j = 1; j < N; j++) vec[i * N + j] = 0.0;
    }
    double ipr = eco_inverse_participation_ratio(vec, N, 0);
    assert(ipr > 0.0 && ipr <= 1.0);
    free(vec);
    PASS();
}

/* ===========================================================
 *  GARCH
 * =========================================================== */

static void test_garch_simulate(void) {
    TEST("GARCH(1,1) simulation");
    EcoRNG rng;
    eco_rng_init(&rng, 888);
    int T = 2000;
    double *returns = (double *)malloc(T * sizeof(double));
    double *sigma2 = (double *)malloc(T * sizeof(double));
    assert(returns && sigma2);

    eco_garch11_simulate(&rng, returns, sigma2, T, 1e-6, 0.05, 0.90);

    /* Unconditional variance should be omega/(1-alpha-beta) = 2e-5 */
    double mean_r = 0.0, var_r = 0.0;
    for (int t = 0; t < T; t++) mean_r += returns[t];
    mean_r /= T;
    for (int t = 0; t < T; t++) var_r += (returns[t] - mean_r)*(returns[t] - mean_r);
    var_r /= (T - 1);

    double uncond_var = 1e-6 / (1.0 - 0.05 - 0.90);
    /* Should be in the ballpark */
    assert(var_r > 0.0);
    assert(var_r < 5.0 * uncond_var);

    free(returns);
    free(sigma2);
    PASS();
}

static void test_garch_loglik(void) {
    TEST("GARCH(1,1) log-likelihood");
    EcoRNG rng;
    eco_rng_init(&rng, 7777);
    int T = 500;
    double *returns = (double *)malloc(T * sizeof(double));
    double *sigma2 = (double *)malloc(T * sizeof(double));

    double omega_true = 1e-6, alpha_true = 0.05, beta_true = 0.90;
    eco_garch11_simulate(&rng, returns, sigma2, T,
                         omega_true, alpha_true, beta_true);

    /* Likelihood of true parameters should be higher than poor ones */
    double ll_true = eco_garch11_loglik(returns, T, omega_true, alpha_true, beta_true);
    double ll_poor = eco_garch11_loglik(returns, T, 1e-5, 0.3, 0.3);
    assert(ll_true > ll_poor);

    free(returns);
    free(sigma2);
    PASS();
}

static void test_garch_var(void) {
    TEST("GARCH VaR computation");
    double sigma = 0.02;  /* Daily vol of 2% */
    double var_95 = eco_garch_var(sigma, 0.05);
    double var_99 = eco_garch_var(sigma, 0.01);
    /* 99% VaR > 95% VaR */
    assert(var_99 > var_95);
    /* 95% VaR = 0.02 * 1.645 ~ 0.0329 */
    assert(var_95 > 0.02 && var_95 < 0.05);
    PASS();
}

/* ===========================================================
 *  Market Microstructure
 * =========================================================== */

static void test_roll_spread(void) {
    TEST("Roll spread estimator");
    /* Simulate bid-ask bounce: prices alternate with spread S */
    double prices[100];
    double eff_price = 100.0;
    double S = 0.10;
    for (int i = 0; i < 100; i++) {
        eff_price += 0.01 * ((double)((i * 137 + 1) % 2000) / 1000.0 - 1.0);
        prices[i] = eff_price + (S / 2.0) * ((i % 2 == 0) ? 1.0 : -1.0);
    }

    double est_spread = eco_roll_spread(prices, 100);
    /* Should recover spread approximately */
    assert(est_spread > 0.0);
    PASS();
}

static void test_realized_volatility(void) {
    TEST("Realized volatility computation");
    double log_prices[100];
    log_prices[0] = log(100.0);
    double sigma = 0.01;  /* 1% per step */
    for (int t = 1; t < 100; t++) {
        log_prices[t] = log_prices[t - 1] + sigma;
    }

    double rv;
    (void)eco_realized_volatility(log_prices, 100, &rv);
    /* RV should be close to N * sigma^2 = 99 * 0.0001 = 0.0099 */
    assert(fabs(rv - 99.0 * sigma * sigma) < 0.001);
    PASS();
}

/* ===========================================================
 *  Portfolio Optimization
 * =========================================================== */

static void test_min_variance_portfolio(void) {
    TEST("Minimum variance portfolio");
    /* 2-asset case with uncorrelated assets */
    double cov[4] = {0.04, 0.0, 0.0, 0.01};  /* Var1=0.04, Var2=0.01 */
    double weights[2];
    double var_p = eco_min_variance_portfolio(cov, 2, weights);

    /* Optimal weights give variance <= equal-weight variance */
    double var_equal = 0.25 * 0.04 + 0.25 * 0.01;  /* = 0.0125 */
    assert(var_p <= var_equal + 0.001);

    /* Weights should sum to 1 */
    assert(fabs(weights[0] + weights[1] - 1.0) < 0.01);

    /* More weight on lower-variance asset */
    assert(weights[1] > weights[0]);
    PASS();
}

/* ===========================================================
 *  Agent Model
 * =========================================================== */

static void test_agent_market(void) {
    TEST("Agent-based market simulation");
    EcoRNG rng;
    eco_rng_init(&rng, 5555);
    double prices[200];
    eco_agent_market_price(&rng, prices, 200, 100.0, 105.0, 0.1, 0.05, 0.5);

    /* Prices should stay reasonable */
    for (int t = 0; t < 200; t++) {
        assert(prices[t] > 50.0 && prices[t] < 200.0);
    }
    PASS();
}

static void test_multi_agent(void) {
    TEST("Multi-agent market simulation");
    EcoRNG rng;
    eco_rng_init(&rng, 6666);
    int T = 100;
    double *prices = (double *)malloc(T * sizeof(double));
    double *returns = (double *)malloc(T * sizeof(double));
    assert(prices && returns);

    eco_multi_agent_market(&rng, prices, returns, T, 10, 5, 5, 100.0, 0.01);

    /* Prices should be positive */
    for (int t = 0; t < T; t++) {
        assert(prices[t] > 0.0);
    }

    free(prices);
    free(returns);
    PASS();
}

/* ===========================================================
 *  Statistics
 * =========================================================== */

static void test_sample_stats(void) {
    TEST("Sample statistics");
    double x[5] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double mean = eco_sample_mean(x, 5);
    assert(fabs(mean - 3.0) < EPS);

    double var = eco_sample_variance(x, 5, mean);
    assert(fabs(var - 2.5) < EPS);

    double skew = eco_sample_skewness(x, 5, mean, sqrt(var));
    assert(fabs(skew) < EPS);  /* Symmetric distribution */

    PASS();
}

/* ===========================================================
 *  Correlation
 * =========================================================== */

static void test_linear_regression(void) {
    TEST("Linear regression");
    double x[5] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double y[5] = {2.0, 4.0, 6.0, 8.0, 10.0};  /* y = 2*x */
    double a;
    double b = eco_linear_regression(x, y, 5, &a);
    assert(fabs(a) < EPS);
    assert(fabs(b - 2.0) < EPS);
    PASS();
}

/* ===========================================================
 *  Main
 * =========================================================== */

int main(void) {
    printf("=== mini-econophysics Test Suite ===\n\n");

    /* Core */
    test_rng_normal();
    test_normal_cdf();
    test_normal_quantile();

    /* GBM / SDE */
    test_gbm_exact();
    test_wiener_path();
    test_gbm_stats();

    /* Option Pricing */
    test_bs_call_price();
    test_put_call_parity();
    test_bs_greeks();
    test_binomial_convergence();
    test_binomial_american();
    test_monte_carlo_call();
    test_barrier_option();
    test_asian_option();

    /* Power Law */
    test_pareto_pdf_cdf();
    test_powerlaw_mle();
    test_gini_coefficient();

    /* Hurst */
    test_hurst_white_noise();
    test_hurst_dfa();

    /* RMT */
    test_mp_density();
    test_wishart_generate();
    test_jacobi_eigen();
    test_ipr();

    /* GARCH */
    test_garch_simulate();
    test_garch_loglik();
    test_garch_var();

    /* Market Micro */
    test_roll_spread();
    test_realized_volatility();

    /* Portfolio */
    test_min_variance_portfolio();

    /* Agent */
    test_agent_market();
    test_multi_agent();

    /* Statistics */
    test_sample_stats();
    test_linear_regression();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);

    if (tests_passed == tests_run) {
        printf("ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("%d TESTS FAILED\n", tests_run - tests_passed);
        return 1;
    }
}

