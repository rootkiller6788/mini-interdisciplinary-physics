/**
 * example_garch.c ? GARCH volatility modeling and VaR
 *
 * Demonstrates:
 *   - GARCH(1,1) simulation with realistic parameters
 *   - Volatility clustering visualization
 *   - Value-at-Risk computation
 *   - GARCH parameter fitting
 *
 * Knowledge: L4 (volatility dynamics), L5 (MLE), L7 (VaR risk management)
 */
#include "econophysics.h"

int main(void) {
    EcoRNG rng;
    eco_rng_init(&rng, (unsigned long)time(NULL));

    printf("=== GARCH Volatility Modeling and Risk Management ===\n\n");

    /* Realistic daily return parameters */
    double omega = 1e-6;
    double alpha = 0.05;
    double beta = 0.90;

    double sigma_uncond = sqrt(omega / (1.0 - alpha - beta));
    printf("Model Parameters:\n");
    printf("  omega = %.2e\n", omega);
    printf("  alpha = %.3f (ARCH effect)\n", alpha);
    printf("  beta  = %.3f (GARCH persistence)\n", beta);
    printf("  alpha+beta = %.3f\n", alpha + beta);
    printf("  Unconditional vol = %.2f%% daily\n", sigma_uncond * 100.0);
    printf("  Volatility half-life = %.1f days\n",
           log(0.5) / log(alpha + beta));

    /* Simulate */
    int T = 1000;
    double *returns = (double *)malloc(T * sizeof(double));
    double *sigma2 = (double *)malloc(T * sizeof(double));

    if (!returns || !sigma2) {
        free(returns); free(sigma2);
        return 1;
    }

    eco_garch11_simulate(&rng, returns, sigma2, T, omega, alpha, beta);

    /* Statistics of simulated returns */
    double mean_r = 0.0, var_r = 0.0;
    double min_r = 1e308, max_r = -1e308;
    for (int t = 0; t < T; t++) {
        mean_r += returns[t];
        if (returns[t] < min_r) min_r = returns[t];
        if (returns[t] > max_r) max_r = returns[t];
    }
    mean_r /= T;
    for (int t = 0; t < T; t++) {
        double dev = returns[t] - mean_r;
        var_r += dev * dev;
    }
    var_r /= (T - 1);

    double skew = eco_sample_skewness(returns, T, mean_r, sqrt(var_r));
    double kurt = eco_sample_kurtosis(returns, T, mean_r, sqrt(var_r));

    printf("\nSimulated Returns (T=%d):\n", T);
    printf("  Mean daily return:  %+.4f%%\n", mean_r * 100.0);
    printf("  Daily volatility:   %.2f%%\n", sqrt(var_r) * 100.0);
    printf("  Min/Max:            %.3f / %.3f\n", min_r, max_r);
    printf("  Skewness:           %.3f\n", skew);
    printf("  Excess Kurtosis:    %.3f  (fat tails if >0)\n", kurt);

    /* Volatility clustering: show some sigma_t values */
    printf("\nVolatility Snapshot (daily sigma %%):\n");
    for (int t = 0; t < 50; t++) {
        if (t % 10 == 0) printf("  ");
        printf("%.2f ", sqrt(sigma2[t]) * 100.0);
        if ((t + 1) % 10 == 0) printf("\n");
    }
    printf("  ...\n");

    /* Value-at-Risk */
    double current_sigma = sqrt(sigma2[T - 1]);
    printf("\nValue-at-Risk (current sigma=%.2f%%):\n", current_sigma * 100.0);
    printf("  95%% 1-day VaR: %.3f%%\n", eco_garch_var(current_sigma, 0.05) * 100.0);
    printf("  99%% 1-day VaR: %.3f%%\n", eco_garch_var(current_sigma, 0.01) * 100.0);
    printf("  99.9%% 1-day VaR: %.3f%%\n", eco_garch_var(current_sigma, 0.001) * 100.0);

    /* Volatility forecast */
    printf("\nVolatility Forecast (forward daily sigma %%):\n");
    int horizon = 20;
    double *forecast = (double *)malloc(horizon * sizeof(double));
    if (forecast) {
        eco_garch_forecast(sigma2[T - 1], omega, alpha, beta,
                           sigma_uncond, horizon, forecast);
        printf("  Day  1: %.2f%%\n", sqrt(forecast[1]) * 100.0);
        printf("  Day  5: %.2f%%\n", sqrt(forecast[4]) * 100.0);
        printf("  Day 10: %.2f%%\n", sqrt(forecast[9]) * 100.0);
        printf("  Day 20: %.2f%%\n", sqrt(forecast[19]) * 100.0);
        printf("  Unconditional: %.2f%%\n", sigma_uncond * 100.0);
        free(forecast);
    }

    /* News impact curve */
    printf("\nNews Impact Curve (sigma_t response to r_{t-1}):\n");
    printf("  %-12s %-12s\n", "r_{t-1}(%)", "sigma_t(%)");
    for (double r_prev = -0.05; r_prev <= 0.05; r_prev += 0.01) {
        double impact = eco_garch_news_impact(r_prev, omega, alpha, beta,
                                              sigma_uncond);
        printf("  %+-11.1f %-11.2f\n", r_prev * 100.0, sqrt(impact) * 100.0);
    }

    /* Fit GARCH to simulated data */
    printf("\nFitting GARCH(1,1) (this may take a moment)...\n");
    double omega_fit, alpha_fit, beta_fit, ll_fit;
    int fit_result = eco_garch11_fit(returns, T, &omega_fit, &alpha_fit,
                                     &beta_fit, &ll_fit);

    if (fit_result == 0) {
        printf("  Fitted omega: %.2e (true: %.2e)\n", omega_fit, omega);
        printf("  Fitted alpha: %.4f (true: %.4f)\n", alpha_fit, alpha);
        printf("  Fitted beta:  %.4f (true: %.4f)\n", beta_fit, beta);
        printf("  Log-likelihood: %.2f\n", ll_fit);
    } else {
        printf("  Fit failed (may need more data or better initial guess)\n");
    }

    free(returns);
    free(sigma2);
    return 0;
}
