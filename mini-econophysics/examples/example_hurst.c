/**
 * example_hurst.c ? Hurst exponent analysis on financial time series
 *
 * Demonstrates:
 *   - R/S analysis
 *   - DFA analysis
 *   - Fractional Brownian motion generation
 *   - Comparison of H estimates from different methods
 *
 * Knowledge: L5 (R/S, DFA), L6 (fBM canonical process)
 */
#include "econophysics.h"

int main(void) {
    EcoRNG rng;
    eco_rng_init(&rng, (unsigned long)time(NULL));

    printf("=== Hurst Exponent Analysis ===\n\n");

    /* Generate fractional Brownian motion with known H */
    int N = 2048;
    double T = 1.0;
    double H_true = 0.70;
    double *fbm = (double *)malloc((N + 1) * sizeof(double));
    double *returns = (double *)malloc(N * sizeof(double));

    if (!fbm || !returns) {
        free(fbm); free(returns);
        return 1;
    }

    eco_fbm_generate(&rng, fbm, N, H_true, T);

    /* Extract increments (returns) from fBM */
    double dt = T / N;
    for (int i = 0; i < N; i++) {
        returns[i] = (fbm[i + 1] - fbm[i]) / sqrt(dt);
    }

    printf("Generated fBM with H_true = %.2f (N=%d)\n\n", H_true, N);

    /* R/S Analysis */
    double H_rs, R2_rs;
    eco_hurst_rs(returns, N, 10, 512, &H_rs, &R2_rs);
    printf("R/S Analysis:\n");
    printf("  H estimated = %.4f  (R^2 = %.4f)\n", H_rs, R2_rs);

    /* DFA Analysis */
    double H_dfa, R2_dfa;
    eco_hurst_dfa(returns, N, 10, 512, &H_dfa, &R2_dfa);
    printf("DFA Analysis:\n");
    printf("  H estimated = %.4f  (R^2 = %.4f)\n", H_dfa, R2_dfa);

    /* Variance-time method */
    double H_var, R2_var;
    eco_hurst_variance(returns, N, 2, 256, &H_var, &R2_var);
    printf("Variance-Time:\n");
    printf("  H estimated = %.4f  (R^2 = %.4f)\n", H_var, R2_var);

    /* Bootstrap CI */
    double H_boot;
    double ci = eco_hurst_bootstrap_ci(returns, N, 50, &H_boot);
    printf("\nBootstrap 95%% CI:\n");
    printf("  H = %.4f +/- %.4f  [%.4f, %.4f]\n",
           H_boot, ci, H_boot - ci, H_boot + ci);

    /* Analysis at different H values */
    printf("\nComparison across H values:\n");
    printf("  %-10s %-12s %-12s %-12s\n", "H_true", "R/S", "DFA", "Var-Time");

    for (double H_test = 0.3; H_test <= 0.8; H_test += 0.1) {
        eco_fbm_generate(&rng, fbm, N, H_test, T);
        for (int i = 0; i < N; i++) {
            returns[i] = (fbm[i + 1] - fbm[i]) / sqrt(dt);
        }

        double hrs, hdfa, hvar, r2tmp;
        eco_hurst_rs(returns, N, 10, 256, &hrs, &r2tmp);
        eco_hurst_dfa(returns, N, 10, 256, &hdfa, &r2tmp);
        eco_hurst_variance(returns, N, 2, 128, &hvar, &r2tmp);

        printf("  %-10.1f %-12.4f %-12.4f %-12.4f\n", H_test, hrs, hdfa, hvar);
    }

    /* Interpretation guide */
    printf("\nHurst Exponent Interpretation:\n");
    printf("  H = 0.5: Random walk (efficient market)\n");
    printf("  H > 0.5: Persistent / trending (momentum)\n");
    printf("  H < 0.5: Anti-persistent / mean-reverting\n");
    printf("  For financial data: H ~ 0.5-0.6 typical\n");

    free(fbm);
    free(returns);
    return 0;
}
