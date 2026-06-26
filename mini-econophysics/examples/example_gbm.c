/**
 * example_gbm.c ? Monte Carlo simulation of stock prices using GBM
 *
 * Demonstrates:
 *   - Generating multiple GBM price paths
 *   - Computing terminal price statistics
 *   - Visualizing the distribution of returns
 *
 * Knowledge: L5 (Euler-Maruyama), L6 (GBM stock model)
 */
#include "econophysics.h"

int main(void) {
    EcoRNG rng;
    eco_rng_init(&rng, (unsigned long)time(NULL));

    double S0 = 100.0, mu = 0.07, sigma = 0.25, T = 1.0;
    int M = 10000;   /* Number of paths */
    int N = 252;     /* Trading days */

    printf("=== Geometric Brownian Motion Simulation ===\n");
    printf("S0=%.2f, mu=%.2f%%, sigma=%.2f%%, T=%.1f yr, paths=%d\n\n",
           S0, mu*100, sigma*100, T, M);

    /* Run Monte Carlo */
    double sum_ST = 0.0, sum_logR = 0.0;
    double min_ST = 1e308, max_ST = -1e308;

    for (int m = 0; m < M; m++) {
        double S = S0;
        for (int t = 0; t < N; t++) {
            double dW = sqrt(T/N) * eco_rng_gaussian(&rng);
            S *= (1.0 + mu * T/N + sigma * dW);
        }
        sum_ST += S;
        sum_logR += log(S / S0);
        if (S < min_ST) min_ST = S;
        if (S > max_ST) max_ST = S;
    }

    double mean_ST = sum_ST / M;
    double mean_logR = sum_logR / M;

    /* Theoretical values */
    double E_ST = S0 * exp(mu * T);
    double E_logR = (mu - 0.5*sigma*sigma) * T;

    printf("Terminal Price Statistics:\n");
    printf("  Simulated E[S_T]  = %.4f  (theoretical: %.4f)\n", mean_ST, E_ST);
    printf("  Simulated E[log R] = %.4f  (theoretical: %.4f)\n", mean_logR, E_logR);
    printf("  Min S_T = %.4f, Max S_T = %.4f\n", min_ST, max_ST);

    printf("\nIto correction: drift(returns) = %.4f\n", mean_logR / T);
    printf("  Note: Ito drift = mu - sigma^2/2 = %.4f\n", mu - 0.5*sigma*sigma);

    /* Histogram bins */
    int bins[10] = {0};
    double bin_width = (max_ST - min_ST) / 10.0;

    /* More efficient: sample only terminal values */
    double *ST_vals = (double *)malloc(M * sizeof(double));
    if (ST_vals) {
        eco_rng_init(&rng, (unsigned long)time(NULL) + 1);
        for (int m = 0; m < M; m++) {
            double S = S0;
            for (int t = 0; t < N; t++) {
                double dW = sqrt(T/N) * eco_rng_gaussian(&rng);
                S *= (1.0 + mu * T/N + sigma * dW);
            }
            ST_vals[m] = S;
            int b = (int)((S - min_ST) / bin_width);
            if (b >= 10) b = 9;
            if (b < 0) b = 0;
            bins[b]++;
        }
        free(ST_vals);
    }

    printf("\nTerminal Price Histogram (log-normal):\n");
    for (int i = 0; i < 10; i++) {
        printf("  [%6.1f-%6.1f]: ", min_ST + i*bin_width, min_ST + (i+1)*bin_width);
        int bar_len = bins[i] * 50 / M;
        for (int j = 0; j < bar_len; j++) printf("#");
        printf(" (%d)\n", bins[i]);
    }

    return 0;
}
