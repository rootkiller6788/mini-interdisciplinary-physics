/**
 * example_powerlaw.c ? Power law distribution analysis
 *
 * Demonstrates:
 *   - Pareto distribution PDF/CDF
 *   - Power law MLE fitting
 *   - Gini coefficient and Lorenz curve
 *   - Zipf law for firm sizes
 *
 * Knowledge: L1 (Pareto), L3 (MLE), L4 (Zipf law), L6 (wealth distribution)
 */
#include "econophysics.h"

int main(void) {
    EcoRNG rng;
    eco_rng_init(&rng, (unsigned long)time(NULL));

    printf("=== Power Law Distribution Analysis ===\n\n");

    /* Generate Pareto-distributed wealth data (alpha=2.5, x_min=10000) */
    int n_people = 1000;
    double *wealth = (double *)malloc(n_people * sizeof(double));
    if (!wealth) return 1;

    double x_min = 10000.0;  /* Minimum wealth */
    double alpha_true = 2.5; /* Pareto exponent */

    for (int i = 0; i < n_people; i++) {
        double u = eco_rng_uniform(&rng);
        wealth[i] = eco_pareto_quantile(u, x_min, alpha_true);
    }

    /* Sort for analysis */
    for (int i = 1; i < n_people; i++) {
        double key = wealth[i];
        int j = i - 1;
        while (j >= 0 && wealth[j] > key) {
            wealth[j + 1] = wealth[j];
            j--;
        }
        wealth[j + 1] = key;
    }

    /* Statistics */
    double total_wealth = 0.0;
    for (int i = 0; i < n_people; i++) total_wealth += wealth[i];

    double mean_w = total_wealth / n_people;
    double median_w = wealth[n_people / 2];

    printf("Wealth Distribution (n=%d):\n", n_people);
    printf("  Minimum:  $%'.0f\n", wealth[0]);
    printf("  Median:   $%'.0f\n", median_w);
    printf("  Mean:     $%'.0f\n", mean_w);
    printf("  Maximum:  $%'.0f\n", wealth[n_people - 1]);

    /* MLE fit */
    double alpha_est = eco_powerlaw_mle(wealth, n_people, x_min);
    printf("\nPower Law MLE:\n");
    printf("  True alpha:  %.3f\n", alpha_true);
    printf("  Estimated:   %.3f\n", alpha_est);
    printf("  Relative error: %.2f%%\n", fabs(alpha_est - alpha_true)/alpha_true * 100.0);

    /* Gini coefficient */
    double gini = eco_gini_coefficient(wealth, n_people);
    printf("\nInequality Measures:\n");
    printf("  Gini coefficient: %.4f\n", gini);
    printf("  Theoretical Gini (Pareto a=%.1f): %.4f\n",
           alpha_true, 1.0/(2.0*alpha_true - 1.0));

    /* Lorenz curve */
    printf("\nLorenz Curve (wealth share by population percentile):\n");
    int n_lorenz = 11;
    double *lorenz = (double *)malloc(n_lorenz * sizeof(double));
    if (lorenz) {
        eco_lorenz_curve(wealth, n_people, lorenz, n_lorenz);
        printf("  %-12s %-15s %-15s\n", "Percentile", "Cum. Wealth%", "Equal Share%");
        for (int i = 0; i < n_lorenz; i++) {
            printf("  %-12d %-15.1f %-15.1f\n",
                   i * 10, lorenz[i] * 100.0, i * 10.0);
        }
        free(lorenz);
    }

    /* Wealth shares */
    double top1_idx = (int)(n_people * 0.99);
    double top10_idx = (int)(n_people * 0.90);
    double top1_share = 0.0, top10_share = 0.0;
    for (int i = top1_idx; i < n_people; i++) top1_share += wealth[i];
    for (int i = top10_idx; i < n_people; i++) top10_share += wealth[i];

    printf("\nWealth Concentration:\n");
    printf("  Top 1%% owns:  %.1f%%\n", top1_share / total_wealth * 100.0);
    printf("  Top 10%% owns: %.1f%%\n", top10_share / total_wealth * 100.0);
    printf("  Pareto 80-20: Top %.0f%% owns %.0f%%\n",
           100*pow(0.5, 1.0/(alpha_true-1)),
           100*(1-pow(0.5, alpha_true/(alpha_true-1))));

    /* Firm size distribution (Zipf) */
    printf("\nFirm Size Distribution (Zipf Law, s=1.0):\n");
    int n_firms = 50;
    double *firm_sizes = (double *)malloc(n_firms * sizeof(double));
    if (firm_sizes) {
        eco_zipf_generate(&rng, n_firms, 1.0, 1000000.0, firm_sizes);
        printf("  %-8s %-15s %-15s\n", "Rank", "Size", "Predicted");
        for (int i = 0; i < 10; i++) {
            double predicted = firm_sizes[0] / pow((double)(i+1), 1.0);
            printf("  %-8d %-15.0f %-15.0f\n", i+1, firm_sizes[i], predicted);
        }
        printf("  ...\n");
        free(firm_sizes);
    }

    free(wealth);
    return 0;
}
