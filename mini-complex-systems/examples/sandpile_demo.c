/**
 * @file sandpile_demo.c
 * @brief Run BTW sandpile and demonstrate self-organized criticality
 *
 * Demonstrates: sandpile simulation, avalanche statistics, power-law fitting
 * Knowledge: L6 canonical system — Bak-Tang-Wiesenfeld sandpile SOC
 *
 * Output: avalanche size distribution (CSV)
 *
 * Usage: ./sandpile_demo
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "../include/statistical_physics.h"

int main(void)
{
    size_t L = 32;
    size_t n_grains = 20000;
    size_t n_transient = 5000; /* let system reach critical state */

    printf("# BTW Sandpile — Self-Organized Criticality\n");
    printf("# Lattice: %zu×%zu\n", L, L);
    printf("# Grains added: %zu (after %zu transient)\n\n", n_grains, n_transient);

    Sandpile2D *sp = sandpile_alloc(L);
    if (!sp) {
        fprintf(stderr, "ERROR: sandpile allocation failed\n");
        return 1;
    }

    /* Transient: let system reach critical state */
    fprintf(stderr, "Running transient (%zu grains)...\n", n_transient);
    sandpile_run(sp, n_transient);

    /* Clear avalanche history after transient */
    sp->n_avalanches = 0;

    /* Production run */
    fprintf(stderr, "Running production (%zu grains)...\n", n_grains);
    sandpile_run(sp, n_grains);

    /* Compute statistics */
    AvalancheStatistics stats;
    size_t n_bins = 20;
    sandpile_statistics(sp, &stats, n_bins);

    printf("# Avalanche count: %zu\n", sp->n_avalanches);
    printf("# Mean avalanche size: %.4f\n", stats.size_mean);
    printf("# Max avalanche size: %zu\n", stats.size_max);
    printf("# Fitted power-law exponent (size): τ = %.4f\n", stats.tau);
    printf("#\n");
    printf("# Expected τ ≈ 1.1 for 2D BTW sandpile\n");
    printf("#\n");
    printf("# bin_center, pdf, cumulative\n");

    if (stats.size_bins && stats.size_pdf) {
        double cum = 0.0;
        for (size_t i = 0; i < stats.n_bins; i++) {
            cum += stats.size_pdf[i] * (stats.size_bins[i] > 0 ?
                   stats.size_bins[i] * 0.2 : 1.0); /* approx bin width */
            printf("%.6f, %.6e, %.6f\n", stats.size_bins[i], stats.size_pdf[i], cum);
        }
    }

    /* Free resources */
    free(stats.size_bins);
    free(stats.size_pdf);
    sandpile_free(sp);

    fprintf(stderr, "Done.\n");
    return 0;
}
