/**
 * @file epidemic_spread.c
 * @brief SIR epidemic simulation on different network topologies
 *
 * Demonstrates: ER/WS/BA network generation, SIR simulation, R0 analysis
 * Knowledge: L7 application — Epidemic spreading on complex networks
 *
 * Output: epidemic size comparison across network types
 *
 * Usage: ./epidemic_spread
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../include/networks.h"
#include "../include/complex_systems.h"

int main(void)
{
    size_t N = 200;
    double beta = 0.15;  /* infection probability per contact */
    double gamma = 0.1;  /* recovery probability per step */
    uint64_t seed = 42;

    printf("# SIR Epidemic on Different Network Topologies\n");
    printf("# N=%zu, β=%.3f, γ=%.3f\n", N, beta, gamma);
    printf("# R0 = β<k>/γ (mean-field estimate)\n\n");

    /* --- Erdős-Rényi --- */
    {
        Graph *g = graph_erdos_renyi(N, 0.1, seed);
        if (g) {
            double k_mean = (double)g->M / (double)g->N; /* undirected: M counts both dirs */
            double R0 = beta * k_mean / gamma;
            size_t initial[1] = {0};
            size_t *final_state = malloc(g->N * sizeof(size_t));

            double frac = network_sir_epidemic(g, beta, gamma, initial, 1, seed + 100, final_state);

            printf("Erdos-Renyi (p=0.1):\n");
            printf("  <k> = %.2f, R0 ≈ %.2f\n", k_mean, R0);
            printf("  Final epidemic size: %.2f%%\n", frac * 100.0);

            free(final_state);
            graph_free(g);
        }
    }

    /* --- Watts-Strogatz --- */
    {
        Graph *g = graph_watts_strogatz(N, 6, 0.05, seed + 1);
        if (g) {
            double k_mean = (double)g->M / (double)g->N;
            double R0 = beta * k_mean / gamma;
            size_t initial[1] = {0};
            size_t *final_state = malloc(g->N * sizeof(size_t));

            double frac = network_sir_epidemic(g, beta, gamma, initial, 1, seed + 200, final_state);

            printf("Watts-Strogatz (K=6, p_rewire=0.05):\n");
            printf("  <k> = %.2f, R0 ≈ %.2f\n", k_mean, R0);
            printf("  Final epidemic size: %.2f%%\n", frac * 100.0);

            free(final_state);
            graph_free(g);
        }
    }

    /* --- Barabási-Albert --- */
    {
        Graph *g = graph_barabasi_albert(N, 4, 3, seed + 2);
        if (g) {
            double k_mean = (double)g->M / (double)g->N;
            double R0 = beta * k_mean / gamma;

            /* Per degree-based analysis: for scale-free with γ≤3, no threshold */
            DegreeDistribution dist = {0};
            degree_distribution_compute(g, &dist);
            /* More accurate R0 for uncorrelated networks: β/γ * <k^2>/<k> */
            double R0_corrected = (beta / gamma) * dist.k2_mean / dist.k_mean;

            size_t initial[1] = {0};
            size_t *final_state = malloc(g->N * sizeof(size_t));

            double frac = network_sir_epidemic(g, beta, gamma, initial, 1, seed + 300, final_state);

            printf("Barabasi-Albert (m0=4, m=3):\n");
            printf("  <k> = %.2f, <k^2>/<k> = %.2f\n", k_mean, dist.k2_mean / dist.k_mean);
            printf("  R0 (mean-field) ≈ %.2f, R0 (corrected) ≈ %.2f\n", R0, R0_corrected);
            printf("  Final epidemic size: %.2f%%\n", frac * 100.0);
            printf("  Note: scale-free networks have β_c → 0 for γ≤3\n");

            free(final_state);
            free(dist.k_values);
            free(dist.P_k);
            graph_free(g);
        }
    }

    printf("\n# Theoretical note:\n");
    printf("#   SIR threshold on networks: (β/γ) > <k>/<k^2>\n");
    printf("#   For ER: <k^2> ≈ <k>(<k>+1) → threshold ≈ 1/<k>\n");
    printf("#   For scale-free with γ=3: <k^2> diverges → no threshold\n");
    printf("#   This explains why epidemics can spread on scale-free\n");
    printf("#   networks even at very low transmission rates.\n");

    return 0;
}
