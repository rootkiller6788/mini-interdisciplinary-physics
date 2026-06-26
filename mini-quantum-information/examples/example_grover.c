/**
 * @file example_grover.c
 * @brief Grover's quantum search algorithm: quadratic speedup for unstructured search.
 *
 * Demonstrates L5 (Computational Methods): Grover's algorithm.
 * Demonstrates L6 (Canonical System): amplitude amplification.
 *
 * Reference: Grover (1996), STOC '96, 212-219.
 *            Nielsen & Chuang §6.1-6.2.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <complex.h>
#include "quantum_state.h"
#include "quantum_algorithm.h"

/* Oracle: marks a specific solution */
static int test_oracle(int x, void *ctx) {
    int solution = *(int *)ctx;
    return (x == solution) ? 1 : 0;
}

int main(void) {
    srand((unsigned)time(NULL));

    printf("=== Grover's Quantum Search Algorithm Demo ===\n\n");

    /* Search in an n=4 qubit database (N=16 items) */
    int n_qubits = 4;
    int N = 1 << n_qubits;

    printf("Database size N = 2^%d = %d items\n", n_qubits, N);
    printf("\n");

    /* Single solution */
    for (int solution = 0; solution < 4; solution++) {
        printf("Searching for item %d:\n", solution);

        int n_iter = grover_optimal_iterations(N, 1);
        printf("  Optimal Grover iterations: %d\n", n_iter);

        int n_success = 0;
        int n_trials = 500;

        for (int t = 0; t < n_trials; t++) {
            int result;
            grover_simulate(n_qubits, solution, &result);
            if (result == solution) n_success++;
        }

        double prob = (double)n_success / n_trials;
        printf("  Success probability: %.1f%% (%d/%d)\n",
               100.0 * prob, n_success, n_trials);
    }

    printf("\n");

    /* Compare with classical search */
    printf("Classical vs Quantum comparison:\n");
    printf("  Classical: O(N) = %d queries average (random guessing)\n", N);
    printf("  Grover:    O(sqrt(N)) = %.1f queries\n", sqrt(N));
    printf("  Speedup:   %.1fx\n\n", N / sqrt(N));

    /* Scan success probability vs number of iterations */
    printf("Success probability vs iteration count (N=16, M=1):\n");
    printf("  Iters   P(success)\n");
    printf("  -----   ----------\n");

    for (int iter = 0; iter <= 8; iter++) {
        int n_success = 0;
        int solution = 7; /* hidden item */
        int n_trials = 200;

        for (int t = 0; t < n_trials; t++) {
            /* Manual Grover simulation with specific iteration count */
            double complex sv[16];
            double inv_sqrtN = 1.0 / sqrt(16.0);
            for (int i = 0; i < 16; i++)
                sv[i] = inv_sqrtN + 0.0*I;

            for (int k = 0; k < iter; k++) {
                sv[solution] = -sv[solution];  /* oracle */
                grover_diffusion(sv, n_qubits); /* diffusion */
            }

            /* Measure */
            double r = (double)rand() / (double)RAND_MAX;
            double cum = 0.0;
            for (int i = 0; i < 16; i++) {
                cum += cmod2(sv[i]);
                if (r < cum) {
                    if (i == solution) n_success++;
                    break;
                }
            }
        }

        printf("  %3d     %.1f%%\n",
               iter, 100.0 * n_success / n_trials);
    }

    printf("\nNote: Peaks at iter = pi/4 * sqrt(N/M) ≈ 3 for N=16.\n\n");
    return 0;
}
