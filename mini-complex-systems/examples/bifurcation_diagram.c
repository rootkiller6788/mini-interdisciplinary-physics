/**
 * @file bifurcation_diagram.c
 * @brief Compute and print the logistic map bifurcation diagram
 *
 * Demonstrates: logistic map orbit, period detection, Lyapunov exponent
 * Knowledge: L6 canonical system — Logistic map period-doubling route to chaos
 *
 * Output: CSV with columns r, x, lyapunov for plotting
 *
 * Usage: ./bifurcation_diagram > bifurcation.csv
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "../include/nonlinear_dynamics.h"

int main(void)
{
    size_t n_r = 2000;
    size_t n_transient = 500;
    size_t n_steady = 200;

    printf("# Logistic map bifurcation diagram\n");
    printf("# r, x_steady, lyapunov_exponent\n");
    printf("# Feigenbaum point (chaos onset): r_inf ≈ 3.5699456\n");
    printf("# Feigenbaum delta: δ = 4.669201609...\n\n");

    for (size_t i = 0; i < n_r; i++) {
        double r = 2.5 + (4.0 - 2.5) * (double)i / (double)(n_r - 1);

        LogisticMap map = {r, 0.5, 0};

        /* Compute Lyapunov exponent */
        LyapunovData lydata;
        /* Run transient iterations first */
        for (size_t t = 0; t < n_transient; t++) logistic_map_iterate(&map);
        lyapunov_exponent_logistic(&map, n_steady, &lydata);

        /* Collect orbit */
        map.x = 0.5;
        map.n = 0;
        double orbit[200];
        logistic_map_orbit(&map, orbit, n_transient, n_steady);

        /* Print all steady-state points for this r */
        for (size_t j = 0; j < n_steady; j++) {
            if (j % 4 == 0) { /* subsample to reduce file size */
                printf("%.15f, %.10f, %.10f\n", r, orbit[j], lydata.lambda);
            }
        }

        if (lydata.trajectory) free(lydata.trajectory);
        if (lydata.derivatives) free(lydata.derivatives);
    }

    /* Print known Feigenbaum constants */
    fprintf(stderr, "# Feigenbaum delta δ ≈ 4.669201609102990\n");
    fprintf(stderr, "# Feigenbaum alpha α ≈ 2.502907875095892\n");
    fprintf(stderr, "# Period-1 stable: r ∈ [1, 3]\n");
    fprintf(stderr, "# Period-2: r ∈ [3, 3.44949]\n");
    fprintf(stderr, "# Period-4: r ∈ [3.44949, 3.54409]\n");
    fprintf(stderr, "# Chaos onset: r_∞ ≈ 3.5699456\n");
    fprintf(stderr, "# Periodic windows in chaos: e.g., period-3 at r≈3.83\n");

    return 0;
}
