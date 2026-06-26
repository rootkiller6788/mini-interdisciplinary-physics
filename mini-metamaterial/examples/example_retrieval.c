/*
 * example_retrieval.c �?S-Parameter Retrieval of Metamaterial Parameters
 *
 * Demonstrates the complete workflow of extracting effective permittivity
 * and permeability from scattering (S-parameter) measurements using both
 * the Nicolson-Ross-Weir (NRW) and Smith methods.
 *
 * Simulates a DNG metamaterial slab and recovers its parameters.
 *
 * Knowledge: L5 (Computational Method) �?Parameter Retrieval
 *             L6 (Canonical System) �?DNG Metamaterial
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/metamaterial_core.h"
#include "../include/effective_medium.h"
#include "../include/s_parameters.h"
#include "../include/dispersion.h"

/* Simulate S-parameters for a homogeneous slab */
static void simulate_s_parameters(double n_real, double n_imag,
                                   double Z_real, double Z_imag,
                                   double thickness, double frequency,
                                   s_params_2port_t *sp) {
    refractive_index_t n = {.n_real = n_real, .n_imag = n_imag};
    wave_impedance_t Z;
    Z.impedance = COMPLEX_MAKE(Z_real, Z_imag);

    double omega = 2.0 * M_PI * frequency;
    complex_scalar_t T11, T12, T21, T22;
    transfer_matrix_slab(n, Z, thickness, omega, &T11, &T12, &T21, &T22);
    transfer_to_s_params(T11, T12, T21, T22, Z_real, sp); /* using Z_real as Z0_VACUUM */
}

int main(void) {
    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("�? Metamaterial Parameter Retrieval from S-Parameters  ║\n");
    printf("�? Nicolson-Ross-Weir (1970) · Smith et al. (2005)    ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    /* Test case: DNG metamaterial slab at 10 GHz */
    double frequency = 10e9;   /* 10 GHz */
    double thickness = 1e-3;   /* 1 mm */
    double lambda = C_LIGHT / frequency;

    printf("--- Measurement Configuration ---\n");
    printf("  Frequency:    %.2f GHz\n", frequency / 1e9);
    printf("  Wavelength:   %.4f mm\n", lambda * 1e3);
    printf("  Sample thickness: %.2f mm (d/λ = %.4f)\n\n",
           thickness * 1e3, thickness / lambda);

    /* True material parameters (what we want to retrieve) */
    double n_true_real = -1.5;  /* DNG: negative refractive index */
    double n_true_imag = 0.05;  /* moderate loss */
    double Z_true_real = 0.6 * Z0_VACUUM;  /* reduced impedance */
    double Z_true_imag = 0.01 * Z0_VACUUM;

    printf("--- True Material Parameters (Ground Truth) ---\n");
    printf("  n = %.4f + i·%.4f\n", n_true_real, n_true_imag);
    printf("  Z = %.2f + i·%.2f Ω\n", Z_true_real, Z_true_imag);

    complex_scalar_t n_c = COMPLEX_MAKE(n_true_real, n_true_imag);
    complex_scalar_t Z_c = COMPLEX_MAKE(Z_true_real / Z0_VACUUM, Z_true_imag / Z0_VACUUM);
    complex_scalar_t eps_true = COMPLEX_DIV(n_c, Z_c);
    complex_scalar_t mu_true  = COMPLEX_MUL(n_c, Z_c);
    printf("  ε = %.4f + i·%.4f\n", eps_true.re, eps_true.im);
    printf("  μ = %.4f + i·%.4f\n", mu_true.re, mu_true.im);

    metamaterial_class_t cls = classify_metamaterial(eps_true, mu_true);
    printf("  Classification: %s\n\n", metamaterial_class_name(cls));

    /* Simulate forward measurement */
    printf("--- Simulated S-Parameters ---\n");
    s_params_2port_t sp_measured;
    simulate_s_parameters(n_true_real, n_true_imag,
                          Z_true_real, Z_true_imag,
                          thickness, frequency, &sp_measured);
    print_s_params(&sp_measured);

    /* NRW Retrieval */
    printf("\n--- NRW Retrieval ---\n");
    retrieved_params_t result_nrw;
    int ret = nrw_retrieval(&sp_measured, thickness, frequency, &result_nrw);
    if (ret == 0) {
        print_retrieved_params(&result_nrw);
        double err_n = fabs(result_nrw.n.n_real - n_true_real) / fabs(n_true_real);
        double err_z = COMPLEX_ABS(COMPLEX_SUB(
            result_nrw.Z.impedance,
            COMPLEX_MAKE(Z_true_real, Z_true_imag))) / Z_true_real;
        printf("  Retrieval error: n' %.2f%%, Z %.2f%%\n",
               err_n * 100.0, err_z * 100.0);
    } else {
        printf("  NRW retrieval FAILED (error code %d)\n", ret);
    }

    /* Smith Retrieval */
    printf("\n--- Smith Retrieval ---\n");
    retrieved_params_t result_smith;
    ret = smith_retrieval(&sp_measured, thickness, frequency, &result_smith);
    if (ret == 0) {
        print_retrieved_params(&result_smith);
        double err_n = fabs(result_smith.n.n_real - n_true_real) / fabs(n_true_real);
        printf("  Retrieval error: n' %.2f%%\n", err_n * 100.0);
    } else {
        printf("  Smith retrieval FAILED (error code %d)\n", ret);
    }

    /* Frequency sweep: show dispersion */
    printf("\n--- Frequency Sweep (NRW with phase unwrapping) ---\n");
    int n_freqs = 21;
    double *freqs = (double *)malloc(n_freqs * sizeof(double));
    s_params_2port_t *sp_arr = (s_params_2port_t *)malloc(n_freqs * sizeof(s_params_2port_t));
    retrieved_params_t *results = (retrieved_params_t *)malloc(n_freqs * sizeof(retrieved_params_t));

    printf("  Freq(GHz) | n'      | n\"      | FOM     | Valid\n");
    printf("  ──────────┼─────────┼─────────┼─────────┼──────\n");

    for (int i = 0; i < n_freqs; i++) {
        freqs[i] = 5e9 + i * 0.5e9; /* 5-15 GHz */
        simulate_s_parameters(n_true_real, n_true_imag,
                              Z_true_real, Z_true_imag,
                              thickness, freqs[i], &sp_arr[i]);
    }

    nrw_phase_unwrapped(freqs, sp_arr, n_freqs, thickness, results);

    for (int i = 0; i < n_freqs; i++) {
        double fom = metamaterial_fom(results[i].n);
        printf("  %8.2f | %7.4f | %7.4f | %7.2f | %s\n",
               freqs[i] / 1e9, results[i].n.n_real, results[i].n.n_imag,
               isfinite(fom) ? fom : 9999.0,
               results[i].physically_valid ? "YES" : "NO");
    }

    /* Absorptance analysis */
    printf("\n--- Absorptance Analysis ---\n");
    double A = absorptance_from_s_params(&sp_measured);
    double R = COMPLEX_ABS2(sp_measured.S11);
    double T = COMPLEX_ABS2(sp_measured.S21);
    printf("  R = %.6f (%.2f dB)\n", R, 10.0 * log10(R));
    printf("  T = %.6f (%.2f dB)\n", T, 10.0 * log10(T));
    printf("  A = %.6f (%.2f%% absorption)\n", A, A * 100.0);

    /* Impedance matching analysis */
    complex_scalar_t Z_in = input_impedance_general(
        COMPLEX_MAKE(Z_true_real, Z_true_imag),
        COMPLEX_MAKE(n_true_real, n_true_imag),
        thickness, 2.0 * M_PI * frequency,
        COMPLEX_MAKE(Z0_VACUUM, 0.0));
    complex_scalar_t Gamma_in = reflection_coefficient(
        Z_in, COMPLEX_MAKE(Z0_VACUUM, 0.0));
    printf("\n--- Impedance Matching ---\n");
    printf("  Z_in = %.2f + i·%.2f Ω\n", Z_in.re, Z_in.im);
    printf("  Γ_in = %.4f + i·%.4f (|Γ| = %.4f)\n",
           Gamma_in.re, Gamma_in.im, COMPLEX_ABS(Gamma_in));
    printf("  Return loss = %.2f dB\n",
           -20.0 * log10(fmax(COMPLEX_ABS(Gamma_in), 1e-15)));

    free(freqs);
    free(sp_arr);
    free(results);

    printf("\n�?S-parameter retrieval demo complete.\n");

    return 0;
}
