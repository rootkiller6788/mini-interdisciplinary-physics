/**
 * example_mri_sim.c — MRI Signal Simulation Example
 *
 * Demonstrates: Larmor frequency, T1/T2 contrast, spin echo and gradient
 * echo signal equations, Ernst angle optimization, Bloch equation RK4
 * simulation of a 90° RF pulse.
 */

#include <stdio.h>
#include <math.h>
#include "mri_physics.h"

int main(void) {
    printf("=== MRI Physics Simulation Example ===\n\n");

    /* ============================================================
     * Part 1: Larmor Frequencies at Common Field Strengths
     * ============================================================ */
    printf("--- Larmor Frequencies (¹H) ---\n");
    double B0_vals[] = {0.5, 1.5, 3.0, 7.0, 9.4};
    const char *B0_labels[] = {"0.5 T", "1.5 T", "3.0 T",
                                "7.0 T", "9.4 T"};
    int i;
    for (i = 0; i < 5; i++) {
        double f0 = larmor_h1_MHz(B0_vals[i]);
        printf("  B0 = %-6s  f0 = %7.2f MHz\n", B0_labels[i], f0);
    }

    /* ============================================================
     * Part 2: T1 and T2 Values for Brain Tissues (3T)
     * ============================================================ */
    printf("\n--- Tissue Relaxation Times at 3T ---\n");
    /* Approximate values at 3T */
    struct { const char *name; double T1, T2, M0; } tissues[] = {
        {"CSF",        4500.0,  2000.0, 1.00},
        {"Gray Matter",1800.0,   80.0,  0.85},
        {"White Matter",1100.0,  70.0,  0.80},
        {"Fat",         350.0,   60.0,  0.70},
        {"Muscle",     1400.0,   45.0,  0.75}
    };

    printf("  %-13s  %7s  %7s  %7s\n", "Tissue", "T1(ms)", "T2(ms)", "M0");
    for (i = 0; i < 5; i++) {
        printf("  %-13s  %7.0f  %7.0f  %7.2f\n",
               tissues[i].name, tissues[i].T1, tissues[i].T2, tissues[i].M0);
    }

    /* ============================================================
     * Part 3: Spin Echo Contrast (T1-weighted, PD, T2-weighted)
     * ============================================================ */
    printf("\n--- Spin Echo Signal (WM vs GM vs CSF) ---\n");

    /* T1-weighted: short TR, short TE */
    double TR_T1w = 500.0, TE_T1w = 15.0;
    printf("  T1-weighted (TR=%.0fms, TE=%.0fms):\n", TR_T1w, TE_T1w);
    for (i = 0; i < 5; i++) {
        double S = spin_echo_signal(tissues[i].M0,
                                     TR_T1w, TE_T1w,
                                     tissues[i].T1, tissues[i].T2, 90.0);
        printf("    %-13s: S = %.4f\n", tissues[i].name, S);
    }

    /* T2-weighted: long TR, long TE */
    double TR_T2w = 4000.0, TE_T2w = 100.0;
    printf("  T2-weighted (TR=%.0fms, TE=%.0fms):\n", TR_T2w, TE_T2w);
    for (i = 0; i < 5; i++) {
        double S = spin_echo_signal(tissues[i].M0,
                                     TR_T2w, TE_T2w,
                                     tissues[i].T1, tissues[i].T2, 90.0);
        printf("    %-13s: S = %.4f\n", tissues[i].name, S);
    }

    /* PD-weighted: long TR, short TE */
    double TR_PD = 4000.0, TE_PD = 15.0;
    printf("  PD-weighted (TR=%.0fms, TE=%.0fms):\n", TR_PD, TE_PD);
    for (i = 0; i < 5; i++) {
        double S = spin_echo_signal(tissues[i].M0,
                                     TR_PD, TE_PD,
                                     tissues[i].T1, tissues[i].T2, 90.0);
        printf("    %-13s: S = %.4f\n", tissues[i].name, S);
    }

    /* ============================================================
     * Part 4: Ernst Angle Optimization (Gradient Echo)
     * ============================================================ */
    printf("\n--- Ernst Angle vs TR (GM, T1=1800 ms) ---\n");
    double TR_vals[] = {10.0, 50.0, 100.0, 300.0, 500.0};
    double T1_GM = 1800.0, T2s_GM = 50.0;
    printf("  %6s  %8s  %10s\n", "TR(ms)", "α_E(°)", "Signal");
    for (i = 0; i < 5; i++) {
        double alpha_E = ernst_angle_deg(TR_vals[i], T1_GM);
        double S_GE = gradient_echo_signal(0.85, TR_vals[i], 5.0,
                                           T1_GM, T2s_GM, alpha_E);
        printf("  %6.0f  %8.1f  %10.4f\n", TR_vals[i], alpha_E, S_GE);
    }

    /* ============================================================
     * Part 5: Bloch Simulation — 90° RF Pulse
     * ============================================================ */
    printf("\n--- Bloch Simulation: 90° Hard Pulse (on-resonance) ---\n");
    double y[3] = {0.0, 0.0, 1.0};  /* M = (0,0,1) at equilibrium */
    double T1_s = 1.0, T2_s = 0.1, M0 = 1.0;

    /* Compute B1 amplitude needed for 90° flip in 1 ms:
     * θ = γ B₁ τ = 90° = π/2
     * B₁ = π/(2 γ τ) = π/(2 × 2π × γ̄ × τ)
     *    = 1/(4 × γ̄ × τ)
     * For γ̄=42.58 MHz/T, τ=1 ms: B₁ ≈ 5.87 μT */
    double tau_90_us = 1000.0;
    double B1_90_uT = 1.0 / (4.0 * GAMMA_BAR_H1_MHZ_PER_T
                               * tau_90_us * 1e-6);
    printf("  B1 amplitude for 90°: %.2f μT\n", B1_90_uT);

    /* Simulate 100 steps over 1 ms */
    double t = 0.0, dt = 1e-5;
    printf("  Time(us)    Mx        My        Mz        |M|\n");
    int step;
    for (step = 0; step <= 10; step++) {
        printf("  %7.0f   %+8.4f  %+8.4f  %+8.4f  %.4f\n",
               t * 1e6, y[0], y[1], y[2],
               sqrt(y[0]*y[0] + y[1]*y[1] + y[2]*y[2]));
        if (step < 10) {
            int sub;
            for (sub = 0; sub < 10; sub++) {
                bloch_rk4_step(t, y, dt,
                               B1_90_uT, 0.0, T1_s, T2_s, M0,
                               GAMMA_BAR_H1_MHZ_PER_T);
                t += dt;
            }
        }
    }

    /* Check final flip: Mz should be near 0, Mx near 1 */
    printf("  Final state: Mx=%.4f My=%.4f Mz=%.4f\n", y[0], y[1], y[2]);
    printf("  Flip angle: %.1f° (target: 90°)\n",
           acos(y[2]) * 180.0 / M_PI);

    /* ============================================================
     * Part 6: Scan Time and SNR
     * ============================================================ */
    printf("\n--- Scan Parameters and SNR ---\n");
    struct { double TR; int Ny; double SNR; double Tacq_s; } scans[] = {
        {500.0,  192, 12.5, 0},
        {500.0,  256, 14.4, 0},
        {2000.0, 256, 9.1,  0},
        {4000.0, 512, 8.2,  0}
    };
    for (i = 0; i < 4; i++) {
        scans[i].Tacq_s = mri_acquisition_time_2d(scans[i].TR,
                                                   scans[i].Ny, 1) / 1000.0;
        printf("  TR=%.0fms Ny=%d: Tacq=%.1fs\n",
               scans[i].TR, scans[i].Ny, scans[i].Tacq_s);
    }

    printf("\n=== MRI Simulation Example Complete ===\n");
    return 0;
}
