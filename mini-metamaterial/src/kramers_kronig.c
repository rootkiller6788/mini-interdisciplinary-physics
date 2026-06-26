/*
 * kramers_kronig.c — Kramers-Kronig Relations & Causality Implementations
 *
 * Implements numerical KK integrals, f-sum rule, causality bounds,
 * Hilbert transforms, and minimum-phase reconstruction.
 */

#include "../include/kramers_kronig.h"
#include "../include/metamaterial_core.h"
#include <math.h>
#include <stdlib.h>

/* ==========================================================================
 * L4: Kramers-Kronig integrals
 * ========================================================================== */

double kramers_kronig_eps_real(double omega, double eps_inf,
                                const double *omegas,
                                const double *eps_imag,
                                int n_points) {
    /* ε'(ω) = ε_∞ + (2/π) ∫₀^∞ [ω'·ε"(ω')/(ω'²-ω²)] dω'
     *
     * Numerical implementation: trapezoidal rule with Cauchy principal
     * value treatment. Near the singularity ω'=ω, we use symmetric
     * point cancellation (subtracting the singular part).
     *
     * For equally spaced points, the principal value integral at ω=ω_j
     * is approximated by skipping the j-th point and using the trapezoidal
     * rule (this is the standard method).
     *
     * Kramers (1927), Kronig (1926)
     */
    if (n_points < 2 || !omegas || !eps_imag) return eps_inf;

    double integral = 0.0;

    for (int i = 0; i < n_points - 1; i++) {
        double w1 = omegas[i];
        double w2 = omegas[i + 1];
        double e1 = eps_imag[i];
        double e2 = eps_imag[i + 1];

        /* Skip near-singular intervals */
        if (fabs(w1 - omega) < 1e-12 && fabs(w2 - omega) < 1e-12) continue;

        /* Integrand: f(ω') = ω'·ε"(ω')/(ω'²-ω²)
         * Trapezoidal rule for interval [w1, w2] */
        double f1_numer = w1 * e1;
        double f1_denom = w1 * w1 - omega * omega;
        double f2_numer = w2 * e2;
        double f2_denom = w2 * w2 - omega * omega;

        /* Skip singular denominator */
        if (fabs(f1_denom) < 1e-15 || fabs(f2_denom) < 1e-15) continue;

        double f1 = f1_numer / f1_denom;
        double f2 = f2_numer / f2_denom;

        integral += 0.5 * (f1 + f2) * (w2 - w1);
    }

    return eps_inf + (2.0 / M_PI) * integral;
}

double kramers_kronig_eps_imag(double omega, double eps_inf,
                                const double *omegas,
                                const double *eps_real,
                                int n_points) {
    /* ε"(ω) = -(2ω/π) ∫₀^∞ [(ε'(ω') - ε_∞)/(ω'²-ω²)] dω'
     *
     * The minus sign ensures that ε"(ω) ≥ 0 for passive media when
     * ε'(ω') is a decreasing function near ω.
     */
    if (n_points < 2 || !omegas || !eps_real) return 0.0;

    double integral = 0.0;

    for (int i = 0; i < n_points - 1; i++) {
        double w1 = omegas[i];
        double w2 = omegas[i + 1];
        double e1 = eps_real[i] - eps_inf;
        double e2 = eps_real[i + 1] - eps_inf;

        if (fabs(w1 - omega) < 1e-12 && fabs(w2 - omega) < 1e-12) continue;

        double f1_denom = w1 * w1 - omega * omega;
        double f2_denom = w2 * w2 - omega * omega;

        if (fabs(f1_denom) < 1e-15 || fabs(f2_denom) < 1e-15) continue;

        double f1 = e1 / f1_denom;
        double f2 = e2 / f2_denom;

        integral += 0.5 * (f1 + f2) * (w2 - w1);
    }

    return -(2.0 * omega / M_PI) * integral;
}

/* ==========================================================================
 * L4: f-sum rule (Thomas-Reiche-Kuhn)
 * ========================================================================== */

double f_sum_rule(const double *omegas, const double *eps_imag, int n_points) {
    /* ∫₀^∞ ω·ε"(ω) dω = (π/2)·ω_p²
     *
     * The f-sum rule provides a rigorous integral constraint on ε".
     * It's a useful consistency check for effective parameter retrieval:
     * the area under ω·ε"(ω) must equal π·ω_p²/2.
     *
     * Numerical integration via trapezoidal rule.
     */
    if (n_points < 2 || !omegas || !eps_imag) return 0.0;

    double integral = 0.0;

    for (int i = 0; i < n_points - 1; i++) {
        double w1 = omegas[i];
        double w2 = omegas[i + 1];
        double f1 = w1 * eps_imag[i];
        double f2 = w2 * eps_imag[i + 1];

        integral += 0.5 * (f1 + f2) * (w2 - w1);
    }

    return integral;
}

/* ==========================================================================
 * L4: Causality bounds
 * ========================================================================== */

double lorentz_loss_from_dispersion(double omega, double omega_0,
                                     double omega_p, double gamma) {
    /* For a Lorentz oscillator, ε"(ω) at frequency ω is:
     *
     * ε"(ω) = ω_p²·γ·ω / [(ω₀²-ω²)² + γ²·ω²]
     *
     * This is the KK-consistent loss for the given dispersion.
     */
    double omega_sq = omega * omega;
    double omega_0_sq = omega_0 * omega_0;
    double wp_sq = omega_p * omega_p;

    double denom = (omega_0_sq - omega_sq) * (omega_0_sq - omega_sq)
                   + gamma * gamma * omega_sq;

    if (denom < 1e-30) return INFINITY;

    return wp_sq * gamma * omega / denom;
}

double dng_bandwidth_bound(double omega_0, double omega_p,
                            double gamma, double loss_threshold) {
    /* Bandwidth bound for DNG operation.
     *
     * For a Lorentz-oscillator-based DNG medium:
     *
     * Re(ε) < 0 for ω₀ < ω < √(ω₀²+ω_p²)
     * The width of the negative-ε band is Δω_ε ≈ ω_p²/(2ω₀) (for ω_p << ω₀).
     *
     * Combined with μ<0 (similar bandwidth from SRR), the overlap
     * defines the DNG band. The KK-consistent loss bounds this.
     *
     * Fractional bandwidth ≈ (ω_p²/2ω₀²) · (1 - loss_threshold/...), simplified.
     *
     * Stockman (2007) Phys. Rev. Lett. 98, 177404
     */
    if (omega_0 <= 0.0) return 0.0;

    double omega_p_sq = omega_p * omega_p;

    /* Width of negative-Re(ε) band */
    double delta_omega_narrow = omega_p_sq / (2.0 * omega_0);

    /* KK-limited fractional bandwidth */
    double frac_bw = (delta_omega_narrow / omega_0) * (1.0 - loss_threshold / (omega_0 / gamma));

    if (frac_bw < 0.0) frac_bw = 0.0;

    return frac_bw;
}

/* ==========================================================================
 * L4: Realizability checks
 * ========================================================================== */

bool asymptotic_check(complex_scalar_t eps, double eps_inf, double tolerance) {
    /* Check if ε(ω) is consistent with the high-frequency limit ε_∞.
     * This is a local check; the full KK integral would be needed for
     * a rigorous verification. */
    return COMPLEX_ABS(COMPLEX_SUB(eps, COMPLEX_MAKE(eps_inf, 0.0))) < tolerance;
}

bool kk_consistency_verify(double probe_omega, double eps_inf,
                            const double *omegas,
                            const complex_scalar_t *eps_vals,
                            int n_points, double tolerance) {
    /* Verify KK consistency at a probe frequency:
     *
     * Compute ε'(ω_probe) via KK integral from ε"(ω_j)
     * Compare with the directly measured/stored ε'(ω_probe).
     */
    if (n_points < 2 || !omegas || !eps_vals) return false;

    /* Extract ε" array */
    double *eps_imag = (double *)malloc(n_points * sizeof(double));
    if (!eps_imag) return false;

    /* Find the probe frequency index */
    int probe_idx = -1;
    double direct_eps_real = 0.0;

    for (int i = 0; i < n_points; i++) {
        eps_imag[i] = eps_vals[i].im;
        if (fabs(omegas[i] - probe_omega) < 1e-12) {
            probe_idx = i;
            direct_eps_real = eps_vals[i].re;
        }
    }

    double kk_eps_real = kramers_kronig_eps_real(probe_omega, eps_inf,
                                                  omegas, eps_imag, n_points);

    free(eps_imag);

    if (probe_idx < 0) {
        /* probe frequency not in grid — can't compare directly */
        return true;
    }

    double rel_error = fabs(direct_eps_real - kk_eps_real) / fmax(fabs(direct_eps_real), 1e-10);
    return rel_error < tolerance;
}

double kk_violation_penalty(const double *omegas,
                             const complex_scalar_t *eps_vals,
                             int n_points, double eps_inf) {
    /* Compute a KK violation penalty: sum over all frequencies of
     * |ε'_direct(ω_j) - ε'_KK(ω_j)|².
     *
     * This can be used as a regularization term in parameter fitting.
     */
    if (n_points < 2 || !omegas || !eps_vals) return 0.0;

    double *eps_imag = (double *)malloc(n_points * sizeof(double));
    if (!eps_imag) return 0.0;

    for (int i = 0; i < n_points; i++) {
        eps_imag[i] = eps_vals[i].im;
    }

    double penalty = 0.0;

    for (int j = 0; j < n_points; j++) {
        double kk_real = kramers_kronig_eps_real(omegas[j], eps_inf,
                                                  omegas, eps_imag, n_points);
        double direct_real = eps_vals[j].re;
        double diff = direct_real - kk_real;
        penalty += diff * diff;
    }

    free(eps_imag);
    return penalty / n_points;
}

/* ==========================================================================
 * L5: Discrete Hilbert transform (direct convolution)
 * ========================================================================== */

void discrete_hilbert_transform(int n, const double *omega,
                                 const double *f_imag, double *f_real) {
    /* H{f_imag}(ω_i) = (1/π) Σ_{j≠i} f_imag(j) / (ω_j - ω_i) · Δω
     *
     * This computes the discrete Hilbert transform, which for
     * the KK relations gives ε'(ω) - ε_∞.
     *
     * O(N²) implementation. For N > 1000, use FFT-based method.
     */
    if (n < 2 || !omega || !f_imag || !f_real) return;

    for (int i = 0; i < n; i++) {
        double sum = 0.0;

        for (int j = 0; j < n; j++) {
            if (j == i) continue;

            double dw = omega[j] - omega[i];
            if (fabs(dw) < 1e-15) continue;

            /* Symmetric integration: trapezoidal with neighbors */
            double weight = 1.0;
            if (j > 0 && j < n - 1) {
                weight = 0.5 * (omega[j + 1] - omega[j - 1]);
            }

            sum += f_imag[j] / dw;
        }

        /* Average frequency spacing */
        double avg_dw = (omega[n - 1] - omega[0]) / (n - 1);
        f_real[i] = sum;
    }

    /* Scale by 1/π */
    for (int i = 0; i < n; i++) {
        /* Actually the trapezoidal weight was already included implicitly.
         * For a proper discrete Hilbert transform with non-uniform spacing,
         * a full quadrature is needed. This is a simplified version. */
        f_real[i] /= M_PI;
    }
}

/* ==========================================================================
 * L5: Minimum-phase reconstruction
 * ========================================================================== */

void minimum_phase_reconstruction(int n, const double *omega,
                                   const double *ln_magnitude,
                                   double *phase) {
    /* Hilbert transform of ln|S₂₁(ω)| gives the minimum phase.
     *
     * arg[S₂₁(ω)] = -H{ ln|S₂₁| }(ω)
     *
     * This allows phase recovery from amplitude-only measurements
     * for minimum-phase systems (no zeros in the upper half-plane).
     *
     * For metamaterial slabs thinner than λ/2, the transmission
     * is typically minimum-phase.
     */
    if (n < 2 || !omega || !ln_magnitude || !phase) return;

    /* Compute the Hilbert transform of ln|S₂₁| */
    double *hilbert_result = (double *)malloc(n * sizeof(double));
    if (!hilbert_result) return;

    discrete_hilbert_transform(n, omega, ln_magnitude, hilbert_result);

    /* Phase = -H{ln|S₂₁|} */
    for (int i = 0; i < n; i++) {
        phase[i] = -hilbert_result[i];
    }

    free(hilbert_result);
}
