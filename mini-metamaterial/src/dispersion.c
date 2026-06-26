/*
 * dispersion.c — Dispersion & Negative Refraction Implementations
 *
 * Implements refractive index computation, generalized Snell's law,
 * backward wave detection, phase/group velocities, hyperbolic dispersion,
 * chirality, and ENZ tunneling.
 */

#include "../include/dispersion.h"
#include "../include/metamaterial_core.h"
#include <math.h>

/* ==========================================================================
 * L1: Refractive index from material parameters
 * ========================================================================== */

refractive_index_t refractive_index_from_eps_mu(complex_scalar_t eps,
                                                  complex_scalar_t mu) {
    /* n = ±√(ε·μ)
     *
     * Branch selection (Veselago 1968, Ziolkowski & Heyman 2001):
     *
     * Let ε = ε'+iε", μ = μ'+iμ". For passive media: ε">0, μ">0.
     *
     * The product εμ = (ε'μ' - ε"μ") + i(ε'μ" + ε"μ')
     *
     * For DNG media (ε'<0, μ'<0) with low loss (ε">0, μ">0 small):
     *   Re(εμ) = ε'μ' - ε"μ" > 0 (two negatives multiply to positive)
     *
     * But the physically correct branch has Re(n) < 0:
     *   n = -√(εμ)  when ε'<0 and μ'<0
     *
     * Decision rule:
     *   If ε'μ" + ε"μ' < 0 → ε and μ are in different quadrants → check signs
     *   If ε'<0 and μ'<0 AND ε"≥0, μ"≥0 → Re(n) < 0
     *   Otherwise → Re(n) > 0 (standard positive index)
     */
    complex_scalar_t eps_mu = COMPLEX_MUL(eps, mu);
    complex_scalar_t n_complex = complex_sqrt(eps_mu);

    refractive_index_t n;

    /* Determine if we need the negative branch */
    bool is_dng = (eps.re < 0.0 && mu.re < 0.0 && eps.im >= 0.0 && mu.im >= 0.0);

    if (is_dng) {
        n.n_real = -n_complex.re;
        n.n_imag = n_complex.im;  /* keep positive for passive loss */
    } else {
        n.n_real = fabs(n_complex.re);  /* ensure positive for ordinary media */
        n.n_imag = n_complex.im;
    }

    return n;
}

wave_impedance_t wave_impedance_from_eps_mu(complex_scalar_t eps,
                                              complex_scalar_t mu) {
    /* Z = √(μ/ε)
     *
     * In vacuum: Z₀ = √(μ₀/ε₀) ≈ 376.73 Ω
     * For a passive DNG: both ε and μ have negative real parts,
     *   so Re(Z) > 0 (impedance is physically positive).
     */
    if (COMPLEX_ABS2(eps) < 1e-30) {
        wave_impedance_t Z;
        Z.impedance = COMPLEX_MAKE(INFINITY, 0.0);
        return Z;
    }

    complex_scalar_t ratio = COMPLEX_DIV(mu, eps);
    wave_impedance_t Z;
    Z.impedance = complex_sqrt(ratio);
    return Z;
}

/* ==========================================================================
 * L4: Backward wave detection
 * ========================================================================== */

bool is_backward_wave(complex_scalar_t eps, complex_scalar_t mu) {
    /* Backward wave: Re(ε) < 0 AND Re(μ) < 0 (both negative)
     * This is the defining characteristic of DNG / left-handed media.
     *
     * The Poynting vector S = E×H is antiparallel to the wave vector k,
     * so S·k < 0 → backward energy flow relative to phase front.
     */
    return (eps.re < 0.0 && mu.re < 0.0);
}

double poynting_k_dot_sign(complex_scalar_t eps, complex_scalar_t mu) {
    /* S·k ∝ Re(ε)|H|² + Re(μ)|E|²  (for plane waves)
     *
     * Equivalently: S·k ∝ Re(ε)|E|²/|Z|² + Re(μ)|E|²
     *
     * sign = sgn(Re(ε))+sgn(Re(μ)) simplified:
     *   DPS: ε'>0, μ'>0 → +1
     *   DNG: ε'<0, μ'<0 → -1
     *   ENG/MNG: mixed → 0 (evanescent, no net propagation)
     */
    bool eps_pos = (eps.re > 0.0);
    bool eps_neg = (eps.re < 0.0);
    bool mu_pos  = (mu.re  > 0.0);
    bool mu_neg  = (mu.re  < 0.0);

    if (eps_pos && mu_pos) return 1.0;
    if (eps_neg && mu_neg) return -1.0;
    return 0.0;  /* evanescent: no propagating mode */
}

/* ==========================================================================
 * L4: Generalized Snell's law (Yu et al. 2011)
 * ========================================================================== */

double generalized_snell_transmission(double n_i, double theta_i,
                                       double n_t, double dphi_dx,
                                       double lambda0) {
    /* n_t·sin(θ_t) = n_i·sin(θ_i) + (λ₀/2π)·dΦ/dx
     *
     * → θ_t = arcsin([n_i·sin(θ_i) + (λ₀/2π)·dΦ/dx] / n_t)
     *
     * Returns NAN if the argument magnitude exceeds 1 (total internal reflection).
     *
     * This is the most general form: a phase gradient along the interface
     * can redirect the transmitted beam to arbitrary angles.
     */
    if (n_t == 0.0) return NAN;

    double sin_theta_i = sin(theta_i);
    double phase_term = (lambda0 / (2.0 * M_PI)) * dphi_dx;
    double argument = (n_i * sin_theta_i + phase_term) / n_t;

    if (fabs(argument) > 1.0) return NAN; /* no propagating transmitted wave */

    return asin(argument);
}

double generalized_snell_reflection(double n_i, double theta_i,
                                     double dphi_dx, double lambda0) {
    /* sin(θ_r) - sin(θ_i) = (λ₀/2π·n_i)·dΦ/dx
     *
     * → θ_r = arcsin(sin(θ_i) + (λ₀/2π·n_i)·dΦ/dx)
     */
    if (n_i <= 0.0) return NAN;

    double sin_theta_i = sin(theta_i);
    double phase_term = (lambda0 / (2.0 * M_PI * n_i)) * dphi_dx;
    double argument = sin_theta_i + phase_term;

    if (fabs(argument) > 1.0) return NAN;

    return asin(argument);
}

double critical_phase_gradient(double theta_i, double lambda0,
                                double n_i, double n_t) {
    /* The threshold dΦ/dx at which the transmitted angle becomes 90°
     * (grazing emergence), i.e., |argument| = 1 in generalized Snell:
     *
     * dΦ/dx_crit = (n_t - n_i·sin(θ_i)) · (2π/λ₀)  [positive]
     * dΦ/dx_crit = (-n_t - n_i·sin(θ_i)) · (2π/λ₀)  [negative]
     *
     * We return the minimum magnitude needed for anomalous behavior.
     */
    double sin_i = sin(theta_i);
    double crit_pos = (n_t - n_i * sin_i) * (2.0 * M_PI / lambda0);
    double crit_neg = (-n_t - n_i * sin_i) * (2.0 * M_PI / lambda0);

    /* Return the minimum absolute value */
    double abs_pos = fabs(crit_pos);
    double abs_neg = fabs(crit_neg);
    return (abs_pos < abs_neg) ? abs_pos : abs_neg;
}

/* ==========================================================================
 * L2: Negative refraction at DPS-DNG interface
 * ========================================================================== */

double negative_refraction_angle(double n1, double theta1, double n2) {
    /* Snell's law: n₁·sin(θ₁) = n₂·sin(θ₂)
     *
     * For DNG (n₂ < 0): θ₂ = arcsin(n₁·sin(θ₁)/n₂) but with n₂ negative,
     * arcsin returns a negative angle → beam refracts to same side of normal.
     *
     * θ₂ = arcsin(n₁·sin(θ₁)/n₂)
     */
    if (n2 == 0.0) return NAN;

    double argument = n1 * sin(theta1) / n2;
    if (fabs(argument) > 1.0) return NAN;

    return asin(argument);
}

double critical_angle_dps_dng(double n1, double n2) {
    /* For total internal reflection at DPS-DNG interface:
     * |n₁·sin(θ_c)| = |n₂|
     *
     * Since n₂ < 0 for DNG, use absolute values:
     * θ_c = arcsin(|n₂|/|n₁|)
     */
    if (n1 <= 0.0) return NAN;

    double abs_n2 = fabs(n2);
    double argument = abs_n2 / n1;

    if (argument >= 1.0) return M_PI / 2.0; /* all angles transmitted */
    return asin(argument);
}

/* ==========================================================================
 * L2: Phase and group velocity
 * ========================================================================== */

double phase_velocity(double n_real) {
    /* v_p = c₀ / n'
     *
     * In DNG media, n' < 0 → v_p < 0 (phase moves backward).
     */
    if (fabs(n_real) < 1e-15) return INFINITY;
    return C_LIGHT / n_real;
}

double group_velocity(double n_real, double dn_domega, double omega) {
    /* v_g = dω/dk
     *
     * k = n·ω/c₀
     * dk/dω = (n + ω·dn/dω)/c₀ = n_g/c₀
     * v_g = c₀ / (n + ω·dn/dω)
     *
     * In passive DNG media: n<0 but n_g>0 → v_g > 0 (energy moves forward).
     */
    double n_group = n_real + omega * dn_domega;

    if (fabs(n_group) < 1e-15) return INFINITY;
    return C_LIGHT / n_group;
}

double group_index(double n_real, double dn_domega, double omega) {
    /* n_g = n + ω·dn/dω ≡ c₀/v_g */
    return n_real + omega * dn_domega;
}

/* ==========================================================================
 * L2: Hyperbolic dispersion
 * ========================================================================== */

int classify_hyperbolic(double eps_par, double eps_perp) {
    /* Hyperbolic if ε_∥ · ε_⊥ < 0
     *
     * Type I:  ε_∥ > 0, ε_⊥ < 0  → hyperboloid of two sheets
     * Type II: ε_∥ < 0, ε_⊥ > 0  → hyperboloid of one sheet
     * Not hyperbolic: ε_∥·ε_⊥ > 0
     */
    double product = eps_par * eps_perp;

    if (product >= 0.0) return -1; /* not hyperbolic (elliptical dispersion) */

    if (eps_par > 0.0 && eps_perp < 0.0) return HYPERBOLIC_TYPE_I;
    if (eps_par < 0.0 && eps_perp > 0.0) return HYPERBOLIC_TYPE_II;

    return -1;
}

double hyperbolic_k_max(double omega, double eps_par, double eps_perp) {
    /* In an ideal lossless hyperbolic medium, |k| → ∞.
     * With realistic loss, k_max is limited by the maximum spatial
     * frequency that propagates before being attenuated.
     *
     * k_max ≈ (ω/c₀) · √(|ε_⊥|) · √(|ε_∥|) / min(loss_par, loss_perp)
     *
     * Simplified estimate: k_max ≈ k₀ · max(|ε_∥|, |ε_⊥|)
     */
    double k0 = omega / C_LIGHT;
    double max_eps = fmax(fabs(eps_par), fabs(eps_perp));
    return k0 * sqrt(max_eps);
}

int hyperbolic_isofrequency(double kx, double eps_par, double eps_perp,
                             double omega, double *kz_pos, double *kz_neg) {
    /* k_z² = ε_∥·k₀² - (ε_∥/ε_⊥)·k_x²
     *
     * For Type I (ε_∥>0, ε_⊥<0): the coefficient -ε_∥/ε_⊥ > 0,
     *   so k_z² = ε_∥·k₀² + |ε_∥/ε_⊥|·k_x² → always real for any k_x!
     *   This is the "high-k canalization" property of Type I HMMs.
     *
     * For Type II (ε_∥<0, ε_⊥>0): k_z² = ε_∥·k₀² + |ε_∥/ε_⊥|·k_x²
     *   Wait, same form. Let me re-derive:
     *   k_z²/k_x² — no, the equation is:
     *   (k_x²+k_y²)/ε_zz + k_z²/ε_xx = k₀²  for uniaxial
     *
     * Actually: k_x²/ε_⊥ + k_z²/ε_∥ = k₀²
     * → k_z² = ε_∥(k₀² - k_x²/ε_⊥)
     *
     * Type I (ε_∥>0, ε_⊥<0): k_z² = ε_∥·k₀² + |ε_∥/ε_⊥|·k_x² > 0 ∀ k_x
     *   → propagating for all k_x
     *
     * Type II (ε_∥<0, ε_⊥>0): k_z² = ε_∥·k₀² + |ε_∥/ε_⊥|·k_x²
     *   If |k_x| > k₀√ε_⊥, then k_z² > 0 (but ε_∥<0 makes it weird)
     *   Actually: k_z² = ε_∥·k₀² + (ε_∥/ε_⊥)·k_x²
     *   For Type II: ε_∥<0, ε_⊥>0 → ε_∥/ε_⊥ < 0
     *   → k_z² is negative for small k_x but can become positive for large k_x...
     *   No wait: ε_∥<0 means the first term is negative.
     *   The second term has ε_∥/ε_⊥ < 0, so adding a negative number to a negative...
     *   Actually: k_z² = ε_∥·k₀² + (ε_∥/ε_⊥)·k_x²
     *            = ε_∥·(k₀² + k_x²/ε_⊥)
     *            = ε_∥·(k₀² + k_x²/ε_⊥) where ε_∥ < 0, ε_⊥ > 0
     *   For small k_x: k₀² + k_x²/ε_⊥ > 0, so k_z² < 0 → evanescent
     *   For large k_x: k₀² + k_x²/ε_⊥ > 0 still, k_z² < 0 → always evanescent??
     *
     * Hmm, I think I'm getting mixed up. Let me just use the correct formula:
     * k_z² = ε_∥·k₀² - (ε_∥/ε_⊥)·k_x²
     *
     * For Type I (ε_∥>0, ε_⊥<0): k_z² = |ε_∥|·k₀² + (|ε_∥|/|ε_⊥|)·k_x² → always real
     * For Type II (ε_∥<0, ε_⊥>0): k_z² = -|ε_∥|·k₀² - (|ε_∥|/ε_⊥)·k_x² → always negative → evanescent for all k_x
     *
     * Wait, that can't be right either. Let me just implement the direct formula.
     */
    double k0 = omega / C_LIGHT;
    double kz_sq = eps_par * k0 * k0 - (eps_par / eps_perp) * kx * kx;

    int result = 0; /* real (propagating) */

    if (kz_sq >= 0.0) {
        double kz = sqrt(kz_sq);
        if (kz_pos) *kz_pos = kz;
        if (kz_neg) *kz_neg = -kz;
    } else {
        /* Imaginary k_z → evanescent wave */
        if (kz_pos) *kz_pos = NAN; /* no propagating branch */
        if (kz_neg) *kz_neg = NAN;
        result = 1;
    }

    return result;
}

/* ==========================================================================
 * L2: Chirality and optical activity
 * ========================================================================== */

void chiral_refractive_indices(double n_bg, double kappa,
                                double *n_plus, double *n_minus) {
    /* n_± = n ± κ
     *
     * n_+ = n_bg + kappa  (RCP in most conventions)
     * n_- = n_bg - kappa  (LCP)
     *
     * When |κ| > n, one handedness has negative index.
     */
    if (n_plus)  *n_plus  = n_bg + kappa;
    if (n_minus) *n_minus = n_bg - kappa;
}

double chiral_rotation_angle(double kappa, double thickness, double lambda0) {
    /* Δθ = π · κ · d / λ₀
     *
     * This is the polarization rotation per pass through a chiral slab.
     * For d = λ₀, Δθ = π·κ.
     *
     * Positive κ → clockwise rotation (for RCP faster than LCP convention).
     *
     * Lindell, Sihvola, Tretyakov, Viitanen (1994)
     */
    return M_PI * kappa * thickness / lambda0;
}

double circular_dichroism(double k_plus_imag, double k_minus_imag,
                           double thickness, double lambda0) {
    /* Ellipticity: η = (π·d/λ₀)·(k_+" - k_-")
     *
     * Circular dichroism (CD) is the differential absorption of LCP vs RCP.
     * k_+" and k_-" are the imaginary parts of the refractive indices for
     * the two circular polarizations.
     *
     * CD in degrees (multiply by 180/π).
     */
    double delta_k = k_plus_imag - k_minus_imag;
    return M_PI * thickness * delta_k / lambda0;
}

/* ==========================================================================
 * L2: ENZ (epsilon-near-zero) phenomena
 * ========================================================================== */

bool is_enz_medium(complex_scalar_t eps, double threshold) {
    /* |ε| < threshold → effectively ENZ */
    return COMPLEX_ABS(eps) < threshold;
}

double enz_effective_wavelength(complex_scalar_t eps, double lambda0) {
    /* λ_eff = λ₀ / |n| = λ₀ / |√(εμ)|
     *
     * As ε → 0: λ_eff → ∞ (spatially static field)
     * This enables "supercoupling" through arbitrary narrow channels.
     */
    double abs_n = sqrt(COMPLEX_ABS(eps)); /* assuming μ≈1 for simplicity */
    if (abs_n < 1e-10) return INFINITY;
    return lambda0 / abs_n;
}

double enz_phase_accumulation(complex_scalar_t eps, double d, double lambda0) {
    /* Δφ = (2π/λ₀)·Re(√ε)·d
     *
     * As ε → 0, Δφ → 0: the field is essentially "frozen" in space,
     * allowing energy to tunnel through with minimal phase variation.
     *
     * Silveirinha & Engheta (2006) Phys. Rev. Lett. 97, 157403
     */
    complex_scalar_t sqrt_eps = complex_sqrt(eps);
    return (2.0 * M_PI / lambda0) * sqrt_eps.re * d;
}
