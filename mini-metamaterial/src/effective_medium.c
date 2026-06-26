/*
 * effective_medium.c — Effective Medium Theory Implementations
 *
 * Implements Maxwell Garnett, Bruggeman, Hashin-Shtrikman,
 * Drude-Lorentz dispersion models, and SRR equivalent circuit models.
 */

#include "../include/effective_medium.h"
#include "../include/metamaterial_core.h"
#include <math.h>
#include <stdlib.h>

/* ==========================================================================
 * L2: Maxwell Garnett mixing formula (1904)
 * ========================================================================== */

complex_scalar_t maxwell_garnett_eps(complex_scalar_t eps_h,
                                      complex_scalar_t eps_i, double f) {
    /* ε_eff = ε_h · [1 + 2f·(ε_i-ε_h)/(ε_i+2ε_h)] / [1 - f·(ε_i-ε_h)/(ε_i+2ε_h)] */
    if (f <= 0.0) return eps_h;
    if (f >= 1.0) return eps_i;

    /* Denominator of the polarization factor: ε_i + 2ε_h */
    complex_scalar_t denom = COMPLEX_ADD(eps_i,
        COMPLEX_MAKE(2.0 * eps_h.re, 2.0 * eps_h.im));

    /* Avoid division by zero */
    if (COMPLEX_ABS2(denom) < 1e-30) {
        return eps_h; /* degenerate case, return host */
    }

    /* Polarization factor: (ε_i - ε_h) / (ε_i + 2ε_h) */
    complex_scalar_t diff = COMPLEX_SUB(eps_i, eps_h);
    complex_scalar_t P = COMPLEX_DIV(diff, denom);

    /* ε_eff = ε_h · (1 + 2f·P) / (1 - f·P) */
    complex_scalar_t fP = COMPLEX_MAKE(f * P.re, f * P.im);
    complex_scalar_t two_fP = COMPLEX_MAKE(2.0 * fP.re, 2.0 * fP.im);

    complex_scalar_t num = COMPLEX_MAKE(1.0 + two_fP.re, two_fP.im);
    complex_scalar_t dden = COMPLEX_MAKE(1.0 - fP.re, -fP.im);

    complex_scalar_t ratio = COMPLEX_DIV(num, dden);

    return COMPLEX_MUL(eps_h, ratio);
}

complex_scalar_t maxwell_garnett_mu(complex_scalar_t mu_h,
                                     complex_scalar_t mu_i, double f) {
    /* Same mathematical form as permittivity */
    return maxwell_garnett_eps(mu_h, mu_i, f);
}

complex_scalar_t anisotropic_mg_eps(complex_scalar_t eps_h,
                                     complex_scalar_t eps_i,
                                     double f, double N_dep) {
    /* Generalized Maxwell Garnett with depolarization factor N_dep (0≤N≤1).
     * ε_eff = ε_h · [1 + f·(ε_i-ε_h)/(ε_h+N_dep·(ε_i-ε_h)·(1-f))]   ...no,
     * correct formula:
     * ε_eff = ε_h + f·ε_h·(ε_i-ε_h) / [ε_h + N_dep·(ε_i-ε_h)·(1-f)]
     *
     * For spheres: N_dep = 1/3 → reduces to standard MG
     * For needles (along axis): N_dep = 0
     * For disks (normal to axis): N_dep = 1
     */
    if (f <= 0.0) return eps_h;
    if (f >= 1.0) return eps_i;

    complex_scalar_t diff = COMPLEX_SUB(eps_i, eps_h);
    double factor = N_dep * (1.0 - f);

    complex_scalar_t diff_scaled = COMPLEX_MAKE(factor * diff.re, factor * diff.im);
    complex_scalar_t denom = COMPLEX_ADD(eps_h, diff_scaled);

    if (COMPLEX_ABS2(denom) < 1e-30) return eps_h;

    complex_scalar_t f_diff = COMPLEX_MAKE(f * diff.re, f * diff.im);
    complex_scalar_t term = COMPLEX_DIV(f_diff, denom);
    complex_scalar_t eps_h_term = COMPLEX_MUL(eps_h, term);

    return COMPLEX_ADD(eps_h, eps_h_term);
}

/* ==========================================================================
 * L3: Bruggeman effective medium approximation (1935)
 * ========================================================================== */

complex_scalar_t bruggeman_eps(complex_scalar_t eps_h,
                                complex_scalar_t eps_i, double f) {
    /* Solve quadratic: 2·ε² + [ε_i·(3f-1) + ε_h·(2-3f)]·ε - ε_h·ε_i = 0
     *
     * Derivation: Multiply the symmetric Bruggeman equation
     *   f·(ε_i-ε)/(ε_i+2ε) + (1-f)·(ε_h-ε)/(ε_h+2ε) = 0
     * by (ε_i+2ε)(ε_h+2ε) to get the quadratic form.
     *
     * Coefficients: a=2, b=ε_i·(3f-1)+ε_h·(2-3f), c=-ε_h·ε_i
     * Solution: ε = [-b + √(b²+8ε_h·ε_i)] / 4  (positive root)
     */
    if (f <= 0.0) return eps_h;
    if (f >= 1.0) return eps_i;

    /* a = 2 (real coefficient) — implicit */

    /* b = ε_i·(3f-1) + ε_h·(2-3f) */
    double coef_i = 3.0 * f - 1.0;
    double coef_h = 2.0 - 3.0 * f;

    complex_scalar_t b = {
        .re = coef_i * eps_i.re + coef_h * eps_h.re,
        .im = coef_i * eps_i.im + coef_h * eps_h.im
    };

    /* c = -ε_h·ε_i */
    complex_scalar_t c = COMPLEX_MUL(eps_h, eps_i);
    c.re = -c.re;
    c.im = -c.im;

    /* discriminant = b² + 8ε_h·ε_i = b² - 8c */
    complex_scalar_t b2 = COMPLEX_MUL(b, b);
    complex_scalar_t eight_c = COMPLEX_MAKE(8.0 * c.re, 8.0 * c.im);
    /* Actually: discriminant = b² - 4ac = b² - 4·2·c = b² - 8c */
    complex_scalar_t disc = COMPLEX_SUB(b2, eight_c);
    /* Wait - b² - 8c = b² - 8(-ε_h·ε_i) = b² + 8ε_h·ε_i, correct. */
    /* But c = -ε_h·ε_i, so b² - 8c = b² + 8ε_h·ε_i. That's exactly the formula. */
    /* So actually subtract eight_c (which is 8*c, c is negative) gives us the right thing.
     * Let me re-derive: discriminant = b² - 4ac = b² - 4(2)(-ε_h·ε_i)
     *   = b² + 8ε_h·ε_i = b² - 8c (since c=-ε_h·ε_i, 8c=-8ε_h·ε_i)
     * So b² - 8c is correct. */

    complex_scalar_t sqrt_disc = complex_sqrt(disc);

    /* ε = (-b + sqrt_disc) / 4 */
    complex_scalar_t neg_b = COMPLEX_NEG(b);
    complex_scalar_t numerator = COMPLEX_ADD(neg_b, sqrt_disc);

    complex_scalar_t result = COMPLEX_MAKE(numerator.re / 4.0, numerator.im / 4.0);

    return result;
}

/* ==========================================================================
 * L3: Hashin-Shtrikman bounds (1963)
 * ========================================================================== */

complex_scalar_t hashin_shtrikman_upper(complex_scalar_t eps_h,
                                         complex_scalar_t eps_i, double f) {
    /* HS upper: ε_HS+ = ε_i + (1-f) / [1/(ε_h-ε_i) + f/(3ε_i)] */
    if (f <= 0.0) return eps_h;
    if (f >= 1.0) return eps_i;

    complex_scalar_t diff = COMPLEX_SUB(eps_h, eps_i);
    if (COMPLEX_ABS2(diff) < 1e-30) return eps_i;

    complex_scalar_t inv_diff = COMPLEX_MAKE(1.0, 0.0);
    inv_diff = COMPLEX_DIV(inv_diff, diff);  /* 1/(ε_h-ε_i) */

    complex_scalar_t three_eps_i = COMPLEX_MAKE(3.0 * eps_i.re, 3.0 * eps_i.im);
    complex_scalar_t f_over_3eps = COMPLEX_MAKE(f / three_eps_i.re,
         -f * three_eps_i.im / (COMPLEX_ABS2(three_eps_i)));
    /* Actually use complex division */
    complex_scalar_t f_num = COMPLEX_MAKE(f, 0.0);
    f_over_3eps = COMPLEX_DIV(f_num, three_eps_i);

    complex_scalar_t denom = COMPLEX_ADD(inv_diff, f_over_3eps);
    double one_minus_f = 1.0 - f;

    complex_scalar_t term;
    if (COMPLEX_ABS2(denom) < 1e-30) {
        term.re = 0.0; term.im = 0.0;
    } else {
        complex_scalar_t inv_denom = COMPLEX_DIV(COMPLEX_MAKE(1.0, 0.0), denom);
        term = COMPLEX_MAKE(one_minus_f * inv_denom.re, one_minus_f * inv_denom.im);
    }

    return COMPLEX_ADD(eps_i, term);
}

complex_scalar_t hashin_shtrikman_lower(complex_scalar_t eps_h,
                                         complex_scalar_t eps_i, double f) {
    /* HS lower: ε_HS- = ε_h + f / [1/(ε_i-ε_h) + (1-f)/(3ε_h)] */
    if (f <= 0.0) return eps_h;
    if (f >= 1.0) return eps_i;

    complex_scalar_t diff = COMPLEX_SUB(eps_i, eps_h);
    if (COMPLEX_ABS2(diff) < 1e-30) return eps_h;

    complex_scalar_t inv_diff = COMPLEX_DIV(COMPLEX_MAKE(1.0, 0.0), diff);

    complex_scalar_t three_eps_h = COMPLEX_MAKE(3.0 * eps_h.re, 3.0 * eps_h.im);
    double one_minus_f = 1.0 - f;
    complex_scalar_t omf_num = COMPLEX_MAKE(one_minus_f, 0.0);
    complex_scalar_t omf_over_3eps = COMPLEX_DIV(omf_num, three_eps_h);

    complex_scalar_t denom = COMPLEX_ADD(inv_diff, omf_over_3eps);
    complex_scalar_t term = {0.0, 0.0};
    if (COMPLEX_ABS2(denom) > 1e-30) {
        complex_scalar_t inv_denom = COMPLEX_DIV(COMPLEX_MAKE(1.0, 0.0), denom);
        term = COMPLEX_MAKE(f * inv_denom.re, f * inv_denom.im);
    }

    return COMPLEX_ADD(eps_h, term);
}

/* ==========================================================================
 * L2: Wire medium effective plasma frequency (Pendry 1996)
 * ========================================================================== */

double wire_medium_plasma_frequency(double a, double r) {
    /* ω_p² = 2πc₀² / [a² · ln(a/r)]
     *
     * Pendry et al. (1996) PRL 76, 4773
     * Valid for r << a (thin wire limit).
     *
     * The ln(a/r) factor reduces the effective plasma frequency compared
     * to the bulk metal value, bringing it into the GHz/THz range.
     */
    if (r <= 0.0 || a <= r) return 0.0;

    double log_factor = log(a / r);
    if (log_factor <= 0.0) return 0.0;

    double omega_p_sq = 2.0 * M_PI * C_LIGHT * C_LIGHT / (a * a * log_factor);
    return sqrt(omega_p_sq);
}

complex_scalar_t drude_permittivity(double omega, double omega_p, double gamma) {
    /* ε(ω) = 1 - ω_p² / (ω² + i·γ·ω)
     *
     * = 1 - ω_p²·(ω² - iγω) / (ω⁴ + γ²ω²)
     *
     * Real part: ε'(ω) = 1 - ω_p²·ω² / (ω⁴ + γ²ω²)
     *                     = 1 - ω_p² / (ω² + γ²)
     *
     * Imag part: ε"(ω) = ω_p²·γω / (ω⁴ + γ²ω²)
     *                    = ω_p²·γ / [ω·(ω² + γ²)]
     *
     * For ω >> ω_p: ε'(ω) → 1, ε"(ω) → 0
     * For ω → 0:    ε'(ω) → -∞ (DC conducting response)
     */
    if (omega <= 0.0) {
        /* DC limit: ε → -∞ (Drude metal is conducting at DC) */
        return COMPLEX_MAKE(-1e100, 1e100);
    }

    double omega_sq = omega * omega;
    double gamma_sq = gamma * gamma;
    double denom = omega_sq * omega_sq + gamma_sq * omega_sq;
    /* denom = ω⁴ + γ²ω² = ω²(ω²+γ²) */

    double wp_sq = omega_p * omega_p;

    double eps_re = 1.0 - wp_sq * omega_sq / denom;
    double eps_im = wp_sq * gamma * omega / denom;

    return COMPLEX_MAKE(eps_re, eps_im);
}

/* ==========================================================================
 * L2: SRR effective permeability (Pendry 1999)
 * ========================================================================== */

complex_scalar_t srr_effective_permeability(double omega, double omega_0,
                                              double gamma_m, double F) {
    /* μ_eff(ω) = 1 - F·ω² / (ω² - ω₀² + i·γ_m·ω)
     *
     * Pendry et al. (1999) IEEE TMTT 47, 2075
     *
     * At ω = ω₀: μ_eff ≈ 1 - i·F·ω₀/γ_m  (large imaginary part)
     * For ω slightly above ω₀: Re(μ) can be negative (magnetic activity).
     */
    double omega_sq = omega * omega;
    double omega_0_sq = omega_0 * omega_0;

    double denom_re = omega_sq - omega_0_sq;
    double denom_im = gamma_m * omega;
    double denom_abs2 = denom_re * denom_re + denom_im * denom_im;

    if (denom_abs2 < 1e-30) {
        return COMPLEX_MAKE(1.0, 0.0); /* degenerate */
    }

    double num_re = F * omega_sq;
    double frac_re = num_re * denom_re / denom_abs2;
    double frac_im = -num_re * denom_im / denom_abs2;

    return COMPLEX_MAKE(1.0 - frac_re, -frac_im);
}

/* ==========================================================================
 * L2: Lorentz oscillator model
 * ========================================================================== */

complex_scalar_t lorentz_permittivity(double omega, double omega_0,
                                       double gamma, double omega_p,
                                       double eps_inf) {
    /* ε(ω) = ε_∞ + ω_p² / (ω₀² - ω² - iγω)
     *
     * This is the classical Lorentz oscillator: a bound electron with
     * resonance frequency ω₀, damping γ, and oscillator strength ω_p².
     */
    double omega_sq = omega * omega;
    double omega_0_sq = omega_0 * omega_0;

    double denom_re = omega_0_sq - omega_sq;
    double denom_im = -gamma * omega;
    double denom_abs2 = denom_re * denom_re + denom_im * denom_im;

    if (denom_abs2 < 1e-30) {
        /* At exact resonance with zero damping: pole */
        return COMPLEX_MAKE(eps_inf, 1e100);
    }

    double wp_sq = omega_p * omega_p;

    double frac_re = wp_sq * denom_re / denom_abs2;
    double frac_im = -wp_sq * denom_im / denom_abs2;
    /* Note: -denom_im = gamma*omega, so frac_im = wp_sq*gamma*omega/denom_abs2 > 0 */

    return COMPLEX_MAKE(eps_inf + frac_re, frac_im);
}

complex_scalar_t lorentz_permeability(double omega, double omega_0,
                                       double gamma, double omega_pm,
                                       double mu_inf) {
    /* Same form as permittivity */
    return lorentz_permittivity(omega, omega_0, gamma, omega_pm, mu_inf);
}

/* ==========================================================================
 * L2: SRR equivalent circuit model
 * ========================================================================== */

double srr_resonance_frequency(const srr_params_t *srr, double eps_r) {
    /* ω₀ = 1/√(L·C)
     *
     * L ≈ μ₀·π·r² / w  (loop inductance, simplified)
     * C ≈ ε₀·ε_r·w·t / d  (gap capacitance)
     *
     * where t ≈ a (wire thickness ≈ wire radius).
     *
     * ω₀ = 1/√(μ₀·ε₀·ε_r·π·r²·t / d)
     *    = c₀ / √(ε_r·π·r²·t/d)
     */
    if (!srr || validate_srr_params(srr) != 0) return 0.0;

    double L = srr_inductance(srr);
    double C = srr_capacitance(srr, eps_r, srr->a);  /* t ≈ a for round wire */

    if (L <= 0.0 || C <= 0.0) return 0.0;

    return 1.0 / sqrt(L * C);
}

double srr_inductance(const srr_params_t *srr) {
    /* L ≈ μ₀ · π · r² / w
     *
     * This is the inductance of a single circular loop of radius r
     * with conductor width w, carrying a uniform current.
     *
     * More accurate formula (Pendry 1999) includes geometry factors
     * for the split-ring double-loop configuration.
     */
    if (!srr || srr->w <= 0.0 || srr->r <= 0.0) return 0.0;
    return MU0 * M_PI * srr->r * srr->r / srr->w;
}

double srr_capacitance(const srr_params_t *srr, double eps_r, double t) {
    /* C ≈ ε₀ · ε_r · w · t / d  (parallel plate capacitor model)
     *
     * The gap d acts as a parallel-plate capacitor with plate area w·t
     * and separation d.
     */
    if (!srr || srr->d <= 0.0) return 0.0;
    if (t <= 0.0) return 0.0;

    return EPS0 * eps_r * srr->w * t / srr->d;
}

/* ==========================================================================
 * L2: Figure of Merit and classification
 * ========================================================================== */

double metamaterial_fom(refractive_index_t n) {
    /* FOM = |Re(n)| / Im(n) = |n'|/n"
     * Higher is better. FOM > 3 typically needed for imaging.
     * n" = 0 → FOM = ∞ (lossless). */
    if (n.n_imag <= 0.0) return INFINITY;
    return fabs(n.n_real) / n.n_imag;
}

metamaterial_class_t classify_metamaterial(complex_scalar_t eps,
                                            complex_scalar_t mu) {
    return classify_metamaterial_signs(eps.re, eps.im, mu.re, mu.im);
}

bool is_negative_index(refractive_index_t n) {
    /* A negative refractive index requires n' < 0 with n" > 0 (passivity).
     * The n'<0 regime occurs in DNG media. */
    return (n.n_real < 0.0 && n.n_imag >= 0.0);
}

/* ==========================================================================
 * L2: Bulk plasma frequency conversion
 * ========================================================================== */

double bulk_plasma_frequency(double n_e, double m_eff) {
    /* ω_p = √(n_e · e² / (ε₀ · m_eff))
     *
     * n_e: electron density [m⁻³]
     * m_eff: effective electron mass [kg]
     * e: elementary charge 1.602176634e-19 C
     */
    const double e_charge = 1.602176634e-19;
    if (n_e <= 0.0 || m_eff <= 0.0) return 0.0;
    return sqrt(n_e * e_charge * e_charge / (EPS0 * m_eff));
}
