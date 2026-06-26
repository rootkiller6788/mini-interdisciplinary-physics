/*
 * metamaterial_core.c — Core Implementations for Metamaterial Physics
 *
 * This file implements the fundamental utility functions used across
 * the metamaterial module: complex arithmetic, material classification,
 * parameter initialization, and validation.
 */

#include "../include/metamaterial_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Complex scalar arithmetic (explicit function versions, complement macros)
 * ========================================================================== */

complex_scalar_t complex_add(complex_scalar_t a, complex_scalar_t b) {
    return COMPLEX_ADD(a, b);
}

complex_scalar_t complex_sub(complex_scalar_t a, complex_scalar_t b) {
    return COMPLEX_SUB(a, b);
}

complex_scalar_t complex_mul(complex_scalar_t a, complex_scalar_t b) {
    return COMPLEX_MUL(a, b);
}

complex_scalar_t complex_div(complex_scalar_t a, complex_scalar_t b) {
    return COMPLEX_DIV(a, b);
}

complex_scalar_t complex_exp_i(double theta) {
    return COMPLEX_EXP_I(theta);
}

complex_scalar_t complex_conj(complex_scalar_t a) {
    return COMPLEX_CONJ(a);
}

double complex_abs_squared(complex_scalar_t a) {
    return COMPLEX_ABS2(a);
}

double complex_abs_val(complex_scalar_t a) {
    return COMPLEX_ABS(a);
}

double complex_arg(complex_scalar_t a) {
    return COMPLEX_ARG(a);
}

complex_scalar_t complex_sqrt(complex_scalar_t a) {
    /* sqrt(z) = ±[sqrt((|z|+a)/2) + i·sgn(b)·sqrt((|z|-a)/2)]
     * Principal branch: Re(sqrt) ≥ 0 */
    double abs_z = COMPLEX_ABS(a);
    double re_sqrt = sqrt((abs_z + a.re) / 2.0);
    double im_sqrt = sqrt((abs_z - a.re) / 2.0);
    if (a.im < 0.0) im_sqrt = -im_sqrt;
    return COMPLEX_MAKE(re_sqrt, im_sqrt);
}

/* ==========================================================================
 * L1: Material parameter initialization
 * ========================================================================== */

complex_scalar_t make_complex_scalar(double re, double im) {
    return COMPLEX_MAKE(re, im);
}

refractive_index_t make_refractive_index(double n_real, double n_imag) {
    refractive_index_t n;
    n.n_real = n_real;
    n.n_imag = n_imag;
    return n;
}

effective_params_t make_effective_params(complex_scalar_t eps,
                                          complex_scalar_t mu) {
    effective_params_t p;
    p.eps = eps;
    p.mu = mu;
    return p;
}

wave_impedance_t make_wave_impedance(complex_scalar_t Z) {
    wave_impedance_t w;
    w.impedance = Z;
    return w;
}

/* ==========================================================================
 * L1: Metamaterial classification (Veselago 1968)
 * ========================================================================== */

metamaterial_class_t classify_metamaterial_signs(double eps_re,
                                                  double eps_im __attribute__((unused)),
                                                  double mu_re,
                                                  double mu_im __attribute__((unused))) {
    /* Uses the real parts for classification, ignoring loss for sign determination.
     * A small threshold avoids floating-point edge cases. */
    const double eps_threshold = 1e-9;
    const double mu_threshold = 1e-9;

    bool eps_pos = (eps_re > eps_threshold);
    bool eps_neg = (eps_re < -eps_threshold);
    bool eps_near_zero = (!eps_pos && !eps_neg);

    bool mu_pos = (mu_re > mu_threshold);
    bool mu_neg = (mu_re < -mu_threshold);
    bool mu_near_zero = (!mu_pos && !mu_neg);

    if (eps_near_zero && mu_pos) return METAMAT_ENZ;
    if (eps_pos && mu_near_zero) return METAMAT_MNZ;
    if (eps_near_zero && mu_near_zero) return METAMAT_DPS;  /* degenerate */
    if (eps_pos && mu_pos) return METAMAT_DPS;
    if (eps_neg && mu_pos) return METAMAT_ENG;
    if (eps_pos && mu_neg) return METAMAT_MNG;
    if (eps_neg && mu_neg) return METAMAT_DNG;

    return METAMAT_DPS; /* fallback: both near-zero treated as DPS */
}

const char *metamaterial_class_name(metamaterial_class_t cls) {
    switch (cls) {
        case METAMAT_DPS: return "DPS (Double Positive / Right-Handed)";
        case METAMAT_ENG: return "ENG (Epsilon-Negative)";
        case METAMAT_MNG: return "MNG (Mu-Negative)";
        case METAMAT_DNG: return "DNG (Double Negative / Left-Handed)";
        case METAMAT_ENZ: return "ENZ (Epsilon-Near-Zero)";
        case METAMAT_MNZ: return "MNZ (Mu-Near-Zero)";
        default: return "Unknown";
    }
}

/* ==========================================================================
 * L1: SRR parameter initialization and validation
 * ========================================================================== */

srr_params_t make_srr_params(double radius, double wire_radius,
                              double gap, double width, double period) {
    srr_params_t srr;
    srr.r = radius;
    srr.a = wire_radius;
    srr.d = gap;
    srr.w = width;
    srr.period = period;
    return srr;
}

int validate_srr_params(const srr_params_t *srr) {
    if (!srr) return -1;
    if (srr->r <= 0.0) return -2;
    if (srr->a <= 0.0 || srr->a >= srr->r) return -3;
    if (srr->d <= 0.0) return -4;
    if (srr->w <= 0.0 || srr->w >= 2.0 * srr->r) return -5;
    if (srr->period <= 0.0) return -6;
    return 0;
}

/* ==========================================================================
 * L1: Fishnet parameter initialization
 * ========================================================================== */

fishnet_params_t make_fishnet_params(double wx, double wy,
                                      double px, double py,
                                      double tm, double td) {
    fishnet_params_t f;
    f.w_x = wx;
    f.w_y = wy;
    f.period_x = px;
    f.period_y = py;
    f.t_metal = tm;
    f.t_dielectric = td;
    return f;
}

/* ==========================================================================
 * L1: Cloak geometry initialization
 * ========================================================================== */

cloak_cylindrical_t make_cloak_cylindrical(double R1, double R2, double height) {
    cloak_cylindrical_t c;
    c.R1 = R1;
    c.R2 = R2;
    c.height = height;
    return c;
}

cloak_spherical_t make_cloak_spherical(double R1, double R2) {
    cloak_spherical_t s;
    s.R1 = R1;
    s.R2 = R2;
    return s;
}

cloak_carpet_t make_cloak_carpet(double H, double L, double h) {
    cloak_carpet_t c;
    c.H = H;
    c.L = L;
    c.h = h;
    return c;
}

/* ==========================================================================
 * L1: Dispersion model parameter initialization
 * ========================================================================== */

drude_lorentz_params_t make_drude_lorentz_params(
    double eps_inf, double omega_p, double gamma_e, double omega_0e,
    double omega_pm, double gamma_m, double omega_0m) {
    drude_lorentz_params_t dl;
    dl.eps_inf = eps_inf;
    dl.omega_p = omega_p;
    dl.gamma_e = gamma_e;
    dl.omega_0e = omega_0e;
    dl.omega_pm = omega_pm;
    dl.gamma_m = gamma_m;
    dl.omega_0m = omega_0m;
    return dl;
}

/* ==========================================================================
 * L1: Metasurface cell initialization
 * ========================================================================== */

metasurface_cell_t make_metasurface_cell(double length, double width,
                                          double period, double gap,
                                          double rotation) {
    metasurface_cell_t mc;
    mc.length = length;
    mc.width = width;
    mc.period = period;
    mc.gap = gap;
    mc.rotation = rotation;
    return mc;
}

/* ==========================================================================
 * L1: Nonzero check — metamaterial tensor validation
 * ========================================================================== */

bool tensor33_is_diagonal(const tensor33_t *T, double tolerance) {
    if (!T) return false;
    return (fabs(T->xy.re) < tolerance && fabs(T->xy.im) < tolerance &&
            fabs(T->xz.re) < tolerance && fabs(T->xz.im) < tolerance &&
            fabs(T->yx.re) < tolerance && fabs(T->yx.im) < tolerance &&
            fabs(T->yz.re) < tolerance && fabs(T->yz.im) < tolerance &&
            fabs(T->zx.re) < tolerance && fabs(T->zx.im) < tolerance &&
            fabs(T->zy.re) < tolerance && fabs(T->zy.im) < tolerance);
}

bool tensor33_is_isotropic(const tensor33_t *T, double tolerance) {
    if (!tensor33_is_diagonal(T, tolerance)) return false;
    /* Diagonal components must be equal for isotropic */
    double eps = tolerance;
    return (fabs(T->xx.re - T->yy.re) < eps && fabs(T->xx.im - T->yy.im) < eps &&
            fabs(T->yy.re - T->zz.re) < eps && fabs(T->yy.im - T->zz.im) < eps);
}

/* ==========================================================================
 * L1: Free-space wave number
 * ========================================================================== */

double free_space_wavenumber(double omega) {
    /* k₀ = ω / c₀ */
    return omega / C_LIGHT;
}

double free_space_wavelength(double omega) {
    /* λ₀ = 2πc₀ / ω */
    return 2.0 * M_PI * C_LIGHT / omega;
}

double angular_frequency_from_wavelength(double lambda) {
    /* ω = 2πc₀ / λ */
    return 2.0 * M_PI * C_LIGHT / lambda;
}

/* ==========================================================================
 * L1: Absorption coefficient from imaginary part of refractive index
 * ========================================================================== */

double absorption_coefficient_alpha(double n_imag, double omega) {
    /* α = 2ω·n"/c₀ = 4π·n"/λ₀
     * Intensity decays as I(z) = I₀·exp(-αz) */
    return 2.0 * n_imag * omega / C_LIGHT;
}

double skin_depth(double n_imag, double omega) {
    /* δ = 1/α = c₀/(2ω·n") = λ₀/(4π·n") */
    double alpha = absorption_coefficient_alpha(n_imag, omega);
    if (alpha <= 0.0) return INFINITY;
    return 1.0 / alpha;
}

/* ==========================================================================
 * L1: Quality factor estimation from material loss
 * ========================================================================== */

double material_quality_factor(double eps_re, double eps_im, double mu_re, double mu_im) {
    /* Dielectric Q: Q_ε = |ε'|/ε"
     * Magnetic Q:   Q_μ = |μ'|/μ"
     * Combined Q:   1/Q ≈ 1/Q_ε + 1/Q_μ */
    double Q_eps = (fabs(eps_im) > 1e-15) ? fabs(eps_re) / eps_im : INFINITY;
    double Q_mu  = (fabs(mu_im)  > 1e-15) ? fabs(mu_re)  / mu_im  : INFINITY;

    if (isinf(Q_eps) && isinf(Q_mu)) return INFINITY;
    if (isinf(Q_eps)) return Q_mu;
    if (isinf(Q_mu)) return Q_eps;

    return 1.0 / (1.0/Q_eps + 1.0/Q_mu);
}

/* ==========================================================================
 * L2: S-parameter display / debug
 * ========================================================================== */

void print_s_params(const s_params_2port_t *sp) {
    if (!sp) return;
    printf("S-parameters (magnitude ∠ phase):\n");
    printf("  S11 = %.6f ∠ %.2f°\n",
           COMPLEX_ABS(sp->S11), COMPLEX_ARG(sp->S11) * 180.0 / M_PI);
    printf("  S21 = %.6f ∠ %.2f°\n",
           COMPLEX_ABS(sp->S21), COMPLEX_ARG(sp->S21) * 180.0 / M_PI);
    printf("  S12 = %.6f ∠ %.2f°\n",
           COMPLEX_ABS(sp->S12), COMPLEX_ARG(sp->S12) * 180.0 / M_PI);
    printf("  S22 = %.6f ∠ %.2f°\n",
           COMPLEX_ABS(sp->S22), COMPLEX_ARG(sp->S22) * 180.0 / M_PI);
}

/* ==========================================================================
 * L2: Effective parameter display
 * ========================================================================== */

void print_retrieved_params(const retrieved_params_t *rp) {
    if (!rp) return;
    printf("=== Retrieved Effective Parameters ===\n");
    printf("  Frequency:  %.6e Hz\n", rp->frequency);
    printf("  Thickness:  %.6e m\n", rp->thickness);
    printf("  ε_eff  = %.6f + i%.6f\n", rp->em_params.eps.re, rp->em_params.eps.im);
    printf("  μ_eff  = %.6f + i%.6f\n", rp->em_params.mu.re, rp->em_params.mu.im);
    printf("  n_eff  = %.6f + i%.6f\n", rp->n.n_real, rp->n.n_imag);
    printf("  Z_eff  = %.6f + i%.6f Ω\n", rp->Z.impedance.re, rp->Z.impedance.im);
    printf("  Physically valid: %s\n", rp->physically_valid ? "YES" : "NO");
}
