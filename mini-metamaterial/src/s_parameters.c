/*
 * s_parameters.c �?S-Parameter Retrieval & Transfer Matrix Implementations
 *
 * Implements transfer matrix method, Nicolson-Ross-Weir retrieval,
 * Smith retrieval, impedance matching, and validation checks.
 */

#include "../include/s_parameters.h"
#include "../include/metamaterial_core.h"
#include <math.h>
#include <stdlib.h>

/* ==========================================================================
 * L5: Transfer matrix for a homogeneous slab
 * ========================================================================== */

void transfer_matrix_slab(refractive_index_t n, wave_impedance_t Z,
                           double d, double omega,
                           complex_scalar_t *T11, complex_scalar_t *T12,
                           complex_scalar_t *T21, complex_scalar_t *T22) {
    /* Transfer matrix T for a homogeneous slab of thickness d:
     *
     * T₁₁ = T₂₂ = cos(n·k₀·d)
     * T₁₂ = -i·Z·sin(n·k₀·d)
     * T₂₁ = -i·(1/Z)·sin(n·k₀·d)
     *
     * where k₀ = ω/c₀.
     */
    double k0 = omega / C_LIGHT;

    /* n·k₀·d */
    complex_scalar_t n_complex = COMPLEX_MAKE(n.n_real, n.n_imag);
    double k0d = k0 * d;
    complex_scalar_t phi = COMPLEX_MAKE(n_complex.re * k0d, n_complex.im * k0d);

    /* cos(φ) = cos(a+ib) = cos(a)cosh(b) - i sin(a)sinh(b) */
    double cos_a = cos(phi.re);
    double sin_a = sin(phi.re);
    double cosh_b = cosh(phi.im);
    double sinh_b = sinh(phi.im);

    complex_scalar_t cos_phi = COMPLEX_MAKE(cos_a * cosh_b, -sin_a * sinh_b);
    complex_scalar_t sin_phi = COMPLEX_MAKE(sin_a * cosh_b, cos_a * sinh_b);

    /* -i = 0 - 1i */
    complex_scalar_t neg_i = COMPLEX_MAKE(0.0, -1.0);

    /* T₁₂ = -i·Z·sin(φ) */
    complex_scalar_t Z_sin = COMPLEX_MUL(Z.impedance, sin_phi);
    complex_scalar_t T12_val = COMPLEX_MUL(neg_i, Z_sin);

    /* T₂₁ = -i·(1/Z)·sin(φ) = -i·sin(φ)/Z */
    complex_scalar_t inv_Z;
    double Z_abs2 = COMPLEX_ABS2(Z.impedance);
    if (Z_abs2 < 1e-30) {
        inv_Z = COMPLEX_MAKE(INFINITY, 0.0);
    } else {
        inv_Z = COMPLEX_DIV(COMPLEX_MAKE(1.0, 0.0), Z.impedance);
    }
    complex_scalar_t sin_over_Z = COMPLEX_MUL(sin_phi, inv_Z);
    complex_scalar_t T21_val = COMPLEX_MUL(neg_i, sin_over_Z);

    if (T11) *T11 = cos_phi;
    if (T12) *T12 = T12_val;
    if (T21) *T21 = T21_val;
    if (T22) *T22 = cos_phi;
}

void transfer_to_s_params(complex_scalar_t T11, complex_scalar_t T12,
                           complex_scalar_t T21, complex_scalar_t T22,
                           double Z0_param, s_params_2port_t *sp) {
    /* Convert transfer matrix T to S-parameters (2-port):
     *
     * Denominator: Δ = T₁₁ + T₂₂ + i·T₁₂/Z₀ + i·Z₀·T₂₁
     * (for symmetric T: T₁₁=T₂₂, the formula simplifies)
     *
     * Actually the standard S-to-T conversion (Pozar §4.3):
     * T = [ (S₁₂S₂₁-S₁₁S₂₂)/S₂₁,  S₁₁/S₂₁;
     *       -S₂₂/S₂₁,              1/S₂₁ ]
     *
     * Inverse (T to S):
     * S₁₁ = T₁₂/T₂₂  (no, let me use the correct formula)
     *
     * Actually for the field-transfer matrix (E,H) format:
     * S₁₁ = (AZ₀+B-CZ₀²-DZ₀) / (AZ₀+B+CZ₀²+DZ₀)
     * where A=T₁₁, B=T₁₂, C=T₂₁, D=T₂₂
     *
     * Let's use the standard transmission-line ABCD:
     * S₁₁ = (A + B/Z₀ - C·Z₀ - D) / (A + B/Z₀ + C·Z₀ + D)
     * S₂₁ = 2 / (A + B/Z₀ + C·Z₀ + D)
     */
    if (!sp) return;

    complex_scalar_t Z0c = COMPLEX_MAKE(Z0_param, 0.0);
    complex_scalar_t inv_Z0 = COMPLEX_MAKE(1.0 / Z0_param, 0.0);

    /* B/Z₀ */
    complex_scalar_t B_over_Z0 = COMPLEX_MUL(T12, inv_Z0);
    /* C·Z₀ */
    complex_scalar_t C_mul_Z0 = COMPLEX_MUL(T21, Z0c);

    /* Denominator */
    complex_scalar_t denom1 = COMPLEX_ADD(T11, B_over_Z0);
    complex_scalar_t denom2 = COMPLEX_ADD(C_mul_Z0, T22);
    complex_scalar_t denom  = COMPLEX_ADD(denom1, denom2);

    if (COMPLEX_ABS2(denom) < 1e-30) {
        sp->S11 = COMPLEX_MAKE(0.0, 0.0);
        sp->S21 = COMPLEX_MAKE(0.0, 0.0);
        sp->S12 = COMPLEX_MAKE(0.0, 0.0);
        sp->S22 = COMPLEX_MAKE(0.0, 0.0);
        return;
    }

    /* S₁₁ numerator */
    complex_scalar_t num11_1 = COMPLEX_ADD(T11, B_over_Z0);
    complex_scalar_t num11_2 = COMPLEX_ADD(C_mul_Z0, T22);
    complex_scalar_t num11 = COMPLEX_SUB(num11_1, num11_2);

    sp->S11 = COMPLEX_DIV(num11, denom);

    /* S₂₁ = 2/denom */
    complex_scalar_t two = COMPLEX_MAKE(2.0, 0.0);
    sp->S21 = COMPLEX_DIV(two, denom);

    /* For symmetric structure: S₁₂ = S₂₁, S₂₂ = S₁₁ */
    sp->S12 = sp->S21;
    sp->S22 = sp->S11;
}

void cascade_transfer_matrices(
    complex_scalar_t Ta11, complex_scalar_t Ta12,
    complex_scalar_t Ta21, complex_scalar_t Ta22,
    complex_scalar_t Tb11, complex_scalar_t Tb12,
    complex_scalar_t Tb21, complex_scalar_t Tb22,
    complex_scalar_t *Tc11, complex_scalar_t *Tc12,
    complex_scalar_t *Tc21, complex_scalar_t *Tc22) {
    /* T_c = T_a · T_b (matrix multiplication)
     *
     * This enables modeling of multilayer metamaterial stacks.
     */
    if (Tc11) *Tc11 = COMPLEX_ADD(COMPLEX_MUL(Ta11, Tb11), COMPLEX_MUL(Ta12, Tb21));
    if (Tc12) *Tc12 = COMPLEX_ADD(COMPLEX_MUL(Ta11, Tb12), COMPLEX_MUL(Ta12, Tb22));
    if (Tc21) *Tc21 = COMPLEX_ADD(COMPLEX_MUL(Ta21, Tb11), COMPLEX_MUL(Ta22, Tb21));
    if (Tc22) *Tc22 = COMPLEX_ADD(COMPLEX_MUL(Ta21, Tb12), COMPLEX_MUL(Ta22, Tb22));
}

/* ==========================================================================
 * L5: Nicolson-Ross-Weir retrieval
 * ========================================================================== */

int nrw_retrieval(const s_params_2port_t *sp, double thickness,
                  double frequency, retrieved_params_t *result) {
    return nrw_retrieval_branch(sp, thickness, frequency, 0, result);
}

int nrw_retrieval_branch(const s_params_2port_t *sp, double thickness,
                         double frequency, int branch_m,
                         retrieved_params_t *result) {
    /* Nicolson-Ross-Weir (NRW) algorithm:
     *
     * 1. V�?= S₂₁ + S₁₁
     * 2. V�?= S₂₁ - S₁₁
     * 3. X = (1 - V₁·V�? / (V�?- V�?
     * 4. Γ = X ± �?X²-1), choose |Γ| �?1
     * 5. T = (V�?- Γ) / (1 - V₁·�?
     * 6. 1/Λ² = -[1/(2πd)·ln(1/T)]²
     *    �?n = c₀/(2π·f·d) · [-i·ln(T)]
     *    With branch correction: n = c₀/(2π·f·d) · [-i·ln(T) + 2π·m]
     * 7. Z = Z₀·(1+Γ)/(1-Γ)
     * 8. ε = n/Z, μ = n·Z
     */
    if (!sp || !result || thickness <= 0.0 || frequency <= 0.0) return -1;

    /* Step 1 & 2 */
    complex_scalar_t V1 = COMPLEX_ADD(sp->S21, sp->S11);
    complex_scalar_t V2 = COMPLEX_SUB(sp->S21, sp->S11);

    /* Step 3 */
    complex_scalar_t V1V2 = COMPLEX_MUL(V1, V2);
    complex_scalar_t one_minus_V1V2 = COMPLEX_SUB(COMPLEX_MAKE(1.0, 0.0), V1V2);
    complex_scalar_t V1_minus_V2 = COMPLEX_SUB(V1, V2);

    if (COMPLEX_ABS2(V1_minus_V2) < 1e-30) {
        return -2; /* degenerate: symmetric structure with no reflection */
    }

    complex_scalar_t X = COMPLEX_DIV(one_minus_V1V2, V1_minus_V2);

    /* Step 4: Γ = X ± �?X²-1)
     * X²-1 */
    complex_scalar_t X_sq = COMPLEX_MUL(X, X);
    complex_scalar_t X2_minus_1 = COMPLEX_SUB(X_sq, COMPLEX_MAKE(1.0, 0.0));
    complex_scalar_t sqrt_term = complex_sqrt(X2_minus_1);

    /* Two candidate Γ values */
    complex_scalar_t Gamma1 = COMPLEX_ADD(X, sqrt_term);
    complex_scalar_t Gamma2 = COMPLEX_SUB(X, sqrt_term);

    /* Choose Γ with |Γ| �?1 (passivity) */
    complex_scalar_t Gamma;
    if (COMPLEX_ABS(Gamma1) <= 1.0) {
        Gamma = Gamma1;
    } else if (COMPLEX_ABS(Gamma2) <= 1.0) {
        Gamma = Gamma2;
    } else {
        /* Both > 1 �?physically invalid or active medium */
        return -3;
    }

    /* Step 5: T = (V�?- Γ)/(1 - V₁·�? */
    complex_scalar_t V1_Gamma = COMPLEX_MUL(V1, Gamma);
    complex_scalar_t one_minus_V1G = COMPLEX_SUB(COMPLEX_MAKE(1.0, 0.0), V1_Gamma);

    if (COMPLEX_ABS2(one_minus_V1G) < 1e-30) return -5;

    complex_scalar_t V1_minus_Gamma = COMPLEX_SUB(V1, Gamma);
    complex_scalar_t T_coeff = COMPLEX_DIV(V1_minus_Gamma, one_minus_V1G);

    /* Step 6: n from T
     * T = exp(i·n·k₀·d) = exp(i·(n'+in")·ωd/c₀)
     *
     * ln(T) = i·n·k₀·d = -n"·k₀·d + i·n'·k₀·d
     *
     * n = -i · c₀/(ωd) · ln(T) = c₀/(ωd) · [-i·ln(|T|) + arg(T)]
     *
     * With branch: n = c₀/(ωd) · [arg(T) + 2πm - i·ln|T|]
     */
    double ln_T_mag = log(COMPLEX_ABS(T_coeff));
    double T_phase = COMPLEX_ARG(T_coeff);

    double k0 = 2.0 * M_PI * frequency / C_LIGHT;
    double k0d = k0 * thickness;

    /* Branch-corrected phase */
    double phase_unwrapped = T_phase + 2.0 * M_PI * branch_m;

    refractive_index_t n_ret;
    n_ret.n_real = phase_unwrapped / k0d;
    n_ret.n_imag = -ln_T_mag / k0d;

    /* Step 7: Z = Z₀·(1+Γ)/(1-Γ) */
    complex_scalar_t one_plus_Gamma = COMPLEX_ADD(COMPLEX_MAKE(1.0, 0.0), Gamma);
    complex_scalar_t one_minus_Gamma = COMPLEX_SUB(COMPLEX_MAKE(1.0, 0.0), Gamma);

    if (COMPLEX_ABS2(one_minus_Gamma) < 1e-30) return -6;

    complex_scalar_t Z_ratio = COMPLEX_DIV(one_plus_Gamma, one_minus_Gamma);
    complex_scalar_t Z_ret = COMPLEX_MAKE(Z0_VACUUM * Z_ratio.re, Z0_VACUUM * Z_ratio.im);

    /* Step 8: ε = n/Z, μ = n·Z (normalized to free space) */
    complex_scalar_t n_ret_c = COMPLEX_MAKE(n_ret.n_real, n_ret.n_imag);
    complex_scalar_t Z_norm = COMPLEX_MAKE(Z_ret.re / Z0_VACUUM, Z_ret.im / Z0_VACUUM);

    complex_scalar_t eps_ret = COMPLEX_DIV(n_ret_c, Z_norm);
    complex_scalar_t mu_ret  = COMPLEX_MUL(n_ret_c, Z_norm);

    /* Fill result */
    result->em_params.eps = eps_ret;
    result->em_params.mu  = mu_ret;
    result->n = n_ret;
    result->Z.impedance = Z_ret;
    result->thickness = thickness;
    result->frequency = frequency;
    result->physically_valid = passivity_check(eps_ret, mu_ret);

    return 0;
}

int nrw_phase_unwrapped(const double *frequencies,
                         const s_params_2port_t *sp_array,
                         int n_freqs, double thickness,
                         retrieved_params_t *results) {
    /* Phase unwrapping for broadband NRW retrieval.
     *
     * At each frequency, compute the NRW parameters and track the
     * branch index m by requiring continuity of the phase.
     *
     * Chen et al. (2004) Phys. Rev. E 70, 016608
     */
    if (!frequencies || !sp_array || !results || n_freqs <= 0) return -1;

    int prev_branch = 0;
    double prev_phase = 0.0;

    for (int i = 0; i < n_freqs; i++) {
        /* Try branches m = -2, -1, 0, 1, 2 and select most continuous */
        int best_m = 0;
        double best_diff = INFINITY;

        for (int m = -2; m <= 2; m++) {
            int ret = nrw_retrieval_branch(&sp_array[i], thickness,
                                            frequencies[i], m, &results[i]);
            if (ret != 0) continue;

            /* Compute the phase of transmission to check continuity */
            double k0 = 2.0 * M_PI * frequencies[i] / C_LIGHT;
            double phase = results[i].n.n_real * k0 * thickness;

            if (i == 0) {
                best_m = m;
                best_diff = 0.0;
                prev_phase = phase;
                break;
            }

            double diff = fabs(phase - prev_phase);
            if (diff < best_diff) {
                best_diff = diff;
                best_m = m;
            }
        }

        /* Re-do with best branch */
        nrw_retrieval_branch(&sp_array[i], thickness,
                              frequencies[i], best_m, &results[i]);

        double k0 = 2.0 * M_PI * frequencies[i] / C_LIGHT;
        prev_phase = results[i].n.n_real * k0 * thickness;
        prev_branch = best_m;
    }

    return 0;
}

/* ==========================================================================
 * L5: Smith retrieval (2005)
 * ========================================================================== */

int smith_retrieval(const s_params_2port_t *sp, double thickness,
                    double frequency, retrieved_params_t *result) {
    /* Smith et al. (2005) retrieval:
     *
     * 1. Z = ±√[ ((1+S₁₁)²-S₂₁²) / ((1-S₁₁)²-S₂₁²) ]
     *    Choose Re(Z) �?0 (passivity).
     *
     * 2. e^{i·n·k₀·d} = X ± i�?1-X²)
     *    where X = (1 - S₁₁² + S₂₁²) / (2·S₂₁)
     *
     * 3. n = [-i·ln(e^{i·n·k₀·d})] / (k₀·d)
     */
    if (!sp || !result || thickness <= 0.0 || frequency <= 0.0) return -1;

    /* Step 1: Impedance Z */
    complex_scalar_t one = COMPLEX_MAKE(1.0, 0.0);
    complex_scalar_t one_plus_S11 = COMPLEX_ADD(one, sp->S11);
    complex_scalar_t one_minus_S11 = COMPLEX_SUB(one, sp->S11);

    complex_scalar_t S21_sq = COMPLEX_MUL(sp->S21, sp->S21);

    complex_scalar_t num_Z_sq = COMPLEX_SUB(COMPLEX_MUL(one_plus_S11, one_plus_S11), S21_sq);
    complex_scalar_t den_Z_sq = COMPLEX_SUB(COMPLEX_MUL(one_minus_S11, one_minus_S11), S21_sq);

    if (COMPLEX_ABS2(den_Z_sq) < 1e-30) return -2;

    complex_scalar_t Z_sq = COMPLEX_DIV(num_Z_sq, den_Z_sq);
    complex_scalar_t Z = complex_sqrt(Z_sq);

    /* Ensure Re(Z) �?0 */
    if (Z.re < 0.0) {
        Z.re = -Z.re;
        Z.im = -Z.im;
    }

    /* Step 2: e^{i·n·k₀·d} */
    complex_scalar_t S11_sq = COMPLEX_MUL(sp->S11, sp->S11);
    complex_scalar_t num_X = COMPLEX_ADD(COMPLEX_SUB(one, S11_sq), S21_sq);
    complex_scalar_t two_S21 = COMPLEX_MAKE(2.0 * sp->S21.re, 2.0 * sp->S21.im);

    if (COMPLEX_ABS2(two_S21) < 1e-30) return -3;

    complex_scalar_t X_val = COMPLEX_DIV(num_X, two_S21);

    /* �?1-X²) */
    complex_scalar_t X_sq = COMPLEX_MUL(X_val, X_val);
    complex_scalar_t one_minus_X2 = COMPLEX_SUB(one, X_sq);
    complex_scalar_t sqrt_1mX2 = complex_sqrt(one_minus_X2);

    /* Two candidate e^{i·n·k₀·d} values */
    complex_scalar_t exp_ink0d_1 = COMPLEX_ADD(X_val, sqrt_1mX2);
    complex_scalar_t exp_ink0d_2 = COMPLEX_SUB(X_val, sqrt_1mX2);

    /* Choose the root with |e^{i·n·k₀·d}| �?1 (passive) */
    complex_scalar_t exp_ink0d;
    if (COMPLEX_ABS(exp_ink0d_1) <= 1.0) {
        exp_ink0d = exp_ink0d_1;
    } else {
        exp_ink0d = exp_ink0d_2;
    }

    /* Step 3: n = -i·ln(e^{i·n·k₀·d}) / (k₀·d) */
    double k0 = 2.0 * M_PI * frequency / C_LIGHT;
    double k0d = k0 * thickness;

    /* ln(e^{i·n·k₀·d}) = ln|...| + i·arg(...)
     * = -n"·k₀·d + i·n'·k₀·d
     *
     * So: n' = arg(...) / (k₀·d)
     *     n" = -ln|...| / (k₀·d)
     */
    double ln_mag = log(COMPLEX_ABS(exp_ink0d));
    double phase_val = COMPLEX_ARG(exp_ink0d);

    refractive_index_t n_ret;
    n_ret.n_real = phase_val / k0d;
    n_ret.n_imag = -ln_mag / k0d;

    /* ε = n/Z_norm, μ = n·Z_norm */
    complex_scalar_t n_ret_c = COMPLEX_MAKE(n_ret.n_real, n_ret.n_imag);
    complex_scalar_t Z_norm = COMPLEX_MAKE(Z.re / Z0_VACUUM, Z.im / Z0_VACUUM);

    complex_scalar_t eps_ret = COMPLEX_DIV(n_ret_c, Z_norm);
    complex_scalar_t mu_ret  = COMPLEX_MUL(n_ret_c, Z_norm);

    result->em_params.eps = eps_ret;
    result->em_params.mu  = mu_ret;
    result->n = n_ret;
    result->Z.impedance = Z;
    result->thickness = thickness;
    result->frequency = frequency;
    result->physically_valid = passivity_check(eps_ret, mu_ret);

    return 0;
}

/* ==========================================================================
 * L5: Impedance matching
 * ========================================================================== */

complex_scalar_t input_impedance_grounded(complex_scalar_t Z,
                                           complex_scalar_t n,
                                           double d, double omega) {
    /* Z_in = i·Z·tan(n·k₀·d)
     *
     * For a grounded (PEC-backed) slab of thickness d.
     */
    double k0 = omega / C_LIGHT;
    complex_scalar_t n_c = n;
    complex_scalar_t phi = COMPLEX_MAKE(n_c.re * k0 * d, n_c.im * k0 * d);

    /* tan(φ) = tan(a+ib) = [sin(2a) + i sinh(2b)] / [cos(2a) + cosh(2b)] */
    double a = phi.re;
    double b = phi.im;
    double sin_2a = sin(2.0 * a);
    double sinh_2b = sinh(2.0 * b);
    double cos_2a = cos(2.0 * a);
    double cosh_2b = cosh(2.0 * b);
    double denom_tan = cos_2a + cosh_2b;

    complex_scalar_t tan_phi;
    if (denom_tan < 1e-15) {
        tan_phi = COMPLEX_MAKE(INFINITY, 0.0);
    } else {
        tan_phi = COMPLEX_MAKE(sin_2a / denom_tan, sinh_2b / denom_tan);
    }

    /* i·Z·tan(φ) */
    complex_scalar_t iZ = COMPLEX_MAKE(-Z.im, Z.re); /* i·(Zr + i·Zi) = -Zi + i·Zr */
    return COMPLEX_MUL(iZ, tan_phi);
}

complex_scalar_t input_impedance_general(complex_scalar_t Z,
                                          complex_scalar_t n,
                                          double d, double omega,
                                          complex_scalar_t Z_back) {
    /* Z_in = Z·(Z_back - i·Z·tan(n·k₀·d)) / (Z - i·Z_back·tan(n·k₀·d))
     *
     * Standard transmission line impedance transformation.
     * Z_back = 0 �?grounded (Z_in = i·Z·tan)
     * Z_back = Z₀ �?free space backing
     */
    double k0 = omega / C_LIGHT;
    complex_scalar_t n_c = n;
    double a = n_c.re * k0 * d;
    double b = n_c.im * k0 * d;

    double sin_2a = sin(2.0 * a);
    double sinh_2b = sinh(2.0 * b);
    double cos_2a = cos(2.0 * a);
    double cosh_2b = cosh(2.0 * b);
    double denom_tan = cos_2a + cosh_2b;

    complex_scalar_t tan_phi;
    if (denom_tan < 1e-15) {
        tan_phi = COMPLEX_MAKE(INFINITY, 0.0);
    } else {
        tan_phi = COMPLEX_MAKE(sin_2a / denom_tan, sinh_2b / denom_tan);
    }

    /* iZ = i·Z */
    complex_scalar_t iZ = COMPLEX_MAKE(-Z.im, Z.re);
    /* iZ·tan */
    complex_scalar_t iZ_tan = COMPLEX_MUL(iZ, tan_phi);

    /* numerator: Z_back - iZ·tan */
    complex_scalar_t num = COMPLEX_SUB(Z_back, iZ_tan);

    /* i·Z_back·tan */
    complex_scalar_t iZb = COMPLEX_MAKE(-Z_back.im, Z_back.re);
    complex_scalar_t iZb_tan = COMPLEX_MUL(iZb, tan_phi);

    /* denominator: Z - iZ_back·tan */
    complex_scalar_t den = COMPLEX_SUB(Z, iZb_tan);

    if (COMPLEX_ABS2(den) < 1e-30) {
        return COMPLEX_MAKE(INFINITY, 0.0);
    }

    /* Z_in = Z · num / den */
    return COMPLEX_MUL(Z, COMPLEX_DIV(num, den));
}

complex_scalar_t reflection_coefficient(complex_scalar_t Z1,
                                         complex_scalar_t Z2) {
    /* Γ = (Z�?- Z�? / (Z�?+ Z�? */
    complex_scalar_t num = COMPLEX_SUB(Z2, Z1);
    complex_scalar_t den = COMPLEX_ADD(Z2, Z1);

    if (COMPLEX_ABS2(den) < 1e-30) {
        return COMPLEX_MAKE(1.0, 0.0); /* perfect reflection if Z�?-Z�?*/
    }

    return COMPLEX_DIV(num, den);
}

double absorptance_from_s_params(const s_params_2port_t *sp) {
    /* A = 1 - |S₁₁|² - |S₂₁|²
     *
     * For passive media: 0 �?A �?1.
     * For a perfect absorber: A = 1, which means |S₁₁| = |S₂₁| = 0.
     */
    double R = COMPLEX_ABS2(sp->S11);
    double T = COMPLEX_ABS2(sp->S21);
    double A = 1.0 - R - T;

    /* Clamp to [0, 1] for numerical safety */
    if (A < 0.0) A = 0.0;
    if (A > 1.0) A = 1.0;

    return A;
}

/* ==========================================================================
 * L5: Validation checks
 * ========================================================================== */

bool passivity_check(complex_scalar_t eps, complex_scalar_t mu) {
    /* For passive media at ω > 0:
     *   ε"(ω) �?0 �?Im(ε) �?0
     *   μ"(ω) �?0 �?Im(μ) �?0
     *
     * Small negative values can arise from numerical noise; we allow
     * a small tolerance.
     */
    const double tol = 1e-12;
    return (eps.im >= -tol * fabs(eps.re)) && (mu.im >= -tol * fabs(mu.re));
}

bool causality_consistency_check(complex_scalar_t eps,
                                  complex_scalar_t mu) {
    /* Simplified single-frequency KK consistency check.
     *
     * For Lorentz-type dispersion, the ratio ε"/ε' near resonance
     * should be consistent. A full check requires broadband data.
     *
     * Here we do a basic sanity check: if ε'<0 (metallic response),
     * then ω must be below the plasma frequency, implying ε" should
     * be relatively small (the medium should be relatively low-loss
     * to support negative real part).
     *
     * A more rigorous check would compare with the KK integral.
     */
    /* Basic check: passivity must hold */
    if (!passivity_check(eps, mu)) return false;

    /* Further checks would require broadband frequency data */
    return true;
}

double absorption_efficiency(const s_params_2port_t *sp,
                              double area, double lambda) {
    /* Q_abs = A / (geometric_area / λ²) = A·λ²/area
     *
     * For a subwavelength absorber, Q_abs can exceed unity
     * (the absorption cross-section exceeds the geometric one).
     */
    if (area <= 0.0) return 0.0;
    double A = absorptance_from_s_params(sp);
    return A * lambda * lambda / area;
}
