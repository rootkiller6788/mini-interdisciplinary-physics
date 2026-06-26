/*
 * nonlinear_meta.c — Nonlinear & Tunable Metamaterials Implementations
 *
 * Implements Kerr nonlinearity, optical bistability, tunable SRR,
 * graphene conductivity, VO₂ phase transition, PT-symmetric systems,
 * and time-varying metamaterials.
 */

#include "../include/nonlinear_meta.h"
#include "../include/metamaterial_core.h"
#include <math.h>

/* ==========================================================================
 * L8: Kerr nonlinearity
 * ========================================================================== */

double kerr_refractive_index(double n_linear, double n2, double intensity) {
    /* n = n₀ + n₂·I
     *
     * In metamaterials, n₂ can be:
     *   - Positive (self-focusing): n increases with I
     *   - Negative (self-defocusing): n decreases with I
     *   - Giant near resonance (enhanced by local field factors)
     *
     * Kerr (1875)
     */
    return n_linear + n2 * intensity;
}

double chi3_to_kerr_n2(double chi3_real, double chi3_imag, double n0) {
    (void)chi3_imag; /* used in TPA coefficient, separate function */
    /* n₂ = (3/4) · χ⁽³⁾' / (ε₀·c₀·n₀²)
     *
     * In SI units. The factor 3/4 comes from the degeneracy of the
     * nonlinear susceptibility for self-action (Boyd §4.1, 3rd ed.).
     *
     * Two-photon absorption: β = (3ω/2ε₀·c₀²·n₀²) · χ⁽³⁾"
     */
    if (n0 <= 0.0) return 0.0;

    double factor = 0.75 / (EPS0 * C_LIGHT * n0 * n0);
    return factor * chi3_real;
}

double two_photon_absorption_coeff(double chi3_imag, double omega, double n0) {
    /* β_TPA = (3ω/2ε₀·c₀²·n₀²) · χ⁽³⁾"  [m/W]
     *
     * Sheik-Bahae et al. (1991) IEEE J. Quantum Electron. 27, 1296
     */
    if (n0 <= 0.0 || omega <= 0.0) return 0.0;

    double factor = 1.5 * omega / (EPS0 * C_LIGHT * C_LIGHT * n0 * n0);
    return factor * chi3_imag;
}

double enhanced_chi3(double chi3_bulk, double Q_factor) {
    /* χ_eff⁽³⁾ ≈ χ_bulk⁽³⁾ · Q⁴
     *
     * The local field enhancement near an SRR resonance boosts
     * the effective nonlinearity by Q^4 (two field enhancements
     * for pump × two for signal = Q⁴).
     *
     * Q_factor = ω₀/γ is the resonance quality factor.
     *
     * Lapine, Shadrivov, Kivshar (2014) Rev. Mod. Phys. 86, 1093
     */
    double Q4 = Q_factor * Q_factor * Q_factor * Q_factor;
    return chi3_bulk * Q4;
}

/* ==========================================================================
 * L8: Optical bistability
 * ========================================================================== */

int optical_bistability_transmission(double I_in, double *I_trans,
                                      double R, double delta_0,
                                      double gamma_nl,
                                      int max_iter, double tol) {
    /* Self-consistent solution of the nonlinear Fabry-Perot:
     *
     * I_T = I_0 · T₀ / [1 + F·sin²(δ₀/2 + γ·I_T/2)]
     *
     * where F = 4R/(1-R)² is the cavity finesse.
     *
     * The equation is solved by fixed-point iteration:
     *   I_T^{(n+1)} = I_0 · T₀ / [1 + F·sin²(δ₀/2 + γ·I_T^{(n)}/2)]
     *
     * For bistable operation, three solutions exist for some I_in range.
     * This function returns the lowest-branch solution (fastest convergence).
     *
     * Gibbs (1985) "Optical Bistability: Controlling Light with Light"
     */
    if (!I_trans || max_iter <= 0) return -1;

    if (R >= 1.0) R = 0.999;
    if (R < 0.0) R = 0.0;

    double F = 4.0 * R / ((1.0 - R) * (1.0 - R));
    double T0 = 1.0 - R; /* transmission of each mirror (assume no absorption) */

    /* Initial guess: linear transmission */
    double sin_sq_0 = sin(delta_0 / 2.0);
    sin_sq_0 *= sin_sq_0;
    double It = I_in * T0 / (1.0 + F * sin_sq_0);

    for (int iter = 0; iter < max_iter; iter++) {
        double phase = delta_0 / 2.0 + gamma_nl * It / 2.0;
        double sin_sq = sin(phase);
        sin_sq *= sin_sq;

        double It_new = I_in * T0 / (1.0 + F * sin_sq);

        if (fabs(It_new - It) < tol * fmax(It, 1e-10)) {
            *I_trans = It_new;
            return 0; /* converged */
        }

        It = It_new;
    }

    /* Max iterations reached — may not be converged for bistable region */
    *I_trans = It;
    return -2;
}

double bistability_threshold(double lambda0, double n2, double d, double F) {
    /* Approximate threshold intensity for optical bistability.
     *
     * I_th ≈ (λ₀·ε₀·c₀)/(2π·n₂·d·F)
     *
     * For I_in > I_th, the system can exhibit bistable behavior
     * (hysteresis in the input-output curve).
     *
     * Gibbs (1985)
     */
    if (n2 <= 0.0 || d <= 0.0 || F <= 0.0) return INFINITY;

    return (lambda0 * EPS0 * C_LIGHT) / (2.0 * M_PI * n2 * d * F);
}

/* ==========================================================================
 * L8: Tunable metamaterials
 * ========================================================================== */

double varactor_tuned_resonance(double V, double V_b, double m,
                                 double omega_0_0) {
    /* C(V) = C₀ / (1 + V/V_b)^m
     *
     * ω₀(V) = 1/√(L·C(V)) = ω₀(0) · (1 + V/V_b)^(m/2)
     *
     * For an abrupt p-n junction: m = 0.5
     * For a hyperabrupt junction: m = 0.75-1.5
     *
     * Shadrivov, Morrison, Kivshar (2006) Optics Express 14, 9344
     */
    if (V_b <= 0.0) return omega_0_0;

    double V_ratio = V / V_b;

    /* Prevent negative argument */
    double base = 1.0 + V_ratio;
    if (base <= 0.0) base = 0.001;

    return omega_0_0 * pow(base, m / 2.0);
}

void graphene_conductivity(double omega, double E_F, double tau,
                            complex_scalar_t *sigma) {
    /* Kubo formula for graphene conductivity (simplified).
     *
     * At THz frequencies (ħω << 2E_F) and room temperature:
     *
     * σ_intra(ω) ≈ i·(e²·k_B·T)/(πħ²·(ω + i/τ)) · [E_F/(k_B·T) + 2·ln(e^{-E_F/(k_B·T)}+1)]
     *
     * For E_F >> k_B·T (degenerate limit):
     * σ(ω) ≈ i·(e²·E_F)/(πħ²·(ω + i/τ))
     *
     * e²/ħ ≈ 2.434×10⁻⁴ S (conductance quantum / π)
     * e²/(πħ) = 2·α·c₀·ε₀ ≈ 1/(π·12906) ??? 
     *
     * Actually e²/(4ħ) ≈ 6.08×10⁻⁵ S (von Klitzing conductance quantum),
     * so e²/(πħ) = (4/π) · e²/(4ħ) ≈ 7.74×10⁻⁵ S.
     *
     * Gusynin, Sharapov, Carbotte (2006) J. Phys.: Condens. Matter
     */
    if (!sigma) return;

    /* Physical constants */
    const double e_charge = 1.602176634e-19;  /* C */
    const double hbar = 1.054571817e-34;       /* J·s */

    if (omega <= 0.0 || tau <= 0.0) {
        *sigma = COMPLEX_MAKE(0.0, 0.0);
        return;
    }

    /* E_F in joules: E_F[eV] → E_F[J] */
    double EF_J = E_F * e_charge;

    /* σ₀ = e²·E_F/(πħ²) */
    double sigma_0 = e_charge * e_charge * EF_J / (M_PI * hbar * hbar);

    /* σ(ω) = i·σ₀/(ω + i/τ) = σ₀/(1/τ - iω) = σ₀·(1/τ + iω)/(1/τ² + ω²) */
    double inv_tau = 1.0 / tau;
    double denom = inv_tau * inv_tau + omega * omega;

    sigma->re = sigma_0 * inv_tau / denom;
    sigma->im = sigma_0 * omega / denom;
}

double vo2_permittivity_transition(double T, double T_c, double delta_T,
                                    double eps_ins, double eps_met) {
    /* VO₂ undergoes a first-order insulator-to-metal transition at T_c ≈ 340 K.
     *
     * Use a smooth sigmoid (Fermi-Dirac-like) to model the transition:
     *
     * ε(T) = ε_ins + (ε_met - ε_ins) / [1 + exp(-(T-T_c)/ΔT)]
     *
     * As T << T_c: ε → ε_ins (dielectric, transparent)
     * As T >> T_c: ε → ε_met (metallic, reflective)
     *
     * Cavalleri et al. (2001) Phys. Rev. Lett. 87, 237401
     */
    if (delta_T <= 0.0) delta_T = 1.0; /* avoid division by zero */

    double x = (T - T_c) / delta_T;
    double sigmoid = 1.0 / (1.0 + exp(-x));

    return eps_ins + (eps_met - eps_ins) * sigmoid;
}

/* ==========================================================================
 * L8: PT-symmetric metamaterials
 * ========================================================================== */

bool pt_symmetry_check(double g1, double g2) {
    /* PT symmetry requires g₁ = -g₂ (balanced gain and loss).
     * Allow a small tolerance for numerical floating-point. */
    return fabs(g1 + g2) < 1e-12 * fmax(fabs(g1), fabs(g2));
}

void pt_eigenfrequencies(double omega_0, double kappa,
                          double g1, double g2,
                          complex_scalar_t *omega_plus,
                          complex_scalar_t *omega_minus) {
    /* Eigenfrequencies of a PT-symmetric dimer:
     *
     * ω_± = ω₀ + i(g₁+g₂)/4 ± √[κ² - (g₁-g₂)²/16]
     *
     * Case analysis for the square root argument:
     *
     * 1. κ² > (g₁-g₂)²/16 (exact PT phase):
     *    → two real distinct eigenfrequencies (real ω splitting)
     *    → Im(ω_+) = Im(ω_-) = (g₁+g₂)/4
     *
     * 2. κ² = (g₁-g₂)²/16 (exceptional point):
     *    → eigenfrequencies coalesce
     *
     * 3. κ² < (g₁-g₂)²/16 (broken PT phase):
     *    → the square root becomes imaginary
     *    → the eigenfrequencies have the same real part but different imaginary parts
     *
     * Bender & Boettcher (1998) Phys. Rev. Lett. 80, 5243
     * Rüter et al. (2010) Nat. Physics 6, 192
     */
    double avg_gain = (g1 + g2) / 4.0;
    double diff_g = g1 - g2;
    double disc = kappa * kappa - diff_g * diff_g / 16.0;

    complex_scalar_t sqrt_disc;
    if (disc >= 0.0) {
        sqrt_disc = COMPLEX_MAKE(sqrt(disc), 0.0);
    } else {
        sqrt_disc = COMPLEX_MAKE(0.0, sqrt(-disc));
    }

    if (omega_plus) {
        omega_plus->re = omega_0 + sqrt_disc.re;
        omega_plus->im = avg_gain + sqrt_disc.im;
    }

    if (omega_minus) {
        omega_minus->re = omega_0 - sqrt_disc.re;
        omega_minus->im = avg_gain - sqrt_disc.im;
    }
}

double pt_exceptional_point_threshold(double kappa) {
    /* Δg_crit = 4κ
     *
     * When |g₁-g₂| = 4κ, the two eigenfrequencies coalesce at the
     * exceptional point (EP).
     */
    return 4.0 * kappa;
}

/* ==========================================================================
 * L8: Time-varying metamaterials
 * ========================================================================== */

double time_refraction_frequency(double omega_1, double eps_1, double eps_2) {
    /* Conservation of wave vector k across a temporal interface:
     *
     * k₁ = k₂  →  n₁·ω₁/c₀ = n₂·ω₂/c₀
     *
     * → ω₂ = n₁·ω₁/n₂ = ω₁·√(ε₁/ε₂)  (assuming μ=1)
     *
     * If ε₁ > ε₂: ω₂ > ω₁ (blue-shift)
     * If ε₁ < ε₂: ω₂ < ω₁ (red-shift)
     *
     * Morgenthaler (1958) IRE Trans. MTT
     * Yablonovitch (1973) Phys. Rev. Lett. 31, 877
     */
    if (eps_1 <= 0.0 || eps_2 <= 0.0) return 0.0;

    return omega_1 * sqrt(eps_1 / eps_2);
}

double parametric_gain_coefficient(double modulation_depth,
                                    double modulation_freq) {
    /* For ε(t) = ε₀·(1 + m·sin(Ωt)):
     *
     * Parametric amplification occurs when Ω ≈ 2ω₀ (degenerate pumping).
     * The exponential growth rate for the signal field amplitude is:
     *
     * g ≈ m·Ω/4  (approximate, valid for m << 1)
     *
     * The intensity grows as exp(2g·t).
     *
     * Cassidy et al. (2017) — parametric amplification in time-modulated media
     */
    if (modulation_depth < 0.0 || modulation_depth > 1.0) return 0.0;

    return modulation_depth * modulation_freq / 4.0;
}
