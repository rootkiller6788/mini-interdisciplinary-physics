/*
 * nonlinear_meta.h — Nonlinear & Tunable Metamaterials
 *
 * Reference: Lapine, Shadrivov, Kivshar (2014) "Colloquium: Nonlinear metamaterials",
 *            Zheludev & Kivshar (2012) "From metamaterials to metadevices",
 *            Boardman et al. (2011) "Active and tunable metamaterials"
 *
 * Knowledge Levels: L8 (Advanced Topics)
 *
 * Nonlinear metamaterials incorporate elements with field-dependent
 * responses, enabling:
 *   - Intensity-dependent refractive index (Kerr effect)
 *   - Bistability and switching
 *   - Frequency conversion (harmonic generation)
 *   - Self-action effects (self-focusing, solitons)
 *   - Tunable metamaterials via external control (electrical, optical, thermal)
 */

#ifndef NONLINEAR_META_H
#define NONLINEAR_META_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L8: Kerr nonlinearity in metamaterials
 *
 * The Kerr effect gives an intensity-dependent refractive index:
 *   n = n₀ + n₂·I   where I = optical intensity [W/m²]
 *
 * or equivalently in terms of the third-order susceptibility χ⁽³⁾:
 *   ε = ε_linear + χ⁽³⁾|E|²
 *
 * In metamaterials, exotic regimes arise:
 *   - Giant nonlinearity near resonances (enhanced local fields)
 *   - Sign reversal of n₂ in DNG media
 *   - Nonlinearity engineering via inclusion design
 * ========================================================================== */

/**
 * Kerr-modified refractive index.
 *
 * n = n₀ + n₂·I
 *
 * @param n_linear  Linear refractive index
 * @param n2        Kerr coefficient [m²/W]
 * @param intensity Optical intensity I [W/m²]
 * @return          Intensity-dependent refractive index
 *
 * Theorem: Kerr (1875) — intensity-dependent refractive index
 */
double kerr_refractive_index(double n_linear, double n2, double intensity);

/**
 * Third-order susceptibility from Kerr coefficient.
 *
 * In SI units: n₂ = (3/4)·χ⁽³⁾' / (ε₀·c₀·n₀²)
 *
 * where χ⁽³⁾ = χ⁽³⁾' + i·χ⁽³⁾" is the third-order susceptibility.
 *
 * @param chi3_real  Real part of χ⁽³⁾ [m²/V²]
 * @param chi3_imag  Imaginary part of χ⁽³⁾ [m²/V²]
 * @param n0         Linear refractive index
 * @return           Kerr coefficient n₂ [m²/W]
 *
 * Theorem: Boyd "Nonlinear Optics" §4.1 (2008, 3rd ed.)
 */
double chi3_to_kerr_n2(double chi3_real, double chi3_imag, double n0);

/**
 * Two-photon absorption coefficient from χ⁽³⁾.
 *
 * β_TPA = (3ω/2ε₀·c₀²·n₀²)·χ⁽³⁾"
 *
 * @param chi3_imag  Imaginary part of χ⁽³⁾ [m²/V²]
 * @param omega      Angular frequency [rad/s]
 * @param n0         Linear refractive index
 * @return           TPA coefficient β [m/W]
 *
 * Theorem: Sheik-Bahae et al. (1991) IEEE JQE
 */
double two_photon_absorption_coeff(double chi3_imag, double omega, double n0);

/**
 * Effective nonlinear susceptibility enhancement in metamaterials.
 *
 * Near the SRR resonance, the local magnetic field can be enhanced
 * by a factor Q (quality factor), leading to a giant effective
 * nonlinear susceptibility:
 *
 *   χ_eff⁽³⁾ ≈ χ_bulk⁽³⁾ · Q⁴
 *
 * @param chi3_bulk  Bulk material χ⁽³⁾
 * @param Q_factor   Local field enhancement (≈ resonance Q)
 * @return           Enhanced effective χ_eff⁽³⁾
 *
 * Theorem: Lapine et al. (2014) — enhanced nonlinearity in metamaterials
 */
double enhanced_chi3(double chi3_bulk, double Q_factor);

/* ==========================================================================
 * L8: Optical bistability in nonlinear metamaterials
 *
 * A nonlinear Fabry-Perot cavity (or a DNG slab with feedback) can
 * exhibit bistability: two stable output states for the same input.
 *
 * The transmitted intensity I_T vs incident intensity I_0:
 *   I_T / I_0 = T₀ / [1 + F·sin²(δ₀ + γ·I_T)]
 *
 * where δ₀ = 2π·n₀·d/λ₀ is the linear phase detuning,
 *       γ = 2π·n₂·d/λ₀ is the nonlinear phase shift per unit intensity,
 *       F = 4R/(1-R)² is the finesse factor.
 * ========================================================================== */

/**
 * Nonlinear Fabry-Perot transmission (bistability equation).
 *
 * @param I_in      Incident intensity [W/m²]
 * @param I_trans   Transmitted intensity [W/m²] (solved self-consistently)
 * @param R         Mirror reflectance (per face, assumed equal)
 * @param delta_0   Linear cavity detuning δ₀ = 2π·n₀·d/λ₀ [rad]
 * @param gamma_nl  Nonlinear phase shift coefficient γ [m²/W]
 * @param max_iter  Maximum iterations for self-consistent solution
 * @param tol       Convergence tolerance
 * @return          0 if converged, -1 if no solution found
 *
 * Theorem: Gibbs "Optical Bistability" (1985)
 *          Lapine et al. (2014) for metamaterial bistability
 * Complexity: O(max_iter)
 */
int optical_bistability_transmission(double I_in, double *I_trans,
                                      double R, double delta_0,
                                      double gamma_nl,
                                      int max_iter, double tol);

/**
 * Bistability threshold intensity.
 *
 * I_th = (λ₀·ε₀·c₀) / (2π·n₂·d·F)  [approximate]
 *
 * @param lambda0   Wavelength [m]
 * @param n2        Kerr coefficient [m²/W]
 * @param d         Cavity/slab thickness [m]
 * @param F         Finesse factor F = 4R/(1-R)²
 * @return          Threshold intensity for bistability [W/m²]
 */
double bistability_threshold(double lambda0, double n2, double d, double F);

/* ==========================================================================
 * L8: Tunable metamaterials
 *
 * Metamaterial properties can be tuned by external stimuli:
 *   - Varactor-loaded SRRs (voltage-tuned capacitance → ω₀(V))
 *   - Liquid crystal infiltration (field-tuned n_LC)
 *   - Phase-change materials (VO₂, GST — thermal switching)
 *   - Graphene conductivity tuning (Fermi level control via gate voltage)
 *   - Photoexcitation of semiconductor islands
 * ========================================================================== */

/**
 * Varactor-tuned SRR resonance frequency.
 *
 * With a voltage-dependent capacitance C(V) = C₀/(1 + V/V_b)^m:
 *   ω₀(V) = ω₀(0)·(1 + V/V_b)^(m/2)
 *
 * @param V         Applied bias voltage [V]
 * @param V_b       Built-in potential [V]
 * @param m         Grading coefficient (m=0.5 for abrupt junction)
 * @param omega_0_0 Zero-bias resonance frequency [rad/s]
 * @return          Voltage-tuned resonance frequency [rad/s]
 *
 * Theorem: Shadrivov et al. (2006) — tunable SRR metamaterials
 */
double varactor_tuned_resonance(double V, double V_b, double m,
                                 double omega_0_0);

/**
 * Graphene conductivity (Kubo formula, simplified for THz).
 *
 * At THz frequencies and room temperature:
 *   σ(ω) ≈ i·(e²·E_F)/(πħ²·(ω + i/τ))
 *
 * where E_F is the Fermi energy, τ is the relaxation time.
 *
 * @param omega    Angular frequency [rad/s]
 * @param E_F      Fermi energy [eV]
 * @param tau      Relaxation time [s]
 * @param sigma    Output: complex conductivity [S]
 *
 * Theorem: Gusynin, Sharapov, Carbotte (2006) — graphene conductivity
 */
void graphene_conductivity(double omega, double E_F, double tau,
                            complex_scalar_t *sigma);

/**
 * VO₂ phase transition: effective permittivity as a function of temperature.
 *
 * VO₂ undergoes an insulator-to-metal transition at ~340 K.
 * The permittivity changes from dielectric (ε ≈ 9) to metallic (ε < 0).
 *
 * @param T          Temperature [K]
 * @param T_c        Critical temperature (≈ 340 K) [K]
 * @param delta_T    Transition width [K]
 * @param eps_ins    Insulating-phase permittivity
 * @param eps_met    Metallic-phase permittivity
 * @return           Effective permittivity at temperature T
 *
 * Theorem: Cavalleri et al. (2001) Phys. Rev. Lett. 87, 237401
 */
double vo2_permittivity_transition(double T, double T_c, double delta_T,
                                    double eps_ins, double eps_met);

/* ==========================================================================
 * L8: PT-symmetric metamaterials
 *
 * Parity-Time (PT) symmetric systems have balanced gain and loss.
 * In optics/metamaterials, this requires:
 *   ε(x) = ε*(-x)   (complex conjugate under parity)
 *
 * PT-symmetric systems exhibit:
 *   - Exceptional points (EP) where eigenmodes coalesce
 *   - Unidirectional invisibility
 *   - Loss-induced transparency
 *   - Single-mode lasing
 * ========================================================================== */

/**
 * PT-symmetry condition check for a pair of coupled resonators.
 *
 * Two coupled resonators with gains/losses g₁, g₂ and coupling κ:
 * The system is PT-symmetric if g₁ = -g₂ (balanced gain/loss).
 *
 * The eigenfrequencies are:
 *   ω_± = ω₀ + i(g₁+g₂)/4 ± √[κ² - (g₁-g₂)²/16]
 *
 * @param g1       Gain/loss coefficient of resonator 1 [rad/s]
 * @param g2       Gain/loss coefficient of resonator 2 [rad/s]
 * @return         true if PT-symmetric (g₁ ≈ -g₂)
 *
 * Theorem: Bender & Boettcher (1998) Phys. Rev. Lett. 80, 5243
 *          Rüter et al. (2010) Nat. Physics 6, 192 — experimental PT optics
 */
bool pt_symmetry_check(double g1, double g2);

/**
 * PT-symmetric coupled resonator eigenfrequencies.
 *
 * ω_± = ω₀ + i·(g₁+g₂)/4 ± √[κ² - (g₁-g₂)²/16]
 *
 * The exceptional point occurs when |g₁-g₂| = 4κ.
 *
 * @param omega_0  Bare resonance frequency [rad/s]
 * @param kappa    Coupling coefficient [rad/s]
 * @param g1, g2   Gain/loss coefficients [rad/s]
 * @param omega_plus  Output: ω_+
 * @param omega_minus Output: ω_-
 *
 * Complexity: O(1)
 */
void pt_eigenfrequencies(double omega_0, double kappa,
                          double g1, double g2,
                          complex_scalar_t *omega_plus,
                          complex_scalar_t *omega_minus);

/**
 * Exceptional point condition for PT-symmetric dimers.
 *
 * The EP occurs when the discriminant vanishes:
 *   |g₁ - g₂| = 4κ
 *
 * At the EP, the two eigenfrequencies and eigenvectors coalesce.
 *
 * @param kappa   Coupling coefficient [rad/s]
 * @return        Critical gain/loss difference Δg_crit = 4κ
 */
double pt_exceptional_point_threshold(double kappa);

/* ==========================================================================
 * L8: Time-varying metamaterials
 *
 * When the material parameters ε(t), μ(t) vary in time, new phenomena emerge:
 *   - Frequency conversion (time-refraction)
 *   - Parametric amplification
 *   - Non-reciprocity without magnetic bias
 *   - Effective "temporal" metamaterials
 * ========================================================================== */

/**
 * Time-refraction: frequency shift due to a sudden change in refractive index.
 *
 * When ε changes from ε₁ to ε₂ instantaneously:
 *   ω₂/ω₁ = √(ε₁/ε₂)    (conservation of k-vector)
 *
 * @param omega_1   Initial frequency [rad/s]
 * @param eps_1     Initial permittivity
 * @param eps_2     Final permittivity
 * @return          New frequency ω₂ [rad/s]
 *
 * Theorem: Morgenthaler (1958), Yablonovitch (1973) — time-refraction
 *          Caloz & Deck-Léger (2020) — temporal metamaterials
 */
double time_refraction_frequency(double omega_1, double eps_1, double eps_2);

/**
 * Parametric gain in a time-modulated medium.
 *
 * For ε(t) = ε₀·(1 + m·sin(Ωt)), with modulation depth m,
 * parametric amplification occurs when Ω ≈ 2ω₀ (degenerate case).
 * The exponential gain coefficient is:
 *
 *   g_parametric ≈ (m·Ω)/(4)  [approximate, near resonance]
 *
 * @param modulation_depth  m (0 to 1)
 * @param modulation_freq   Ω [rad/s]
 * @return                  Exponential gain coefficient [1/s]
 */
double parametric_gain_coefficient(double modulation_depth,
                                    double modulation_freq);

#endif /* NONLINEAR_META_H */
