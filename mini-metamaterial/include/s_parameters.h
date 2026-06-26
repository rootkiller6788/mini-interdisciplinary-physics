/*
 * s_parameters.h — S-Parameter Retrieval & Transfer Matrix Method
 *
 * Reference: Nicolson & Ross (1970), Weir (1974), Smith et al. (2002, 2005),
 *            Chen et al. (2004) "Robust method to retrieve the constitutive
 *            effective parameters of metamaterials"
 *
 * Knowledge Levels: L3 (Math Structures), L5 (Computational Methods), L6 (Canonical Systems)
 *
 * The retrieval of effective parameters from scattering data is the workhorse
 * of metamaterial characterization. From measured or simulated S-parameters
 * of a planar slab, we extract n, Z, ε_eff, μ_eff.
 *
 * Key formulas (Smith et al. 2005):
 *
 *   Z = ±√[ ((1+S₁₁)² - S₂₁²) / ((1-S₁₁)² - S₂₁²) ]
 *   e^{i n k₀ d} = X ± i√(1-X²)  where X = (1 - S₁₁² + S₂₁²)/(2S₂₁)
 *   n = [Im(ln(e^{i n k₀ d})) + 2πm - i·Re(ln(e^{i n k₀ d}))] / (k₀d)
 *
 * Branch selection is the hard part: multiple branch ambiguities exist for
 * thick samples (m = 0, ±1, ±2, ...).
 */

#ifndef S_PARAMETERS_H
#define S_PARAMETERS_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L5: Transfer matrix for a planar metamaterial slab
 *
 * The transfer matrix T relates the tangential fields on the two sides:
 *
 *   [E(z=0)]   [T₁₁  T₁₂] [E(z=d)]
 *   [H(z=0)] = [T₂₁  T₂₂] [H(z=d)]
 *
 * For a homogeneous slab:
 *   T₁₁ = T₂₂ = cos(n·k₀·d)
 *   T₁₂ = -i·Z·sin(n·k₀·d)
 *   T₂₁ = -i·(1/Z)·sin(n·k₀·d)
 *
 * S-parameters from transfer matrix:
 *   S₁₁ = (T₁₁ - T₂₂ + i·T₁₂/Z₀ - i·Z₀·T₂₁) / Δ
 *   S₂₁ = 2 / Δ
 *   where Δ = T₁₁ + T₂₂ + i·T₁₂/Z₀ + i·Z₀·T₂₁
 * ========================================================================== */

/**
 * Transfer matrix of a homogeneous metamaterial slab of thickness d.
 *
 * @param n       Complex refractive index of the slab
 * @param Z       Complex wave impedance of the slab
 * @param d       Slab thickness [m]
 * @param omega   Angular frequency [rad/s]
 * @param T11,T12,T21,T22  Output: transfer matrix elements
 *
 * Theorem: Born & Wolf §1.6, transfer matrix formalism
 * Complexity: O(1)
 */
void transfer_matrix_slab(refractive_index_t n, wave_impedance_t Z,
                           double d, double omega,
                           complex_scalar_t *T11, complex_scalar_t *T12,
                           complex_scalar_t *T21, complex_scalar_t *T22);

/**
 * Compute 2-port S-parameters from a transfer matrix.
 *
 * @param T11,T12,T21,T22  Transfer matrix elements
 * @param Z0_param         Reference impedance (typically Z₀_VACUUM = 377 Ω)
 * @param sp               Output: S-parameters
 *
 * Theorem: Pozar "Microwave Engineering" §4.3
 */
void transfer_to_s_params(complex_scalar_t T11, complex_scalar_t T12,
                           complex_scalar_t T21, complex_scalar_t T22,
                           double Z0_param, s_params_2port_t *sp);

/**
 * Cascade two transfer matrices: T_total = T_A · T_B.
 *
 * For multilayer metamaterial stacks.
 *
 * @param T_A, T_B  Input transfer matrices
 * @param T_out     Output: cascaded matrix
 *
 * Complexity: O(1)
 */
void cascade_transfer_matrices(
    complex_scalar_t Ta11, complex_scalar_t Ta12,
    complex_scalar_t Ta21, complex_scalar_t Ta22,
    complex_scalar_t Tb11, complex_scalar_t Tb12,
    complex_scalar_t Tb21, complex_scalar_t Tb22,
    complex_scalar_t *Tc11, complex_scalar_t *Tc12,
    complex_scalar_t *Tc21, complex_scalar_t *Tc22);

/* ==========================================================================
 * L5: Nicolson-Ross-Weir (NRW) retrieval algorithm
 *
 * The NRW method extracts ε and μ from S₁₁ and S₂₁ measurements.
 *
 * Algorithm (Nicolson & Ross 1970):
 *   1. V₁ = S₂₁ + S₁₁
 *   2. V₂ = S₂₁ - S₁₁
 *   3. Γ = X ± √(X²-1)  where X = (1 - V₁·V₂) / (V₁ - V₂)
 *      Choose |Γ| ≤ 1 for passive media.
 *   4. T = (V₁ - Γ) / (1 - V₁·Γ)
 *   5. n = i·ln(T) / (k₀·d)
 *   6. Z = Z₀·(1+Γ)/(1-Γ)
 *   7. ε = n/Z,  μ = n·Z
 *
 * Branch ambiguity: Im(ln(T)) = φ ± 2πm. For thin samples (d < λ_eff/2),
 * the principal branch (m=0) is typically correct.
 * ========================================================================== */

/**
 * Nicolson-Ross-Weir retrieval of effective parameters from S-parameters.
 *
 * Assumes a thin sample (d < λ/4) so that the m=0 branch is correct.
 * For thicker samples, use nrw_with_branch_correction().
 *
 * @param sp         Measured 2-port S-parameters
 * @param thickness  Sample thickness [m]
 * @param frequency  Measurement frequency [Hz]
 * @param result     Output: retrieved effective parameters
 * @return           0 on success, -1 if physically invalid (|Γ|>1 for passive),
 *                   -2 if degenerate (V₁-V₂ ≈ 0)
 *
 * Theorem: Nicolson & Ross (1970) IEEE Trans. IM-19, 377
 *          Weir (1974) Proc. IEEE 62, 33
 * Complexity: O(1)
 */
int nrw_retrieval(const s_params_2port_t *sp, double thickness,
                  double frequency, retrieved_params_t *result);

/**
 * NRW retrieval with explicit branch selection.
 *
 * @param sp         S-parameters
 * @param thickness  Sample thickness [m]
 * @param frequency  Frequency [Hz]
 * @param branch_m   Branch index m (integer, typically 0 for thin samples)
 * @param result     Output: retrieved parameters
 * @return           0 on success, negative on error
 */
int nrw_retrieval_branch(const s_params_2port_t *sp, double thickness,
                         double frequency, int branch_m,
                         retrieved_params_t *result);

/**
 * Phase unwrapping for NRW branch selection.
 *
 * For a sequence of frequencies, track the phase of the transmission
 * coefficient T to select the correct branch at each frequency.
 *
 * @param frequencies  Array of frequencies [Hz]
 * @param sp_array     Array of corresponding S-parameters
 * @param n_freqs      Number of frequency points
 * @param thickness    Sample thickness [m]
 * @param results      Output: retrieved parameters at each frequency
 * @return             0 on success
 *
 * Theorem: Chen et al. (2004) Phys. Rev. E 70, 016608
 * Complexity: O(N) where N = n_freqs
 */
int nrw_phase_unwrapped(const double *frequencies,
                         const s_params_2port_t *sp_array,
                         int n_freqs, double thickness,
                         retrieved_params_t *results);

/* ==========================================================================
 * L5: Direct inversion method (Smith et al. 2005)
 *
 * An alternative to NRW that avoids the intermediate Γ and T calculations.
 *
 * From S-parameters directly:
 *   Z = ±√[ ((1+S₁₁)²-S₂₁²) / ((1-S₁₁)²-S₂₁²) ]
 *
 *   e^{i·n·k₀·d} = X ± i√(1-X²)
 *   where X = (1 - S₁₁² + S₂₁²) / (2·S₂₁)
 *
 * Then n = [-i·ln(e^{i·n·k₀·d})] / (k₀·d)
 * ========================================================================== */

/**
 * Smith retrieval method — extract n and Z directly from S-parameters.
 *
 * @param sp         S-parameters
 * @param thickness  Sample thickness [m]
 * @param frequency  Measurement frequency [Hz]
 * @param result     Output: retrieved parameters
 * @return           0 on success, -1 on physically invalid results
 *
 * Theorem: Smith, Vier, Koschny, Soukoulis (2005) Phys. Rev. E 71, 036617
 */
int smith_retrieval(const s_params_2port_t *sp, double thickness,
                    double frequency, retrieved_params_t *result);

/* ==========================================================================
 * L5: Impedance matching condition
 *
 * For zero reflection at an interface, the wave impedances must match:
 *
 *   Z_in = Z₀ (or Z₁ = Z₂ for general interface)
 *
 * For a grounded slab (backed by PEC):
 *   Z_in = i·Z·tan(n·k₀·d)
 *   Reflection: Γ = (Z_in - Z₀) / (Z_in + Z₀)
 *
 * Perfect absorption occurs when Z_in = Z₀ (impedance matching).
 * ========================================================================== */

/**
 * Input impedance of a grounded metamaterial slab.
 *
 * Z_in = i·Z·tan(n·k₀·d)
 *
 * @param Z       Complex wave impedance of material
 * @param n       Complex refractive index
 * @param d       Slab thickness [m]
 * @param omega   Frequency [rad/s]
 * @return        Input impedance at the front face [Ω]
 */
complex_scalar_t input_impedance_grounded(complex_scalar_t Z,
                                           complex_scalar_t n,
                                           double d, double omega);

/**
 * Input impedance of a slab backed by a medium of impedance Z_back.
 *
 * Z_in = Z·(Z_back - i·Z·tan(n·k₀·d)) / (Z - i·Z_back·tan(n·k₀·d))
 *
 * @param Z        Wave impedance of slab
 * @param n        Refractive index of slab
 * @param d        Slab thickness [m]
 * @param omega    Frequency [rad/s]
 * @param Z_back   Backing medium impedance (Z₀ for transmission, 0 for PEC) [Ω]
 * @return         Input impedance [Ω]
 *
 * Theorem: Transmission line theory (Pozar §2.3), generalized for metamaterials
 */
complex_scalar_t input_impedance_general(complex_scalar_t Z,
                                          complex_scalar_t n,
                                          double d, double omega,
                                          complex_scalar_t Z_back);

/**
 * Reflection coefficient at an interface between two impedances.
 *
 * Γ = (Z₂ - Z₁) / (Z₂ + Z₁)
 *
 * @param Z1  Impedance of medium 1
 * @param Z2  Impedance of medium 2
 * @return    Complex reflection coefficient Γ
 */
complex_scalar_t reflection_coefficient(complex_scalar_t Z1,
                                         complex_scalar_t Z2);

/**
 * Absorptance from S-parameters: A = 1 - |S₁₁|² - |S₂₁|²
 *
 * For a metal-backed absorber (S₂₁ ≈ 0): A ≈ 1 - |S₁₁|²
 *
 * @param sp  S-parameters
 * @return    Absorptance (0 ≤ A ≤ 1 for passive media)
 */
double absorptance_from_s_params(const s_params_2port_t *sp);

/* ==========================================================================
 * L5: Retrieval validation — passivity and causality checks
 * ========================================================================== */

/**
 * Passivity check: for passive media at ω > 0:
 *   ε"(ω) ≥ 0,  μ"(ω) ≥ 0
 *
 * Also: Im(n) ≥ 0 (wave decays, not amplifies)
 *
 * @param eps  Effective permittivity
 * @param mu   Effective permeability
 * @return     true if passivity conditions are satisfied
 */
bool passivity_check(complex_scalar_t eps, complex_scalar_t mu);

/**
 * Causality check via Kramers-Kronig consistency.
 *
 * For retrieved ε(ω) and μ(ω) at frequency ω, verify that the real and
 * imaginary parts are consistent with the Kramers-Kronig relations.
 * This is a single-frequency check using the local slope test:
 *   dε'/dω and dε"/dω have consistent signs with the resonance model.
 *
 * @param eps  Permittivity at ω
 * @param mu   Permeability at ω
 * @return     true if consistent with causality
 */
bool causality_consistency_check(complex_scalar_t eps,
                                  complex_scalar_t mu);

/**
 * Calculate the absorption cross-section efficiency from S-parameters.
 *
 * Q_abs = A / (geometric cross-section area)
 *
 * @param sp      S-parameters
 * @param area    Geometric area of the metamaterial sample [m²]
 * @param lambda  Wavelength [m]
 * @return        Absorption efficiency
 */
double absorption_efficiency(const s_params_2port_t *sp,
                              double area, double lambda);

#endif /* S_PARAMETERS_H */
