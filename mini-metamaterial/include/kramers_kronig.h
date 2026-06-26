/*
 * kramers_kronig.h — Causality & Kramers-Kronig Relations for Metamaterials
 *
 * Reference: Kramers (1927), Kronig (1926), Landau & Lifshitz Vol. 8 §62,
 *            Jackson "Classical Electrodynamics" §7.10,
 *            Smith et al. (2005) for metamaterial-specific application
 *
 * Knowledge Levels: L2 (Core Concepts), L4 (Fundamental Laws), L5 (Computational Methods)
 *
 * The Kramers-Kronig (KK) relations are a direct consequence of causality:
 * the polarization P(t) cannot precede the applied field E(t). In the
 * frequency domain, this implies that the real and imaginary parts of
 * the susceptibility χ(ω) = χ'(ω) + iχ"(ω) [and hence ε(ω), μ(ω)] are
 * Hilbert transforms of each other.
 *
 * KK relations for permittivity ε(ω) = ε'(ω) + iε"(ω):
 *
 *   ε'(ω) - ε_∞ = (2/π) · P ∫₀^∞ [ω'ε"(ω') / (ω'² - ω²)] dω'
 *
 *   ε"(ω) = -(2ω/π) · P ∫₀^∞ [(ε'(ω') - ε_∞) / (ω'² - ω²)] dω'
 *
 * where P denotes the Cauchy principal value integral.
 *
 * For metamaterials, KK provides:
 *   1. A consistency check on retrieved effective parameters
 *   2. A bound on achievable negative-index bandwidth
 *   3. The fundamental loss-dispersion tradeoff
 */

#ifndef KRAMERS_KRONIG_H
#define KRAMERS_KRONIG_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L4: Kramers-Kronig relations for ε(ω) = ε'(ω) + iε"(ω)
 *
 * The fundamental result of causality:
 *   ε(ω) - ε_∞ has no poles in the upper half-plane of complex ω
 *   → real and imaginary parts are Hilbert transforms
 * ========================================================================== */

/**
 * Compute ε'(ω) from ε"(ω) via the Kramers-Kronig integral.
 *
 * ε'(ω) = ε_∞ + (2/π) ∫₀^∞ [ω'ε"(ω') / (ω'² - ω²)] dω'
 *
 * Numerical integration uses a trapezoidal rule with singularity
 * subtraction at ω' = ω (Cauchy principal value).
 *
 * @param omega       Frequency of interest [rad/s]
 * @param eps_inf     High-frequency limit ε_∞
 * @param omegas      Array of frequencies ω' [rad/s] (sorted)
 * @param eps_imag    Array of ε"(ω') values
 * @param n_points    Number of frequency points (should be dense near ω)
 * @return            Real part ε'(ω)
 *
 * Theorem: Kramers (1927), Kronig (1926) — dispersion relations
 * Complexity: O(N) per evaluation
 *
 * Precondition: omegas must be sorted in ascending order
 */
double kramers_kronig_eps_real(double omega, double eps_inf,
                                const double *omegas,
                                const double *eps_imag,
                                int n_points);

/**
 * Compute ε"(ω) from ε'(ω) via the inverse Kramers-Kronig integral.
 *
 * ε"(ω) = -(2ω/π) ∫₀^∞ [(ε'(ω') - ε_∞) / (ω'² - ω²)] dω'
 *
 * @param omega       Frequency of interest [rad/s]
 * @param eps_inf     High-frequency limit ε_∞
 * @param omegas      Array of frequencies [rad/s]
 * @param eps_real    Array of ε'(ω') values
 * @param n_points    Number of frequency points
 * @return            Imaginary part ε"(ω)
 *
 * Complexity: O(N)
 */
double kramers_kronig_eps_imag(double omega, double eps_inf,
                                const double *omegas,
                                const double *eps_real,
                                int n_points);

/**
 * Sum-rule check from Kramers-Kronig.
 *
 * The f-sum rule (Thomas-Reiche-Kuhn):
 *   ∫₀^∞ ω·ε"(ω) dω = (π/2)·ω_p²
 *
 * where ω_p is the plasma frequency. This provides a consistency
 * check for retrieved effective parameters.
 *
 * @param omegas     Frequency array [rad/s]
 * @param eps_imag   ε"(ω) array
 * @param n_points   Number of points
 * @return           Computed integral value (should equal π·ω_p²/2)
 *
 * Theorem: Altarelli, Dexter, Nussenzveig, Smith (1972) Phys. Rev. B 6, 4502
 * Complexity: O(N)
 */
double f_sum_rule(const double *omegas, const double *eps_imag, int n_points);

/* ==========================================================================
 * L4: Causality bounds on negative-index bandwidth
 *
 * Kramers-Kronig imposes a fundamental tradeoff between the strength of
 * dispersion (dn'/dω, needed for negative index) and the unavoidable loss
 * (n" > 0). This limits the bandwidth over which a low-loss negative
 * refractive index can be achieved.
 *
 * Stockman (2007) derived a bound:
 *   Δω/ω₀ ≤ FOM^{-1} for narrowband DNG operation
 * ========================================================================== */

/**
 * Minimum achievable loss for a given dispersion strength.
 *
 * From KK, the ratio of loss to dispersion gradient is bounded:
 *   ε"(ω) / (dε'/dω) ≥ something related to the bandwidth
 *
 * This function computes the KK-consistent minimum ε" for a Lorentz
 * oscillator with given parameters at frequency ω.
 *
 * @param omega      Operating frequency [rad/s]
 * @param omega_0    Resonance frequency [rad/s]
 * @param omega_p    Plasma frequency [rad/s]
 * @param gamma      Damping [rad/s]
 * @return           Predicted ε"(ω) from the Lorentz model
 *
 * Theorem: Lorentz oscillator + KK consistency
 */
double lorentz_loss_from_dispersion(double omega, double omega_0,
                                     double omega_p, double gamma);

/**
 * Bandwidth bound for a negative-index metamaterial.
 *
 * For a DNG material operating near resonance, the fractional bandwidth
 * over which Re(n) < 0 and Im(n) is acceptably small is bounded by:
 *
 *   Δω/ω₀ ≲ (ω_p/ω₀)² · (1/Q)
 *
 * where Q = ω₀/γ is the quality factor.
 *
 * @param omega_0  Resonance frequency [rad/s]
 * @param omega_p  Plasma frequency [rad/s]
 * @param gamma    Damping [rad/s]
 * @param loss_threshold  Maximum acceptable n" for the bandwidth
 * @return         Achievable fractional bandwidth Δω/ω₀
 *
 * Theorem: Stockman (2007) Phys. Rev. Lett. 98, 177404
 *          The causality-based bound on negative-index bandwidth
 */
double dng_bandwidth_bound(double omega_0, double omega_p,
                            double gamma, double loss_threshold);

/* ==========================================================================
 * L4: Realizability condition for passive metamaterials
 *
 * For any passive medium, causality requires:
 *   1. ε"(ω) ≥ 0, μ"(ω) ≥ 0  for ω > 0  (passivity)
 *   2. ε'(ω) → 1, μ'(ω) → 1  as ω → ∞  (inertia)
 *   3. ε(ω) has no poles in the upper half-plane
 *   4. ε' and ε" satisfy KK relations
 * ========================================================================== */

/**
 * Check if effective parameters satisfy the asymptotic limit.
 *
 * As ω → ∞: ε(ω) → ε_∞, μ(ω) → μ_∞
 * For vacuum-like high-frequency behavior: ε_∞ ≈ 1, μ_∞ ≈ 1.
 *
 * @param eps       Effective permittivity
 * @param eps_inf   Expected high-frequency limit
 * @param tolerance Allowed deviation
 * @return          true if |ε - ε_∞| < tolerance
 */
bool asymptotic_check(complex_scalar_t eps, double eps_inf, double tolerance);

/**
 * KK consistency check: verify that ε'(ω_n) and ε"(ω_n) are
 * approximately consistent across a frequency grid.
 *
 * Compares the directly computed ε' with the KK-predicted ε'
 * at a probe frequency.
 *
 * @param probe_omega  Frequency at which to check [rad/s]
 * @param eps_inf      ε_∞
 * @param omegas       Frequency grid
 * @param eps_vals     Complex permittivity values (ε'+iε")
 * @param n_points     Number of grid points
 * @param tolerance    Maximum allowed relative error
 * @return             true if |ε'_direct - ε'_KK|/|ε'_direct| < tolerance
 *
 * Complexity: O(N)
 */
bool kk_consistency_verify(double probe_omega, double eps_inf,
                            const double *omegas,
                            const complex_scalar_t *eps_vals,
                            int n_points, double tolerance);

/**
 * Causality penalty function for parameter retrieval optimization.
 *
 * Returns a penalty > 0 if the retrieved parameters violate KK.
 * This can be used as a regularization term in fitting algorithms.
 *
 * @param omegas      Frequency grid
 * @param eps_vals    Retrieved complex permittivity
 * @param n_points    Number of points
 * @param eps_inf     ε_∞
 * @return            KK violation penalty (0 = perfect consistency)
 *
 * Complexity: O(N²)
 */
double kk_violation_penalty(const double *omegas,
                             const complex_scalar_t *eps_vals,
                             int n_points, double eps_inf);

/* ==========================================================================
 * L5: Numerical Hilbert transform for discrete data
 *
 * The Hilbert transform relates the real and imaginary parts:
 *   H{f}(x) = (1/π) P ∫_{-∞}^{∞} f(y)/(x-y) dy
 *
 * Efficient computation via FFT: H{f} = IFFT( i·sgn(k)·FFT(f) )
 * ========================================================================== */

/**
 * Discrete Hilbert transform using direct convolution.
 *
 * Computes H{ε"}(ω_i) ≈ ε'(ω_i) - ε_∞ at a set of frequency points.
 *
 * @param n          Number of frequency points
 * @param omega      Frequency array [rad/s]
 * @param f_imag     Input: imaginary part values (ε")
 * @param f_real     Output: Hilbert transform (real part, ε'-ε_∞)
 *
 * Complexity: O(N²) — use for N ≤ 1000; larger sets need FFT
 */
void discrete_hilbert_transform(int n, const double *omega,
                                 const double *f_imag, double *f_real);

/**
 * Log-Hilbert transform for minimum-phase systems.
 *
 * If the transfer function H(ω) is minimum-phase (no zeros in UHP),
 * then ln|H(ω)| and arg[H(ω)] are Hilbert transforms:
 *
 *   arg[H(ω)] = -H{ ln|H| }(ω)
 *
 * This is useful for S-parameter phase retrieval from magnitude-only
 * measurements.
 *
 * @param n            Number of frequency points
 * @param omega        Frequency array [rad/s]
 * @param ln_magnitude ln|S₂₁(ω)| array
 * @param phase        Output: reconstructed phase [rad]
 *
 * Complexity: O(N²)
 */
void minimum_phase_reconstruction(int n, const double *omega,
                                   const double *ln_magnitude,
                                   double *phase);

#endif /* KRAMERS_KRONIG_H */
