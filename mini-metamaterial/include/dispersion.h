/*
 * dispersion.h — Dispersion, Negative Refraction & Generalized Laws
 *
 * Reference: Veselago (1968), Pendry (2000), Smith et al. (2004),
 *            Yu et al. (2011) "Generalized Snell's Law",
 *            Engheta & Ziolkowski (2006)
 *
 * Knowledge Levels: L1 (Definitions), L2 (Core Concepts), L4 (Fundamental Laws),
 *                   L6 (Canonical Systems)
 *
 * Metamaterials derive their exotic properties from engineered dispersion.
 * This module covers:
 *   - Dispersion relations (ω vs k diagram)
 *   - Negative refraction and backward waves
 *   - Generalized Snell's law for metasurfaces
 *   - Hyperbolic dispersion regimes
 *   - Phase and group velocities in anomalous media
 */

#ifndef DISPERSION_H
#define DISPERSION_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L1: Refractive index from material parameters
 *
 * n = ±√(ε·μ)
 *
 * The sign choice is dictated by the passivity condition:
 * For passive media (ε">0, μ">0): Re(n) takes the negative sign when
 * both Re(ε) < 0 and Re(μ) < 0 simultaneously.
 * ========================================================================== */

/**
 * Compute complex refractive index n = √(ε·μ).
 *
 * Branch cut choice following Veselago (1968) and Ziolkowski & Heyman (2001):
 *   If Re(ε)<0, Re(μ)<0, and the medium is passive → Re(n) < 0
 *   Otherwise → Re(n) > 0
 *
 * @param eps  Complex permittivity
 * @param mu   Complex permeability
 * @return     Complex refractive index n = n' + i n"
 *
 * Theorem: Veselago (1968) — left-handed materials
 * Complexity: O(1)
 */
refractive_index_t refractive_index_from_eps_mu(complex_scalar_t eps,
                                                  complex_scalar_t mu);

/**
 * Compute wave impedance Z = √(μ/ε).
 *
 * For a plane wave in a homogeneous medium: Z = E/H = √(μ/ε)
 *
 * @param eps  Complex permittivity
 * @param mu   Complex permeability
 * @return     Wave impedance [Ω]
 */
wave_impedance_t wave_impedance_from_eps_mu(complex_scalar_t eps,
                                              complex_scalar_t mu);

/* ==========================================================================
 * L4: Backward wave condition
 *
 * In DNG media, the Poynting vector S = E×H is antiparallel to the
 * wave vector k (phase velocity). This is the defining feature of
 * left-handed materials.
 *
 * Dot product test: S·k < 0 → backward wave
 *
 * Equivalently: group velocity v_g = dω/dk is opposite to phase velocity v_p.
 * ========================================================================== */

/**
 * Check if a medium supports backward wave propagation at given frequency.
 * Condition: Re(ε) < 0 AND Re(μ) < 0 → backward wave (DNG medium).
 *
 * @param eps  Complex permittivity at frequency ω
 * @param mu   Complex permeability at frequency ω
 * @return     true if backward wave, false if forward wave
 *
 * Theorem: Veselago (1968), backward wave in DNG media
 */
bool is_backward_wave(complex_scalar_t eps, complex_scalar_t mu);

/**
 * Compute the Poynting vector direction indicator.
 * S·k sign: negative for DNG, positive for DPS.
 *
 * @param eps  Complex permittivity
 * @param mu   Complex permeability
 * @return     -1.0 for backward wave, +1.0 for forward wave, 0 for evanescent
 */
double poynting_k_dot_sign(complex_scalar_t eps, complex_scalar_t mu);

/* ==========================================================================
 * L4: Generalized Snell's law for metasurfaces (Yu et al. 2011)
 *
 * A metasurface imparts a phase discontinuity Φ(x) along the interface.
 * This modifies Snell's law:
 *
 *   n_t·sin(θ_t) - n_i·sin(θ_i) = (λ₀/2π)·(dΦ/dx)
 *
 *   sin(θ_r) - sin(θ_i) = (λ₀/2π·n_i)·(dΦ/dx)   [reflection]
 *
 * This allows arbitrary beam steering, negative refraction, and
 * anomalous reflection beyond the critical angle.
 * ========================================================================== */

/**
 * Compute transmitted angle using generalized Snell's law.
 *
 * θ_t = arcsin( [n_i·sin(θ_i) + (λ₀/2π)·dΦ/dx] / n_t )
 *
 * @param n_i     Incident medium refractive index
 * @param theta_i Incident angle [rad]
 * @param n_t     Transmitted medium refractive index
 * @param dphi_dx Phase gradient along interface [rad/m]
 * @param lambda0 Free-space wavelength [m]
 * @return        Transmitted angle θ_t [rad]; returns NAN if |argument| > 1
 *
 * Theorem: Yu, Genevet, Kats, Aieta, Tetienne, Capasso, Gaburro (2011)
 *          Science 334, 333 — Generalized Snell's law
 */
double generalized_snell_transmission(double n_i, double theta_i,
                                       double n_t, double dphi_dx,
                                       double lambda0);

/**
 * Compute reflected angle using generalized Snell's law.
 *
 * θ_r = arcsin( sin(θ_i) + (λ₀/2π·n_i)·dΦ/dx )
 *
 * @param n_i     Incident medium refractive index
 * @param theta_i Incident angle [rad]
 * @param dphi_dx Phase gradient along interface [rad/m]
 * @param lambda0 Free-space wavelength [m]
 * @return        Reflected angle θ_r [rad]
 */
double generalized_snell_reflection(double n_i, double theta_i,
                                     double dphi_dx, double lambda0);

/**
 * Critical phase gradient for achieving negative refraction from air.
 * When dΦ/dx > 2π·sin(θ_i)/λ₀, the transmitted beam bends anomalously.
 *
 * @param theta_i   Incident angle [rad]
 * @param lambda0   Free-space wavelength [m]
 * @param n_i       Incident index
 * @param n_t       Transmitted index
 * @return          Critical phase gradient magnitude [rad/m]
 */
double critical_phase_gradient(double theta_i, double lambda0,
                                double n_i, double n_t);

/* ==========================================================================
 * L2: Negative refraction at a DPS-DNG interface
 *
 * For an interface between DPS (n₁>0) and DNG (n₂<0), Snell's law:
 *   n₁·sin(θ₁) = n₂·sin(θ₂)
 *
 * Since n₂ < 0, sin(θ₂) < 0, meaning θ₂ < 0 — the beam is refracted
 * to the same side of the normal as the incident beam ("negative refraction").
 * ========================================================================== */

/**
 * Refracted angle at a DPS-DNG interface (negative refraction).
 *
 * @param n1     Incident medium index (positive)
 * @param theta1 Incident angle [rad] (0 ≤ θ₁ < π/2)
 * @param n2     Transmitted medium index (negative for DNG)
 * @return       Refracted angle θ₂ [rad] (negative if n₂<0)
 *
 * Theorem: Veselago (1968), negative refraction
 */
double negative_refraction_angle(double n1, double theta1, double n2);

/**
 * Critical angle for total internal reflection at DPS-DNG interface.
 *
 * At the DPS-DNG boundary, total internal reflection can also occur
 * when |n₁·sin(θ₁)| > |n₂|.
 *
 * @param n1  Incident index (positive)
 * @param n2  Transmitted index (negative)
 * @return    Critical angle for TIR [rad]
 */
double critical_angle_dps_dng(double n1, double n2);

/* ==========================================================================
 * L2: Phase and group velocity in dispersive media
 *
 * Phase velocity: v_p = c₀ / n'
 * Group velocity: v_g = dω/dk = c₀ / (n' + ω·dn'/dω) = c₀ / n_g
 *
 * In DNG media: v_p < 0, v_g > 0 (for passive media by causality).
 * The group index n_g = n' + ω·dn'/dω
 * ========================================================================== */

/**
 * Phase velocity in a medium.
 *
 * @param n_real  Real part of refractive index
 * @return        Phase velocity v_p = c/n' [m/s]
 */
double phase_velocity(double n_real);

/**
 * Group velocity given refractive index and its frequency derivative.
 *
 * @param n_real  Real part of refractive index
 * @param dn_domega  Frequency derivative dn'/dω
 * @param omega   Angular frequency [rad/s]
 * @return        Group velocity v_g [m/s]
 *
 * Theorem: Sommerfeld & Brillouin (1914) — wave propagation in dispersive media
 */
double group_velocity(double n_real, double dn_domega, double omega);

/**
 * Group index n_g = n' + ω·dn'/dω.
 *
 * For metamaterials, n_g can be very large (slow light) or negative
 * (superluminal group velocity).
 *
 * @param n_real     Real part of refractive index
 * @param dn_domega  dn'/dω
 * @param omega      Angular frequency
 * @return           Group index
 */
double group_index(double n_real, double dn_domega, double omega);

/* ==========================================================================
 * L2: Hyperbolic dispersion
 *
 * In uniaxial materials with ε_∥·ε_⊥ < 0, the isofrequency surface is a
 * hyperboloid instead of an ellipsoid:
 *
 * Type I (ε_∥>0, ε_⊥<0):   k_x²/ε_⊥ + k_y²/ε_⊥ + k_z²/ε_∥ = ω²/c²
 *   → hyperboloid of two sheets (supporting high-k waves)
 *
 * Type II (ε_∥<0, ε_⊥>0):  hyperboloid of one sheet
 * ========================================================================== */

/**
 * Classify hyperbolic dispersion type.
 *
 * @param eps_par   Parallel permittivity ε_∥
 * @param eps_perp  Perpendicular permittivity ε_⊥
 * @return          Type I, Type II, or non-hyperbolic (returns -1)
 *
 * Theorem: Smith & Schurig (2003), Jacob et al. (2006) for hyperbolic metamaterials
 */
int classify_hyperbolic(double eps_par, double eps_perp);

/**
 * Maximum propagating wave vector in a hyperbolic metamaterial.
 * Unlike isotropic media, hyperbolic media support arbitrarily large k
 * (in the ideal lossless limit). With loss, kmax is finite.
 *
 * k_max ≈ k₀·√(|ε_⊥·ε_∥|) / (loss factor)
 *
 * @param omega    Angular frequency [rad/s]
 * @param eps_par  ε_∥
 * @param eps_perp ε_⊥
 * @return         Maximum |k| magnitude [rad/m]
 */
double hyperbolic_k_max(double omega, double eps_par, double eps_perp);

/**
 * Isofrequency contour: compute k_z(k_x) for a uniaxial hyperbolic medium.
 *
 * k_z(k_x) = ± √( ε_∥·k₀² - (ε_∥/ε_⊥)·k_x² )
 *
 * @param kx        Transverse wave number k_x [rad/m]
 * @param eps_par   ε_∥
 * @param eps_perp  ε_⊥
 * @param omega     Angular frequency [rad/s]
 * @param kz_pos    Output: positive branch k_z
 * @param kz_neg    Output: negative branch k_z
 * @return          0 if real (propagating), 1 if imaginary (evanescent)
 *
 * Theorem: Hyperbolic dispersion, isofrequency analysis
 */
int hyperbolic_isofrequency(double kx, double eps_par, double eps_perp,
                             double omega, double *kz_pos, double *kz_neg);

/* ==========================================================================
 * L2: Chirality and optical activity
 *
 * Chiral media exhibit different refractive indices for left-circular
 * polarization (LCP) and right-circular polarization (RCP):
 *
 *   n_± = n ± κ
 *
 * where κ is the chirality parameter (Pasteur parameter).
 * This causes polarization rotation (optical activity):
 *
 *   Δθ = π·κ·d / λ₀
 * ========================================================================== */

/**
 * Refractive indices for LCP and RCP in a chiral medium.
 *
 * @param n_bg   Background refractive index
 * @param kappa  Chirality parameter κ
 * @param n_plus  Output: n for RCP (+)
 * @param n_minus Output: n for LCP (-)
 *
 * Theorem: Lindell, Sihvola, Tretyakov, Viitanen (1994)
 *          "Electromagnetic Waves in Chiral and Bi-isotropic Media"
 */
void chiral_refractive_indices(double n_bg, double kappa,
                                double *n_plus, double *n_minus);

/**
 * Polarization rotation angle (optical activity) for a chiral slab.
 *
 * Δθ = π·κ·d / λ₀  (radians)
 *
 * @param kappa    Chirality parameter
 * @param thickness  Slab thickness [m]
 * @param lambda0    Free-space wavelength [m]
 * @return           Rotation angle [rad]
 */
double chiral_rotation_angle(double kappa, double thickness, double lambda0);

/**
 * Circular dichroism: differential absorption of LCP vs RCP.
 *
 * If n_± = n_±' + i·n_±", the ellipticity is:
 *   η = (π·d/λ₀)·(n_+" - n_-")   [radians]
 *
 * @param k_plus_imag   Im(n_+)
 * @param k_minus_imag  Im(n_-)
 * @param thickness     Slab thickness [m]
 * @param lambda0       Wavelength [m]
 * @return              Ellipticity angle [rad]
 */
double circular_dichroism(double k_plus_imag, double k_minus_imag,
                           double thickness, double lambda0);

/* ==========================================================================
 * L2: ENZ (epsilon-near-zero) tunneling
 *
 * When ε → 0 in a narrow channel, the effective wavelength λ_eff = λ₀/√(ε)
 * becomes very large, allowing energy to tunnel through arbitrarily shaped
 * channels with near-zero phase variation. This enables:
 *   - Supercoupling (Silveirinha & Engheta 2006)
 *   - Geometry-independent waveguides
 *   - Energy squeezing through subwavelength apertures
 * ========================================================================== */

/**
 * ENZ tunneling condition: check if permittivity is near-zero.
 *
 * @param eps       Complex permittivity
 * @param threshold Absolute |ε| threshold for ENZ classification
 * @return          true if |ε| < threshold
 */
bool is_enz_medium(complex_scalar_t eps, double threshold);

/**
 * Effective wavelength in an ENZ medium.
 *
 * λ_eff = λ₀ / √(|ε|), which diverges as ε → 0.
 *
 * @param eps      Complex permittivity (near zero)
 * @param lambda0  Free-space wavelength [m]
 * @return         Effective wavelength [m]; returns INFINITY if |ε| ≈ 0
 */
double enz_effective_wavelength(complex_scalar_t eps, double lambda0);

/**
 * Phase accumulation over distance d in an ENZ medium.
 *
 * Δφ = (2π/λ₀)·Re(√ε)·d → 0 as ε → 0
 *
 * @param eps  Complex permittivity
 * @param d    Propagation distance [m]
 * @param lambda0  Free-space wavelength [m]
 * @return     Phase shift [rad]
 *
 * Theorem: Silveirinha & Engheta (2006) Phys. Rev. Lett. 97, 157403
 */
double enz_phase_accumulation(complex_scalar_t eps, double d, double lambda0);

#endif /* DISPERSION_H */
