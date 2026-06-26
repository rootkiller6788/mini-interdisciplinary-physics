/*
 * effective_medium.h — Effective Medium Theory for Metamaterials
 *
 * Reference: Maxwell Garnett (1904), Bruggeman (1935), Pendry et al. (1996),
 *            Smith et al. (2002), Sihvola "Electromagnetic Mixing Formulas" (1999)
 *
 * Knowledge Levels: L1 (Definitions), L2 (Core Concepts), L3 (Math Structures),
 *                   L5 (Computational Methods)
 *
 * Effective medium theory allows homogenization of composite metamaterials
 * composed of sub-wavelength inclusions in a host medium. When the structural
 * period p << λ, the composite can be described by effective parameters ε_eff, μ_eff.
 */

#ifndef EFFECTIVE_MEDIUM_H
#define EFFECTIVE_MEDIUM_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L2: Maxwell Garnett mixing formula (1904)
 *
 * Spherical inclusions of permittivity ε_i in host ε_h with volume fraction f.
 *
 * Key assumption: f << 1 (dilute limit), spherical inclusions,
 *                 interaction between inclusions ignored.
 *
 * Formula:
 *   (ε_eff - ε_h) / (ε_eff + 2ε_h) = f * (ε_i - ε_h) / (ε_i + 2ε_h)
 *
 * Rearranged:
 *   ε_eff = ε_h * [1 + 2f*(ε_i-ε_h)/(ε_i+2ε_h)] / [1 - f*(ε_i-ε_h)/(ε_i+2ε_h)]
 * ========================================================================== */

/**
 * Maxwell Garnett effective permittivity for spherical inclusions.
 *
 * @param eps_h  Host medium permittivity (complex)
 * @param eps_i  Inclusion permittivity (complex)
 * @param f      Volume fraction of inclusions [0, 1]
 * @return       Effective permittivity ε_eff
 *
 * Theorem: Maxwell Garnett (1904) — dilute limit f << 1
 * Complexity: O(1)
 */
complex_scalar_t maxwell_garnett_eps(complex_scalar_t eps_h,
                                      complex_scalar_t eps_i, double f);

/**
 * Maxwell Garnett effective permeability for spherical magnetic inclusions.
 * Same mathematical form as the permittivity formula.
 *
 * @param mu_h  Host medium permeability
 * @param mu_i  Inclusion permeability
 * @param f     Volume fraction
 * @return      Effective permeability μ_eff
 */
complex_scalar_t maxwell_garnett_mu(complex_scalar_t mu_h,
                                     complex_scalar_t mu_i, double f);

/**
 * Anisotropic Maxwell Garnett for ellipsoidal inclusions with depolarization
 * factor N_dep. The inclusion shape breaks isotropy.
 *
 * Formula:
 *   ε_eff = ε_h * [1 + f*(ε_i-ε_h)/(ε_h+N_dep*(ε_i-ε_h)*(1-f))]
 *
 * @param eps_h   Host permittivity
 * @param eps_i   Inclusion permittivity
 * @param f       Volume fraction
 * @param N_dep   Depolarization factor (sphere=1/3, needle=0, disk=1)
 * @return        Effective permittivity along the ellipsoid axis
 *
 * Theorem: Sihvola (1999) — generalized Maxwell Garnett
 */
complex_scalar_t anisotropic_mg_eps(complex_scalar_t eps_h, complex_scalar_t eps_i,
                                     double f, double N_dep);

/* ==========================================================================
 * L3: Bruggeman effective medium approximation (1935)
 *
 * Self-consistent formulation for higher inclusion fractions (f → 1).
 *
 * Formula (symmetric):
 *   f*(ε_i - ε_eff)/(ε_i + 2ε_eff) + (1-f)*(ε_h - ε_eff)/(ε_h + 2ε_eff) = 0
 *
 * This is solved self-consistently for ε_eff.
 * ========================================================================== */

/**
 * Bruggeman effective permittivity via self-consistent iteration.
 *
 * Solves the quadratic equation derived from the symmetric Bruggeman formula:
 *   2ε_eff² + [ε_i(3f-1) + ε_h(2-3f)]ε_eff - ε_h*ε_i = 0
 *
 * @param eps_h    Host permittivity
 * @param eps_i    Inclusion permittivity
 * @param f        Volume fraction [0, 1]
 * @return         Effective permittivity ε_eff (positive-root solution)
 *
 * Theorem: Bruggeman (1935) — self-consistent effective medium
 * Complexity: O(1)
 */
complex_scalar_t bruggeman_eps(complex_scalar_t eps_h,
                                complex_scalar_t eps_i, double f);

/* ==========================================================================
 * L3: Hashin-Shtrikman bounds (1963)
 *
 * Rigorous upper and lower bounds on ε_eff for arbitrary isotropic mixtures
 * of two materials, given only the volume fractions.
 *
 * HS upper: ε_eff ≤ ε_i + (1-f)/[1/(ε_h-ε_i) + f/(3ε_i)]
 * HS lower: ε_eff ≥ ε_h + f/[1/(ε_i-ε_h) + (1-f)/(3ε_h)]
 *
 * Assumption: ε_i > ε_h (if reversed, swap upper/lower).
 * ========================================================================== */

/**
 * Hashin-Shtrikman upper bound for effective permittivity.
 *
 * @param eps_h  Host permittivity
 * @param eps_i  Inclusion permittivity
 * @param f      Volume fraction
 * @return       HS upper bound (complex)
 *
 * Theorem: Hashin & Shtrikman (1963)
 */
complex_scalar_t hashin_shtrikman_upper(complex_scalar_t eps_h,
                                         complex_scalar_t eps_i, double f);

/**
 * Hashin-Shtrikman lower bound for effective permittivity.
 *
 * @param eps_h  Host permittivity
 * @param eps_i  Inclusion permittivity
 * @param f      Volume fraction
 * @return       HS lower bound (complex)
 */
complex_scalar_t hashin_shtrikman_lower(complex_scalar_t eps_h,
                                         complex_scalar_t eps_i, double f);

/* ==========================================================================
 * L2: Wire medium effective permittivity (Pendry 1996)
 *
 * A periodic array of thin metallic wires acts as a low-frequency plasma
 * with an effective plasma frequency ω_p reduced by the wire geometry.
 *
 * ε_eff(ω) = 1 - ω_p²/ω²  (lossless Drude form)
 *
 * Effective plasma frequency:
 *   ω_p² = 2πc₀² / [a² ln(a/r)]
 *
 * where a = lattice constant, r = wire radius.
 * ========================================================================== */

/**
 * Effective plasma frequency of a wire medium (Pendry 1996).
 *
 * @param a  Lattice constant [m]
 * @param r  Wire radius [m]  (r << a)
 * @return   Effective plasma frequency ω_p [rad/s]
 *
 * Theorem: Pendry et al. (1996) "Extremely Low Frequency Plasmons in Metallic Mesostructures"
 * Precondition: a > r > 0
 */
double wire_medium_plasma_frequency(double a, double r);

/**
 * Drude-model effective permittivity for wire medium at frequency ω.
 * ε_eff(ω) = 1 - ω_p² / (ω² + iγe*ω)
 *
 * @param omega    Angular frequency [rad/s]
 * @param omega_p  Plasma frequency [rad/s]
 * @param gamma    Damping coefficient [rad/s]
 * @return         Complex effective permittivity
 *
 * Theorem: Drude (1900) model applied to wire medium
 */
complex_scalar_t drude_permittivity(double omega, double omega_p, double gamma);

/* ==========================================================================
 * L2: SRR effective permeability (Pendry 1999)
 *
 * Split-ring resonators provide a resonant magnetic response:
 *
 * μ_eff(ω) = 1 - F·ω² / (ω² - ω₀² + iγω)
 *
 * where F = πr²/a² (filling fraction), ω₀ = resonance frequency.
 * ========================================================================== */

/**
 * Effective resonant permeability of a split-ring resonator array.
 *
 * @param omega      Angular frequency [rad/s]
 * @param omega_0    SRR resonance frequency ω₀ = 1/√(LC) [rad/s]
 * @param gamma_m    Magnetic damping [rad/s]
 * @param F          Filling fraction (πr²/a²)
 * @return           Complex effective permeability μ_eff
 *
 * Theorem: Pendry et al. (1999) "Magnetism from Conductors"
 */
complex_scalar_t srr_effective_permeability(double omega, double omega_0,
                                              double gamma_m, double F);

/* ==========================================================================
 * L2: Lorentz oscillator model for material dispersion
 *
 * Generic Lorentz model for bound-electron resonances:
 *   ε(ω) = ε_∞ + (ε_s - ε_∞)ω₀² / (ω₀² - ω² - iγω)
 *
 * or with plasma frequency:
 *   ε(ω) = ε_∞ + ω_p² / (ω₀² - ω² - iγω)
 * ========================================================================== */

/**
 * Lorentz oscillator permittivity.
 *
 * @param omega     Angular frequency [rad/s]
 * @param omega_0   Resonance frequency [rad/s]
 * @param gamma     Damping coefficient [rad/s]
 * @param omega_p   Oscillator strength (plasma frequency) [rad/s]
 * @param eps_inf   High-frequency permittivity limit ε_∞
 * @return          Complex permittivity at frequency ω
 *
 * Theorem: Lorentz (1878, revised 1905) classical electron oscillator
 */
complex_scalar_t lorentz_permittivity(double omega, double omega_0,
                                       double gamma, double omega_p,
                                       double eps_inf);

/**
 * Lorentz oscillator permeability (analogous for magnetic resonances).
 *
 * @param omega     Angular frequency [rad/s]
 * @param omega_0   Magnetic resonance frequency [rad/s]
 * @param gamma     Damping coefficient [rad/s]
 * @param omega_pm  Magnetic oscillator strength [rad/s]
 * @param mu_inf    High-frequency permeability limit
 * @return          Complex permeability
 */
complex_scalar_t lorentz_permeability(double omega, double omega_0,
                                       double gamma, double omega_pm,
                                       double mu_inf);

/* ==========================================================================
 * L2: Equivalent circuit model for SRR
 *
 * The SRR acts as an LC resonator:
 *   ω₀ = 1 / √(L·C)
 *
 * Inductance L ≈ μ₀·π·r² / w    (single loop inductance)
 * Capacitance C ≈ ε₀·ε_r·w·t / d  (gap capacitance)
 * ========================================================================== */

/**
 * SRR resonance frequency from equivalent circuit.
 *
 * @param srr  SRR geometric parameters
 * @param eps_r  Relative permittivity of gap material
 * @return      Resonance angular frequency ω₀ [rad/s]
 *
 * Theorem: Pendry et al. (1999), equivalent LC circuit model
 */
double srr_resonance_frequency(const srr_params_t *srr, double eps_r);

/**
 * SRR equivalent inductance.
 *
 * L ≈ μ₀ * π * r² / w  (magnetic energy stored in the loop)
 *
 * @param srr  SRR parameters
 * @return     Inductance L [H]
 */
double srr_inductance(const srr_params_t *srr);

/**
 * SRR equivalent capacitance (gap capacitance).
 *
 * C ≈ ε₀ * ε_r * w * t / d
 *
 * @param srr   SRR parameters
 * @param eps_r  Relative permittivity of gap
 * @param t      Thickness of metal layer [m]
 * @return       Capacitance C [F]
 */
double srr_capacitance(const srr_params_t *srr, double eps_r, double t);

/* ==========================================================================
 * L2: Figure of Merit (FOM) for metamaterials
 * ========================================================================== */

/**
 * Metamaterial Figure of Merit: FOM = |Re(n)| / Im(n) = |n'| / n"
 * Higher FOM = lower loss for a given refractive power.
 * For imaging applications, FOM > 3 is typically needed.
 *
 * @param n  Refractive index
 * @return   FOM value (returns INFINITY if n_imag == 0)
 */
double metamaterial_fom(refractive_index_t n);

/* ==========================================================================
 * L2: Negative index condition check
 * ========================================================================== */

/**
 * Determine metamaterial class based on signs of ε and μ.
 *
 * Veselago (1968) classification:
 *   DPS: ε'>0, μ'>0 → forward wave, n>0
 *   ENG: ε'<0, μ'>0 → evanescent
 *   MNG: ε'>0, μ'<0 → evanescent  
 *   DNG: ε'<0, μ'<0 → backward wave, n<0
 *
 * @param eps  Effective permittivity
 * @param mu   Effective permeability
 * @return     Metamaterial class
 *
 * Theorem: Veselago (1968) "Electrodynamics of Substances with ε<0, μ<0"
 */
metamaterial_class_t classify_metamaterial(complex_scalar_t eps,
                                            complex_scalar_t mu);

/**
 * Check if a metamaterial exhibits negative refractive index.
 *
 * For DNG materials: both ε'<0 and μ'<0, and the passivity condition
 * requires n' < 0 (backward wave) if both are negative.
 *
 * @param n  Complex refractive index
 * @return   true if effectively left-handed
 */
bool is_negative_index(refractive_index_t n);

#endif /* EFFECTIVE_MEDIUM_H */
