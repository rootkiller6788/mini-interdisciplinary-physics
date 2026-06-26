/*
 * metasurface.h — Metasurface Optics & Wavefront Engineering
 *
 * Reference: Yu & Capasso (2014) "Flat optics with designer metasurfaces",
 *            Kildishev, Boltasseva, Shalaev (2013) "Planar Photonics with Metasurfaces",
 *            Chen, Taylor, Yu (2016) "A review of metasurfaces: physics and applications"
 *
 * Knowledge Levels: L2 (Core Concepts), L4 (Fundamental Laws), L6 (Canonical Systems),
 *                   L7 (Applications)
 *
 * Metasurfaces are 2D arrays of sub-wavelength scatterers that impart
 * abrupt phase, amplitude, and polarization changes to incident light.
 * Key functionalities:
 *   - Beam steering / anomalous reflection/transmission
 *   - Planar lensing (metalens)
 *   - Vortex beam generation (OAM)
 *   - Holography
 *   - Polarization control
 */

#ifndef METASURFACE_H
#define METASURFACE_H

#include "metamaterial_core.h"
#include "dispersion.h"

/* ==========================================================================
 * L6: Metasurface phase profile for a focusing lens (metalens)
 *
 * To focus a plane wave to a point at focal length f:
 *   Φ(x,y) = - (2π/λ₀) · (√(x² + y² + f²) - f)
 *
 * This implements a hyperbolic phase profile. In the paraxial limit
 * (x,y << f), it reduces to a quadratic phase:
 *   Φ(x,y) ≈ - (π/λ₀f) · (x² + y²)
 * ========================================================================== */

/**
 * Phase profile of a focusing metalens at radial position r.
 *
 * φ(r) = -(2π/λ₀)·(√(r²+f²) - f)
 *
 * @param r        Radial distance from lens center [m]
 * @param lambda0  Free-space wavelength [m]
 * @param f        Focal length [m]
 * @return         Required phase shift at r [rad]
 *
 * Theorem: Wavefront reconstruction — Huygens' principle applied to metasurfaces
 *          Yu et al. (2011), Aieta et al. (2012) Nano Letters
 */
double metalens_phase_profile(double r, double lambda0, double f);

/**
 * Paraxial approximation of the metalens phase profile.
 *
 * φ_paraxial(r) ≈ -(π/λ₀f)·r²   (valid for r << f)
 *
 * @param r        Radial position [m]
 * @param lambda0  Wavelength [m]
 * @param f        Focal length [m]
 * @return         Approximate phase shift [rad]
 */
double metalens_phase_paraxial(double r, double lambda0, double f);

/**
 * Required local phase gradient for lensing at radius r.
 *
 * dφ/dr = - (2π/λ₀) · r / √(r² + f²)
 *
 * This determines the required metasurface element spacing.
 *
 * @param r        Radial position [m]
 * @param lambda0  Wavelength [m]
 * @param f        Focal length [m]
 * @return         Radial phase gradient dφ/dr [rad/m]
 */
double metalens_phase_gradient(double r, double lambda0, double f);

/**
 * Numerical aperture of a metalens.
 *
 * NA = n·sin(θ_max) = n·R/√(R² + f²)
 *
 * where R is the lens radius and f the focal length.
 *
 * @param R   Lens radius [m]
 * @param f   Focal length [m]
 * @param n   Background refractive index
 * @return    Numerical aperture
 */
double metalens_numerical_aperture(double R, double f, double n);

/**
 * Diffraction-limited spot size (Airy disk radius) for a metalens.
 *
 * r_Airy = 0.61·λ₀ / NA
 *
 * @param lambda0  Wavelength [m]
 * @param NA       Numerical aperture
 * @return         Airy disk radius [m]
 */
double metalens_airy_radius(double lambda0, double NA);

/* ==========================================================================
 * L6: Beam steering metasurface
 *
 * A metasurface with a linear phase gradient Φ(x) = (2π/Λ)·x
 * steers a normally incident beam to angle θ = arcsin(λ₀/Λ).
 *
 * The phase gradient is implemented by varying the geometry of
 * sub-wavelength resonators along the metasurface.
 * ========================================================================== */

/**
 * Beam steering angle from phase gradient period.
 *
 * sin(θ) = λ₀ / Λ  (for normal incidence, generalized to Snell's law)
 *
 * @param lambda0    Free-space wavelength [m]
 * @param period_L   Phase gradient period Λ [m]
 * @return           Steering angle θ [rad]
 *
 * Theorem: Generalized Snell law for constant phase gradient
 */
double beam_steering_angle(double lambda0, double period_L);

/**
 * Required phase gradient period for a desired steering angle.
 *
 * Λ = λ₀ / sin(θ_out)
 *
 * @param theta_out  Desired steering angle [rad]
 * @param lambda0    Free-space wavelength [m]
 * @return           Phase gradient period Λ [m]
 */
double beam_steering_period(double theta_out, double lambda0);

/**
 * Linear phase profile for beam steering along x.
 *
 * Φ(x) = (2π/Λ)·x  (mod 2π for practical implementation)
 *
 * @param x        Position along metasurface [m]
 * @param period_L Phase period Λ [m]
 * @return         Phase at position x [rad]
 */
double beam_steering_phase(double x, double period_L);

/* ==========================================================================
 * L6: Orbital Angular Momentum (OAM) metasurface
 *
 * An azimuthal phase profile Φ(φ) = ℓ·φ imparts an OAM of ℓ·ħ per photon,
 * creating a vortex beam with a helical wavefront.
 * ========================================================================== */

/**
 * OAM metasurface phase profile.
 *
 * Φ(φ) = ℓ·φ  where ℓ is the topological charge (integer).
 *
 * @param phi  Azimuthal angle [rad]
 * @param l    Topological charge ℓ (integer)
 * @return     Phase [rad]
 *
 * Theorem: Allen et al. (1992) — orbital angular momentum of light
 */
double oam_phase_profile(double phi, int l);

/**
 * Phase singularity check: vortex core radius.
 *
 * For a vortex beam of charge ℓ with beam waist w₀, the intensity null
 * at the center has a radius approximately:
 *   r_vortex ≈ w₀·√(|ℓ|/2)
 *
 * @param w0  Beam waist radius [m]
 * @param l   Topological charge
 * @return    Approximate vortex core radius [m]
 */
double oam_vortex_core_radius(double w0, int l);

/* ==========================================================================
 * L6: Huygens' metasurface
 *
 * A Huygens' metasurface supports both electric and magnetic dipole
 * resonances, enabling full transmission-phase coverage (0 to 2π)
 * with unity transmission.
 *
 * The condition for unity transmission (zero reflection):
 *   Z_s = Z₀  and  Z_s^E = Z_s^M  (balanced electric/magnetic response)
 *
 * where Z_s^E and Z_s^M are the electric and magnetic surface impedances.
 * ========================================================================== */

/**
 * Huygens' metasurface transmission condition.
 *
 * For perfect transmission (T=1, R=0), the electric and magnetic
 * polarizabilities must satisfy Kerker's condition:
 *   α_e = α_m  (in appropriate units)
 *
 * @param alpha_e  Electric polarizability [m³]
 * @param alpha_m  Magnetic polarizability [m³]
 * @return         Deviation from Kerker condition (0 = perfect Huygens source)
 *
 * Theorem: Kerker, Wang, Giles (1983) J. Opt. Soc. Am. 73, 765
 *          Pfeiffer & Grbic (2013) Phys. Rev. Lett. 110, 197401
 */
double huygens_kerker_condition(double alpha_e, double alpha_m);

/**
 * Transmission amplitude for a Huygens' metasurface.
 *
 * T = 1 - R, with R minimized when Kerker condition holds.
 *
 * @param alpha_e   Electric polarizability [m³]
 * @param alpha_m   Magnetic polarizability [m³]
 * @param k0        Free-space wave number [rad/m]
 * @return          Transmission coefficient magnitude |T|
 */
double huygens_transmission(double alpha_e, double alpha_m, double k0);

/**
 * Phase coverage of a Huygens metasurface element.
 *
 * By tuning the resonance frequency of the element, the transmission
 * phase can span 0 to 2π.
 *
 * @param omega       Operating frequency [rad/s]
 * @param omega_0     Element resonance frequency [rad/s]
 * @param gamma       Damping coefficient [rad/s]
 * @return            Transmission phase [rad]
 *
 * Theorem: Pfeiffer et al. (2014) IEEE Trans. AP
 */
double huygens_element_phase(double omega, double omega_0, double gamma);

/* ==========================================================================
 * L7: Achromatic metalens (broadband focusing)
 *
 * To achieve achromatic focusing, the phase profile must satisfy:
 *   Φ(r, ω) = -(ω/c)·(√(r²+f²) - f) + C(ω)
 *
 * This requires dispersion-engineered meta-atoms with specific
 * frequency-dependent phase responses.
 * ========================================================================== */

/**
 * Required phase dispersion for an achromatic metalens element at radius r.
 *
 * φ(r, ω) = -(ω/c₀)·(√(r²+f²) - f)
 *
 * The group delay: τ_g(r) = -dΦ/dω = (√(r²+f²) - f)/c₀
 *
 * @param r        Radial position [m]
 * @param f        Focal length [m]
 * @param omega    Angular frequency [rad/s]
 * @return         Required phase [rad] for achromatic operation
 */
double achromatic_metalens_phase(double r, double f, double omega);

/**
 * Required group delay for an achromatic metalens element.
 *
 * τ_g = dΦ/dω = (√(r²+f²) - f)/c₀
 *
 * @param r  Radial position [m]
 * @param f  Focal length [m]
 * @return   Group delay [s]
 *
 * Theorem: Chen et al. (2018) Nat. Nanotech. — achromatic metalens
 */
double achromatic_metalens_group_delay(double r, double f);

/**
 * Bandwidth limitation of a diffractive metalens.
 *
 * Δλ/λ₀ ≈ 1/N where N is the number of phase zones (Fresnel zones).
 *
 * @param f       Focal length [m]
 * @param lambda0 Center wavelength [m]
 * @param R       Lens radius [m]
 * @return        Fractional bandwidth Δλ/λ₀
 */
double diffractive_metalens_bandwidth(double f, double lambda0, double R);

/* ==========================================================================
 * L6: Pancharatnam-Berry (PB) phase metasurface
 *
 * PB phase (geometric phase) is acquired through polarization manipulation.
 * A half-wave plate rotated by angle θ imparts a phase of ±2θ to circularly
 * polarized light, where the sign depends on the handedness.
 *
 * Φ_PB = ±2·θ
 * ========================================================================== */

/**
 * Pancharatnam-Berry phase from a rotated half-wave plate element.
 *
 * For incident LCP light: Φ = +2θ
 * For incident RCP light: Φ = -2θ
 *
 * @param theta      Rotation angle of the nano-structure [rad]
 * @param is_LCP     true for LCP incident, false for RCP
 * @return           Geometric phase [rad]
 *
 * Theorem: Pancharatnam (1956), Berry (1984) geometric phase
 *          Hasman, Bomzon, Biener, Kleiner (2002) Opt. Lett. — space-variant PB phase
 */
double pb_phase(double theta, bool is_LCP);

/**
 * Required rotation angle profile for a PB-phase metalens.
 *
 * θ(r) = φ_lens(r) / 2  (for one circular polarization)
 *
 * @param r        Radial position [m]
 * @param lambda0  Wavelength [m]
 * @param f        Focal length [m]
 * @return         Required nano-structure rotation angle [rad]
 */
double pb_metalens_rotation(double r, double lambda0, double f);

/* ==========================================================================
 * L7: Metasurface hologram
 *
 * A computer-generated hologram implemented as a metasurface phase mask.
 * The Gerchberg-Saxton algorithm iteratively recovers the phase profile
 * required to produce a target intensity pattern.
 * ========================================================================== */

/**
 * Simple single-depth CGH: superposition of spherical wavefronts from
 * each point in the target image plane.
 *
 * Φ(x,y) = arg( Σ_j A_j·exp(i·k₀·r_j(x,y)) )
 *
 * where r_j is the distance from metasurface point (x,y) to image point j.
 *
 * @param x, y       Position on metasurface [m]
 * @param n_points   Number of image points
 * @param xi, yi     Arrays of image point coordinates [m]
 * @param Ai         Arrays of image point amplitudes
 * @param lambda0    Wavelength [m]
 * @return           Hologram phase at (x,y) [rad]
 */
double metasurface_hologram_phase(double x, double y,
                                   int n_points,
                                   const double *xi, const double *yi,
                                   const double *Ai, double lambda0);

#endif /* METASURFACE_H */
