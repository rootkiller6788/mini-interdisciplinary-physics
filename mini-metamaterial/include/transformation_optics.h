/*
 * transformation_optics.h — Transformation Optics & Electromagnetic Cloaking
 *
 * Reference: Pendry, Schurig, Smith (2006) "Controlling Electromagnetic Fields",
 *            Leonhardt (2006) "Optical Conformal Mapping",
 *            Li & Pendry (2008) "Hiding under the Carpet",
 *            Chen, Chan, Sheng (2010) "Transformation Optics and Metamaterials"
 *
 * Knowledge Levels: L2 (Core Concepts), L3 (Math Structures), L4 (Fundamental Laws),
 *                   L6 (Canonical Systems), L7 (Applications)
 *
 * Transformation optics exploits the form-invariance of Maxwell's equations
 * under coordinate transformations. By designing a material with ε = μ given
 * by the Jacobian of the transformation, one can guide EM waves along
 * arbitrary curved trajectories — enabling cloaking, illusion optics, etc.
 *
 * The constitutive parameters in the transformed space are:
 *   ε'^{ij} = (J^i_k J^j_l / det J) ε^{kl}
 *   μ'^{ij} = (J^i_k J^j_l / det J) μ^{kl}
 *
 * where J = ∂x'^i/∂x^j is the Jacobian matrix of the transformation.
 */

#ifndef TRANSFORMATION_OPTICS_H
#define TRANSFORMATION_OPTICS_H

#include "metamaterial_core.h"

/* ==========================================================================
 * L2: Coordinate stretching transformations
 *
 * A cylindrical cloak compresses a region r ∈ [0, R₂] into r' ∈ [R₁, R₂]:
 *   r'(r) = R₁ + r·(R₂ - R₁)/R₂   for r ∈ [0, R₂]
 *   φ' = φ,  z' = z
 *
 * This maps the origin to the inner boundary R₁, creating a void.
 * ========================================================================== */

/**
 * Cylindrical cloak radial coordinate transformation.
 *
 * Maps the physical radius r to the virtual (cloaking) radius r'.
 * The interior region r' < R₁ is the "hidden" region.
 *
 * @param r   Original radial coordinate [m]
 * @param R1  Inner radius of cloak [m]
 * @param R2  Outer radius of cloak [m]
 * @return    Transformed radial coordinate r'(r)
 *
 * Theorem: Pendry, Schurig, Smith (2006) Science 312, 1780
 * Precondition: 0 ≤ r ≤ R₂, 0 < R₁ < R₂
 */
double cylindrical_cloak_radius(double r, double R1, double R2);

/**
 * Derivative of the cylindrical cloak radius transformation: dr'/dr.
 * Needed for computing the Jacobian.
 *
 * @param R1  Inner radius
 * @param R2  Outer radius
 * @return    dr'/dr = (R₂ - R₁)/R₂  (constant for linear mapping)
 */
double cylindrical_cloak_dr(double R1, double R2);

/**
 * Cylindrical cloak permittivity/permeability components ε_r, ε_φ, ε_z.
 *
 * For the Pendry linear mapping:
 *   ε_r(r') = μ_r(r') = (r' - R₁) / r'
 *   ε_φ(r') = μ_φ(r') = r' / (r' - R₁)
 *   ε_z(r') = μ_z(r') = [R₂/(R₂-R₁)]² * (r' - R₁) / r'
 *
 * Note: These are parameterized in terms of the transformed coordinate r'.
 *
 * @param r_prime  Transformed radial coordinate r' [m] (R₁ ≤ r' ≤ R₂)
 * @param R1       Inner radius [m]
 * @param R2       Outer radius [m]
 * @param eps_r     Output: radial permittivity ε_r(r')
 * @param eps_phi   Output: azimuthal permittivity ε_φ(r')
 * @param eps_z     Output: axial permittivity ε_z(r')
 *
 * Theorem: Schurig et al. (2006) Optics Express
 */
void cylindrical_cloak_params(double r_prime, double R1, double R2,
                               double *eps_r, double *eps_phi, double *eps_z);

/* ==========================================================================
 * L6: Spherical cloak (Pendry 2006)
 *
 *   r'(r) = R₁ + r·(R₂ - R₁)/R₂
 *
 * In spherical coordinates:
 *   ε_r = μ_r = (R₂/(R₂-R₁)) * [(r' - R₁)/r']²
 *   ε_θ = μ_θ = ε_φ = μ_φ = R₂/(R₂-R₁)
 * ========================================================================== */

/**
 * Spherical cloak coordinate transformation.
 *
 * @param r   Original radial coordinate [m]
 * @param R1  Inner radius [m]
 * @param R2  Outer radius [m]
 * @return    Transformed radius r'
 */
double spherical_cloak_radius(double r, double R1, double R2);

/**
 * Spherical cloak material parameters.
 *
 * @param r_prime  Transformed radius [m]
 * @param R1       Inner radius
 * @param R2       Outer radius
 * @param eps_r     Output: radial permittivity
 * @param eps_theta Output: polar permittivity (same for φ)
 */
void spherical_cloak_params(double r_prime, double R1, double R2,
                             double *eps_r, double *eps_theta);

/* ==========================================================================
 * L6: Carpet cloak (Li & Pendry 2008)
 *
 * A carpet cloak hides an object placed on a reflecting surface (ground plane).
 * The transformation maps a curved bump into a flat plane.
 *
 * For a Gaussian bump of height H centered at x=0:
 *   z'(x,z) = z + H·exp(-x²/(2σ²)) · (1 - z/h)
 *
 * where h is the cloak layer thickness.
 * ========================================================================== */

/**
 * Carpet cloak vertical coordinate transformation (Gaussian bump).
 *
 * @param x      Horizontal coordinate [m]
 * @param z      Original vertical coordinate [m]
 * @param H      Bump height [m]
 * @param sigma  Bump width parameter (σ = L/√(2ln2) where L = HWHM) [m]
 * @param h      Cloak layer thickness [m]
 * @return       Transformed vertical coordinate z'(x, z)
 *
 * Theorem: Li & Pendry (2008) Phys. Rev. Lett. 101, 203901
 */
double carpet_cloak_z_prime(double x, double z, double H, double sigma, double h);

/**
 * Carpet cloak permittivity and permeability (isotropic approximation).
 *
 * For the quasi-conformal mapping, the anisotropy is minimized, and the
 * required material can be approximated by an isotropic gradient-index profile:
 *
 *   n(x,z) ≈ 1 + (∂z'/∂z)⁻¹ · [∂z'/∂x term]
 *
 * @param x       Horizontal coordinate [m]
 * @param z       Original vertical coordinate [m]
 * @param H       Bump height [m]
 * @param sigma   Bump width parameter [m]
 * @param h       Cloak thickness [m]
 * @return        Required refractive index n(x,z)
 *
 * Theorem: Valentine et al. (2009) Nat. Materials — experimental carpet cloak
 */
double carpet_cloak_refractive_index(double x, double z, double H,
                                      double sigma, double h);

/* ==========================================================================
 * L3: General Jacobian-based transformation
 *
 * For an arbitrary coordinate transformation x'^i = f^i(x^j),
 * the material parameters in the transformed space are:
 *
 *   ε'^{ij} = (T^{ij}) ε_0,  μ'^{ij} = (T^{ij}) μ_0
 *
 * where T^{ij} = J^i_k J^j_l δ^{kl} / det(J)  (for isotropic background ε₀, μ₀)
 *
 * This function computes T^{ij} for a given Jacobian matrix.
 * ========================================================================== */

/**
 * Compute the material transformation tensor T^{ij} = J·J^T / det(J)
 * for a given 2D Jacobian matrix (3D generalization available).
 *
 * | J_xx  J_xz |
 * | J_zx  J_zz |
 *
 * @param J_xx, J_xz, J_zx, J_zz  Jacobian matrix elements
 * @param T_xx, T_xz, T_zx, T_zz  Output: transformation tensor elements
 * @return                         Determinant of Jacobian (for validation: det > 0 required)
 *
 * Theorem: Ward & Pendry (1996), Schurig et al. (2006)
 * Complexity: O(1)
 */
double transformation_tensor_2d(double J_xx, double J_xz,
                                 double J_zx, double J_zz,
                                 double *T_xx, double *T_xz,
                                 double *T_zx, double *T_zz);

/**
 * Compute the Jacobian of the cylindrical cloak transformation analytically.
 *
 * J = ∂(r',φ',z')/∂(r,φ,z) — diagonal in cylindrical coordinates.
 *
 * @param r   Original radial coordinate
 * @param R1  Inner radius
 * @param R2  Outer radius
 * @param Jr  Output: ∂r'/∂r
 * @param Jp  Output: (∂φ'/∂φ)·(r'/r) — normalized
 */
void cylindrical_cloak_jacobian(double r, double R1, double R2,
                                 double *Jr, double *Jp);

/* ==========================================================================
 * L6: Concentrator and rotator transformations
 * ========================================================================== */

/**
 * Electromagnetic field concentrator transformation.
 *
 * Concentrates EM energy from a region r ∈ [0, R₃] into r ∈ [0, R₁],
 * creating a high-intensity zone.
 *
 *   r'(r) = (R₁/R₃)·r       for 0 ≤ r ≤ R₃
 *   r'(r) = α·r + β         for R₃ < r ≤ R₂ (matching at boundaries)
 *
 * where α = (R₂-R₁)/(R₂-R₃), β = R₂·(R₁-R₃)/(R₂-R₃)
 *
 * @param r   Original radial coordinate [m]
 * @param R1  Inner (concentrated) region radius [m]
 * @param R2  Outer boundary radius [m]
 * @param R3  Transition boundary [m] (R₁ < R₃ < R₂)
 * @return    Transformed radius r'
 *
 * Theorem: Rahm et al. (2008) Photonics and Nanostructures 6, 87
 */
double concentrator_radius(double r, double R1, double R2, double R3);

/**
 * EM field rotator transformation.
 *
 * Rotates the field pattern by angle θ₀ inside a cylindrical shell.
 * Within the shell: φ'(r,φ) = φ + θ₀·(R₂-r)/(R₂-R₁)
 *
 * @param r        Radial coordinate [m]
 * @param phi      Original azimuthal angle [rad]
 * @param theta_0  Total rotation angle [rad]
 * @param R1       Inner radius [m]
 * @param R2       Outer radius [m]
 * @return         Rotated azimuthal angle φ' [rad]
 *
 * Theorem: Chen & Chan (2007) Appl. Phys. Lett. 90, 241105
 */
double field_rotator_phi(double r, double phi, double theta_0,
                          double R1, double R2);

/* ==========================================================================
 * L7: Illusion optics — making one object look like another
 *
 * By combining coordinate transformations, one can create a device that
 * makes the scattered field of object A appear to be that of object B.
 * ========================================================================== */

/**
 * Illusion optics: compute the required transformation tensor for making
 * an object of actual permittivity ε_actual appear as ε_illusion.
 *
 * The required metamaterial parameters are:
 *   ε'_device = T·ε_actual
 *
 * This is the "anti-object" concept (Lai et al. 2009).
 *
 * @param eps_actual   Actual permittivity of the hidden object
 * @param eps_illusion Target (apparent) permittivity
 * @param T_ij         Transformation tensor from the cloak
 * @return             Required device permittivity ε'_device
 *
 * Theorem: Lai et al. (2009) Phys. Rev. Lett. 102, 253902
 */
complex_scalar_t illusion_device_eps(complex_scalar_t eps_actual,
                                      complex_scalar_t eps_illusion,
                                      double T_ij);

/**
 * Anti-object permittivity for perfect cloaking.
 *
 * ε_anti = -ε_object + 2·ε_background
 *
 * @param eps_object      Permittivity of the object being hidden
 * @param eps_background  Background medium permittivity
 * @return                Required anti-object permittivity
 */
double anti_object_eps(double eps_object, double eps_background);

#endif /* TRANSFORMATION_OPTICS_H */
