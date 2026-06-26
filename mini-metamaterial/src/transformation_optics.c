/*
 * transformation_optics.c — Transformation Optics & Cloaking Implementations
 *
 * Implements the coordinate transformations and material parameter
 * calculations for cylindrical, spherical, and carpet cloaks,
 * plus concentrators, rotators, and illusion optics.
 */

#include "../include/transformation_optics.h"
#include "../include/metamaterial_core.h"
#include <math.h>

/* ==========================================================================
 * L2: Cylindrical cloak (Pendry, Schurig, Smith 2006)
 * ========================================================================== */

double cylindrical_cloak_radius(double r, double R1, double R2) {
    /* r'(r) = R₁ + r·(R₂ - R₁)/R₂  for r ∈ [0, R₂]
     *
     * r=0    → r'=R₁ (center maps to inner boundary → hidden region)
     * r=R₂   → r'=R₂ (outer boundary unchanged)
     */
    if (r < 0.0 || R1 <= 0.0 || R2 <= R1) return NAN;
    if (r > R2) return r; /* outside cloak — no transformation */
    return R1 + r * (R2 - R1) / R2;
}

double cylindrical_cloak_dr(double R1, double R2) {
    /* dr'/dr = (R₂ - R₁)/R₂ (constant for linear mapping) */
    if (R1 <= 0.0 || R2 <= R1) return NAN;
    return (R2 - R1) / R2;
}

void cylindrical_cloak_params(double r_prime, double R1, double R2,
                               double *eps_r, double *eps_phi, double *eps_z) {
    /* Parameters in the cloak region r' ∈ [R₁, R₂]:
     *
     * ε_r(r') = (r' - R₁)/r'
     * ε_φ(r') = r'/(r' - R₁)
     * ε_z(r') = [R₂/(R₂-R₁)]² · (r' - R₁)/r'
     *
     * For the reduced set (TE polarization, E along z), only ε_z, μ_r, μ_φ matter.
     * The full parameter set satisfies ε = μ everywhere (Pendry condition).
     *
     * Precondition: R₁ < r' < R₂
     */
    if (r_prime < R1 || r_prime > R2 || !eps_r || !eps_phi || !eps_z) {
        if (eps_r) *eps_r = NAN;
        if (eps_phi) *eps_phi = NAN;
        if (eps_z) *eps_z = NAN;
        return;
    }

    double dr = r_prime - R1;
    if (dr < 1e-15) dr = 1e-15; /* avoid division by zero at inner boundary */

    double scale = R2 / (R2 - R1);
    double scale_sq = scale * scale;

    *eps_r   = dr / r_prime;
    *eps_phi = r_prime / dr;
    *eps_z   = scale_sq * dr / r_prime;
}

/* ==========================================================================
 * L6: Spherical cloak (Pendry 2006)
 * ========================================================================== */

double spherical_cloak_radius(double r, double R1, double R2) {
    /* Same linear mapping: r'(r) = R₁ + r·(R₂-R₁)/R₂ */
    if (r < 0.0 || R1 <= 0.0 || R2 <= R1) return NAN;
    if (r > R2) return r;
    return R1 + r * (R2 - R1) / R2;
}

void spherical_cloak_params(double r_prime, double R1, double R2,
                             double *eps_r, double *eps_theta) {
    /* Spherical cloak material parameters:
     *
     * ε_r = μ_r = [R₂/(R₂-R₁)] · [(r'-R₁)/r']²
     * ε_θ = ε_φ = μ_θ = μ_φ = R₂/(R₂-R₁)
     *
     * Note: ε_θ and ε_φ are constant throughout the cloak!
     * Only ε_r varies with radius.
     */
    if (r_prime < R1 || r_prime > R2 || !eps_r || !eps_theta) {
        if (eps_r) *eps_r = NAN;
        if (eps_theta) *eps_theta = NAN;
        return;
    }

    double scale = R2 / (R2 - R1);
    double dr = r_prime - R1;
    if (dr < 1e-15) dr = 1e-15;

    *eps_r     = scale * (dr / r_prime) * (dr / r_prime);
    *eps_theta = scale;
}

/* ==========================================================================
 * L6: Carpet cloak (Li & Pendry 2008)
 * ========================================================================== */

double carpet_cloak_z_prime(double x, double z, double H, double sigma, double h) {
    /* z'(x,z) = z + H·exp(-x²/(2σ²))·(1 - z/h)
     *
     * Gaussian bump: at z=0, the surface has the full bump height.
     *               At z=h, the transformation is identity (z'=z).
     * For x→∞, exp(-x²/(2σ²)) → 0, so z' → z.
     */
    double x_sq_over_2sigma2 = x * x / (2.0 * sigma * sigma);
    double gaussian = exp(-x_sq_over_2sigma2);
    double z_factor = 1.0 - z / h;
    if (z_factor < 0.0) z_factor = 0.0; /* z > h: outside cloak region */

    return z + H * gaussian * z_factor;
}

double carpet_cloak_refractive_index(double x, double z, double H,
                                      double sigma, double h) {
    /* For the quasi-conformal carpet cloak (Li & Pendry 2008):
     *
     * The transformation minimizes anisotropy. In the reduced parameter
     * approximation, the required refractive index profile is:
     *
     * n(x,z) ≈ 1 + Δn(x,z)
     *
     * where Δn comes from the spatial distortion.
     *
     * Full formula requires computing the Jacobian. Here we implement
     * the approximate profile derived in Valentine et al. (2009):
     *
     * ∂z'/∂z = 1 - (H/h)·exp(-x²/(2σ²))
     * ∂z'/∂x = -(H·x/σ²)·exp(-x²/(2σ²))·(1-z/h)
     *
     * n(x,z) ≈ 1/√(∂z'/∂z)  for |∂z'/∂x| << |∂z'/∂z|  (quasi-conformal limit)
     */
    if (z > h) return 1.0; /* above cloak */
    if (z < 0.0) z = 0.0;

    double x_sq_over_2sigma2 = x * x / (2.0 * sigma * sigma);
    double gaussian = exp(-x_sq_over_2sigma2);
    double z_factor = 1.0 - z / h;

    double dzp_dz = 1.0 - (H / h) * gaussian;
    /* Prevent index from going below 0 or blowing up */
    if (dzp_dz < 0.05) dzp_dz = 0.05;

    double dzp_dx = -H * x * gaussian * z_factor / (sigma * sigma);
    dzp_dx = fabs(dzp_dx);

    /* Isotropic approximation: n ≈ 1/√(∂z'/∂z) */
    double n_approx = 1.0 / sqrt(dzp_dz);

    /* Add small correction from the x-derivative */
    n_approx += 0.5 * dzp_dx * dzp_dx / dzp_dz;

    return n_approx;
}

/* ==========================================================================
 * L3: General transformation tensor calculation (2D)
 * ========================================================================== */

double transformation_tensor_2d(double J_xx, double J_xz,
                                 double J_zx, double J_zz,
                                 double *T_xx, double *T_xz,
                                 double *T_zx, double *T_zz) {
    /* T = J·J^T / det(J)
     *
     * J = | J_xx  J_xz |
     *     | J_zx  J_zz |
     *
     * det = J_xx·J_zz - J_xz·J_zx
     *
     * J·J^T = | J_xx²+J_xz²   J_xx·J_zx+J_xz·J_zz |
     *         | J_zx·J_xx+J_zz·J_xz   J_zx²+J_zz² |
     *
     * T_ij = (J·J^T)_ij / det
     */
    double det = J_xx * J_zz - J_xz * J_zx;

    if (fabs(det) < 1e-15) {
        if (T_xx) *T_xx = NAN;
        if (T_xz) *T_xz = NAN;
        if (T_zx) *T_zx = NAN;
        if (T_zz) *T_zz = NAN;
        return det;
    }

    double JJT_xx = J_xx * J_xx + J_xz * J_xz;
    double JJT_xz = J_xx * J_zx + J_xz * J_zz;
    double JJT_zx = J_zx * J_xx + J_zz * J_xz;
    double JJT_zz = J_zx * J_zx + J_zz * J_zz;

    if (T_xx) *T_xx = JJT_xx / det;
    if (T_xz) *T_xz = JJT_xz / det;
    if (T_zx) *T_zx = JJT_zx / det;
    if (T_zz) *T_zz = JJT_zz / det;

    return det;
}

void cylindrical_cloak_jacobian(double r, double R1, double R2,
                                 double *Jr, double *Jp) {
    /* Jacobian of the cylindrical cloak transformation in 2D (r, φ):
     *
     * r'(r) = R₁ + r·(R₂-R₁)/R₂
     * φ' = φ
     *
     * J_rr = ∂r'/∂r = (R₂-R₁)/R₂
     * J_φφ = (r'/r)·(∂φ'/∂φ) = r'/r  [coordinate scale factor]
     *
     * Output Jr = J_rr, Jp = J_φφ * (r/R2) normalized
     */
    if (r <= 0.0) {
        if (Jr) *Jr = NAN;
        if (Jp) *Jp = NAN;
        return;
    }

    double r_prime = cylindrical_cloak_radius(r, R1, R2);

    if (Jr) *Jr = (R2 - R1) / R2;
    if (Jp) *Jp = r_prime / r;
}

/* ==========================================================================
 * L6: Field concentrator
 * ========================================================================== */

double concentrator_radius(double r, double R1, double R2, double R3) {
    /* Two-region transformation:
     *
     * Region 1 (r ≤ R₃):  r' = (R₁/R₃)·r  — compresses R₃ to R₁
     * Region 2 (R₃ < r ≤ R₂): r' = α·r + β
     *   where α = (R₂-R₁)/(R₂-R₃), β = R₂·(R₁-R₃)/(R₂-R₃)
     *
     * Boundary conditions:
     *   r'(R₃⁻) = R₁ = r'(R₃⁺)  — continuous at R₃
     *   r'(R₂) = R₂               — identity at outer boundary
     */
    if (r < 0.0 || R1 <= 0.0 || R2 <= R3 || R3 <= R1) return NAN;
    if (r > R2) return r;

    if (r <= R3) {
        return (R1 / R3) * r;
    } else {
        double alpha = (R2 - R1) / (R2 - R3);
        double beta = R2 * (R1 - R3) / (R2 - R3);
        return alpha * r + beta;
    }
}

/* ==========================================================================
 * L6: Field rotator
 * ========================================================================== */

double field_rotator_phi(double r, double phi, double theta_0,
                          double R1, double R2) {
    /* φ'(r,φ) = φ + θ₀·(R₂-r)/(R₂-R₁)  for R₁ ≤ r ≤ R₂
     *
     * At r=R₁: φ' = φ + θ₀  (full rotation)
     * At r=R₂: φ' = φ       (no rotation, matched to exterior)
     *
     * Inside r < R₁: φ' = φ + θ₀ (rigid rotation)
     * Outside r > R₂: φ' = φ (no rotation)
     *
     * Chen & Chan (2007) Appl. Phys. Lett. 90, 241105
     */
    if (r < 0.0 || R1 <= 0.0 || R2 <= R1) return NAN;

    if (r <= R1) {
        return phi + theta_0;
    } else if (r <= R2) {
        double weight = (R2 - r) / (R2 - R1);
        return phi + theta_0 * weight;
    } else {
        return phi; /* outside device, no rotation */
    }
}

/* ==========================================================================
 * L7: Illusion optics
 * ========================================================================== */

complex_scalar_t illusion_device_eps(complex_scalar_t eps_actual,
                                      complex_scalar_t eps_illusion,
                                      double T_ij) {
    /* Simplified 1D illusion device formula.
     *
     * To make a slab of actual ε look like it has illusion ε:
     *   ε_device = T · ε_actual
     *
     * where T = ε_illusion / ε_actual (in the simplest case).
     * For a general transformation, T_ij is computed from the Jacobian.
     *
     * Lai et al. (2009) Phys. Rev. Lett. 102, 253902
     */
    if (fabs(COMPLEX_ABS2(eps_actual)) < 1e-30) {
        return eps_illusion; /* degenerate */
    }

    double factor = T_ij;
    return COMPLEX_MAKE(factor * eps_actual.re, factor * eps_actual.im);
}

/* ==========================================================================
 * L7: Anti-object concept
 * ========================================================================== */

double anti_object_eps(double eps_object, double eps_background) {
    /* For a perfect cloak to hide an object of permittivity ε_obj
     * in a background ε_bg, an "anti-object" with permittivity
     * ε_anti = -ε_obj + 2·ε_bg must be placed at the image point.
     *
     * This annihilates the scattered field via destructive interference.
     *
     * Lai et al. (2009) — illusion optics
     */
    return -eps_object + 2.0 * eps_background;
}
