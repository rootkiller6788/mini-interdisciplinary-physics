/**
 * @file geomagnetism.h
 * @brief Geomagnetic field models, paleomagnetism, and magnetic anomalies.
 *
 * Knowledge coverage:
 *   L1 - Dipole field, IGRF coefficients, magnetic elements
 *   L2 - Geodynamo concept, secular variation
 *   L3 - Spherical harmonic expansion of magnetic potential
 *   L4 - Maxwell's equations (magnetostatics)
 *   L5 - Magnetic anomaly computation, pole reduction
 *   L6 - IGRF model, virtual geomagnetic pole
 *
 * Reference: Merrill, McElhinny & McFadden (1996), The Magnetic Field
 *            of the Earth (Paleomagnetism, the Core, and the Deep Mantle).
 *            Langel & Hinze (1998), The Magnetic Field of the Earth's
 *            Lithosphere.
 * MIT: 12.002 Physics and Chemistry of the Earth
 */

#ifndef GEOMAGNETISM_H
#define GEOMAGNETISM_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef GEO_MU0
#define GEO_MU0 1.25663706212e-6
#endif

/* ================================================================
 * L1+L6: Geomagnetic dipole field �?fundamental model
 * ================================================================ */

/**
 * @brief Geomagnetic dipole field components (radial, theta).
 *
 * V = (μ₀/4π)·(m·ŕ)/r² = (μ₀·m·cosθ)/(4π·r²)
 * Br = -∂V/∂r = (μ₀·2·m·cosθ)/(4π·r³)
 * Bθ = -(1/r)·∂V/∂�?= (μ₀·m·sinθ)/(4π·r³)
 * Bφ = 0 (axial dipole)
 *
 * where m = dipole moment �?7.8×10²² A·m² for Earth.
 *
 * @param r        radial distance from Earth center (m)
 * @param theta    colatitude (rad, 0=north pole)
 * @param dipole_moment  Earth's dipole moment (A·m²)
 * @param Br       output radial component (T, positive outward)
 * @param Btheta   output colatitude component (T, positive southward)
 * Complexity: O(1)
 */
void dipole_field_components(double r, double theta, double dipole_moment,
                              double *Br, double *Btheta);

/**
 * @brief Total dipole field intensity.
 * B = sqrt(Br² + Bθ²) = (μ₀·m)/(4π·r³)·sqrt(1 + 3·cos²θ)
 *
 * @param r     radial distance (m)
 * @param theta colatitude (rad)
 * @param m     dipole moment (A·m²)
 * @return total field intensity (T)
 * Complexity: O(1)
 */
double dipole_field_intensity(double r, double theta, double m);

/**
 * @brief Dipole field lines: r = r₀·sin²(θ) for a given field line.
 * Given colatitude θ, find r at which the field line crosses.
 *
 * @param r0    equatorial radius of field line (m), where θ=π/2
 * @param theta colatitude (rad)
 * @return r (m)
 * Complexity: O(1)
 */
double dipole_field_line_r(double r0, double theta);

/**
 * @brief Magnetic latitude from dipole field inclination.
 * tan(I) = 2·tan(λ)  where I = inclination, λ = magnetic latitude
 * Equivalently: λ = atan(tan(I)/2)
 *
 * @param inclination_rad  inclination angle (rad, positive downward in NH)
 * @return magnetic latitude (rad)
 * Complexity: O(1)
 */
double magnetic_latitude_from_inclination(double inclination_rad);

/**
 * @brief Inclination from magnetic latitude (dipole formula).
 * I = atan(2·tan(λ))
 *
 * @param mag_lat_rad  magnetic latitude (rad)
 * @return inclination (rad)
 * Complexity: O(1)
 */
double inclination_from_mag_lat(double mag_lat_rad);

/* ================================================================
 * L1: Magnetic elements �?declination, inclination, total field
 * ================================================================ */

/**
 * @brief Compute declination, inclination, and total intensity
 *        from field components (X,Y,Z) in local ENU frame.
 *
 * D = atan2(Y, X)        declination (E of N)
 * I = atan2(Z, H)        inclination (below horizontal)
 * F = sqrt(X²+Y²+Z²)     total intensity
 * H = sqrt(X²+Y²)        horizontal intensity
 *
 * @param X,Y,Z  field components (nT): X=north, Y=east, Z=down
 * @param D,I,F,H  output: declination(rad), inclination(rad), total(nT), horizontal(nT)
 * Complexity: O(1)
 */
void magnetic_elements(double X, double Y, double Z,
                        double *D, double *I, double *F, double *H);

/* ================================================================
 * L5: Magnetic anomaly of simple bodies
 * ================================================================ */

/**
 * @brief Total-field magnetic anomaly of a buried sphere (dipole approximation).
 * ΔT = (μ₀/(4π))·(m·R)·(3·(F·R)²/R�?- F·F/R³)
 *
 * Simplified: ΔT �?(μ₀/(4π))·(m/r³)·(3·cos²I·sin²θ - 1)
 *
 * @param x          horizontal distance from center (m)
 * @param zc         depth to center (m)
 * @param R          sphere radius (m)
 * @param chi        magnetic susceptibility (SI)
 * @param B0         inducing field intensity (T)
 * @param I_rad      inclination of inducing field (rad)
 * @param D_rad      declination of inducing field (rad)
 * @return total-field anomaly (T)
 * Complexity: O(1)
 */
double sphere_magnetic_anomaly(double x, double zc, double R, double chi,
                                double B0, double I_rad, double D_rad);

/**
 * @brief Magnetic anomaly of a vertical prism (2.5D, simplified).
 * ΔT = 2·k·B0·Fe·(volume integral)
 * Fe = geometric factor depending on geometry and field direction.
 *
 * Simplified line-source approximation for a thin dike:
 * ΔT(x) = 2·k·B0·Fe·t·zc/(x²+zc²)
 *
 * @param x        profile coordinate (m)
 * @param zc       depth to top of dike (m)
 * @param t        dike thickness (m)
 * @param chi      susceptibility (SI)
 * @param B0       inducing field (T)
 * @param Fe       geometric factor (sin²I for E-W striking in N hemisphere)
 * @return total-field anomaly (T)
 * Complexity: O(1)
 */
double dike_magnetic_anomaly(double x, double zc, double t,
                              double chi, double B0, double Fe);

/**
 * @brief Reduction-to-pole (RTP) operator �?simplified 2D.
 * Converts anomaly at magnetic latitude to pole-equivalent.
 * |RTP(k)| = 1 / (sin²I + cos²I·cos²(D-φ_k))
 *
 * Simplified: RTP_factor �?1/sin²I for E-W profile at low latitudes.
 *
 * @param I_rad   inclination (rad)
 * @return RTP amplitude factor
 * Complexity: O(1)
 */
double reduction_to_pole_factor(double I_rad);

/* ================================================================
 * L6: Virtual Geomagnetic Pole (VGP)
 * ================================================================ */

/**
 * @brief Virtual geomagnetic pole from paleomagnetic direction.
 * Given site (λ_s, φ_s) and remanent direction (D, I), compute VGP.
 *
 * colatitude p: cot p = (1/2)·tan(I)
 * VGP latitude: λ_p = asin(sin λ_s·cos p + cos λ_s·sin p·cos D)
 * VGP longitude: φ_p = φ_s + β  (with quadrant correction)
 *
 * @param site_lat_rad   site latitude (rad)
 * @param site_lon_rad   site longitude (rad)
 * @param D_rad          declination of remanence (rad)
 * @param I_rad          inclination of remanence (rad)
 * @param vgp_lat_rad    output VGP latitude (rad)
 * @param vgp_lon_rad    output VGP longitude (rad)
 * Complexity: O(1)
 */
void virtual_geomagnetic_pole(double site_lat_rad, double site_lon_rad,
                               double D_rad, double I_rad,
                               double *vgp_lat_rad, double *vgp_lon_rad);

/**
 * @brief Paleolatitude from inclination (dipole hypothesis).
 * tan(I) = 2·tan(λ_mag)
 * λ_mag = atan(tan(I)/2)
 *
 * This is the foundation of paleogeographic reconstruction.
 *
 * @param I_rad  inclination (rad)
 * @return paleolatitude (rad)
 * Complexity: O(1)
 */
double paleolatitude_from_inclination(double I_rad);

/* ================================================================
 * L2+L6: Curie depth �?magnetic bottom of crust
 * ================================================================ */

/**
 * @brief Curie temperature depth �?simple thermal model.
 * Depth where T = T_Curie (�?80°C for magnetite).
 * z_Curie = (T_Curie - T_surface) / dT_dz
 *
 * @param T_surface      surface temperature (°C)
 * @param T_curie        Curie temperature (°C)
 * @param geothermal_gradient  geothermal gradient (°C/km)
 * @return Curie depth (km), -1 on invalid
 * Complexity: O(1)
 */
double curie_depth(double T_surface, double T_curie, double geothermal_gradient);

/* ================================================================
 * L2: Magnetotelluric basics �?impedance
 * ================================================================ */

/**
 * @brief Apparent resistivity from magnetotelluric impedance.
 * ρ_a = |Z|² / (ω·μ₀) = |E|² / (ω·μ₀·|H|²)
 *
 * Cagniard (1953): Basic theory of the magneto-telluric method.
 *
 * @param E_horiz  horizontal electric field (V/m)
 * @param H_horiz  orthogonal horizontal magnetic field (A/m)
 * @param omega    angular frequency (rad/s)
 * @return apparent resistivity (Ω·m)
 * Complexity: O(1)
 */
double mt_apparent_resistivity(double E_horiz, double H_horiz, double omega);

/**
 * @brief Skin depth for MT sounding.
 * δ = sqrt(2·ρ/(ω·μ₀))
 *
 * @param rho_a  apparent resistivity (Ω·m)
 * @param omega  angular frequency (rad/s)
 * @return skin depth (m)
 * Complexity: O(1)
 */
double mt_skin_depth(double rho_a, double omega);

/* ================================================================
 * L3: IGRF simplified �?spherical harmonic representation
 * ================================================================ */

/**
 * @brief IGRF magnetic potential evaluated at a point (simplified).
 * V(r,θ,φ) = R_E Σ (R_E/r)^(n+1) Σ [g_n^m·cos(mφ) + h_n^m·sin(mφ)]·P_n^m(cos θ)
 *
 * This simplified version uses only the axial dipole (n=1, m=0) term:
 * V = R_E·(R_E/r)²·g₁⁰·cos(θ)
 *
 * @param r          radial distance (m)
 * @param theta      colatitude (rad)
 * @param g10        Gauss coefficient g₁⁰ for dipole (nT)
 * @param RE         reference Earth radius (m)
 * @return magnetic potential V (nT·m)
 * Complexity: O(1)
 */
double igrf_dipole_potential(double r, double theta, double g10, double RE);

/**
 * @brief Evaluate associated Legendre polynomial P_n^m(cos θ).
 * Uses recurrence: (n-m+1)·P_{n+1}^m = (2n+1)·x·P_n^m - (n+m)·P_{n-1}^m
 *
 * @param n  degree (0 �?n)
 * @param m  order (0 �?m �?n)
 * @param x  cos(colatitude), |x| �?1
 * @return P_n^m(x)
 * Complexity: O(n)
 */
double legendre_schmidt(double n, double m, double x);

/**
 * @brief Schmidt semi-normalized associated Legendre function.
 * P_schmidt = P_n^m(cos θ) for m=0; �?2·(n-m)!/(n+m)!)·P_n^m(cos θ) for m>0
 *
 * Used in geomagnetism (IGRF/DGRF) for historical reasons.
 *
 * @param n    degree
 * @param m    order
 * @param x    cos(colatitude)
 * @return Schmidt-normalized Legendre function value
 * Complexity: O(n²)
 */
double schmidt_legendre(int n, int m, double x);

#endif /* GEOMAGNETISM_H */