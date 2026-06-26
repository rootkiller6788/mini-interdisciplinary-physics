/**
 * @file geomagnetism.c
 * @brief Geomagnetic field models: dipole field, magnetic elements,
 *        anomalies, VGP computation, and IGRF basics.
 *
 * Knowledge: L1 (Dipole field, magnetic elements),
 *            L2 (Geodynamo, secular variation),
 *            L3 (Spherical harmonics),
 *            L4 (Magnetostatics),
 *            L5 (Anomaly computation, RTP),
 *            L6 (IGRF dipole, VGP, paleolatitude)
 *
 * Reference: Merrill, McElhinny & McFadden (1996), The Magnetic
 *            Field of the Earth. Langel & Hinze (1998).
 */

#include "geomagnetism.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>

/* Earth dipole moment ≈ 7.8×10²² A·m² (IGRF-13, 2020) */
#define GEO_DIPOLE_MOMENT 7.8e22

/* ================================================================
 * L1: Dipole field components
 * ================================================================
 *
 * The geomagnetic field is dominantly dipolar (∼90% at surface).
 * Gauss (1839) showed this using spherical harmonic analysis.
 *
 * The scalar potential of a dipole aligned with Earth's axis:
 *   V = (μ₀/4π)·(m·cos θ)/r²
 *
 * Field components (in spherical coordinates r,θ,φ):
 *   Br = -∂V/∂r = (μ₀/4π)·(2m·cos θ)/r³
 *   Bθ = -(1/r)·∂V/∂θ = (μ₀/4π)·(m·sin θ)/r³
 *   Bφ = 0 (axial symmetry)
 *
 * Sign convention: θ = 0 at geographic north (colatitude).
 *   Br positive outward (negative in northern hemisphere).
 *   Bθ positive southward (northward horizontal in NH).
 */
void dipole_field_components(double r, double theta, double dipole_moment,
                              double *Br, double *Btheta)
{
    if (r <= 0.0 || !Br || !Btheta) return;

    double factor = GEO_MU0 * dipole_moment / (4.0 * M_PI * r * r * r);
    *Br = factor * 2.0 * cos(theta);
    *Btheta = factor * sin(theta);
}

/* Total intensity: B = sqrt(Br²+ Bθ²) = (μ₀·m/(4π·r³))·√(1+3cos²θ) */
double dipole_field_intensity(double r, double theta, double m)
{
    if (r <= 0.0) return -1.0;
    double factor = GEO_MU0 * m / (4.0 * M_PI * r * r * r);
    return factor * sqrt(1.0 + 3.0 * cos(theta) * cos(theta));
}

/* ================================================================
 * L2: Dipole field line equation
 * ================================================================
 *
 * Field lines satisfy: dr/Br = r·dθ/Bθ
 * Integrating: r = r₀·sin²(θ)
 *
 * where r₀ is the equatorial crossing radius of the field line.
 * At the Earth's surface (r=Re), the field line's footpoint
 * colatitude satisfies: sin²(θ_f) = Re/r₀
 *
 * The auroral oval maps to field lines with r₀ ≈ 6-10 Re
 * → θ_f ≈ 15-23° → magnetic latitude ≈ 67-75°.
 */
double dipole_field_line_r(double r0, double theta)
{
    if (r0 <= 0.0) return -1.0;
    double sin_theta = sin(theta);
    return r0 * sin_theta * sin_theta;
}

/* ================================================================
 * L6: Dipole formula for inclination → latitude
 * ================================================================
 *
 * tan(I) = 2·tan(λ_mag)  where I = inclination, λ = magnetic latitude
 * → λ_mag = atan(tan(I)/2)
 *
 * This is the geocentric axial dipole (GAD) hypothesis.
 * It's the basis for paleomagnetic continent reconstruction:
 * measure remanent inclination → compute paleolatitude.
 */
double magnetic_latitude_from_inclination(double inclination_rad)
{
    return atan(tan(inclination_rad) / 2.0);
}

double inclination_from_mag_lat(double mag_lat_rad)
{
    return atan(2.0 * tan(mag_lat_rad));
}

/* ================================================================
 * L1: Magnetic elements
 * ================================================================
 *
 * Navigators and surveyors need:
 *   D (declination): angle between true N and magnetic N
 *   I (inclination): angle below horizontal
 *   F (total intensity): scalar magnitude
 *   H (horizontal intensity): sqrt(X²+Y²)
 *
 * X = north component, Y = east component, Z = down component.
 * D = atan2(Y, X), I = atan2(Z, H).
 *
 * At the magnetic equator: I ≈ 0°, H ≈ F.
 * At the magnetic poles: I ≈ ±90°, H ≈ 0.
 */
void magnetic_elements(double X, double Y, double Z,
                        double *D, double *I, double *F, double *H)
{
    double H_local = sqrt(X * X + Y * Y);
    double F_local = sqrt(X * X + Y * Y + Z * Z);

    if (D) *D = atan2(Y, X);
    if (I) *I = atan2(Z, H_local);
    if (F) *F = F_local;
    if (H) *H = H_local;
}

/* ================================================================
 * L5: Sphere magnetic anomaly
 * ================================================================
 *
 * A buried magnetized sphere produces a dipole anomaly.
 * The total field anomaly ΔT is:
 *
 * ΔT ≈ (μ₀/4π)·(m/r³)·(3·cos²I·sin²θ - 1)
 *
 * where the induced magnetization: m = χ·V·B₀/μ₀
 *
 * For χ << 1 (typical crustal rocks): anomaly amplitude ≈ few nT to
 * hundreds of nT. Iron ore bodies can reach 10⁵ nT.
 */
double sphere_magnetic_anomaly(double x, double zc, double R, double chi,
                                double B0, double I_rad, double D_rad)
{
    if (zc <= 0.0 || R <= 0.0 || B0 <= 0.0) return -DBL_MAX;

    (void)D_rad; /* D affects the 3D geometry, simplified here */

    double r = sqrt(x * x + zc * zc);
    if (r < 1e-10) return 0.0;

    /* Induced magnetic moment of sphere */
    double volume = (4.0 / 3.0) * M_PI * R * R * R;
    double m = chi * volume * B0 / GEO_MU0;

    /* Anomaly: dipole approximation */
    double sin_I = sin(I_rad);
    double cos_I = cos(I_rad);

    /* For profile through center: θ = atan2(x, zc) gives local geometry */
    double factor = GEO_MU0 * m / (4.0 * M_PI * r * r * r);

    /* Direction cosine of field along profile */
    double cos_field = (x * cos_I + zc * sin_I) / r;
    /* 3*cos^2(θ) - 1 term from dipole interaction; sin_field unused here */
    (void)sqrt(1.0 - cos_field * cos_field);

    /* Simplified anomaly: principal term */
    double anomaly = factor * (3.0 * cos_field * cos_field - 1.0);

    return anomaly;
}

/* ================================================================
 * L5: Dike magnetic anomaly (thin infinite dike)
 * ================================================================
 *
 * A thin, vertical, infinitely extending dike produces a
 * characteristic asymmetric anomaly (if not at the pole).
 * The shape reveals dip and depth.
 *
 * Simplified line-source approximation:
 *   ΔT = 2·χ·B₀·Fe·t·zc / (x² + zc²)
 *
 * Fe = geometric factor depending on field direction and dike strike.
 * For E-W striking dike in N hemisphere: Fe ≈ sin²I.
 */
double dike_magnetic_anomaly(double x, double zc, double t,
                              double chi, double B0, double Fe)
{
    if (zc <= 0.0 || t <= 0.0 || B0 <= 0.0) return -DBL_MAX;

    double denom = x * x + zc * zc;
    if (denom < 1e-10) return 0.0;

    return 2.0 * chi * B0 * Fe * t * zc / denom;
}

/* ================================================================
 * L5: Reduction-to-pole factor
 * ================================================================
 *
 * At the magnetic pole (I=±90°), anomalies are symmetric and
 * centered over their sources. At lower latitudes, anomalies
 * are skewed. RTP transforms the anomaly to its pole-equivalent
 * form, simplifying interpretation.
 *
 * 2D RTP amplitude factor: 1/(sin²I + cos²I·cos²(D-φ_profile))
 * Simplified: ≈ 1/sin²I for N-S profiles.
 *
 * At the equator (I=0°), RTP is unstable (division by near-zero),
 * requiring regularization.
 */
double reduction_to_pole_factor(double I_rad)
{
    double sin_I = sin(I_rad);
    if (fabs(sin_I) < 1e-6) return 1e6; /* avoid division by zero */
    return 1.0 / (sin_I * sin_I);
}

/* ================================================================
 * L6: Virtual Geomagnetic Pole (VGP)
 * ================================================================
 *
 * Given a paleomagnetic direction (D, I) at site (λ_s, φ_s),
 * the VGP is computed assuming a geocentric dipole:
 *
 * Colatitude of VGP: p = arccot((1/2)·tan(I))
 *   → cot p = (1/2)·tan(I)  →  p = atan(2/tan(I))
 * VGP latitude: λ_p = asin(sin λ_s·cos p + cos λ_s·sin p·cos D)
 * VGP longitude: φ_p = φ_s + asin(sin p·sin D / cos λ_p)
 *
 * This is the fundamental calculation in paleomagnetism.
 * VGP scatter → paleosecular variation → constraints on
 * geomagnetic field morphology through time.
 */
void virtual_geomagnetic_pole(double site_lat_rad, double site_lon_rad,
                               double D_rad, double I_rad,
                               double *vgp_lat_rad, double *vgp_lon_rad)
{
    if (!vgp_lat_rad || !vgp_lon_rad) return;

    /* Magnetic colatitude p */
    /* tan(I) = 2·cot(p)  →  cot(p) = tan(I)/2  →  p = atan(2/tan(I)) */
    double tan_I = tan(I_rad);
    double p;
    if (fabs(tan_I) < 1e-10) {
        p = M_PI / 2.0; /* equator → VGP at 90° colatitude */
    } else {
        p = atan(2.0 / tan_I);
        if (p < 0.0) p += M_PI;
    }

    /* VGP latitude */
    double sin_lat_vgp = sin(site_lat_rad) * cos(p)
                       + cos(site_lat_rad) * sin(p) * cos(D_rad);

    /* Clamp to [-1, 1] */
    if (sin_lat_vgp > 1.0) sin_lat_vgp = 1.0;
    if (sin_lat_vgp < -1.0) sin_lat_vgp = -1.0;

    *vgp_lat_rad = asin(sin_lat_vgp);

    /* VGP longitude (with sign determination) */
    double sin_beta = sin(p) * sin(D_rad) / cos(*vgp_lat_rad);
    if (sin_beta > 1.0) sin_beta = 1.0;
    if (sin_beta < -1.0) sin_beta = -1.0;

    double beta = asin(sin_beta);

    /* Quadrant correction */
    double cos_beta_check = cos(p) - sin(site_lat_rad) * sin_lat_vgp;
    if (cos_beta_check < 0.0) {
        beta = M_PI - beta;
    }

    *vgp_lon_rad = site_lon_rad + beta;

    /* Normalize longitude to [-π, π] */
    while (*vgp_lon_rad > M_PI) *vgp_lon_rad -= 2.0 * M_PI;
    while (*vgp_lon_rad < -M_PI) *vgp_lon_rad += 2.0 * M_PI;
}

/* ================================================================
 * L6: Paleolatitude from inclination (GAD hypothesis)
 * ================================================================
 *
 * Under the Geocentric Axial Dipole hypothesis:
 *   tan(I) = 2·tan(λ_p)
 * → λ_p = atan(tan(I)/2)
 *
 * This assumes: (1) the field is a pure geocentric dipole,
 * (2) time-averaged to remove secular variation.
 * Valid for ≥ 10⁴-10⁵ yr averages.
 */
double paleolatitude_from_inclination(double I_rad)
{
    return atan(tan(I_rad) / 2.0);
}

/* ================================================================
 * L2+L6: Curie depth
 * ================================================================
 *
 * Magnetite loses its ferrimagnetism above the Curie temperature
 * (~580°C). This defines the magnetic bottom of the crust.
 *
 * In continental crust with dT/dz ≈ 25°C/km:
 *   z_Curie = (580 - 10) / 25 ≈ 23 km
 *
 * In oceanic regions near ridges, Curie depth can be <5 km.
 * Mapping Curie depth → thermal structure of the lithosphere.
 */
double curie_depth(double T_surface, double T_curie, double geothermal_gradient)
{
    if (geothermal_gradient <= 0.0 || T_curie <= T_surface) return -1.0;
    return (T_curie - T_surface) / geothermal_gradient;
}

/* ================================================================
 * L2: Magnetotelluric apparent resistivity and skin depth
 * ================================================================
 *
 * MT measures natural EM field variations to probe conductivity
 * structure from near-surface to >100 km depth.
 *
 * |Z| = |E|/|H|, ρ_a = |Z|²/(ω·μ₀)
 *
 * Skin depth δ = √(2·ρ/(ω·μ₀)) controls penetration.
 * Low frequencies → deep penetration → mantle sensing.
 */
double mt_apparent_resistivity(double E_horiz, double H_horiz, double omega)
{
    if (H_horiz <= 0.0 || omega <= 0.0) return -1.0;
    double Z = E_horiz / H_horiz;
    return Z * Z / (omega * GEO_MU0);
}

double mt_skin_depth(double rho_a, double omega)
{
    if (rho_a <= 0.0 || omega <= 0.0) return -1.0;
    return sqrt(2.0 * rho_a / (omega * GEO_MU0));
}

/* ================================================================
 * L3: IGRF simplified — dipole potential
 * ================================================================
 *
 * The full IGRF uses spherical harmonics up to n=13 (195 coefficients).
 * The dominant term is g₁⁰ (axial dipole, ~ -29500 nT for IGRF-13).
 *
 * V(r,θ) = R_E·(R_E/r)²·g₁⁰·cos(θ)   [nT·m]
 *
 * The negative sign of g₁⁰ indicates the dipole points southward
 * → Earth's magnetic north pole is actually a south magnetic pole.
 */
double igrf_dipole_potential(double r, double theta, double g10, double RE)
{
    if (r <= 0.0 || RE <= 0.0) return -DBL_MAX;
    return RE * (RE / r) * (RE / r) * g10 * cos(theta);
}

/* ================================================================
 * L3: Associated Legendre polynomial (unnormalized)
 * ================================================================
 *
 * P_n^m(x) = (1-x²)^{m/2} · d^m/dx^m P_n(x)
 *
 * Computed via recurrence:
 *   P_n^n = -(2n-1)·√(1-x²)·P_{n-1}^{n-1}
 *   P_n^m = ((2n-1)·x·P_{n-1}^m - (n+m-1)·P_{n-2}^m) / (n-m)
 *
 * These are the building blocks of spherical harmonic expansions
 * for gravity, magnetic, and geoid fields.
 */
double legendre_schmidt(double n, double m, double x)
{
    /* Simplified: only integer n,m supported */
    int ni = (int)n;
    int mi = (int)m;

    if (mi < 0 || ni < mi) return 0.0;
    if (ni == 0 && mi == 0) return 1.0;

    /* Use recurrence for associated Legendre */
    double sin_theta = sqrt(1.0 - x * x);
    if (sin_theta < 1e-15) sin_theta = 1e-15;

    /* P_m^m */
    double pmm = 1.0;
    double fact = 1.0;
    for (int i = 1; i <= mi; i++) {
        pmm *= -fact * sin_theta;
        fact += 2.0;
    }

    if (ni == mi) return pmm;

    /* P_{m+1}^m */
    double pm1m = (2.0 * mi + 1.0) * x * pmm;

    if (ni == mi + 1) return pm1m;

    /* Recurse upward */
    double pnm = 0.0;
    for (int nn = mi + 2; nn <= ni; nn++) {
        pnm = ((2.0 * nn - 1.0) * x * pm1m - (nn + mi - 1.0) * pmm) / (nn - mi);
        pmm = pm1m;
        pm1m = pnm;
    }

    return pnm;
}

/* ================================================================
 * L3: Schmidt semi-normalized Legendre function
 * ================================================================
 *
 * P_schmidt(n,m,x) = P_n^m(x)           for m=0
 *                   = √(2·(n-m)!/(n+m)!) · P_n^m(x)   for m>0
 *
 * Schmidt normalization is the historical standard in geomagnetism.
 * It makes the spherical harmonic coefficients comparable across
 * degrees (each harmonic contributes equally to mean square field).
 *
 * Computed iteratively via recurrence to avoid factorial overflow.
 */
double schmidt_legendre(int n, int m, double x)
{
    if (m < 0 || n < m) return 0.0;

    /* P_n^m (unnormalized) */
    double pnm = legendre_schmidt((double)n, (double)m, x);

    if (m == 0) return pnm;

    /* Schmidt factor: sqrt(2·(n-m)!/(n+m)!) */
    /* Compute iteratively to avoid factorial overflow */
    double factor = 1.0;
    for (int k = n - m + 1; k <= n + m; k++) {
        factor /= (double)k;
    }
    factor = sqrt(2.0 * factor);

    /* For m>0, compute factorial ratio properly */
    double log_factor = 0.0;
    for (int k = n - m + 1; k <= n + m; k++) {
        log_factor -= 0.5 * log((double)k);
    }
    log_factor += 0.5 * log(2.0);

    return pnm * exp(log_factor);
}