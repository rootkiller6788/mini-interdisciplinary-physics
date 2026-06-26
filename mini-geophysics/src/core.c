/**
 * @file core.c
 * @brief Implementation of core geophysics definitions 鈥?Earth model,
 *        velocity-density transforms, and coordinate utilities.
 *
 * Knowledge: L1 (Definitions), L2 (Core Concepts), L6 (Canonical Systems)
 *
 * Reference: PREM (Dziewonski & Anderson 1981), PEPI 25, 297-356.
 */

#include "geophysics_core.h"
#include <math.h>
#include <stdlib.h>

/* ================================================================
 * Gardner's relation: 蟻 = a * Vp^b
 * ================================================================
 *
 * Knowledge L2: Empirical rock physics relationship.
 * For typical sand-shale sequences, a=0.31, b=0.25 gives 蟻 in g/cm^3.
 * The physical basis: higher Vp generally means denser, less porous rock.
 */
double gardner_rho(double vp, double a, double b)
{
    if (vp <= 0.0) return -1.0;
    if (a <= 0.0 || b <= 0.0) return -1.0;
    return a * pow(vp, b);
}

/* ================================================================
 * Birch's law: Vp = a + b*rho
 * ================================================================
 *
 * Knowledge L2: Linear relation between velocity and density for
 * mantle minerals (Birch 1961). For upper mantle:
 * Vp 鈮?0.97 + 2.0*蟻  (km/s, g/cm^3).
 *
 * This is the basis for interpreting mantle composition from tomography.
 */
double birch_vp(double rho, double a, double b)
{
    if (rho <= 0.0) return -1.0;
    return a + b * rho;
}

/* ================================================================
 * Nafe-Drake curve (piecewise linear)
 * ================================================================
 *
 * Knowledge L2: Empirical velocity-density relation widely used in
 * marine geophysics. Based on lab measurements of marine sediments
 * and upper crustal rocks.
 *
 * Ludwig, Nafe & Drake (1970): vp-蟻 relation for marine sediments.
 */
double nafe_drake_rho(double vp)
{
    if (vp <= 1.5) return 1.0;
    if (vp <= 2.0) return 1.8;
    if (vp <= 3.0) return 1.93 + 0.2 * (vp - 2.0);
    if (vp <= 4.0) return 2.13 + 0.17 * (vp - 3.0);
    if (vp <= 5.0) return 2.30 + 0.15 * (vp - 4.0);
    if (vp <= 6.0) return 2.45 + 0.15 * (vp - 5.0);
    if (vp <= 7.0) return 2.60 + 0.18 * (vp - 6.0);
    /* vp > 7.0 */
    return 2.78 + 0.15 * (vp - 7.0);
}

/* ================================================================
 * PREM density 鈥?simplified piecewise model
 * ================================================================
 *
 * Knowledge L6: The Preliminary Reference Earth Model is the standard
 * 1D Earth model. This simplified version provides density at any
 * radius using representative layer values and linear interpolation.
 *
 * Layers: Inner core (0-1221.5), Outer core (1221.5-3480),
 *          Lower mantle (3480-5701), Transition zone (5701-5971),
 *          Upper mantle (5971-6346.6), Crust (6346.6-6371)
 */
double prem_density(double r)
{
    /* Pre-computed key radii (km) and densities (g/cm^3 then converted) */
    static const double radii_km[11] = {
        0.0,    1221.5, 1221.5, 3480.0, 3480.0,
        5701.0, 5701.0, 5971.0, 5971.0, 6346.6,
        6371.0
    };
    static const double rho_vals[11] = {
        13.088, 13.088, 12.177, 9.903, 5.566,
        5.566,  4.381,  3.992,  3.543,  3.380,
        2.600
    };

    double r_km = r / 1000.0;
    if (r_km < 0.0) return -1.0;
    if (r_km >= 6371.0) return 2600.0;  /* surface rho ~2.6 g/cm^3 = 2600 kg/m^3 */ /* atmosphere */

    /* Locate which layer r_km is in */
    for (int i = 0; i < 10; i++) {
        if (r_km >= radii_km[i] && r_km <= radii_km[i+1]) {
            if (radii_km[i+1] - radii_km[i] < 1.0) {
                /* jump discontinuity 鈥?return upper value */
                return rho_vals[i+1] * 1000.0;
            }
            double frac = (r_km - radii_km[i]) / (radii_km[i+1] - radii_km[i]);
            return (rho_vals[i] + frac * (rho_vals[i+1] - rho_vals[i])) * 1000.0;
        }
    }
    return -1.0;
}

/* ================================================================
 * PREM pressure by hydrostatic integration
 * ================================================================
 *
 * Knowledge L6: Pressure at depth is computed from dP/dr = -蟻(r)路g(r).
 * We approximate gravity using Gauss's law inside a spherical Earth,
 * integrating the density profile analytically in piecewise fashion.
 */
double prem_pressure(double r)
{
    double r_km = r / 1000.0;
    if (r_km < 0.0 || r_km > 6371.0) return -1.0;

    /* Numerical integration of dP = -rho(r) * g(r) * dr
     * g(r) = G * M_enclosed(r) / r^2
     * Step from surface down to r in increments */
    int nsteps = 1000;
    double dr = (6371.0 - r_km) / nsteps;
    double pressure = 1.01325e5; /* surface atmospheric pressure */
    double rp = 6371.0;

    for (int i = 0; i < nsteps; i++) {
        double r_mid = (rp + rp - dr) / 2.0;
        if (r_mid <= 0.0) break;
        double rho_mid = prem_density(r_mid * 1000.0);
        if (rho_mid < 0) break;
        double M_enc = prem_mass_enclosed(r_mid * 1000.0);
        if (M_enc < 0) break;
        double gr = GEO_G * M_enc / ((r_mid * 1000.0) * (r_mid * 1000.0));
        pressure += rho_mid * gr * (dr * 1000.0);
        rp -= dr;
    }
    return pressure;
}

/* ================================================================
 * PREM gravity profile
 * ================================================================
 *
 * Knowledge L6: Gravity inside the Earth increases slightly with
 * depth in the upper mantle (due to high core density), peaks at
 * the CMB (~10.7 m/s^2), then decreases to zero at center.
 */
double prem_gravity(double r)
{
    if (r <= 0.0) return 0.0;
    if (r >= GEO_R_MEAN) return GEO_G0_MEAN;

    double M_enc = prem_mass_enclosed(r);
    if (M_enc < 0) return -1.0;
    return GEO_G * M_enc / (r * r);
}

/* ================================================================
 * PREM mass enclosed 鈥?analytic piecewise integration
 * ================================================================
 *
 * Knowledge L1+L6: The mass distribution is the fundamental property
 * that determines the gravity field. This simplified model estimates
 * M(r) using representative densities for each spherical shell.
 */
double prem_mass_enclosed(double r)
{
    double r_km = r / 1000.0;
    if (r_km <= 0.0) return 0.0;
    if (r_km >= 6371.0) return GEO_ME;

    /* Layers and their mean densities (kg/m^3) */
    struct layer { double r_top_km; double rho_mean; };
    static const struct layer layers[] = {
        {1221.5, 13000.0},   /* inner core */
        {3480.0, 11000.0},   /* outer core */
        {5701.0, 5000.0},    /* lower mantle */
        {5971.0, 4200.0},    /* transition zone */
        {6346.6, 3600.0},    /* upper mantle */
        {6371.0, 2800.0}     /* crust */
    };
    static const int n_layers = 6;

    double mass = 0.0;
    double r_bottom = 0.0;

    for (int i = 0; i < n_layers; i++) {
        double r_top_this = layers[i].r_top_km;
        if (r_km <= r_bottom) break;

        double r_eff_top = (r_km < r_top_this) ? r_km : r_top_this;
        double vol_sphere_top = (4.0 / 3.0) * M_PI * pow(r_eff_top * 1000.0, 3);
        double vol_sphere_bot = (4.0 / 3.0) * M_PI * pow(r_bottom * 1000.0, 3);
        double vol_layer = vol_sphere_top - vol_sphere_bot;
        mass += vol_layer * layers[i].rho_mean;
        r_bottom = r_top_this;
    }
    return mass;
}

/* ================================================================
 * Coordinate conversions
 * ================================================================ */

double geocentric_to_geodetic_lat(double gc_lat, double flattening)
{
    if (flattening <= 0.0 || flattening >= 1.0) return gc_lat;
    double one_minus_f_sq = (1.0 - flattening) * (1.0 - flattening);
    return atan(tan(gc_lat) / one_minus_f_sq);
}

double earth_radius_at_latitude(double geodetic_lat)
{
    double sin_lat = sin(geodetic_lat);
    double cos_lat = cos(geodetic_lat);
    double num = (GEO_RE * GEO_RE * cos_lat) * (GEO_RE * GEO_RE * cos_lat)
               + (GEO_RP * GEO_RP * sin_lat) * (GEO_RP * GEO_RP * sin_lat);
    double den = (GEO_RE * cos_lat) * (GEO_RE * cos_lat)
               + (GEO_RP * sin_lat) * (GEO_RP * sin_lat);
    return sqrt(num / den);
}

double spherical_band_area(double lat1, double lat2, double r)
{
    /* Area = 2蟺R虏 |sin(lat2) - sin(lat1)| */
    if (lat1 > lat2) { double tmp = lat1; lat1 = lat2; lat2 = tmp; }
    return 2.0 * M_PI * r * r * fabs(sin(lat2) - sin(lat1));
}