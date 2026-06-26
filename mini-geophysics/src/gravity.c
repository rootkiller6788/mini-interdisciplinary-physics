/**
 * @file gravity.c
 * @brief Implementation of gravity field modeling: anomalies, isostasy,
 *        terrain corrections, and geoid computation.
 *
 * Knowledge: L1 (Definitions), L2 (Isostasy), L4 (Newton's law),
 *            L5 (Terrain correction, prism integration), L6 (Bouguer pipeline)
 *
 * Reference: Telford, Geldart & Sheriff (1990), Applied Geophysics.
 *            Turcotte & Schubert (2014), Geodynamics.
 */

#include "geophysics_core.h"
#include "gravity.h"
#include <math.h>
#include <float.h>

/* ================================================================
 * L1: Free-air anomaly
 * ================================================================
 *
 * Free-air correction accounts for elevation above the geoid.
 * dg_FAC = -閳揩/閳楷璺痟 閳?0.3086璺痟 mgal (h in meters)
 *
 * The sign convention: observed gravity at height is lower than at
 * datum, so we ADD the correction to reduce to datum level.
 *
 * 閳揩/閳楷 = -2g閳р偓/R_E  (free-air gradient)
 * g閳р偓 閳?980000 mgal, R_E 閳?6371000 m
 * 閳揩/閳楷 閳?-2璺?80000/6371000 閳?-0.3076 mgal/m
 *
 * The standard value 0.3086 mgal/m accounts for Earth flattening
 * and rotation (normal gravity formula).
 */
double free_air_anomaly(double g_obs, double g_norm, double elevation)
{
    return g_obs - g_norm + 0.3086 * elevation;
}

/* ================================================================
 * L1: Bouguer slab correction
 * ================================================================
 *
 * Infinite horizontal slab of thickness h and density 锜?
 * 铻杇 = 2锜篏锜籬
 *
 * 2锜篏 = 2锜?璺?6.67430e-11 = 4.193e-10 m椴?(kg璺痵铏?
 * Converting to mgal with 锜?in g/cm椴?
 * 铻杇 [mgal] = 0.04191 璺?锜?[g/cm椴乚 璺?h [m]
 *
 * This correction removes the gravitational attraction of rock
 * between the station elevation and the datum.
 */
double bouguer_slab_correction(double rho_gcm3, double h)
{
    /* 2锜篏 in mgal/(g/cm椴佽矾m) */
    /* 2*pi*G = 0.04191 mgal/(g/cm^3路m) */
    /* More directly: 0.04191 * rho_gcm3 * h */
    if (rho_gcm3 <= 0.0 || h < 0.0) return -1.0;
    return 0.04191 * rho_gcm3 * h;
}

/* ================================================================
 * L1+L6: Complete Bouguer anomaly
 * ================================================================
 *
 * CBA = g_obs - g_norm + FAC - BC + TC
 *
 * This is the standard reduction used in gravity surveys.
 * The complete Bouguer anomaly reveals subsurface density contrasts.
 */
double complete_bouguer_anomaly(double g_obs, double g_norm,
                                 double elevation, double rho_gcm3,
                                 double terr_corr)
{
    double fac = 0.3086 * elevation;
    double bc = bouguer_slab_correction(rho_gcm3, elevation);
    if (bc < 0.0) return -DBL_MAX;
    return g_obs - g_norm + fac - bc + terr_corr;
}

/* ================================================================
 * L6: Normal gravity on WGS 84 ellipsoid (Somigliana 1929)
 * ================================================================
 *
 * g(锠? = g_e 璺?(1 + k璺痵in铏忚爜) / sqrt(1 - e铏忚矾sin铏忚爜)
 *
 * WGS 84 constants:
 *   g_e = 9.7803253359 m/s铏? (equatorial gravity)
 *   g_p = 9.8321849378 m/s铏? (polar gravity)
 *   k    = (b璺痝_p)/(a璺痝_e) - 1 閳?0.00193185265241
 *   e铏?  = 0.00669437999014   (first eccentricity squared)
 *
 * Convert to mgal for consistency with survey conventions.
 */
double normal_gravity_wgs84(double geodetic_lat)
{
    const double g_e = 978032.53359;           /* mgal */
    const double k   = 0.00193185265241;
    const double e2  = 0.00669437999014;

    double sin2_lat = sin(geodetic_lat) * sin(geodetic_lat);
    double numerator = 1.0 + k * sin2_lat;
    double denominator = sqrt(1.0 - e2 * sin2_lat);

    return g_e * numerator / denominator;
}

/* ================================================================
 * L1: Latitude correction
 * ================================================================
 *
 * For small latitude differences between base station and
 * measurement points, the latitudinal gravity variation is
 * approximately linear:
 *
 * dg/d锠?閳?0.812 sin(2锠? mgal/arcmin
 *
 * This is derived from the normal gravity formula.
 */
double gravity_latitude_correction(double lat_base, double lat_stn)
{
    /* dg/d锠?in mgal per radian */
    double dlat_deg = (lat_stn - lat_base) * 180.0 / M_PI;
    double dlat_arcmin = dlat_deg * 60.0;
    double lat_mid = (lat_base + lat_stn) / 2.0;
    return 0.812 * sin(2.0 * lat_mid) * dlat_arcmin;
}

/* ================================================================
 * L1: Eotvos correction for moving-platform gravimetry
 * ================================================================
 *
 * The Eotvos effect is the change in measured gravity due to
 * the centrifugal acceleration of a moving platform.
 *
 * 铻杇_E = 7.503璺疺璺痗os(锠?璺痵in(浼? + 0.004154璺疺铏? [mgal]
 *
 * V = ship speed (knots), 锠?= latitude, 浼?= heading (from N)
 *
 * Named after Lorand Eotvos who first measured it in 1919.
 */
double eotvos_correction(double speed_knots, double lat, double heading_rad)
{
    double term1 = 7.503 * speed_knots * cos(lat) * sin(heading_rad);
    double term2 = 0.004154 * speed_knots * speed_knots;
    return term1 + term2;
}

/* ================================================================
 * L2: Airy isostasy
 * ================================================================
 *
 * Airy (1855) proposed that mountains have deep roots, like
 * icebergs floating in water. The crust floats on a denser mantle.
 *
 * Archimedes principle: 锜籣c璺?H+h_root+T0)璺痝 = 锜籣c璺疶0璺痝 + 锜籣m璺痟_root璺痝
 * 閳?锜籣c璺疕 + 锜籣c璺痟_root = 锜籣m璺痟_root
 * 閳?锜籣c璺疕 = (锜籣m - 锜籣c)璺痟_root
 * 閳?h_root = 锜籣c璺疕/(锜籣m - 锜籣c)
 *
 * For typical densities: 锜籣c=2800, 锜籣m=3300:
 *   h_root 閳?5.6璺疕  (root is ~5.6x the topographic height)
 */
double airy_root_thickness(double H, double rho_c, double rho_m)
{
    if (rho_m <= rho_c || H < 0.0) return -1.0;
    return rho_c * H / (rho_m - rho_c);
}

double airy_crustal_thickness(double H, double rho_c, double rho_m, double T0)
{
    double root = airy_root_thickness(H, rho_c, rho_m);
    if (root < 0.0) return -1.0;
    return H + T0 + root;
}

/* ================================================================
 * L2: Pratt isostasy 閳?variable density compensation
 * ================================================================
 *
 * Pratt (1855) proposed equal mass columns above a compensation
 * depth D. Higher topography 閳?lower density.
 *
 * 锜籣c璺?D+H) = 锜籣m璺疍  閳? 锜籣c = 锜籣m璺疍/(D+H)
 *
 * For ocean basins: 锜籣c = 锜籣m璺疍/(D-Hw) where Hw is water depth.
 */
double pratt_crustal_density(double H, double D, double rho_m)
{
    if (D <= 0.0 || D + H <= 0.0) return -1.0;
    return rho_m * D / (D + H);
}

/* ================================================================
 * L3+L6: Flexural rigidity and flexure
 * ================================================================
 *
 * The lithosphere behaves as an elastic plate overlying a weak
 * asthenosphere. The flexural rigidity D controls how it bends.
 *
 * D = E璺疶e椴?/ (12璺?1-璋撹檹))
 *
 * For Te = 30 km, E = 7e10 Pa, 璋?= 0.25:
 *   D 閳?7e10璺?30000)椴?/ (12璺?1-0.0625)) 閳?1.7鑴?0铏忛瞾 N璺痬
 */
double flexural_rigidity(double E, double Te, double nu)
{
    if (E <= 0.0 || Te <= 0.0 || nu >= 1.0 || nu < 0.0) return -1.0;
    double Te3 = Te * Te * Te;
    double one_minus_nu2 = 1.0 - nu * nu;
    return E * Te3 / (12.0 * one_minus_nu2);
}

/* The flexural parameter 浼?sets the wavelength of bending:
 * 浼?= (4D/(铻栬熁璺痝))^{1/4}
 * For D閳?.7e23 N璺痬, 铻栬熁閳?300 kg/m椴? g閳?.81:
 *   浼?閳?(4璺?.7e23/(2300璺?.81))^{0.25} 閳?70 km */
double flexural_parameter(double D, double drho, double g)
{
    if (D <= 0.0 || drho <= 0.0 || g <= 0.0) return -1.0;
    return pow(4.0 * D / (drho * g), 0.25);
}

/* Flexural deflection under a line load (broken plate, end load V0).
 * w(x) = V閳р偓璺吉椴?(2D) 璺?exp(-x/浼? 璺?cos(x/浼? */
double flexural_deflection_line_load(double x, double V0, double D, double alpha)
{
    if (D <= 0.0 || alpha <= 0.0 || x < 0.0) return -1.0;
    double decay = exp(-x / alpha);
    double oscillation = cos(x / alpha);
    double w0 = V0 * alpha * alpha * alpha / (2.0 * D);
    return w0 * decay * oscillation;
}

/* ================================================================
 * L5: Rectangular prism gravity 閳?Nagy (1966) analytical formula
 * ================================================================
 *
 * This is the exact closed-form solution for the vertical gravity
 * attraction of a right rectangular prism. It is the fundamental
 * building block for 3D gravity modeling.
 *
 * Nagy, D. (1966): Geophysics 31, 362-371.
 * Li & Chouteau (1998): Three-dimensional gravity modeling in
 *   spherical coordinates, providing the conditioning improvements.
 */
double prism_gravity_nagy(double x1, double x2, double y1, double y2,
                          double z1, double z2, double drho, double G)
{
    /* Ensure bounds: x1<x2, y1<y2, z1<z2 (z positive down) */
    double xx1 = (x1 < x2) ? x1 : x2;
    double xx2 = (x1 < x2) ? x2 : x1;
    double yy1 = (y1 < y2) ? y1 : y2;
    double yy2 = (y1 < y2) ? y2 : y1;
    double zz1 = (z1 < z2) ? z1 : z2;
    double zz2 = (z1 < z2) ? z2 : z1;

    if (zz1 < 0.0) zz1 = 0.0; /* prism cannot extend above surface */

    double gz = 0.0;
    /* Sum over 8 corners with sign (鍗?) */
    for (int i = 0; i < 2; i++) {
        double sx = (i == 0) ? 1.0 : -1.0;
        double x = (i == 0) ? xx2 : xx1;
        for (int j = 0; j < 2; j++) {
            double sy = (j == 0) ? 1.0 : -1.0;
            double y = (j == 0) ? yy2 : yy1;
            for (int k = 0; k < 2; k++) {
                double sz = (k == 0) ? 1.0 : -1.0;
                double z = (k == 0) ? zz2 : zz1;
                double r = sqrt(x*x + y*y + z*z);

                /* Guard against singularities */
                if (r < 1e-10) continue;

                double term = 0.0;

                /* First term: x璺痩n(y+r) */
                if (fabs(x) > 1e-15) {
                    term -= x * log(fabs(y + r));
                }
                /* Second term: y璺痩n(x+r) */
                if (fabs(y) > 1e-15) {
                    term -= y * log(fabs(x + r));
                }
                /* Third term: z璺痑tan(x璺痽/(z璺痳)) */
                if (fabs(z) > 1e-15 && fabs(x*y) > 1e-15) {
                    term += z * atan2(x * y, z * r);
                }

                gz += sx * sy * sz * term;
            }
        }
    }
    return G * drho * gz;
}

/* ================================================================
 * L5: Sphere gravity anomaly
 * ================================================================
 *
 * g_z = G璺疢璺痾_c / (x铏?+ z_c铏?^(3/2)
 * M = (4/3)锜篟椴佽矾铻栬熁
 *
 * This is the simplest 3D body and is widely used for initial
 * interpretation of gravity anomalies (ore bodies, cavities,
 * magma chambers).
 */
double sphere_gravity_anomaly(double x, double zc, double drho, double R, double G)
{
    if (zc <= 0.0 || R <= 0.0) return -DBL_MAX;
    double volume = (4.0 / 3.0) * M_PI * R * R * R;
    double mass = drho * volume;
    double dist_sq = x * x + zc * zc;
    double dist = sqrt(dist_sq);
    return G * mass * zc / (dist * dist_sq);
}

/* ================================================================
 * L5: Horizontal cylinder gravity anomaly
 * ================================================================
 *
 * g_z = 2G璺綅璺痾_c / (x铏?+ z_c铏?
 * 浣?= 锜篟铏忚矾铻栬熁  (mass per unit length)
 *
 * This is the 2D equivalent of the sphere model. Useful for
 * interpreting elongated structures (pipes, tunnels, dikes).
 */
double cylinder_gravity_anomaly(double x, double zc, double drho, double R, double G)
{
    if (zc <= 0.0 || R <= 0.0) return -DBL_MAX;
    double lambda = M_PI * R * R * drho;
    double denom = x * x + zc * zc;
    if (denom < 1e-20) return -DBL_MAX;
    return 2.0 * G * lambda * zc / denom;
}

/* ================================================================
 * L5: Dipping sheet gravity anomaly (simplified 2D)
 * ================================================================
 *
 * For a thin dipping sheet, the anomaly has an asymmetric shape
 * that reveals the dip direction. The steep side points updip.
 *
 * g_z 閳?2G璺熃璺痶璺?cos(dip)璺灃鑳?+ sin(dip)璺痩n(r閳?r閳?)
 * where 铻栬儍 = angle subtended by sheet at observation point.
 *
 * Simplified normalized form returned here.
 */
double dipping_sheet_gravity(double x, double x0, double z0, double dip_rad,
                              double sigma, double t, double G)
{
    if (z0 <= 0.0 || t <= 0.0) return -DBL_MAX;

    double dx = x - x0;
    double r0 = sqrt(dx*dx + z0*z0);
    if (r0 < 1e-10) return 0.0;

    /* Extent along dip */
    double L = t / sin(dip_rad);
    double x1 = x0 + L * cos(dip_rad);
    double z1 = z0 + L * sin(dip_rad);

    double r1 = sqrt((x-x1)*(x-x1) + z1*z1);

    /* Subtended angle 铻栬儍 and radial log ratio */
    double theta0 = atan2(z0, dx);
    double theta1 = atan2(z1, x - x1);
    double dtheta = theta1 - theta0;

    double ln_ratio = log(r1 / r0);

    return 2.0 * G * sigma * t *
           (cos(dip_rad) * dtheta + sin(dip_rad) * ln_ratio);
}

/* ================================================================
 * L5: Hammer terrain correction
 * ================================================================
 *
 * Hammer (1939) divided the terrain into cylindrical compartments
 * (zones A through M). For each compartment:
 *
 * TC_segment = (2锜篏锜?N) 璺?(r_o - r_i + 閳?r_i铏?z铏? - 閳?r_o铏?z铏?)
 *
 * where r_i, r_o are inner/outer radii, z = elevation difference,
 * N = number of segments in annulus.
 *
 * The terrain correction is always positive (terrain always reduces
 * measured gravity by its upward attraction from above or missing
 * mass below).
 */
double hammer_zone_correction(double r_inner, double r_outer, double dz,
                               double rho, int N_seg)
{
    if (r_inner < 0.0 || r_outer <= r_inner || N_seg <= 0) return 0.0;
    if (rho <= 0.0) return 0.0;

    double dz_abs = fabs(dz);
    double term1 = r_outer - r_inner;
    double term2 = sqrt(r_inner * r_inner + dz_abs * dz_abs);
    double term3 = sqrt(r_outer * r_outer + dz_abs * dz_abs);

    double gz = 2.0 * M_PI * GEO_G * rho / N_seg *
                (term1 + term2 - term3);

    /* Convert to mgal */
    return gz * 1e5;
}

double hammer_terrain_correction(double station_elev,
                                  const double *zone_radius,
                                  const double *zone_elev,
                                  const int *zone_segments,
                                  int n_zones, double rho)
{
    double TC_total = 0.0;
    for (int i = 0; i < n_zones; i++) {
        double r_inner = zone_radius[i];
        double r_outer = zone_radius[i + 1];
        double dz = zone_elev[i] - station_elev;
        TC_total += hammer_zone_correction(r_inner, r_outer, dz,
                                            rho, zone_segments[i]);
    }
    return TC_total;
}

/* ================================================================
 * L7: Geoid undulation from point mass anomaly
 * ================================================================
 *
 * Bruns formula: N = T/绾?where T is the disturbing potential.
 * For a point mass: T = G璺灃M / r
 * N = G璺灃M / (绾矾r)
 *
 * Geoid anomalies reveal deep density contrasts and mantle
 * convection patterns. Applications: GOCE/GRACE satellite
 * gravimetry, mantle dynamics.
 */
double geoid_point_mass(double anomaly_mass, double depth, double x, double gamma)
{
    if (depth <= 0.0 || gamma <= 0.0) return -DBL_MAX;
    double r = sqrt(x * x + depth * depth);
    if (r < 1e-10) return -DBL_MAX;
    return GEO_G * anomaly_mass / (gamma * r);
}

double geoid_sphere_impl(double drho, double R, double depth, double x,
                    double gamma)
{
    if (depth <= 0.0 || R <= 0.0 || gamma <= 0.0) return -DBL_MAX;
    double volume = (4.0 / 3.0) * M_PI * R * R * R;
    double mass = drho * volume;
    return GEO_G * mass / (gamma * sqrt(x * x + depth * depth));
}