/**
 * @file gravity.h
 * @brief Gravity field modeling, anomalies, and isostasy.
 *
 * Knowledge coverage:
 *   L1 - Bouguer slab, free-air, gravity anomaly definitions
 *   L2 - Isostasy concept (Airy, Pratt, flexural)
 *   L3 - Poisson equation, spherical harmonics
 *   L4 - Newton's inverse-square law
 *   L5 - Terrain correction by prism integration
 *   L6 - Complete Bouguer reduction pipeline
 *
 * Reference: Telford, Geldart & Sheriff (1990), Applied Geophysics.
 *            Turcotte & Schubert (2014), Geodynamics.
 * MIT: 12.201 Essentials of Geophysics
 */

#ifndef GRAVITY_H
#define GRAVITY_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: Basic gravity anomalies �?Definitions
 * ================================================================ */

/**
 * @brief Free-air anomaly: FAA = g_obs - g_norm + dg_FAC
 * The free-air correction accounts for elevation above the geoid.
 *
 * dg_FAC = 0.3086 * h   [mgal]  (h in meters)
 *
 * Derivation: dg/dh �?-2g/R, sign convention: upward = reduce to datum
 * using ∂g/∂h = -2g₀/R_E �?-0.3086 mgal/m.
 *
 * @param g_obs     observed gravity (mgal)
 * @param g_norm    normal gravity at the latitude (mgal)
 * @param elevation station elevation (m, positive above geoid)
 * @return free-air anomaly (mgal)
 * Complexity: O(1)
 */
double free_air_anomaly(double g_obs, double g_norm, double elevation);

/**
 * @brief Bouguer slab correction (infinite slab).
 * dg_B = 2πGρh = 0.04191 * ρ * h  [mgal] (ρ in g/cm^3, h in m)
 *
 * @param rho_gcm3 density of slab (g/cm^3)
 * @param h        slab thickness (m)
 * @return Bouguer correction (mgal, subtract from FAA)
 * Complexity: O(1)
 */
double bouguer_slab_correction(double rho_gcm3, double h);

/**
 * @brief Complete Bouguer anomaly:
 *   CBA = g_obs - g_norm + dg_FAC - dg_B + dg_TC
 * @param g_obs      observed gravity (mgal)
 * @param g_norm     normal gravity at latitude (mgal)
 * @param elevation  station elevation (m)
 * @param rho_gcm3   reduction density (g/cm^3)
 * @param terr_corr  terrain correction (mgal, always positive)
 * @return complete Bouguer anomaly (mgal)
 * Complexity: O(1)
 */
double complete_bouguer_anomaly(double g_obs, double g_norm,
                                 double elevation, double rho_gcm3,
                                 double terr_corr);

/**
 * @brief Normal gravity on the ellipsoid �?Somigliana's formula (WGS 84).
 * Somigliana (1929): g(φ) = g_e (1 + k sin²φ) / sqrt(1 - e² sin²φ)
 *
 * @param geodetic_lat geodetic latitude (radians)
 * @return normal gravity (mgal)
 * Complexity: O(1)
 */
double normal_gravity_wgs84(double geodetic_lat);

/**
 * @brief Latitude correction: g_norm at latitude relative to base station.
 * For small latitude differences dφ: dg �?0.812 sin(2φ) dφ  [mgal/arc-min]
 *
 * @param lat_base  base latitude (radians)
 * @param lat_stn   station latitude (radians)
 * @return latitude correction (mgal, add to base to get difference)
 * Complexity: O(1)
 */
double gravity_latitude_correction(double lat_base, double lat_stn);

/**
 * @brief Eötvös correction for moving-platform gravimetry.
 * Accounts for centrifugal acceleration on a moving vessel.
 *
 * Δg_E = 7.503 * V * cos(φ) * sin(α) + 0.004154 * V²  [mgal]
 *   V = ship speed (knots), φ = latitude, α = heading (from north)
 *
 * @param speed_knots vessel speed (knots)
 * @param lat         latitude (radians)
 * @param heading_rad heading angle (rad, 0=north, π/2=east)
 * @return Eötvös correction (mgal)
 * Complexity: O(1)
 */
double eotvos_correction(double speed_knots, double lat, double heading_rad);

/* ================================================================
 * L2+L6: Isostasy �?Airy, Pratt, Flexural models
 * ================================================================ */

/**
 * @brief Airy isostatic root thickness.
 * h_root = ρ_c * H / (ρ_m - ρ_c)
 *
 * @param H       topographic height above sea level (m)
 * @param rho_c   crustal density (kg/m^3)
 * @param rho_m   mantle density (kg/m^3)
 * @return root thickness below base of normal crust (m)
 *
 * Reference: Airy, G.B. (1855), Phil. Trans. R. Soc. 145, 101-104.
 * Complexity: O(1)
 */
double airy_root_thickness(double H, double rho_c, double rho_m);

/**
 * @brief Airy isostatic regional compensation depth.
 * Total crustal thickness = H + h_root + T0 (normal crust)
 *
 * @param H       topographic height (m)
 * @param rho_c   crustal density (kg/m^3)
 * @param rho_m   mantle density (kg/m^3)
 * @param T0      normal crustal thickness (m)
 * @return compensated crustal thickness (m)
 * Complexity: O(1)
 */
double airy_crustal_thickness(double H, double rho_c, double rho_m, double T0);

/**
 * @brief Pratt isostasy: variable crustal density compensates topography.
 * ρ_c = ρ_m * D / (D + H)   where D = compensation depth
 *
 * @param H  topographic height (m, positive above sea level)
 * @param D  compensation depth (m)
 * @param rho_m  mantle density (kg/m^3)
 * @return compensating crustal density (kg/m^3)
 * Complexity: O(1)
 */
double pratt_crustal_density(double H, double D, double rho_m);

/**
 * @brief Flexural rigidity of an elastic plate.
 * D = E·Te³ / (12·(1-ν²))
 *
 * Governs how the lithosphere bends under loads (e.g., volcanoes,
 * sediment basins, subduction).
 *
 * @param E       Young's modulus (Pa)
 * @param Te      effective elastic thickness (m)
 * @param nu      Poisson's ratio (dimensionless)
 * @return flexural rigidity D (N·m)
 *
 * Reference: Turcotte & Schubert, Geodynamics, Chap. 3.
 * Complexity: O(1)
 */
double flexural_rigidity(double E, double Te, double nu);

/**
 * @brief Flexural parameter α: characteristic bending wavelength.
 * α = (4D / (Δρ·g))^{1/4}
 *
 * @param D     flexural rigidity (N·m)
 * @param drho  density contrast between mantle and infill (kg/m^3)
 * @param g     gravity (m/s^2)
 * @return flexural parameter α (m)
 * Complexity: O(1)
 */
double flexural_parameter(double D, double drho, double g);

/**
 * @brief Flexural deflection of a broken plate under end load (line load V0).
 * w(x) = w_b * exp(-x/α) * cos(x/α)
 * where w_b = V0·α³/(2D) for broken plate.
 *
 * @param x   distance from load (m)
 * @param V0  line load (N/m)
 * @param D   flexural rigidity (N·m)
 * @param alpha flexural parameter (m)
 * @return vertical deflection w (m)
 * Complexity: O(1)
 */
double flexural_deflection_line_load(double x, double V0, double D, double alpha);

/* ================================================================
 * L3+L5: Gravity computation from arbitrary density distributions
 * ================================================================ */

/**
 * @brief Gravity attraction of a rectangular prism (Nagy 1966 formulation).
 * Computes vertical component g_z at origin from a prism with density contrast
 * dρ bounded by [x1,x2], [y1,y2], [z1,z2] (z positive downward).
 *
 * Nagy, D. (1966), Geophysics 31, 362-371.
 * This is the workhorse of terrain corrections and forward modeling.
 *
 * @param x1,x2  x-bounds of prism (m)
 * @param y1,y2  y-bounds of prism (m)
 * @param z1,z2  depth bounds (m, positive down, z1 < z2)
 * @param drho   density contrast (kg/m^3)
 * @param G      gravitational constant
 * @return g_z at origin (m/s^2)
 * Complexity: O(1)
 */
double prism_gravity_nagy(double x1, double x2, double y1, double y2,
                          double z1, double z2, double drho, double G);

/**
 * @brief Gravity of a buried sphere.
 * g_z = G·M·z_c / (x² + z_c²)^(3/2)  where z_c = depth to center
 *
 * @param x      horizontal distance from center (m)
 * @param zc     depth to sphere center (m, positive down)
 * @param drho   density contrast (kg/m^3)
 * @param R      sphere radius (m)
 * @param G      gravitational constant
 * @return g_z (m/s^2)
 * Complexity: O(1)
 */
double sphere_gravity_anomaly(double x, double zc, double drho, double R, double G);

/**
 * @brief Gravity of an infinite horizontal cylinder.
 * g_z = 2G·λ·z_c / (x² + z_c²)  where λ = πR²Δρ (mass per unit length)
 *
 * @param x     horizontal distance from axis (m)
 * @param zc    depth to cylinder center (m)
 * @param drho  density contrast (kg/m^3)
 * @param R     cylinder radius (m)
 * @param G     gravitational constant
 * @return g_z (m/s^2)
 * Complexity: O(1)
 */
double cylinder_gravity_anomaly(double x, double zc, double drho, double R, double G);

/**
 * @brief Gravity of a thin dipping sheet (2D).
 * g_z = 2G·σ·t· [ sin(θ) atan((x-x0)/z0) + cos(θ)·0.5·ln(((x-x0)²+z0²)/(x²+z²)) ]
 * (Simplified normalized form)
 *
 * @param x      profile coordinate (m)
 * @param x0,z0  sheet top position (m)
 * @param dip_rad dip angle (rad, from horizontal)
 * @param sigma  density contrast (kg/m^3)
 * @param t      sheet thickness (m)
 * @param G      gravitational constant
 * @return g_z (m/s^2)
 * Complexity: O(1)
 */
double dipping_sheet_gravity(double x, double x0, double z0, double dip_rad,
                              double sigma, double t, double G);

/* ================================================================
 * L5: Terrain correction by Hammer chart method
 * ================================================================ */

/**
 * @brief Terrain correction for a single Hammer zone segment.
 * Hammer (1939): divides terrain into cylindrical compartments.
 * TC for one compartment = 2πGρ/N · (r_o - r_i + sqrt(r_i²+z²) - sqrt(r_o²+z²))
 *
 * @param r_inner  inner radius (m)
 * @param r_outer  outer radius (m)
 * @param dz       mean elevation difference zone-to-station (m)
 * @param rho      density (kg/m^3)
 * @param N_seg    number of segments in the annulus
 * @return terrain correction for one segment (m/s^2)
 * Complexity: O(1)
 */
double hammer_zone_correction(double r_inner, double r_outer, double dz,
                               double rho, int N_seg);

/**
 * @brief Full terrain correction summing Hammer zones.
 * Hammer zones: A(r=0-2m), B(2-17m), C(17-53m), D(53-170m), E(170-390m),
 *               F(390-895m), G(895-1529m) ... M(15.2-22km)
 * Implementation sums contribution from each defined zone.
 *
 * @param station_elev  station elevation (m)
 * @param zone_radius   array of zone outer radii [n_zones+1]
 * @param zone_elev     mean elevation of each zone [n_zones]
 * @param zone_segments segments in each zone [n_zones]
 * @param n_zones       number of Hammer zones
 * @param rho           reduction density (kg/m^3)
 * @return terrain correction (mgal)
 * Complexity: O(n_zones)
 */
double hammer_terrain_correction(double station_elev,
                                  const double *zone_radius,
                                  const double *zone_elev,
                                  const int *zone_segments,
                                  int n_zones, double rho);

/* ================================================================
 * L7: Geoid height from Stokes' formula (simplified)
 * ================================================================ */

/**
 * @brief Geoid undulation from a point mass anomaly (Bruns formula).
 * N = (T/γ) where T = GM_anom/r (disturbing potential)
 * Simplified for a point mass anomaly at depth.
 *
 * @param anomaly_mass mass excess/deficit (kg)
 * @param depth        depth to anomaly (m)
 * @param x            horizontal coordinate (m)
 * @param gamma        normal gravity at surface (m/s^2)
 * @return geoid undulation N (m)
 * Complexity: O(1)
 */
double geoid_point_mass(double anomaly_mass, double depth, double x, double gamma);

/**
 * @brief Geoid effect of a buried sphere.
 * @param drho    density contrast (kg/m^3)
 * @param R       sphere radius (m)
 * @param depth   depth to center (m)
 * @param x       horizontal distance (m)
 * @param gamma   normal gravity (m/s^2)
 * @param G       gravitational constant
 * @return geoid undulation (m)
 * Complexity: O(1)
 */
double geoid_sphere_impl(double drho, double R, double depth, double x,
                    double gamma);

#endif /* GRAVITY_H */