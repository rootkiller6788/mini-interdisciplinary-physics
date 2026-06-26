/**
 * @file geophysics_core.h
 * @brief Core definitions and Earth model parameters for geophysics.
 *
 * Knowledge: L1 Definitions - Fundamental physical constants of Earth,
 * PREM-derived reference values, and common geophysical unit conversions.
 *
 * Reference: Preliminary Reference Earth Model (PREM),
 *            Dziewonski & Anderson (1981), PEPI 25, 297-356.
 * MIT Course: 12.002 Physics and Chemistry of the Earth
 */

#ifndef GEOPHYSICS_CORE_H
#define GEOPHYSICS_CORE_H

#include <math.h>

/* Ensure M_PI is defined (C99 strict mode may not define it) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Earth Parameters - Level 1 (Definitions)
 * ================================================================
 *
 * These constants define the physical Earth as a geophysical body.
 * Every reduction, inversion, and forward model depends on these
 * reference values.  Understanding their origin is the first step
 * in geophysical analysis.
 */

/** Gravitational constant (m^3 kg^-1 s^-2), CODATA 2018 */
#define GEO_G 6.67430e-11

/** Earth mean equatorial radius (m), WGS 84 / IERS conventions */
#define GEO_RE 6378137.0

/** Earth mean polar radius (m), WGS 84 */
#define GEO_RP 6356752.3

/** Earth mean radius (m), volumetric equivalent sphere */
#define GEO_R_MEAN 6371000.0

/** Earth mass (kg) */
#define GEO_ME 5.972168e24

/** Earth mean density (kg/m^3) */
#define GEO_RHO_MEAN 5513.0

/** Surface gravity (m/s^2), mean */
#define GEO_G0_MEAN 9.80665

/** Surface gravity at equator (m/s^2) */
#define GEO_G0_EQ 9.7803267715

/** Earth flattening f = (Re - Rp)/Re, WGS 84 */
#define GEO_FLATTENING 0.00335281066475

/** Earth angular velocity (rad/s), WGS 84 */
#define GEO_OMEGA 7.292115e-5

/** Earth moment of inertia factor I/(MR^2) */
#define GEO_MOI_FACTOR 0.3307

/** Mean heat flow from Earth (mW/m^2) */
#define GEO_Q_MEAN 87.0e-3

/** Core-mantle boundary radius (m) */
#define GEO_R_CMB 3480000.0

/** Inner core boundary radius (m) */
#define GEO_R_ICB 1221500.0

/** Radius to Moho (m) - continental mean */
#define GEO_R_MOHO_CONT 6351000.0

/** Radius to Moho (m) - oceanic mean */
#define GEO_R_MOHO_OCEAN 6366000.0

/** Lithosphere thickness (m) - continental */
#define GEO_H_LITH_CONT 150000.0

/** Lithosphere thickness (m) - oceanic (at ridge axis) */
#define GEO_H_LITH_OCEAN_0 5000.0

/* ================================================================
 * Material Properties - Level 1 (Definitions)
 * ================================================================
 */

/* Densities (kg/m^3) */
#define RHO_AIR        1.225
#define RHO_WATER      1000.0
#define RHO_ICE        917.0
#define RHO_SEDIMENT   2200.0
#define RHO_SANDSTONE  2450.0
#define RHO_LIMESTONE  2600.0
#define RHO_SHALE      2550.0
#define RHO_DOLOMITE   2750.0
#define RHO_GRANITE    2670.0
#define RHO_BASALT     2900.0
#define RHO_GABBRO     2980.0
#define RHO_PERIDOTITE 3300.0
#define RHO_CRUST_MEAN 2800.0
#define RHO_MANTLE_UPPER 3400.0
#define RHO_MANTLE_LOWER 4500.0
#define RHO_CORE_OUTER 10000.0
#define RHO_CORE_INNER 13000.0

/* P-wave velocities (m/s) */
#define VP_AIR          340.0
#define VP_WATER        1500.0
#define VP_ICE          3800.0
#define VP_SEDIMENT     2500.0
#define VP_SANDSTONE    3500.0
#define VP_LIMESTONE    5500.0
#define VP_GRANITE      5800.0
#define VP_BASALT       6400.0
#define VP_PERIDOTITE   8100.0
#define VP_MANTLE_UPPER 8100.0
#define VP_MANTLE_LOWER 11000.0
#define VP_CORE_OUTER   8000.0

/* S-wave velocities (m/s) */
#define VS_ICE          1900.0
#define VS_SEDIMENT     1200.0
#define VS_SANDSTONE    2100.0
#define VS_LIMESTONE    3100.0
#define VS_GRANITE      3400.0
#define VS_BASALT       3800.0
#define VS_PERIDOTITE   4500.0
#define VS_MANTLE_LOWER 6200.0

/* Thermal properties */
#define GEO_K_GRANITE    3.0     /* W/(m*K) */
#define GEO_K_BASALT     2.0
#define GEO_K_PERIDOTITE 4.0
#define GEO_K_SEDIMENT   1.5
#define GEO_CP_ROCK      1000.0  /* J/(kg*K) */
#define GEO_ALPHA_THERMAL 3.0e-5 /* 1/K thermal expansivity */
#define GEO_KAPPA_THERMAL 1.0e-6 /* m^2/s thermal diffusivity */

/* Magnetic properties (SI) */
#define GEO_MU0 1.25663706212e-6  /* vacuum permeability */
#define GEO_B0_EQ 30000.0e-9      /* equatorial dipole field (T) */
#define GEO_CHI_GRANITE 0.001     /* magnetic susceptibility (SI) */
#define GEO_CHI_BASALT  0.01

/* ================================================================
 * Conversions - Level 1 (Definitions)
 * ================================================================ */

/** mgal to m/s^2 (1 mgal = 1e-5 m/s^2) */
#define MGAL_TO_MS2 1.0e-5

/** nT to T (1 nT = 1e-9 T) */
#define NT_TO_T 1.0e-9

/** mW/m^2 to W/m^2 */
#define MWM2_TO_WM2 1.0e-3

/** dyne-cm to N*m (seismic moment) */
#define DYNE_CM_TO_NM 1.0e-7

/** km to m */
#define KM_TO_M 1000.0

/** Myr to seconds */
#define MYR_TO_S (1.0e6 * 365.25 * 24.0 * 3600.0)

/** Degree to radian */
#define DEG2RAD (M_PI / 180.0)

/** Radian to degree */
#define RAD2DEG (180.0 / M_PI)

/* ================================================================
 * Velocity-density transforms - Level 2
 * ================================================================
 */

double gardner_rho(double vp, double a, double b);
double birch_vp(double rho, double a, double b);
double nafe_drake_rho(double vp);

/* ================================================================
 * Reference Earth Models - Level 6 (Canonical Systems)
 * ================================================================ */

double prem_density(double r);
double prem_pressure(double r);
double prem_gravity(double r);
double prem_mass_enclosed(double r);

/* ================================================================
 * Utility - Level 1
 * ================================================================ */

double geocentric_to_geodetic_lat(double gc_lat, double flattening);
double earth_radius_at_latitude(double geodetic_lat);
double spherical_band_area(double lat1, double lat2, double r);

#endif /* GEOPHYSICS_CORE_H */