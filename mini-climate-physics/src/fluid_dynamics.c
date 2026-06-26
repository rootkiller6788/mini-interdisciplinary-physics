/**
 * fluid_dynamics.c - Geophysical Fluid Dynamics
 *
 * Implements geophysical fluid dynamics for climate:
 * geostrophic/thermal wind, Ekman layer, Rossby waves,
 * Hadley cell theory, potential vorticity, baroclinic instability.
 *
 * Knowledge: L2 geostrophic balance, L3 shallow water/PV,
 * L4 Navier-Stokes on rotating sphere, L5 Ekman/Hadley,
 * L6 Rossby waves, baroclinic instability
 *
 * References: Vallis (2017) "Atmospheric and Oceanic Fluid Dynamics",
 *             Holton & Hakim (2013) "An Introduction to Dynamic Meteorology",
 *             Gill (1982) "Atmosphere-Ocean Dynamics"
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* ========================================================================
 * L2/L4: Coriolis and Geostrophy
 *
 * On a rotating planet, the Coriolis force deflects moving air:
 *   Coriolis acceleration = -f * k x v
 *   where f = 2*Omega*sin(phi) is the Coriolis parameter.
 *
 * Geostrophic balance: Coriolis = pressure gradient force
 *   f * v_g = (1/rho) * dp/dx  (meridional from zonal PG)
 *   f * u_g = -(1/rho) * dp/dy  (zonal from meridional PG)
 *
 * This is the dominant force balance for large-scale (L > 1000 km)
 * mid-latitude flows.
 * ======================================================================== */

double coriolis_parameter(double latitude)
{
    /* f = 2 * Omega * sin(latitude)
     * Earth: Omega = 7.2921159e-5 rad/s.
     * At 45N: f ~ 1.03e-4 s^{-1}.
     * f = 0 at equator (no Coriolis deflection).
     * f > 0 in NH (rightward deflection); f < 0 in SH (leftward).
     * Complexity: O(1). */
    return 2.0 * EARTH_OMEGA * sin(latitude);
}

double beta_parameter(double latitude)
{
    /* beta = df/dy = 2*Omega*cos(latitude) / a
     * Rossby parameter: meridional gradient of f.
     * At 45N: beta ~ 1.62e-11 m^{-1} s^{-1}.
     * beta is essential for Rossby wave propagation:
     * waves propagate westward relative to mean flow.
     * Complexity: O(1). */
    return 2.0 * EARTH_OMEGA * cos(latitude) / EARTH_RADIUS;
}

double geostrophic_wind_u(double dp_dy, double rho, double f)
{
    /* u_g = -(1/rho*f) * dp/dy
     * Zonal geostrophic wind from meridional pressure gradient.
     * dp_dy < 0 (pressure decreases northward) -> u_g > 0 (westerly).
     * At mid-latitudes, climatological dp/dy ~ -5e-4 Pa/m
     * -> u_g ~ 5/(1.2*1e-4) ~ 40 m/s (jet stream).
     * Complexity: O(1). */
    if (fabs(f) < 1e-12 || rho <= 0.0) return 0.0;
    return -dp_dy / (rho * f);
}

double geostrophic_wind_v(double dp_dx, double rho, double f)
{
    /* v_g = (1/rho*f) * dp/dx
     * Meridional geostrophic wind from zonal pressure gradient.
     * Complexity: O(1). */
    if (fabs(f) < 1e-12 || rho <= 0.0) return 0.0;
    return dp_dx / (rho * f);
}

double thermal_wind_shear(double dT_dy, double f, double p, double dp)
{
    /* du_g/d(ln p) = -R/f * dT/dy
     * Delta_u_g = -(R/f) * dT/dy * ln(p_upper/p_lower)
     *
     * Thermal wind: vertical wind shear from horizontal
     * temperature gradients. Warmer air to the south -> westerly
     * winds increase with height (NH). This explains the mid-
     * latitude westerly jet.
     *
     * For Earth: meridional T gradient ~ -40 K / 5000 km
     * at 45N, f~1e-4 -> u_g(200hPa) - u_g(850hPa) ~ 30 m/s.
     *
     * Complexity: O(1). */
    if (fabs(f) < 1e-12 || p <= 0.0) return 0.0;
    double dlnp = log((p + dp) / p);
    return -R_DRY_AIR / f * dT_dy * dlnp;
}

double rossby_number(double U, double f, double L)
{
    /* Ro = U / (f * L)
     * Ratio of inertial to Coriolis acceleration.
     * Ro << 1: geostrophic (large-scale mid-latitude flow)
     * Ro ~ 1: ageostrophic (tropical cyclones, fronts)
     * Ro >> 1: inertial (tornadoes, small-scale convection)
     * Complexity: O(1). */
    if (fabs(f) < 1e-12 || L <= 0.0) return 1e99;
    return U / (f * L);
}

double richardson_number(double N_sq, double du_dz)
{
    /* Ri = N^2 / (du/dz)^2
     * Ratio of buoyancy suppression to shear production of turbulence.
     * Ri < 0.25: Kelvin-Helmholtz instability (turbulence)
     * Ri > 1:   strongly stable (turbulence suppressed)
     * Complexity: O(1). */
    double shear_sq = du_dz * du_dz;
    if (shear_sq < 1e-12) return 1e99;
    return N_sq / shear_sq;
}


/* ========================================================================
 * L5/L6: Ekman Layer
 *
 * The Ekman layer is the frictional boundary layer where
 * Coriolis, pressure gradient, and turbulent friction balance:
 *   -f*v = K*d^2u/dz^2
 *   f*u = K*d^2v/dz^2
 *
 * Solution: Ekman spiral ¡ª wind turns with height.
 * The vertically integrated Ekman transport is 90 degrees
 * to the right of the geostrophic wind (NH).
 * ======================================================================== */

double ekman_depth(double Kv, double f)
{
    /* D_E = pi * sqrt(2*Kv/|f|)
     * Atmospheric boundary layer: Kv ~ 5 m^2/s -> D_E ~ 1 km.
     * Oceanic Ekman layer: Kv ~ 0.05 m^2/s -> D_E ~ 50 m.
     * Complexity: O(1). */
    if (fabs(f) < 1e-12) return 1e99;
    return M_PI * sqrt(2.0 * Kv / fabs(f));
}

void ekman_spiral(double z, double u_g, double D_E, double *u, double *v)
{
    /* Ekman spiral velocity profile:
     * u(z) = u_g * [1 - exp(-z/D_E)*cos(z/D_E)]
     * v(z) = u_g * exp(-z/D_E)*sin(z/D_E)
     *
     * At z=0: u=v=0 (no-slip)
     * At z=D_E: u ~ u_g, v ~ 0 (approaches geostrophic)
     * Maximum v ~ 0.05*u_g at z ~ 0.25*pi*D_E.
     *
     * The Ekman spiral explains why surface winds are backed
     * (counterclockwise) relative to geostrophic winds in NH.
     *
     * Complexity: O(1). */
    if (D_E <= 0.0 || z < 0.0) {
        *u = 0.0; *v = 0.0;
        return;
    }
    double zeta = z / D_E;
    double exp_factor = exp(-zeta);
    *u = u_g * (1.0 - exp_factor * cos(zeta));
    *v = u_g * exp_factor * sin(zeta);
}

/* ========================================================================
 * L6: Hadley Cell (Held-Hou Model, 1980)
 *
 * The Held-Hou model explains the width of the Hadley cell
 * using angular momentum conservation and thermal wind balance.
 *
 * Key result: phi_H ~ (5*g*H*Delta_theta/(3*Omega^2*a^2*theta_0))^(1/2)
 *
 * For Earth: phi_H ~ 25-30 degrees latitude, consistent with
 * the observed subtropical jet location.
 * ======================================================================== */

double hadley_cell_width(double Delta_theta, double H, double theta_0)
{
    /* Held-Hou Hadley cell edge latitude [radians].
     *
     * phi_H = sqrt(5*g*H*Delta_theta/(3*Omega^2*a^2*theta_0))
     *
     * Delta_theta: equator-to-pole potential temp difference [K]
     * H: tropopause height [m] (~15 km)
     * theta_0: global mean potential temp [K] (~300 K)
     *
     * Typical: Delta_theta=30K, H=15km, theta_0=300K
     * -> phi_H ~ 0.45 rad ~ 26 degrees.
     *
     * Reference: Held & Hou (1980) JAS
     * Complexity: O(1). */
    if (theta_0 <= 0.0) return 0.0;
    double Omega_sq = EARTH_OMEGA * EARTH_OMEGA;
    double a_sq = EARTH_RADIUS * EARTH_RADIUS;
    double arg = 5.0 * GRAVITY_ACCEL * H * Delta_theta
               / (3.0 * Omega_sq * a_sq * theta_0);
    if (arg < 0.0) return 0.0;
    return sqrt(arg);
}

double rossby_radius_deformation(double N, double H, double f)
{
    /* Rossby radius of deformation:
     * L_R = N * H / |f|  (stratified, continuously)
     * or L_R = sqrt(g*H)/|f|  (barotropic)
     *
     * This is the length scale at which rotational effects
     * become as important as buoyancy effects.
     *
     * Atmospheric L_R (baroclinic): ~1000 km at mid-latitudes
     * Oceanic L_R (baroclinic): ~30-50 km
     *
     * The most unstable baroclinic wave has wavelength ~ 4*L_R.
     *
     * Complexity: O(1). */
    if (fabs(f) < 1e-12) return 1e99;
    if (N <= 0.0) {
        /* Barotropic Rossby radius */
        return sqrt(GRAVITY_ACCEL * H) / fabs(f);
    }
    return N * H / fabs(f);
}

double potential_vorticity_shallow_water(double zeta, double f, double H)
{
    /* PV = (zeta + f) / H
     *
     * Potential vorticity is conserved following fluid parcels
     * in adiabatic, frictionless flow. PV conservation is the
     * central dynamical principle of geophysical fluid dynamics.
     *
     * Units: m^{-1} s^{-1}
     * For typical mid-latitude: PV ~ 1e-4 / 1e4 ~ 1e-8 m^{-1} s^{-1}
     *
     * PV thinking: a negative PV anomaly implies cyclonic
     * circulation, a positive PV tongue indicates a tropopause fold
     * (stratospheric intrusion).
     *
     * Reference: Rossby (1936), Ertel (1942)
     * Complexity: O(1). */
    if (H <= 0.0) return 0.0;
    return (zeta + f) / H;
}

double ertel_potential_vorticity(double f, double zeta, double dtheta_dp)
{
    /* Ertel PV (isentropic form):
     * PV = -g * (f + zeta_theta) * dtheta/dp
     *
     * Units: PVU = 10^{-6} K m^2/kg/s
     * Tropospheric PV: < 2 PVU
     * Stratospheric PV: > 2 PVU (tropopause = 2 PVU surface)
     *
     * Dynamic tropopause is commonly defined as the
     * PV = 2 PVU surface.
     *
     * Negative dtheta/dp means potential temperature
     * increases upward (stable), so PV > 0 in NH.
     *
     * Complexity: O(1). */
    return -GRAVITY_ACCEL * (f + zeta) * dtheta_dp * 1e6; /* PVU */
}


/* ========================================================================
 * L6: Baroclinic Instability and Wave Dynamics
 *
 * Baroclinic instability is the mechanism that generates
 * mid-latitude weather systems. It draws energy from the
 * available potential energy stored in horizontal temperature
 * gradients (thermal wind).
 *
 * Eady (1949) model: most unstable wavelength ~ 4*L_R
 * Phase speed: c ~ U(z_mean), typically eastward at ~10 m/s.
 * ======================================================================== */

double baroclinic_phase_speed_eady(double U_mean, double dU_dz, double L_R)
{
    /* Eady model baroclinic wave phase speed:
     * c = U_mean  (at steering level, ~600-700 hPa)
     *
     * The Eady model predicts that the most unstable baroclinic
     * wave propagates at the speed of the mean zonal wind at
     * approximately the steering level.
     *
     * Reference: Eady (1949) Tellus
     * Complexity: O(1). */
    return U_mean;
}

/**
 * @brief Most unstable baroclinic wavenumber (Eady model).
 *
 * k_max = 1.61 / L_R
 * Wavelength lambda_max = 2*pi/k_max ~ 3.9*L_R
 *
 * @param L_R Rossby radius of deformation [m]
 * @return Most unstable zonal wavenumber [rad/m]
 */
double eady_most_unstable_wavenumber(double L_R)
{
    if (L_R <= 0.0) return 0.0;
    return 1.61 / L_R;
}

/**
 * @brief Eady growth rate (maximum).
 *
 * sigma_max = 0.31 * |f| * dU_dz / N
 *           = 0.31 * dU_dz / sqrt(Ri)
 *
 * Typical e-folding time: 1/sigma ~ 1-3 days for mid-latitude cyclones.
 *
 * @param du_dz Vertical wind shear [s^{-1}]
 * @param f     Coriolis parameter [s^{-1}]
 * @param N     Brunt-Vaisala frequency [s^{-1}]
 * @return Maximum growth rate [s^{-1}]
 */
double eady_growth_rate(double du_dz, double f, double N)
{
    if (fabs(N) < 1e-12) return 0.0;
    return 0.31 * fabs(f) * fabs(du_dz) / fabs(N);
}

void rossby_wave_dispersion(double k, double l, double beta, double L_R,
                            double *phase_speed, double *group_speed)
{
    /* Rossby wave dispersion relation (quasi-geostrophic):
     *
     * omega = -beta * k / (k^2 + l^2 + 1/L_R^2)
     *
     * Phase speed: c_x = omega/k = -beta/(k^2 + l^2 + 1/L_R^2)
     * Group velocity: c_gx = beta*(k^2 - l^2 - 1/L_R^2)/(k^2 + l^2 + 1/L_R^2)^2
     *                 c_gy = 2*beta*k*l/(k^2 + l^2 + 1/L_R^2)^2
     *
     * Rossby waves propagate westward relative to the mean flow
     * (negative phase speed for positive beta).
     *
     * Stationary waves: k_s = sqrt(beta/U - 1/L_R^2)
     * For beta=1.6e-11, U=20 m/s: k_s ~ 9e-7 rad/m -> lambda ~ 7000 km
     *
     * Reference: Rossby (1939); Holton & Hakim (2013) Ch.7
     *
     * Complexity: O(1). */
    double K_sq = k * k + l * l + 1.0 / (L_R * L_R);
    if (K_sq < 1e-20) {
        *phase_speed = 0.0;
        *group_speed = 0.0;
        return;
    }

    double omega = -beta * k / K_sq;
    *phase_speed = omega / k;

    /* Zonal group velocity */
    double c_gx = beta * (k * k - l * l - 1.0/(L_R*L_R)) / (K_sq * K_sq);
    *group_speed = c_gx;
}

double kelvin_wave_speed(double g, double H)
{
    /* Kelvin wave phase speed (shallow water):
     * c_K = sqrt(g * H)
     *
     * Atmospheric Kelvin waves: c ~ 30-60 m/s (dry)
     * Coupled with convection: c ~ 12-25 m/s
     * These are equatorially trapped (decay scale = c/beta)
     * and propagate eastward only.
     *
     * Oceanic Kelvin waves (thermocline): c ~ 2-3 m/s
     * Important for ENSO dynamics (e.g., El Nino onset).
     *
     * Complexity: O(1). */
    if (H <= 0.0 || g <= 0.0) return 0.0;
    return sqrt(g * H);
}

double gradient_wind_speed(double v_geos, double f, double R_curvature)
{
    /* Gradient wind balance (curved flow):
     * v_gr^2/R + f*v_gr = f*v_geo
     *
     * v_gr = -f*R/2 + sqrt((f*R/2)^2 + f*R*v_geo)
     *
     * For cyclonic flow (R>0, f>0): v_gr < v_geo (subgeostrophic)
     * For anticyclonic flow (R<0): v_gr > v_geo (supergeostrophic)
     *
     * This explains why anticyclones can have stronger winds
     * than geostrophic balance would suggest, and why
     * cyclones have weaker winds near the center.
     *
     * Complexity: O(1). */
    if (fabs(f) < 1e-12) return v_geos;
    double fR = f * R_curvature;
    if (fR == 0.0) return v_geos;

    double discriminant = 0.25 * fR * fR + fR * v_geos;
    if (discriminant < 0.0) return v_geos;
    return -0.5 * fR + sqrt(discriminant);
}

double inertial_oscillation_period(double latitude)
{
    /* Inertial period = 2*pi / |f|
     *
     * At 30N: f ~ 7.3e-5, period ~ 24 hours
     * At 45N: f ~ 1.03e-4, period ~ 17 hours
     * At pole: f ~ 1.46e-4, period ~ 12 hours
     * At equator: f = 0, period -> infinity
     *
     * Inertial oscillations are prominent in ocean currents
     * after wind events (e.g., hurricane passage).
     *
     * Complexity: O(1). */
    double f = coriolis_parameter(latitude);
    if (fabs(f) < 1e-12) return 1e99;
    return 2.0 * M_PI / fabs(f);
}

double burger_number(double N, double H, double f, double L)
{
    /* Bu = (N*H / f*L)^2 = (L_R / L)^2
     *
     * Ratio of buoyancy to rotation effects at length scale L.
     * Bu >> 1: rotation dominated (geostrophic)
     * Bu << 1: buoyancy dominated (stratified, non-rotating)
     * Bu ~ 1: both important (baroclinic eddies)
     *
     * Complexity: O(1). */
    if (fabs(f) < 1e-12 || L <= 0.0) return 1e99;
    double L_R = rossby_radius_deformation(N, H, f);
    return (L_R / L) * (L_R / L);
}

/**
 * @brief Zonal-mean zonal wind from thermal wind integration.
 *
 * Computes u(z) at given latitude by integrating thermal wind
 * from the surface upward. Assumes u=0 at surface.
 *
 * @param T_y_profile Meridional temperature gradient at each level [K/m]
 * @param p_profile   Pressure levels [Pa], size nlev
 * @param nlev        Number of vertical levels
 * @param f           Coriolis parameter [s^{-1}]
 * @param u_profile   Output: zonal wind at each level [m/s]
 */
void thermal_wind_integrate(const double *T_y_profile, const double *p_profile,
                             int nlev, double f, double *u_profile)
{
    if (nlev < 2 || fabs(f) < 1e-12) {
        for (int k = 0; k < nlev; k++) u_profile[k] = 0.0;
        return;
    }

    u_profile[0] = 0.0; /* Assume zero at surface */
    for (int k = 1; k < nlev; k++) {
        double T_y_avg = 0.5 * (T_y_profile[k] + T_y_profile[k - 1]);
        double dlnp = log(p_profile[k - 1] / p_profile[k]);
        u_profile[k] = u_profile[k - 1]
                     - R_DRY_AIR / f * T_y_avg * dlnp;
    }
}

/**
 * @brief Rossby number from length scale.
 *
 * Ro = U / (f * L)
 * Convenience wrapper.
 */
double rossby_number_from_U(double U, double latitude, double L)
{
    double f = fabs(coriolis_parameter(latitude));
    if (f < 1e-12 || L <= 0.0) return 1e99;
    return U / (f * L);
}
