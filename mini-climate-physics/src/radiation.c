/**
 * radiation.c - Atmospheric Radiative Transfer
 *
 * Implements Planck function, Beer-Lambert law, Schwarzschild equation,
 * two-stream approximations, and grey/semi-grey atmosphere models.
 *
 * Knowledge: L2 radiative equilibrium, L3 radiative transfer eqn,
 * L4 Stefan-Boltzmann/Planck/Kirchhoff, L5 two-stream/delta-Eddington,
 * L6 grey atmosphere, semi-grey model
 *
 * References: Pierrehumbert (2010) Ch.4-5, Goody & Yung (1989),
 *             Petty (2006), Liou (2002)
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

double stefan_boltzmann_flux(double T, double emiss)
{
    /* F = emiss * sigma * T^4
     * Total radiant emittance of a blackbody.
     * Derived by integrating Planck function over all wavelengths.
     * Reference: Stefan (1879), Boltzmann (1884). Complexity: O(1). */
    return emiss * SIGMA_SB * T * T * T * T;
}

double planck_function_lambda(double lambda, double T)
{
    /* B_lambda(T) = (2hc^2/lambda^5) / (exp(hc/(lambda*k*T)) - 1)
     * Spectral radiance per unit wavelength of a blackbody.
     * Units: W/m^2/sr/m.
     * Wien approx for lambda << hc/kT; Rayleigh-Jeans for lambda >> hc/kT.
     * Reference: Planck (1900). Complexity: O(1). */
    if (lambda <= 0.0 || T <= 0.0) return 0.0;
    double x = PLANCK_H * SPEED_OF_LIGHT / (lambda * BOLTZMANN_K * T);
    if (x > 700.0) return 0.0;
    if (x < 1e-10) {
        return 2.0 * SPEED_OF_LIGHT * BOLTZMANN_K * T / pow(lambda, 4.0);
    }
    double ex = exp(x);
    return (2.0 * PLANCK_H * SPEED_OF_LIGHT * SPEED_OF_LIGHT / pow(lambda, 5.0))
           / (ex - 1.0);
}

double planck_function_nu(double nu, double T)
{
    /* B_nu(T) = (2h*nu^3/c^2) / (exp(h*nu/(k*T)) - 1)
     * Units: W/m^2/sr/Hz. Conservation: B_lambda*d_lambda = B_nu*d_nu.
     * Complexity: O(1). */
    if (nu <= 0.0 || T <= 0.0) return 0.0;
    double x = PLANCK_H * nu / (BOLTZMANN_K * T);
    if (x > 700.0) return 0.0;
    if (x < 1e-10) {
        return 2.0 * BOLTZMANN_K * T * nu * nu / (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
    }
    double ex = exp(x);
    return (2.0 * PLANCK_H * nu * nu * nu / (SPEED_OF_LIGHT * SPEED_OF_LIGHT))
           / (ex - 1.0);
}


double wien_peak_wavelength(double T)
{
    /* Wien displacement law: lambda_max = b/T, b=2.897771955e-3 m*K.
     * Sun (5778K): ~0.501um; Earth (288K): ~10.1um.
     * The separation of solar and terrestrial spectra enables the
     * greenhouse effect: atmosphere transparent at visible, opaque in IR.
     * Reference: Wien (1893). Complexity: O(1). */
    if (T <= 0.0) return 0.0;
    return WIEN_CONST / T;
}

/* ========================================================================
 * L2/L4: Beer-Lambert Law and Optical Depth
 * ======================================================================== */

double beer_lambert_transmission(double I0, double tau)
{
    /* I = I0 * exp(-tau). Transmission through absorbing layer.
     * tau=0 fully transparent; tau=1 37% transmitted; tau=4 opaque.
     * Reference: Bouguer (1729), Lambert (1760), Beer (1852). */
    return I0 * exp(-tau);
}

double optical_depth_uniform(double kappa, double rho, double dz)
{
    /* tau = kappa * rho * dz.
     * kappa: mass absorption coefficient [m^2/kg]
     * CO2 at 15um: kappa~20; H2O in IR: kappa~0.01-10.
     * Complexity: O(1). */
    return kappa * rho * dz;
}

double optical_depth_pressure_scaling(double tau_ref, double p, double p_ref, double n)
{
    /* tau(p) = tau_ref * (p/p_ref)^n.
     * Pressure broadening causes absorption lines to widen.
     * CO2 (Lorentz broadening): n~2; H2O (continuum): n~1.
     * Crucial for water vapor feedback: warmer air holds more H2O,
     * increasing IR opacity and amplifying initial warming.
     * Reference: Pierrehumbert (2010) Ch.4.6. */
    if (p_ref <= 0.0) return 0.0;
    return tau_ref * pow(p / p_ref, n);
}

/* ========================================================================
 * L4: Schwarzschild Radiative Transfer Equation
 * dI/d_tau = -I + B(T)
 * ======================================================================== */

void schwarzschild_grey_solution(double tau, double tau_surf, double T_s,
                                 double F_solar, double *F_up, double *F_down)
{
    /* Analytic solution for plane-parallel grey atmosphere.
     * F_up(tau)   = pi*B(T_s)*exp(-(tau_surf-tau))
     *             + pi*B(T_a)*[1-exp(-(tau_surf-tau))]
     * F_down(tau) = pi*B(T_a)*[1-exp(-tau)]
     * where T_a^4 = F_solar/(2*sigma) from radiative equilibrium.
     * Reference: Schwarzschild (1906); Goody & Yung (1989) Ch.2. */
    double T_a4 = F_solar / (2.0 * SIGMA_SB);
    double B_a = SIGMA_SB * T_a4;
    double B_s = SIGMA_SB * T_s * T_s * T_s * T_s;

    double delta_tau = tau_surf - tau;
    if (delta_tau > 40.0) {
        *F_up = B_a;
    } else {
        *F_up = B_s * exp(-delta_tau) + B_a * (1.0 - exp(-delta_tau));
    }
    if (tau > 40.0) {
        *F_down = B_a;
    } else {
        *F_down = B_a * (1.0 - exp(-tau));
    }
}

/* ========================================================================
 * L5: Two-Stream Longwave Solver (Isothermal Layer Method)
 *
 * F+_{k+1} = F+_k * T_k + pi*B_k * (1 - T_k)
 * F-_{k}   = F-_{k+1} * T_k + pi*B_k * (1 - T_k)
 * where T_k = exp(-Delta_tau_k).
 * BC: F-=0 at TOA; F+=sigma*T_s^4 at surface.
 * Reference: Fu & Liou (1993); Petty (2006) Ch.13.
 * ======================================================================== */

void two_stream_longwave(const VerticalProfile *profile, const double *tau_lw,
                         RadiativeFluxProfile *flux)
{
    int nlev = profile->nlev;
    if (nlev < 2) return;

    double *B_pi = (double*)malloc(nlev * sizeof(double));
    double *T_lay = (double*)malloc((nlev - 1) * sizeof(double));
    if (!B_pi || !T_lay) {
        free(B_pi); free(T_lay);
        return;
    }

    for (int k = 0; k < nlev; k++) {
        double Tk = profile->T[k];
        B_pi[k] = SIGMA_SB * Tk * Tk * Tk * Tk;
    }

    for (int k = 0; k < nlev - 1; k++) {
        double dtau = tau_lw[k + 1] - tau_lw[k];
        if (dtau < 0.0) dtau = 0.0;
        T_lay[k] = exp(-dtau);
    }

    flux->LW_down[0] = 0.0;

    for (int k = 1; k < nlev; k++) {
        double trans = T_lay[k - 1];
        flux->LW_down[k] = flux->LW_down[k - 1] * trans
                         + B_pi[k - 1] * (1.0 - trans);
    }

    double T_s = profile->T[nlev - 1];
    flux->LW_up[nlev - 1] = SIGMA_SB * T_s * T_s * T_s * T_s;

    for (int k = nlev - 2; k >= 0; k--) {
        double trans = T_lay[k];
        flux->LW_up[k] = flux->LW_up[k + 1] * trans
                       + B_pi[k] * (1.0 - trans);
    }

    flux->TOA_LW_out = flux->LW_up[0];
    flux->surface_LW_net = flux->LW_down[nlev - 1] - flux->LW_up[nlev - 1];

    for (int k = 0; k < nlev; k++) {
        flux->net_flux[k] = flux->LW_down[k] - flux->LW_up[k]
                          + flux->SW_down[k] - flux->SW_up[k];
    }

    free(B_pi);
    free(T_lay);
}


/* ========================================================================
 * L5: Two-Stream Shortwave with Delta-Eddington
 * tau'' = (1 - omega*g^2) * tau
 * omega'' = (1 - g^2)*omega / (1 - omega*g^2)
 * g'' = g / (1 + g)
 * Reference: Joseph, Wiscombe & Weinman (1976) JAS
 * ======================================================================== */

void two_stream_shortwave(const VerticalProfile *profile,
                          const double *tau_sw, const double *ssa,
                          const double *asymmetry_g,
                          double cos_zenith, double surface_albedo,
                          RadiativeFluxProfile *flux)
{
    int nlev = profile->nlev;
    if (nlev < 2) return;

    if (cos_zenith <= 0.0) cos_zenith = 0.001;
    if (cos_zenith > 1.0) cos_zenith = 1.0;

    double F_TOA = SOLAR_CONSTANT * cos_zenith;
    flux->SW_down[0] = F_TOA;
    flux->SW_up[0] = 0.0;

    double direct = F_TOA;
    for (int k = 1; k < nlev; k++) {
        double dtau = tau_sw[k] - tau_sw[k - 1];
        if (dtau < 0.0) dtau = 0.0;

        double omega = (k > 0 && k <= nlev) ? ssa[k - 1] : 1.0;
        double g = (k > 0 && k <= nlev) ? asymmetry_g[k - 1] : 0.0;

        double f = g * g;
        double tau_p = (1.0 - omega * f) * dtau;
        double denom = 1.0 - omega * f;
        if (denom < 1e-12) denom = 1e-12;
        double omega_p = (1.0 - f) * omega / denom;

        direct *= exp(-tau_p / cos_zenith);

        double gamma1 = 0.25 * (7.0 - omega_p * (4.0 + 3.0 * g));
        double gamma2 = -0.25 * (1.0 - omega_p * (4.0 - 3.0 * g));
        double gamma3 = 0.25 * (2.0 - 3.0 * g * cos_zenith);
        double gamma4 = 1.0 - gamma3;
        double discr = gamma1 * gamma1 - gamma2 * gamma2;
        if (discr < 1e-20) discr = 1e-20;
        double k_eff = sqrt(discr);

        double Rd = gamma2 / (gamma1 + k_eff);
        double Td = exp(-k_eff * tau_p);

        flux->SW_down[k] = flux->SW_down[k - 1] * Td
                         + direct * (gamma3 - gamma4);
        flux->SW_up[k] = flux->SW_up[k - 1] * Td
                       + direct * gamma4;
    }

    flux->SW_up[nlev - 1] += flux->SW_down[nlev - 1] * surface_albedo;
    flux->surface_SW_net = flux->SW_down[nlev - 1] - flux->SW_up[nlev - 1];
    flux->TOA_SW_net = flux->SW_down[0] - flux->SW_up[0];
}

/* ========================================================================
 * L6: Grey and Semi-Grey Atmosphere Models
 * ======================================================================== */

double grey_atmosphere_temperature(double tau, double T_eff)
{
    /* T^4(tau) = T_eff^4 * (1 + 1.5*tau) / 2
     * Surface: T_s^4 = T_eff^4*(1+1.5*tau_s)/2
     * Skin temp at tau=0: T_skin = T_eff / 2^(1/4) */
    double T4 = T_eff * T_eff * T_eff * T_eff * (1.0 + 1.5 * tau) / 2.0;
    if (T4 < 0.0) T4 = 0.0;
    return pow(T4, 0.25);
}

double semi_grey_surface_temperature(double T_eff, double tau_SW, double tau_LW,
                                     double albedo)
{
    /* T_s^4 = T_eff^4*(tau_SW+2)/((tau_LW+2)*(1-alpha*tau_SW/(tau_SW+2)))
     * SW optical depth ~ 0.1-0.3; LW optical depth ~ 2-4
     * Reference: Pierrehumbert (2010) Ch.4.4 */
    double num = tau_SW + 2.0;
    double denom = tau_LW + 2.0;
    double alb_f = 1.0 - albedo * tau_SW / num;
    if (alb_f <= 0.0) alb_f = 0.01;
    double T4 = T_eff * T_eff * T_eff * T_eff * num / (denom * alb_f);
    return pow(T4, 0.25);
}

/* ========================================================================
 * L6: Broadband Emissivity Parameterizations
 * ======================================================================== */

double broadband_emissivity_h2o(double e_water, double T)
{
    /* Water vapor broadband emissivity. Staley & Jurica (1970):
     * epsilon_H2O = 0.67 * u^0.24  where u is water vapor path [cm].
     * Complexity: O(1). */
    if (e_water <= 0.0) return 0.0;
    double u = e_water * 0.01;
    if (u < 1e-6) u = 1e-6;
    double eps = 0.67 * pow(u, 0.24);
    if (eps > 0.98) eps = 0.98;
    return eps;
}

double broadband_emissivity_co2(double co2_path, double p, double T)
{
    /* CO2 broadband emissivity. Sasamori (1968):
     * epsilon_CO2 = 0.034 * u^0.26 * (p/p0)^0.5
     * Complexity: O(1). */
    if (co2_path <= 0.0) return 0.0;
    double u = co2_path * 1000.0;
    double eps = 0.034 * pow(u, 0.26) * sqrt(p / P0_STANDARD);
    if (eps > 0.5) eps = 0.5;
    return eps;
}

double scattering_optical_depth_rayleigh(double lambda, double p_surf)
{
    /* Rayleigh scattering optical depth.
     * tau_R = tau_1um * (1um/lambda)^4 * (p/p0)
     * Earth: tau_R(0.55um) = 0.097 at sea level.
     * Reference: Bucholtz (1995) Applied Optics. */
    if (lambda <= 0.0) return 0.0;
    return 0.008569 * pow(1.0e-6 / lambda, 4.0) * (p_surf / P0_STANDARD);
}

double single_scattering_albedo_cloud(double tau_c, double tau_a)
{
    /* omega = tau_cloud / (tau_cloud + tau_absorption)
     * Water clouds: omega~0.9999; polluted: omega~0.99; BC aerosol: omega~0.3. */
    double tau_tot = tau_c + tau_a;
    if (tau_tot < 1e-12) return 1.0;
    return tau_c / tau_tot;
}

double cloud_effective_radius(double LWC, double Nd)
{
    /* r_eff = (3 LWC/(4*pi*rho_w*N_d))^(1/3). Cloud microphysics.
     * LWC: liquid water content [kg/m^3]; Nd: droplet number [#/m^3]. */
    if (Nd <= 0.0) return 10e-6;
    double vol = LWC / (RHO_WATER * Nd);
    return pow(3.0 * vol / (4.0 * M_PI), 1.0 / 3.0);
}

double cloud_optical_depth(double LWP, double r_eff)
{
    /* tau_c = 3*LWP/(2*rho_w*r_eff)
     * LWP: liquid water path [kg/m^2]; r_eff: effective radius [m]. */
    if (r_eff <= 0.0) return 0.0;
    return 3.0 * LWP / (2.0 * RHO_WATER * r_eff);
}

double radiative_cooling_rate(double dFLW_dz, double rho, double cp)
{
    /* dT/dt = -(1/rho/cp)*dF_LW/dz. Longwave cooling rate [K/s]. */
    if (rho <= 0.0 || cp <= 0.0) return 0.0;
    return -dFLW_dz / (rho * cp);
}

double radiative_heating_rate(double dFSW_dz, double rho, double cp)
{
    /* dT/dt = -(1/rho/cp)*dF_SW/dz. Shortwave heating rate [K/s]. */
    if (rho <= 0.0 || cp <= 0.0) return 0.0;
    return -dFSW_dz / (rho * cp);
}


double daily_mean_insolation(double lat, double declination)
{
    /* Q_day = (S0/pi)*(H*sin(lat)*sin(dec) + cos(lat)*cos(dec)*sin(H))
     * cos(H) = -tan(lat)*tan(dec). H is half-day length in radians.
     * Annual mean over all declinations gives the latitudinal insolation
     * distribution that drives the general circulation. */
    double tan_lat = tan(lat);
    double tan_dec = tan(declination);
    double cos_H = -tan_lat * tan_dec;

    double H;
    if (cos_H >= 1.0) {
        H = M_PI;
    } else if (cos_H <= -1.0) {
        return 0.0;
    } else {
        H = acos(cos_H);
    }

    return SOLAR_CONSTANT / M_PI * (
        H * sin(lat) * sin(declination)
        + cos(lat) * cos(declination) * sin(H)
    );
}

double window_region_olr(double T_s, double tau_w)
{
    /* OLR through 8-12um atmospheric window.
     * ~30% of surface blackbody emission falls in this window.
     * H2O continuum, CO2, O3, and clouds all reduce window transmission.
     * OLR_window = f_window * sigma*T_s^4 * exp(-tau_w) */
    const double f_window = 0.30;
    double B_s = SIGMA_SB * T_s * T_s * T_s * T_s;
    return f_window * B_s * exp(-tau_w);
}

double column_water_vapor(const VerticalProfile *profile)
{
    /* Total column precipitable water [m].
     * W = integral(q * dp / g) from surface to TOA.
     * Multiply by 1000 for mm. */
    double total = 0.0;
    for (int k = 0; k < profile->nlev - 1; k++) {
        double dp = profile->p[k] - profile->p[k + 1];
        double q_avg = 0.5 * (profile->q[k] + profile->q[k + 1]);
        total += q_avg * dp / GRAVITY_ACCEL;
    }
    return total;
}

double integrated_planck_band(double lambda_min, double lambda_max,
                               double T, int n_sub)
{
    /* Numerically integrates B_lambda(T) over a spectral band
     * using Simpson''s rule. For solar band (0.2-4 um): yields
     * total solar irradiance. For terrestrial band (4-100 um):
     * yields OLR for a blackbody.
     * Complexity: O(n_sub). */
    if (n_sub < 2 || lambda_min >= lambda_max || T <= 0.0) return 0.0;
    if (n_sub % 2 == 1) n_sub++; /* Ensure even number for Simpson */
    double d_lambda = (lambda_max - lambda_min) / n_sub;
    double sum = 0.0;

    for (int i = 0; i <= n_sub; i++) {
        double lam = lambda_min + i * d_lambda;
        double B = planck_function_lambda(lam, T);
        if (i == 0 || i == n_sub) {
            sum += B;
        } else if (i % 2 == 1) {
            sum += 4.0 * B;
        } else {
            sum += 2.0 * B;
        }
    }
    return sum * d_lambda / 3.0;
}

double solar_spectrum_toa(double lambda)
{
    /* TOA solar spectral irradiance. Models sun as blackbody at
     * T_sun=5778K, scaled by (R_sun/d_earth)^2 solid angle factor.
     * Compare with measured TSI=1361 W/m^2 when integrated over
     * all wavelengths. */
    const double T_sun = 5778.0;
    const double R_sun = 6.957e8;
    const double d_es = 1.496e11;
    double sf = (R_sun / d_es) * (R_sun / d_es);
    double B_sun = planck_function_lambda(lambda, T_sun);
    return M_PI * sf * B_sun;
}

double ozone_optical_depth(double lambda, double O3_column)
{
    /* Ozone absorption optical depth.
     * Hartley band (200-310nm): strong, k~1e-21 m^2/molecule
     * Huggins band (310-350nm): moderate, k~1e-23
     * Chappuis band (450-750nm): weak, k~5e-25
     * O3_column in Dobson Units (1 DU = 2.687e20 molecules/m^2).
     * The ozone layer absorbs ~90% of UV-B radiation, enabling
     * life on land. */
    double k_O3;
    if (lambda < 310e-9) {
        k_O3 = 1.0e-21;
    } else if (lambda < 350e-9) {
        k_O3 = 1.0e-23;
    } else if (lambda < 750e-9) {
        k_O3 = 5.0e-25;
    } else {
        k_O3 = 1.0e-27;
    }
    double molecules_per_m2 = O3_column * 2.687e20;
    return k_O3 * molecules_per_m2;
}

/**
 * @brief Broadband surface albedo from land cover type.
 *
 * @param cover_type 0=ocean, 1=forest, 2=grassland, 3=desert, 4=ice, 5=urban
 * @return Broadband albedo [0-1]
 */
double surface_albedo_landcover(int cover_type)
{
    switch (cover_type) {
        case 0: return 0.07;  /* Ocean (low sun: 0.05-0.10) */
        case 1: return 0.15;  /* Forest (0.10-0.20) */
        case 2: return 0.22;  /* Grassland (0.18-0.25) */
        case 3: return 0.35;  /* Desert (0.30-0.40) */
        case 4: return 0.70;  /* Ice/snow (0.40-0.90) */
        case 5: return 0.15;  /* Urban (0.10-0.20) */
        default: return 0.15;
    }
}

/**
 * @brief Net radiation at a surface given all flux components.
 *
 * R_n = (SW_down - SW_up) + (LW_down - LW_up)
 *
 * Positive R_n means the surface is gaining energy (typically daytime).
 * At night, SW terms are zero and R_n is typically negative
 * (surface cools by LW emission).
 */
double net_radiation_surface(double SW_down, double SW_up,
                              double LW_down, double LW_up)
{
    return (SW_down - SW_up) + (LW_down - LW_up);
}

/**
 * @brief Estimate clear-sky longwave emissivity from temperature
 * and humidity using Prata (1996) formula.
 *
 * epsilon_clear = 1 - (1 + xi)*exp(-sqrt(a + b*xi))
 * xi = RH * e_sat(T) / (100 * T) * 465
 *
 * Reference: Prata (1996) QJRMS
 */
double clear_sky_emissivity_prata(double T, double RH_pct)
{
    double e_sat = saturation_vapor_pressure(T);
    double e_actual = e_sat * RH_pct / 100.0;
    double xi = 46.5 * e_actual / T;
    double a = 1.2 + 3.0e-4 * xi * xi;
    double b = 2.5 * xi;
    return 1.0 - (1.0 + xi) * exp(-sqrt(a + b));
}
