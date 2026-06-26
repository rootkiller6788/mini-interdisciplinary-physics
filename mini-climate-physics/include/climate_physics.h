/**
 * mini-climate-physics -- Climate Physics Core API
 *
 * Implements fundamental climate physics from:
 *   - Pierrehumbert, "Principles of Planetary Climate" (2010)
 *   - Hartmann, "Global Physical Climatology" (2016)
 *   - IPCC AR6 WG1 (2021)
 *
 * Knowledge levels covered:
 *   L1: Core typedefs and constants (radiative forcing, climate sensitivity)
 *   L2: Energy balance, greenhouse effect, radiative-convective equilibrium
 *   L3: Radiative transfer equations, thermodynamic potentials
 *   L4: Stefan-Boltzmann, Beer-Lambert, Clausius-Clapeyron, geophysical fluid eqns
 *
 * Author: mini-pure-physics project
 * License: MIT
 */

#ifndef CLIMATE_PHYSICS_H
#define CLIMATE_PHYSICS_H

#include <stddef.h>
#include <math.h>


/* Ensure M_PI is defined for strict C99 compliance */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/*==============================================================================
 * L1: Physical Constants (CODATA 2022 / IPCC AR6)
 *============================================================================*/

#define SIGMA_SB        5.670374419e-8   /* Stefan-Boltzmann constant [W/m^2/K^4] */
#define SOLAR_CONSTANT  1361.0           /* Total Solar Irradiance (TSI) [W/m^2] */
#define EARTH_RADIUS    6371.0e3         /* Earth mean radius [m] */
#define EARTH_OMEGA     7.2921159e-5     /* Earth rotation rate [rad/s] */
#define GRAVITY_ACCEL   9.80665          /* Standard gravity [m/s^2] */
#define CP_DRY_AIR      1004.0           /* Specific heat capacity dry air [J/kg/K] */
#define CP_WATER_VAPOR  1850.0           /* Specific heat capacity water vapor [J/kg/K] */
#define R_DRY_AIR       287.058          /* Gas constant dry air [J/kg/K] */
#define R_WATER_VAPOR   461.5            /* Gas constant water vapor [J/kg/K] */
#define LATENT_HEAT_VAP 2.501e6          /* Latent heat of vaporization water [J/kg] */
#define LATENT_HEAT_FUS 3.34e5           /* Latent heat of fusion water [J/kg] */
#define MOLECULAR_WEIGHT_DRY 28.97e-3    /* Molecular weight dry air [kg/mol] */
#define MOLECULAR_WEIGHT_H2O 18.015e-3   /* Molecular weight water [kg/mol] */

#define P0_STANDARD     101325.0         /* Standard pressure [Pa] */
#define RHO_WATER       1000.0           /* Density of water [kg/m^3] */
#define EPSILON_MW      0.62198          /* M_wv / M_d ratio (molecular weight ratio) */
#define KAPPA_DRY       0.2857           /* R_d / cp_d = 287/1004 */
#define T0_CELSIUS      273.15           /* 0 deg C in Kelvin */
#define PLANCK_H        6.62607015e-34   /* Planck constant [J s] */
#define BOLTZMANN_K     1.380649e-23     /* Boltzmann constant [J/K] */
#define SPEED_OF_LIGHT  2.99792458e8     /* Speed of light [m/s] */
#define WIEN_CONST      2.897771955e-3   /* Wien displacement constant [m K] */

/*==============================================================================
 * L1: Core Data Types
 *============================================================================*/

/** @brief Vertical profile discretization for 1D column models */
typedef struct {
    int      nlev;
    double  *p;
    double  *p_half;
    double  *T;
    double  *z;
    double  *rho;
    double  *q;
} VerticalProfile;

/** @brief Radiative flux profile for SW and LW bands */
typedef struct {
    int      nlev;
    double  *SW_up;
    double  *SW_down;
    double  *LW_up;
    double  *LW_down;
    double  *net_flux;
    double   TOA_SW_net;
    double   TOA_LW_out;
    double   surface_LW_net;
    double   surface_SW_net;
} RadiativeFluxProfile;

/** @brief Radiative forcing agent per IPCC conventions */
typedef struct {
    char     name[64];
    double   forcing;
    double   uncertainty;
    double   efficacy;
    double   lifetime;
    double   GWP20;
    double   GWP100;
    double   GTP100;
} ForcingAgent;

/** @brief Climate system state vector for simple climate models */
typedef struct {
    double   Ts;
    double   To;
    double   Td;
    double   CO2;
    double   CH4;
    double   N2O;
    double   aerosol;
    double   ocean_heat;
    double   sea_level;
    double   ice_fraction;
} ClimateState;

/** @brief Climate feedback parameters following IPCC AR6 framework */
typedef struct {
    double   planck;
    double   water_vapor;
    double   lapse_rate;
    double   surface_albedo;
    double   cloud;
    double   cloud_SW;
    double   cloud_LW;
    double   carbon_cycle;
    double   total;
} ClimateFeedback;

/** @brief 2D latitude-height atmospheric state */
typedef struct {
    int      nlat;
    int      nlev;
    double  *lat;
    double  *sin_lat;
    double  *lev;
    double  *T;
    double  *u;
    double  *v;
    double  *omega;
    double  *psi;
    double  *q;
} ZonalMeanState;

/** @brief Orbital parameters for Milankovitch calculations */
typedef struct {
    double   eccentricity;
    double   obliquity;
    double   precession;
    double   eccentricity_obliquity;
} OrbitalParams;

/** @brief Spectral band definition */
typedef struct {
    double   lambda_min;
    double   lambda_max;
    double   weight;
    double   kappa;
    double   tau_ref;
} SpectralBand;

/** @brief 4-box carbon cycle model */
typedef struct {
    double   atm_C;
    double   land_C;
    double   ocean_surf_C;
    double   ocean_deep_C;
    double   atm_C0;
    double   land_uptake;
    double   ocean_uptake;
} CarbonCycleBox;

/*==============================================================================
 * L2-L4: Core Function Declarations
 *============================================================================*/

/* --- Energy Balance Model (L2/L4) --- */
double effective_temperature(double S0, double albedo, double emiss, double forcing);
double greenhouse_effect(double Ts, double Teff);
double radiative_forcing_co2(double C, double C0);
double radiative_forcing_ch4(double CH4, double CH4_0, double N2O);
double radiative_forcing_n2o(double N2O, double N2O_0, double CH4, double CH4_0);
double climate_sensitivity_equilibrium(double forcing, double lambda);
double transient_climate_response(double forcing_2xCO2, double lambda, double gamma);
double energy_balance_rate(double forcing, double lambda, double ocean_heat_uptake,
                           double heat_capacity, double dt, double *T);
double toa_energy_imbalance(double forcing, double lambda, double dT);

void energy_balance_two_box_step(ClimateState *state, double forcing, double lambda, double gamma_up, double gamma_down, double C, double Co, double dt);
int energy_balance_solve_equilibrium(ClimateState *state, double forcing, double lambda, double gamma_up, double gamma_dn, double C, double Co, double dt, double tol, int max_iter);
double compute_net_feedback(const ClimateFeedback *fb);
void ipcc_ar6_best_estimate_feedbacks(ClimateFeedback *fb);
double solar_flux_at_toa(double lat, double declination, double hour_angle);
double planetary_albedo_parameterization(double T, double ice_threshold);
double outgoing_longwave_linear(double T, double A, double B);
double heat_capacity_ocean_mixed_layer(double depth);
double effective_emissivity(double T, double co2_ppm);

/* --- Radiative Transfer (L2/L4) --- */
double stefan_boltzmann_flux(double T, double emiss);
double planck_function_lambda(double lambda, double T);
double planck_function_nu(double nu, double T);
double wien_peak_wavelength(double T);
double beer_lambert_transmission(double I0, double tau);
double optical_depth_uniform(double kappa, double rho, double dz);
double optical_depth_pressure_scaling(double tau_ref, double p, double p_ref, double n);
void schwarzschild_grey_solution(double tau, double tau_surf, double T_s,
                                 double F_solar, double *F_up, double *F_down);
void two_stream_longwave(const VerticalProfile *profile, const double *tau_lw,
                         RadiativeFluxProfile *flux);
void two_stream_shortwave(const VerticalProfile *profile,
                          const double *tau_sw, const double *ssa,
                          const double *asymmetry_g,
                          double cos_zenith, double surface_albedo,
                          RadiativeFluxProfile *flux);
double broadband_emissivity_h2o(double e_water, double T);
double broadband_emissivity_co2(double co2_path, double p, double T);
double scattering_optical_depth_rayleigh(double lambda, double p_surf);
double single_scattering_albedo_cloud(double tau_c, double tau_a);

double cloud_effective_radius(double LWC, double Nd);
double cloud_optical_depth(double LWP, double r_eff);
double radiative_cooling_rate(double dFLW_dz, double rho, double cp);
double radiative_heating_rate(double dFSW_dz, double rho, double cp);
double daily_mean_insolation(double lat, double declination);

double grey_atmosphere_temperature(double tau, double T_eff);
double semi_grey_surface_temperature(double T_eff, double tau_SW, double tau_LW, double albedo);

/* --- Atmospheric Thermodynamics (L2/L4) --- */
double dry_adiabatic_lapse_rate(double g, double cp);
double moist_adiabatic_lapse_rate(double T, double p, double cp_d, double L_v);
double potential_temperature(double T, double p, double p0);
double equivalent_potential_temperature(double T, double p, double q, double p0);
double virtual_temperature(double T, double q);
double saturation_vapor_pressure(double T);
double saturation_vapor_pressure_tetens(double T);
double relative_humidity(double e, double e_sat);
double specific_humidity(double e, double p);
double mixing_ratio(double e, double p);
double dew_point_temperature(double T, double RH);
double moist_static_energy(double T, double z, double q);
double dry_static_energy(double T, double z);
double cape(const VerticalProfile *profile, const double *parcel_T,
            const double *parcel_q, int lfc_idx, int el_idx);
double cin(const VerticalProfile *profile, const double *parcel_T,
           const double *parcel_q, int lfc_idx);
double brunt_vaisala_frequency_sq(double T_below, double T_above,
                                   double theta_below, double theta_above, double dz);
double wet_bulb_temperature(double T, double RH, double p);
double lifted_condensation_level(double T, double RH, double p);
double precipitable_water(const VerticalProfile *profile);

double column_water_vapor(const VerticalProfile *profile);

/* --- Geophysical Fluid Dynamics (L2/L4) --- */
double coriolis_parameter(double latitude);
double beta_parameter(double latitude);
double geostrophic_wind_u(double dp_dy, double rho, double f);
double geostrophic_wind_v(double dp_dx, double rho, double f);
double thermal_wind_shear(double dT_dy, double f, double p, double dp);
double rossby_number(double U, double f, double L);
double richardson_number(double N_sq, double du_dz);
double ekman_depth(double Kv, double f);
void ekman_spiral(double z, double u_g, double D_E, double *u, double *v);
double hadley_cell_width(double Delta_theta, double H, double theta_0);
double rossby_radius_deformation(double N, double H, double f);
double potential_vorticity_shallow_water(double zeta, double f, double H);
double ertel_potential_vorticity(double f, double zeta, double dtheta_dp);
double baroclinic_phase_speed_eady(double U_mean, double dU_dz, double L_R);
void rossby_wave_dispersion(double k, double l, double beta, double L_R,
                            double *phase_speed, double *group_speed);
double kelvin_wave_speed(double g, double H);
double gradient_wind_speed(double v_geos, double f, double R_curvature);
double inertial_oscillation_period(double latitude);
double burger_number(double N, double H, double f, double L);

/* --- Carbon Cycle (L2/L4) --- */
double co2_mass_atmosphere(double C);
double airborne_fraction(double delta_C_atm, double cumulative_emissions,
                         double land_use_emissions);
double bern_carbon_impulse_response(double t);
double revelle_factor(double DIC, double Alk, double T, double S);
double henry_co2_solubility(double pCO2, double T, double S);
double ocean_ph_from_carbonate(double DIC, double Alk, double T, double S);
double net_primary_production(double T_annual, double P_annual);
double methane_lifetime(double CH4, double CH4_ref, double tau_ref);
double soil_carbon_turnover_rate(double C_soil, double T, double moisture);
double carbon_climate_feedback_gamma(double dC_dT);

/* --- Paleoclimate (L7/L8) --- */
double milankovitch_eccentricity(double t);
double milankovitch_obliquity(double t);
double milankovitch_precession_index(double t);
double insolation_65N_summer(double t);
double delta18O_to_temperature(double delta18O_calcite, double delta18O_water);
double sea_level_from_ice_volume_approx(double ice_volume_anomaly);

/* --- Climate Impacts / TCRE (L7) --- */
double tcre(double TCR, double cum_emiss_2x);
double remaining_carbon_budget(double T_target, double T_historical,
                               double TCRE, double committed_future);
double sea_level_rise_thermal(double ocean_heat_uptake, double ocean_area);
double extreme_precipitation_scaling(double dT, double base_precip);

/* --- Utility --- */
VerticalProfile* vertical_profile_alloc(int nlev);
void vertical_profile_free(VerticalProfile *vp);
void vertical_profile_init_pressure(VerticalProfile *vp, double ps, double ptop);
RadiativeFluxProfile* radiative_flux_profile_alloc(int nlev);
void radiative_flux_profile_free(RadiativeFluxProfile *rfp);
ZonalMeanState* zonal_mean_alloc(int nlat, int nlev);
void zonal_mean_free(ZonalMeanState *zm);

#endif /* CLIMATE_PHYSICS_H */

