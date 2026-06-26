/**
 * energy_balance.c ? Energy Balance Climate Models
 *
 * Implements zero-dimensional and one-dimensional energy balance models
 * following the Budyko-Sellers tradition and IPCC AR6 framework.
 *
 * Knowledge coverage:
 *   L2: Energy balance concept, greenhouse effect, radiative forcing
 *   L4: Stefan-Boltzmann law, energy conservation, Beer-Lambert
 *   L5: Time-stepping, equilibrium solvers
 *   L6: Zero-dimensional EBM, Budyko-Sellers 1D model
 *
 * References:
 *   - Budyko (1969) "The effect of solar radiation variations on climate"
 *   - Sellers (1969) "A global climatic model based on the energy balance"
 *   - Pierrehumbert (2010) "Principles of Planetary Climate", Ch. 3
 *   - IPCC AR6 WG1 (2021), Ch. 7
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* =========================================================================
 * L2/L4: Zero-Dimensional Energy Balance Model
 *
 * Energy balance equation:
 *   C * dTs/dt = (1 - alpha)*S0/4 - epsilon*sigma*Ts^4 + Delta_F
 *
 * At equilibrium (dTs/dt = 0):
 *   Ts_eq = [((1-alpha)*S0/4 + Delta_F) / (epsilon*sigma)]^(1/4)
 *
 * This is the simplest possible climate model ? a single number for
 * global mean surface temperature. Despite its simplicity, it captures
 * the first-order physics of planetary climate.
 * ========================================================================= */

double effective_temperature(double S0, double albedo, double emiss, double forcing)
{
    /* T_eff = [(S0*(1-alpha)/4 + F) / (epsilon*sigma)]^(1/4)
     *
     * S0: Solar constant [W/m^2] (default 1361)
     * albedo: Planetary albedo [0-1] (Earth ~0.3)
     * emiss: LW emissivity [0-1] (Earth ~0.6-0.65 for clear sky)
     * forcing: Additional radiative forcing [W/m^2]
     *
     * For Earth: T_eff ? 255 K (-18 deg C) without greenhouse
     *
     * Complexity: O(1)
     * Theorem source: Stefan-Boltzmann + energy conservation
     */
    double absorbed = S0 * (1.0 - albedo) / 4.0;
    double total_input = absorbed + forcing;
    if (total_input <= 0.0 || emiss <= 0.0) return 0.0;
    return pow(total_input / (emiss * SIGMA_SB), 0.25);
}

double greenhouse_effect(double Ts, double Teff)
{
    /* G = Ts - T_eff
     *
     * For Earth: Ts ? 288 K, T_eff ? 255 K ? G ? 33 K
     *
     * The greenhouse effect is the difference between the surface
     * temperature and the effective radiating temperature. It arises
     * because the atmosphere is relatively transparent to shortwave
     * solar radiation but opaque to longwave terrestrial radiation.
     *
     * Complexity: O(1)
     */
    return Ts - Teff;
}

double radiative_forcing_co2(double C, double C0)
{
    /* Simplified IPCC AR6 formula for CO2 RF:
     *
     *   Delta_F = 5.35 * ln(C/C0) + 0.0023 * (C - C0)
     *
     * The logarithmic term comes from the spectral saturation of CO2
     * absorption bands (pressure-broadened Lorentz lines). The linear
     * correction accounts for the weak bands that become important at
     * high CO2 concentrations.
     *
     * For 2xCO2 (C/C0=2): Delta_F ? 3.7 W/m^2
     * For C0=277 ppm (PI), C=420 ppm (2025): Delta_F ? 2.1 W/m^2
     *
     * C0: Reference CO2 [ppm], typically 277 (pre-industrial)
     * C:  Current CO2 [ppm]
     *
     * Reference: Etminan et al. (2016), GRL; IPCC AR6 Ch. 7
     *
     * Complexity: O(1)
     */
    if (C <= 0.0 || C0 <= 0.0) return 0.0;
    return 5.35 * log(C / C0) + 0.0023 * (C - C0);
}

double radiative_forcing_ch4(double CH4, double CH4_0, double N2O)
{
    /* CH4 radiative forcing with N2O overlap correction (IPCC AR6).
     *
     * Delta_F = a * (sqrt{M} - sqrt{M0}) - f(M, N0) + f(M0, N0)
     * where M = CH4 concentration [ppb]
     *
     * Simplified form (Etminan et al. 2016):
     *   Delta_F = 0.043 * (sqrt{CH4} - sqrt{CH4_0})
     *            - (overlap term with N2O)
     *
     * Overlap correction: f(M,N) = 0.47 * ln(1 + 2.01e-5*(M*N)^0.75
     *                             + 5.31e-15*M*(M*N)^1.52)
     *
     * Complexity: O(1)
     */
    double M = CH4;
    double M0 = CH4_0;
    double N = N2O;

    if (M <= 0.0 || M0 <= 0.0 || N <= 0.0) return 0.0;

    /* Direct term */
    double direct = 0.043 * (sqrt(M) - sqrt(M0));

    /* Overlap function f(M, N) */
    double term1 = 1.0 + 2.01e-5 * pow(M * N, 0.75);
    double term2 = 5.31e-15 * M * pow(M * N, 1.52);
    double f_MN = 0.47 * log(term1 + term2);

    double term1_0 = 1.0 + 2.01e-5 * pow(M0 * N, 0.75);
    double term2_0 = 5.31e-15 * M0 * pow(M0 * N, 1.52);
    double f_M0N = 0.47 * log(term1_0 + term2_0);

    return direct - (f_MN - f_M0N);
}

double radiative_forcing_n2o(double N2O, double N2O_0, double CH4, double CH4_0)
{
    /* N2O radiative forcing (IPCC AR6).
     *
     * Delta_F = 0.12 * (sqrt{N2O} - sqrt{N2O_0})
     *          - (overlap term with CH4)
     *
     * Reference: Etminan et al. (2016); IPCC AR6 Ch.7
     *
     * Complexity: O(1)
     */
    if (N2O <= 0.0 || N2O_0 <= 0.0 || CH4 <= 0.0 || CH4_0 <= 0.0) return 0.0;

    double direct = 0.12 * (sqrt(N2O) - sqrt(N2O_0));

    /* Overlap with CH4 ? N2O and CH4 absorption bands partially overlap */
    double overlap_current = 0.47 * log(1.0 + 2.01e-5 * pow(CH4 * N2O, 0.75));
    double overlap_ref = 0.47 * log(1.0 + 2.01e-5 * pow(CH4_0 * N2O_0, 0.75));

    return direct - (overlap_current - overlap_ref);
}

/* =========================================================================
 * L2/L4: Climate Sensitivity
 *
 * Equilibrium Climate Sensitivity (ECS) is the equilibrium warming
 * for a doubling of CO2. The IPCC AR6 best estimate is 3.0 K with
 * a likely range of 2.5?4.0 K.
 *
 * Transient Climate Response (TCR) is the warming at the time of
 * CO2 doubling in a 1%/yr increase scenario.
 * ========================================================================= */

double climate_sensitivity_equilibrium(double forcing, double lambda)
{
    /* ECS = Delta_F_2xCO2 / lambda
     *
     * where lambda = net feedback parameter [W/m^2/K]
     *
     * Typical values:
     *   Planck feedback only: lambda ? 3.2 W/m^2/K ? ECS ? 1.2 K
     *   Including WV+LR+albedo: lambda ? 1.2 W/m^2/K ? ECS ? 3.1 K
     *   With positive cloud feedback: lambda ? 0.8 W/m^2/K ? ECS ? 4.6 K
     *
     * Reference: IPCC AR6 WG1 Ch.7, Box 7.1
     *
     * Complexity: O(1)
     */
    if (fabs(lambda) < 1e-12) return 1e99; /* infinite sensitivity */
    return forcing / lambda;
}

double transient_climate_response(double forcing_2xCO2, double lambda, double gamma)
{
    /* TCR = Delta_F_2xCO2 / (lambda + gamma)
     *
     * gamma = ocean heat uptake efficiency [W/m^2/K]
     * TCR < ECS because the ocean acts as a heat sink during
     * transient warming, delaying surface warming.
     *
     * Typical: lambda ? 1.2, gamma ? 0.7 ? TCR ? 3.7/1.9 ? 1.9 K
     * (close to IPCC AR6 TCR best estimate of 1.8 K)
     *
     * Reference: Gregory & Forster (2008); IPCC AR6 Ch.7
     *
     * Complexity: O(1)
     */
    if (fabs(lambda + gamma) < 1e-12) return 1e99;
    return forcing_2xCO2 / (lambda + gamma);
}

double toa_energy_imbalance(double forcing, double lambda, double dT)
{
    /* N = F - lambda * dT
     *
     * N: TOA net radiation imbalance [W/m^2]
     * Positive N means Earth is gaining energy (warming in the pipeline)
     *
     * Currently (2010-2020): N ? 0.7 W/m^2
     * This "committed warming" is the warming that will occur even if
     * CO2 concentrations were stabilized today.
     *
     * Reference: von Schuckmann et al. (2020); IPCC AR6 Ch.7
     *
     * Complexity: O(1)
     */
    return forcing - lambda * dT;
}

/* =========================================================================
 * L2/L4: Time-dependent Energy Balance
 *
 * The simplest time-dependent climate model is:
 *   C * dTs/dt = F(t) - lambda * Ts
 *
 * This is a first-order ODE with solution:
 *   Ts(t) = F/lambda * [1 - exp(-t/tau)]  (for constant forcing)
 *   where tau = C/lambda is the e-folding timescale
 * ========================================================================= */

double energy_balance_rate(double forcing, double lambda,
                           double ocean_heat_uptake, double heat_capacity,
                           double dt, double *T)
{
    /* dTs/dt = (F - (lambda + ocean_heat_uptake)*T) / heat_capacity
     *
     * Forward Euler time step:
     *   T_new = T_old + dTs/dt * dt
     *
     * Applications:
     *   - Project future warming under RCP/SSP scenarios
     *   - Estimate committed warming
     *   - Invert for climate sensitivity from observed warming
     *
     * The two-box extension separates mixed layer from deep ocean:
     *   C*dTs/dt = F - lambda*Ts - gamma*(Ts - Td)
     *   Cd*dTd/dt = gamma*(Ts - Td)
     *
     * where Td is deep ocean temperature and gamma is the heat
     * exchange coefficient between layers.
     *
     * Complexity: O(1) per time step
     */
    double dTdt = (forcing - (lambda + ocean_heat_uptake) * (*T)) / heat_capacity;
    *T += dTdt * dt;
    return dTdt;
}

double heat_capacity_ocean_mixed_layer(double depth)
{
    /* Heat capacity per unit area of an ocean mixed layer.
     *
     * C = rho * cp * H
     *
     * For water: rho = 1000 kg/m^3, cp = 4184 J/kg/K
     * Mixed layer depth H ~ 50-100 m
     * ? C ? 2-4 ? 10^8 J/m^2/K
     *
     * Compare to atmosphere: C_atm ? 1 ? 10^7 J/m^2/K
     * The ocean mixed layer has ~30x the heat capacity of the
     * entire atmosphere ? the ocean dominates climate timescales.
     *
     * Complexity: O(1)
     */
    return RHO_WATER * 4184.0 * depth;
}

/* =========================================================================
 * L2: Solar Radiation and Albedo
 * ========================================================================= */

double solar_flux_at_toa(double lat, double declination, double hour_angle)
{
    /* Incoming solar radiation at top of atmosphere.
     *
     * S = S0 * (sin(lat)*sin(dec) + cos(lat)*cos(dec)*cos(HA))
     *
     * lat: Latitude [radians]
     * declination: Solar declination angle [radians]
     * hour_angle: Hour angle [radians]
     *
     * This is the astronomical forcing for the seasonal cycle.
     * When S < 0, the sun is below the horizon (polar night).
     *
     * Annual-mean insolation at latitude ?:
     *   <S> = S0/? * (sin ? sin ?)^2 + ... (depends on orbit)
     *
     * Complexity: O(1)
     */
    double mu = sin(lat) * sin(declination)
              + cos(lat) * cos(declination) * cos(hour_angle);
    if (mu <= 0.0) return 0.0; /* Sun below horizon */
    return SOLAR_CONSTANT * mu;
}

double planetary_albedo_parameterization(double T, double ice_threshold)
{
    /* Nonlinear albedo parameterization with ice-albedo feedback.
     *
     * Simple threshold model:
     *   alpha(T) = alpha_warm  if T > T_ice
     *   alpha(T) = alpha_cold  if T < T_ice
     *
     * Smoother version (sigmoid):
     *   alpha(T) = alpha_warm + (alpha_cold - alpha_warm) * sigmoid((T_ice - T)/dT)
     *
     * Earth: alpha_warm ? 0.3 (ocean+land), alpha_cold ? 0.6 (ice/snow)
     * T_ice ? 263 K (-10 deg C): approximate ice line
     * dT ? 5 K: transition width
     *
     * This nonlinearity is responsible for the "small ice cap instability"
     * and hysteresis in energy balance models ? a key mechanism for
     * Snowball Earth events.
     *
     * Reference: Budyko (1969); North (1975)
     *
     * Complexity: O(1)
     */
    const double alpha_warm = 0.30;
    const double alpha_cold = 0.60;
    const double dT = 5.0; /* Transition width [K] */

    double z = (T - ice_threshold) / dT;
    /* Soft sigmoid transition to avoid discontinuity */
    double sigmoid = 1.0 / (1.0 + exp(-z));
    return alpha_warm + (alpha_cold - alpha_warm) * (1.0 - sigmoid);
}

double outgoing_longwave_linear(double T, double A, double B)
{
    /* Linearized outgoing longwave radiation (OLR).
     *
     * OLR = A + B * T
     *
     * This is the Budyko-Sellers formulation. For Earth:
     *   A ? 200-220 W/m^2
     *   B ? 1.5-2.0 W/m^2/K
     *
     * While the true Stefan-Boltzmann emission is OLR = sigma*T^4,
     * the linear form is surprisingly accurate over a ~30 K range
     * around Earth''s mean temperature. It greatly simplifies
     * analytic work on energy balance models.
     *
     * The coefficients A and B can be derived by linearizing
     * sigma*T^4 around a reference temperature T0:
     *   sigma*T^4 ? sigma*T0^4 + 4*sigma*T0^3*(T-T0)
     *   ? A = -3*sigma*T0^4, B = 4*sigma*T0^3
     *
     * For T0 = 255 K: A ? 189 W/m^2, B ? 3.8 W/m^2/K
     * Greenhouse effect reduces B by ~50%.
     *
     * Reference: North et al. (1981) Rev. Geophys.
     *
     * Complexity: O(1)
     */
    return A + B * T;
}

double effective_emissivity(double T, double co2_ppm)
{
    /* Effective atmospheric emissivity parameterization.
     *
     * epsilon = 1 - exp(-tau_infinity)
     * tau_infinity = tau_ref * (CO2/CO2_ref)^n
     *
     * For H2O-dominated atmosphere with CO2 contribution:
     *   epsilon ? epsilon_base + Gamma * ln(CO2/CO2_ref)
     *
     * T: Surface temperature [K] (higher T ? more water vapor ? higher epsilon)
     * co2_ppm: CO2 concentration [ppm]
     *
     * Complexity: O(1)
     */
    const double epsilon_base = 0.65; /* Base emissivity at CO2_ref */
    const double CO2_ref = 280.0;     /* Pre-industrial CO2 [ppm] */
    const double Gamma = 0.04;        /* CO2 emissivity sensitivity */

    if (co2_ppm <= 0.0) return epsilon_base;
    double eps = epsilon_base + Gamma * log(co2_ppm / CO2_ref);
    if (eps > 0.95) eps = 0.95;
    if (eps < 0.05) eps = 0.05;
    return eps;
}

/* =========================================================================
 * L5: Time-Stepping Solver for Energy Balance
 * ========================================================================= */

/**
 * @brief One step of the 2-box energy balance model.
 *
 * Solves the coupled system:
 *   C*dTs/dt = F - lambda*Ts - gamma_up*(Ts - To)
 *   Co*dTo/dt = gamma_up*(Ts - To) - gamma_down*(To - Td)
 *
 * This captures the essential two-timescale behavior of the
 * climate system: fast (years-decades) surface+mixed layer
 * response and slow (centuries-millennia) deep ocean response.
 *
 * @param state     Climate state (Ts, To, Td in/out)
 * @param forcing   Total radiative forcing [W/m^2]
 * @param lambda    Climate feedback parameter [W/m^2/K]
 * @param gamma_up  Heat exchange surface?deep [W/m^2/K]
 * @param gamma_down Heat exchange deep?deeper [W/m^2/K]
 * @param C         Upper ocean heat capacity [J/m^2/K]
 * @param Co        Deep ocean heat capacity [J/m^2/K]
 * @param dt        Time step [s]
 */
void energy_balance_two_box_step(ClimateState *state, double forcing,
                                  double lambda, double gamma_up,
                                  double gamma_down, double C, double Co,
                                  double dt)
{
    /* Heat fluxes */
    double F_s = forcing - lambda * state->Ts
               - gamma_up * (state->Ts - state->To);
    double F_o = gamma_up * (state->Ts - state->To)
               - gamma_down * (state->To - state->Td);
    double F_d = gamma_down * (state->To - state->Td);

    /* Euler step */
    state->Ts += F_s / C * dt;
    state->To += F_o / Co * dt;
    state->Td += F_d / Co * dt;

    /* Update ocean heat content [J] */
    state->ocean_heat = Co * (state->To + state->Td);
}

/**
 * @brief Run 2-box EBM to equilibrium.
 *
 * Integrates until |dTs/dt| < tol or max_iter reached.
 * Returns final global mean surface temperature anomaly.
 *
 * @param state    Climate state (updated in place)
 * @param forcing  Constant forcing [W/m^2]
 * @param lambda   Feedback parameter [W/m^2/K]
 * @param gamma_up Upper ocean exchange [W/m^2/K]
 * @param gamma_dn Deep ocean exchange [W/m^2/K]
 * @param C        Upper heat capacity [J/m^2/K]
 * @param Co       Deep heat capacity [J/m^2/K]
 * @param dt       Time step [s]
 * @param tol      Convergence tolerance [K/s]
 * @param max_iter Maximum iterations
 * @return         Number of iterations performed
 */
int energy_balance_solve_equilibrium(ClimateState *state, double forcing,
                                      double lambda, double gamma_up,
                                      double gamma_dn, double C, double Co,
                                      double dt, double tol, int max_iter)
{
    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double Ts_old = state->Ts;
        energy_balance_two_box_step(state, forcing, lambda,
                                     gamma_up, gamma_dn, C, Co, dt);
        if (fabs(state->Ts - Ts_old) / dt < tol) break;
    }
    return iter;
}

/**
 * @brief Compute net feedback parameter from component feedbacks.
 *
 * lambda_total = sum of individual feedback parameters
 *
 * IPCC AR6 convention: positive lambda means negative feedback
 * (warming ? more OLR ? cooling). So lambda > 0 is stabilizing.
 *
 * lambda = lambda_planck + lambda_wv + lambda_lr + lambda_albedo + lambda_cloud
 *
 * @param fb ClimateFeedback struct with component values
 * @return   Net feedback parameter lambda [W/m^2/K]
 */
double compute_net_feedback(const ClimateFeedback *fb)
{
    return fb->planck + fb->water_vapor + fb->lapse_rate
         + fb->surface_albedo + fb->cloud + fb->carbon_cycle;
}

/**
 * @brief Fill IPCC AR6 best-estimate feedback values.
 *
 * Planck: -3.2 W/m^2/K (negative = stabilizing)
 * Water vapor + lapse rate: +1.15 W/m^2/K (positive)
 * Surface albedo: +0.30 W/m^2/K
 * Cloud: +0.42 W/m^2/K
 * Total: -1.33 W/m^2/K ? ECS = 3.7/1.33 ? 2.8 K for 2xCO2
 *
 * These are multi-model mean values from CMIP6.
 *
 * Reference: IPCC AR6 WG1 Ch.7, Table 7.10
 *
 * @param fb Feedback struct to fill
 */
void ipcc_ar6_best_estimate_feedbacks(ClimateFeedback *fb)
{
    fb->planck = -3.22;
    fb->water_vapor = 1.15;   /* Combined WV + LR */
    fb->lapse_rate = 0.0;      /* Already combined in water_vapor */
    fb->surface_albedo = 0.30;
    fb->cloud = 0.42;
    fb->cloud_SW = 0.22;
    fb->cloud_LW = 0.20;
    fb->carbon_cycle = 0.05;   /* Additional warming from carbon feedback */
    fb->total = compute_net_feedback(fb);
}

/* =========================================================================
 * L6: Budyko-Sellers 1D Energy Balance Model
 *
 * C * dT(x)/dt = S(x)*(1-alpha(x,T)) - (A + B*T(x))
 *                + D * d/dx[(1-x^2)*dT/dx]
 *
 * where x = sin(latitude), D = diffusion coefficient
 *
 * The diffusion term represents meridional heat transport by
 * atmosphere and ocean. This simple 1D model captures ice-albedo
 * feedback, latitudinal temperature gradients, and the potential
 * for multiple climate states (Snowball Earth hysteresis).
 * ========================================================================= */

/**
 * @brief Annual-mean insolation distribution as function of sin(latitude).
 *
 * S(x) = S0/4 * (1 + s2 * P2(x))
 *
 * where P2(x) = (3*x^2 - 1)/2 is the second Legendre polynomial,
 * and s2 ? -0.48 is a coefficient fit from detailed radiative calculations.
 *
 * x = sin(latitude) ? [-1, 1]
 * Equator: x=0 ? S = S0/4 * (1 + s2*(-0.5)) = S0/4 * 1.24
 * Pole: x=1 ? S = S0/4 * (1 + s2*1) = S0/4 * 0.52
 *
 * The equator receives ~2.4x more insolation than the pole in
 * the annual mean, driving the large-scale atmospheric circulation.
 *
 * Reference: North (1975) JAS
 *
 * Complexity: O(1) per evaluation
 */
double annual_mean_insolation(double x)
{
    const double s2 = -0.482;
    double P2 = 0.5 * (3.0 * x * x - 1.0); /* Second Legendre polynomial */
    return SOLAR_CONSTANT / 4.0 * (1.0 + s2 * P2);
}

/**
 * @brief Latent heat flux from surface (Bowen ratio approach).
 *
 * LE = rho * L_v * C_E * U * (q_sat(T_s) - q_air)
 *
 * Simplified using bulk aerodynamic formula.
 *
 * @param T_s   Surface temperature [K]
 * @param T_air Air temperature [K]
 * @param RH    Relative humidity [0-1]
 * @param U     Wind speed [m/s]
 * @return Latent heat flux [W/m^2]
 */
double latent_heat_flux_bulk(double T_s, double T_air, double RH, double U)
{
    /* Bulk transfer coefficient for water vapor */
    const double C_E = 1.2e-3;
    double rho_air = P0_STANDARD / (R_DRY_AIR * T_air);
    double e_sat_s = saturation_vapor_pressure(T_s);
    double e_sat_a = saturation_vapor_pressure(T_air);
    double q_sat_s = EPSILON_MW * e_sat_s / (P0_STANDARD - e_sat_s);
    double q_a = EPSILON_MW * RH * e_sat_a / (P0_STANDARD - RH * e_sat_a);
    return rho_air * LATENT_HEAT_VAP * C_E * U * (q_sat_s - q_a);
}

/**
 * @brief Sensible heat flux from surface.
 *
 * SH = rho * cp * C_H * U * (T_s - T_air)
 *
 * @param T_s   Surface temperature [K]
 * @param T_air Air temperature [K]
 * @param U     Wind speed [m/s]
 * @return Sensible heat flux [W/m^2]
 */
double sensible_heat_flux_bulk(double T_s, double T_air, double U)
{
    const double C_H = 1.0e-3; /* Bulk transfer coefficient for heat */
    double rho_air = P0_STANDARD / (R_DRY_AIR * T_air);
    return rho_air * CP_DRY_AIR * C_H * U * (T_s - T_air);
}

/**
 * @brief Net surface energy balance.
 *
 * R_n = SW_down - SW_up + LW_down - LW_up = G + SH + LE
 *
 * where G is ground heat flux, SH sensible, LE latent.
 *
 * @param SW_down  Downwelling shortwave [W/m^2]
 * @param SW_up    Upwelling shortwave [W/m^2]
 * @param LW_down  Downwelling longwave [W/m^2]
 * @param LW_up    Upwelling longwave [W/m^2]
 * @return Net radiation [W/m^2]
 */
double net_surface_radiation(double SW_down, double SW_up,
                              double LW_down, double LW_up)
{
    return SW_down - SW_up + LW_down - LW_up;
}

/**
 * @brief Bowen ratio from sensible and latent heat fluxes.
 *
 * B = SH / LE
 *
 * Typical values: 0.1 over ocean, 0.5 over moist land, >5 over desert
 *
 * @param SH Sensible heat flux [W/m^2]
 * @param LE Latent heat flux [W/m^2]
 * @return Bowen ratio (dimensionless)
 */
double bowen_ratio(double SH, double LE)
{
    if (fabs(LE) < 1e-12) return 1e99;
    return SH / LE;
}

/**
 * @brief Ocean heat content from temperature profile.
 *
 * OHC = rho * cp * integral(T(z) * dz)
 *
 * @param T_profile Temperature at each depth [K], size nz
 * @param z_depth   Depth levels [m], size nz
 * @param nz        Number of levels
 * @param area      Ocean area [m^2]
 * @return Ocean heat content [J]
 */
double ocean_heat_content(const double *T_profile, const double *z_depth,
                           int nz, double area)
{
    double ohc = 0.0;
    for (int i = 0; i < nz - 1; i++) {
        double dz = z_depth[i + 1] - z_depth[i];
        double T_avg = 0.5 * (T_profile[i] + T_profile[i + 1]);
        ohc += RHO_WATER * 4184.0 * T_avg * dz * area;
    }
    return ohc;
}
