/**
 * thermodynamics.c - Atmospheric Thermodynamics
 *
 * Implements atmospheric thermodynamic processes:
 * dry/moist adiabatic lapse rates, potential temperature,
 * Clausius-Clapeyron, humidity variables, stability indices.
 *
 * Knowledge: L2 moist processes, L3 thermodynamic potentials,
 * L4 Clausius-Clapeyron/Ideal Gas Law/First Law, L5 CAPE/CIN calcs,
 * L6 parcel theory, atmospheric stability
 *
 * References: Emanuel (1994) "Atmospheric Convection",
 *             Bohren & Albrecht (1998) "Atmospheric Thermodynamics",
 *             Wallace & Hobbs (2006) "Atmospheric Science" Ch.3
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* ========================================================================
 * L2/L4: Adiabatic Lapse Rates
 *
 * Dry adiabatic lapse rate: Gamma_d = g/cp ~ 9.76 K/km
 * Derived from First Law of Thermodynamics for adiabatic process:
 *   dQ = cp*dT - dp/rho = 0  (adiabatic)
 *   dp/dz = -rho*g  (hydrostatic)
 *   => dT/dz = -g/cp
 *
 * Moist adiabatic lapse rate accounts for latent heat release
 * during condensation, making it always less than Gamma_d.
 * Gamma_m depends on T and p: warmer air holds more moisture,
 * releasing more latent heat and reducing the lapse rate.
 * ======================================================================== */

double dry_adiabatic_lapse_rate(double g, double cp)
{
    /* Gamma_d = g/cp. First Law + hydrostatic equilibrium.
     * Earth: g=9.81, cp=1004 -> Gamma_d=0.00976 K/m = 9.76 K/km.
     * This is the temperature decrease rate for a dry parcel
     * rising adiabatically.
     * Complexity: O(1). */
    if (cp <= 0.0) return 0.0;
    return g / cp;
}

double moist_adiabatic_lapse_rate(double T, double p, double cp_d, double L_v)
{
    /* Gamma_m = Gamma_d * (1 + L_v*r_s/(R_d*T))
     *               / (1 + L_v^2*r_s*epsilon/(cp_d*R_d*T^2))
     *
     * where r_s = epsilon * e_s(T) / (p - e_s(T)) is the saturation
     * mixing ratio. epsilon = R_d/R_v = 0.622.
     *
     * Typical values:
     *   Tropical surface (T=300K, p=1000hPa): Gamma_m ~ 4 K/km
     *   Mid-troposphere (T=260K, p=500hPa): Gamma_m ~ 7 K/km
     *   Upper trop (T=220K, p=200hPa): Gamma_m ~ Gamma_d (dry, no moisture)
     *
     * The difference Gamma_d - Gamma_m determines the moist
     * available energy for convection.
     *
     * Complexity: O(1). */
    double e_s = saturation_vapor_pressure(T);
    double r_s = EPSILON_MW * e_s / (p - e_s);
    if (r_s < 0.0) r_s = 0.0;

    double Gamma_d = GRAVITY_ACCEL / cp_d;
    double num = 1.0 + L_v * r_s / (R_DRY_AIR * T);
    double denom = 1.0 + L_v * L_v * r_s * EPSILON_MW
                        / (cp_d * R_DRY_AIR * T * T);

    return Gamma_d * num / denom;
}

/* ========================================================================
 * L2/L4: Potential Temperature and Conserved Variables
 *
 * Potential temperature theta is the temperature a parcel would have
 * if brought adiabatically to a reference pressure (usually 1000 hPa).
 * It''s conserved under dry adiabatic processes.
 *
 * Virtual temperature T_v accounts for water vapor''s lower density,
 * which makes moist air more buoyant than dry air at the same T.
 *
 * Equivalent potential temperature theta_e includes the latent heat
 * of condensation, making it conserved under both dry and moist
 * adiabatic processes (including condensation).
 * ======================================================================== */

double potential_temperature(double T, double p, double p0)
{
    /* Poisson equation: theta = T * (p0/p)^(R/cp) = T * (p0/p)^kappa
     * where kappa = R/cp ~ 0.286 for dry air.
     *
     * For T=288K at p=1013hPa, p0=1000hPa: theta ~ 289K.
     * Potential temperature increases with height in stable
     * stratification (d_theta/dz > 0), is constant in neutral,
     * and decreases in unstable conditions.
     *
     * Complexity: O(1). */
    if (p <= 0.0 || p0 <= 0.0 || T <= 0.0) return 0.0;
    return T * pow(p0 / p, KAPPA_DRY);
}

double equivalent_potential_temperature(double T, double p, double q, double p0)
{
    /* theta_e ~ theta * exp(L_v * r / (cp * T_LCL))
     *
     * Approximate form for equivalent potential temperature.
     * Conserved under moist adiabatic processes including
     * condensation and evaporation.
     *
     * Warm-sector theta_e values: 340-360 K (tropical maritime air)
     * Cold sector theta_e values: 280-300 K (polar air)
     *
     * Gradients in theta_e drive moist baroclinic instability
     * and extratropical cyclone development.
     *
     * Complexity: O(1). */
    double theta = potential_temperature(T, p, p0);
    double r = q / (1.0 - q); /* Convert specific humidity to mixing ratio */
    if (r < 0.0) r = 0.0;
    double T_LCL = lifted_condensation_level(T, relative_humidity(
        saturation_vapor_pressure(T) * q / EPSILON_MW, saturation_vapor_pressure(T)), p);
    if (T_LCL <= 0.0) T_LCL = T;
    return theta * exp(LATENT_HEAT_VAP * r / (CP_DRY_AIR * T_LCL));
}

double virtual_temperature(double T, double q)
{
    /* T_v = T * (1 + 0.61*q)
     *
     * Virtual temperature is the temperature dry air would need
     * to have the same density as the moist air parcel.
     * Since water vapor (Mw=18) is lighter than dry air (Md=29),
     * moist air is less dense -> T_v > T -> buoyancy increase.
     *
     * The 0.61 factor comes from (R_v/R_d - 1) = 461.5/287.058 - 1 ~ 0.608.
     *
     * T_v is used in the ideal gas law for moist air:
     *   p = rho * R_d * T_v
     *
     * Complexity: O(1). */
    return T * (1.0 + 0.61 * q);
}

double moist_static_energy(double T, double z, double q)
{
    /* MSE = cp*T + g*z + L_v*q  [J/kg]
     *
     * Moist static energy is approximately conserved in moist
     * adiabatic processes. It combines sensible heat (cp*T),
     * potential energy (g*z), and latent heat (L_v*q).
     *
     * MSE is the key diagnostic for deep convection:
     * convection transports high-MSE air upward and low-MSE
     * air downward, stabilizing the column.
     *
     * Tropical MSE profiles are nearly constant with height
     * above the boundary layer (Neelin & Held 1987).
     *
     * Complexity: O(1). */
    return CP_DRY_AIR * T + GRAVITY_ACCEL * z + LATENT_HEAT_VAP * q;
}

double dry_static_energy(double T, double z)
{
    /* DSE = cp*T + g*z  [J/kg]
     * Conserved in dry adiabatic processes.
     * Complexity: O(1). */
    return CP_DRY_AIR * T + GRAVITY_ACCEL * z;
}


/* ========================================================================
 * L4: Clausius-Clapeyron and Humidity Variables
 *
 * The Clausius-Clapeyron equation governs the saturation vapor
 * pressure of water as function of temperature:
 *   d(e_s)/dT = L_v * e_s / (R_v * T^2)
 *
 * Integrated (assuming constant L_v):
 *   e_s(T) = e_0 * exp[(L_v/R_v)*(1/T0 - 1/T)]
 *
 * This exponential dependence means a ~7% increase in saturation
 * vapor pressure per K of warming near Earth''s surface temperature
 * (Clausius-Clapeyron scaling). This is the thermodynamic basis
 * for the "water vapor feedback" and for the expectation that
 * extreme precipitation intensifies with warming.
 * ======================================================================== */

double saturation_vapor_pressure(double T)
{
    /* e_s(T) = e_0 * exp[(L_v/R_v)*(1/T0 - 1/T)]
     *
     * Integrated Clausius-Clapeyron equation with constant L_v.
     * e_0 = 611.2 Pa at T0 = 273.16 K (water triple point).
     * L_v/R_v = 2.501e6/461.5 ~ 5420 K.
     *
     * T=288 K (15C): e_s ~ 1705 Pa
     * T=300 K (27C): e_s ~ 3560 Pa
     * T=273 K (0C):  e_s ~ 611 Pa
     *
     * Reference: Clausius (1850), Clapeyron (1834)
     * Complexity: O(1). */
    const double T0 = 273.16;
    const double e0 = 611.2;
    if (T <= 0.0) return 0.0;
    return e0 * exp(LATENT_HEAT_VAP / R_WATER_VAPOR * (1.0 / T0 - 1.0 / T));
}

double saturation_vapor_pressure_tetens(double T)
{
    /* Tetens formula (1930):
     * e_s(T) = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65))
     *
     * Empirical fit widely used in meteorology. More accurate than
     * the simple Clausius-Clapeyron integration near 0-30 C.
     * Valid range: ~ -40 C to +40 C.
     *
     * Complexity: O(1). */
    if (T <= 0.0) return 0.0;
    double Tc = T - 273.15;
    return 611.2 * exp(17.67 * Tc / (T - 29.65));
}

double relative_humidity(double e, double e_sat)
{
    /* RH = e / e_sat * 100 [%]
     * e: actual vapor pressure; e_sat: saturation vapor pressure.
     * Complexity: O(1). */
    if (e_sat <= 0.0) return 0.0;
    double rh = 100.0 * e / e_sat;
    if (rh > 100.0) rh = 100.0;
    if (rh < 0.0) rh = 0.0;
    return rh;
}

double specific_humidity(double e, double p)
{
    /* q = epsilon * e / (p - (1-epsilon)*e)
     * where epsilon = R_d/R_v = 0.622.
     * q is mass of water vapor per mass of moist air [kg/kg].
     * Complexity: O(1). */
    if (p <= e) return EPSILON_MW;
    return EPSILON_MW * e / (p - (1.0 - EPSILON_MW) * e);
}

double mixing_ratio(double e, double p)
{
    /* r = epsilon * e / (p - e)
     * Mass of water vapor per mass of DRY air [kg/kg].
     * r ~ q for typical atmospheric values (q < 0.04).
     * Complexity: O(1). */
    if (p <= e) return 1.0;
    return EPSILON_MW * e / (p - e);
}

double dew_point_temperature(double T, double RH)
{
    /* Magnus formula inverse for dew point.
     *
     * T_dew = b * gamma / (a - gamma)
     * where gamma = ln(RH/100) + a*T/(b+T)
     * a = 17.67, b = 243.5 C
     *
     * Dew point is the temperature at which air becomes saturated
     * when cooled at constant pressure. It''s a better measure of
     * atmospheric moisture content than relative humidity because
     * it''s independent of temperature.
     *
     * Complexity: O(1). */
    const double a = 17.67;
    const double b = 243.5;

    if (RH <= 0.0) return 0.0;
    if (RH >= 100.0) return T;

    double Tc = T - T0_CELSIUS;
    double gamma = log(RH / 100.0) + a * Tc / (b + Tc);
    double Td_C = b * gamma / (a - gamma);
    return Td_C + T0_CELSIUS;
}

double wet_bulb_temperature(double T, double RH, double p)
{
    /* Wet-bulb temperature approximation.
     *
     * The wet-bulb temperature is the temperature air would have
     * if cooled by evaporation to saturation. It''s measured by
     * a thermometer with a wet wick.
     *
     * T_w ~ T - (e_sat(T_w) - e) / (gamma * p)
     * where gamma = cp / (epsilon * L_v) is the psychrometric constant.
     *
     * Solved iteratively (Newton-Raphson, 3 iterations sufficient).
     * Complexity: O(1) with bounded iterations. */

    const double gamma_psy = CP_DRY_AIR / (EPSILON_MW * LATENT_HEAT_VAP);
    double e = saturation_vapor_pressure(T) * RH / 100.0;
    double Tw = T;

    for (int iter = 0; iter < 10; iter++) {
        double e_s_w = saturation_vapor_pressure(Tw);
        double f = Tw - T + (e_s_w - e) / (gamma_psy * p);
        /* derivative df/dTw = 1 + de_s/dTw / (gamma_psy * p) */
        double de_s_dT = LATENT_HEAT_VAP * e_s_w / (R_WATER_VAPOR * Tw * Tw);
        double df_dTw = 1.0 + de_s_dT / (gamma_psy * p);
        double dTw = -f / df_dTw;
        Tw += dTw;
        if (fabs(dTw) < 0.001) break;
    }

    if (Tw > T) Tw = T;
    return Tw;
}

double lifted_condensation_level(double T, double RH, double p)
{
    /* LCL temperature approximation.
     *
     * T_LCL = T * (1/(1 + (T*log(RH/100))/(a - log(RH/100))))
     * where a = L_v / (cp * T).
     *
     * The LCL is the height (or temperature) at which a rising
     * parcel becomes saturated. It marks the base of cumulus clouds.
     *
     * More precisely, it''s where the dry adiabat through (T,p)
     * intersects the saturation mixing ratio line through the
     * dew point.
     *
     * Complexity: O(1). */
    if (RH <= 0.0) return 0.0;
    if (RH >= 100.0) return T;

    double a = LATENT_HEAT_VAP / (CP_DRY_AIR * T);
    double term = log(RH / 100.0) / (a - log(RH / 100.0));
    return T / (1.0 + term);
}

double precipitable_water(const VerticalProfile *profile)
{
    /* Total column precipitable water [m].
     * PW = integral(rho_v * dz) from surface to TOA.
     * Using hydrostatic approximation: PW = integral(q * dp/g).
     * Multiply by 1000 for mm.
     * Global mean PW ~ 25 mm; tropical PW ~ 50 mm.
     * Complexity: O(nlev). */
    return column_water_vapor(profile);
}

/* ========================================================================
 * L5/L6: Convective Stability, CAPE, CIN
 * ======================================================================== */

double cape(const VerticalProfile *profile, const double *parcel_T,
            const double *parcel_q, int lfc_idx, int el_idx)
{
    if (lfc_idx >= el_idx || el_idx >= profile->nlev) return 0.0;
    if (lfc_idx < 0) lfc_idx = 0;
    double cape_val = 0.0;
    for (int k = lfc_idx; k < el_idx; k++) {
        double T_ve = virtual_temperature(profile->T[k], profile->q[k]);
        double T_vp = virtual_temperature(parcel_T[k], parcel_q[k]);
        double buoyancy = T_vp - T_ve;
        if (buoyancy > 0.0) {
            double dlnp = log(profile->p[k] / profile->p[k+1]);
            cape_val += R_DRY_AIR * buoyancy * dlnp;
        }
    }
    return cape_val;
}

double cin(const VerticalProfile *profile, const double *parcel_T,
           const double *parcel_q, int lfc_idx)
{
    if (lfc_idx <= 0 || lfc_idx >= profile->nlev) return 0.0;
    double cin_val = 0.0;
    for (int k = 0; k < lfc_idx; k++) {
        double T_ve = virtual_temperature(profile->T[k], profile->q[k]);
        double T_vp = virtual_temperature(parcel_T[k], parcel_q[k]);
        double neg_buoyancy = T_ve - T_vp;
        if (neg_buoyancy > 0.0) {
            double dlnp = log(profile->p[k] / profile->p[k+1]);
            cin_val += R_DRY_AIR * neg_buoyancy * dlnp;
        }
    }
    return cin_val;
}


double brunt_vaisala_frequency_sq(double T_below, double T_above,
                                   double theta_below, double theta_above,
                                   double dz)
{
    /* N^2 = g/theta_avg * dtheta/dz
     * N^2 > 0: stable (gravity waves); N^2 < 0: unstable (convection).
     * Typical troposphere: N ~ 0.01 s^{-1}, N^2 ~ 1e-4 s^{-2}.
     * Complexity: O(1). */
    if (dz <= 0.0) return 0.0;
    double theta_avg = 0.5 * (theta_below + theta_above);
    if (theta_avg <= 0.0) return 0.0;
    return GRAVITY_ACCEL / theta_avg * (theta_above - theta_below) / dz;
}

double lapse_rate_environmental(double T_lower, double T_upper, double dz)
{
    /* Gamma = -(T_upper - T_lower)/dz  (positive = cooling with height).
     * Complexity: O(1). */
    if (dz <= 0.0) return 0.0;
    return (T_lower - T_upper) / dz;
}

int stability_classification(double Gamma, double Gamma_d, double Gamma_m)
{
    /* Returns: -1=absolutely unstable, 0=conditional, +1=absolutely stable.
     * Gamma > Gamma_d: absolutely unstable (superadiabatic)
     * Gamma_m < Gamma < Gamma_d: conditionally unstable
     * Gamma < Gamma_m: absolutely stable
     * Complexity: O(1). */
    if (Gamma > Gamma_d) return -1;
    if (Gamma < Gamma_m) return 1;
    return 0;
}

double lifted_index(double T_env_500, double T_parcel_500)
{
    /* LI = T_env_500 - T_parcel_500. Negative LI favors convection.
     * LI < -6: severe; LI < 0: possible; LI > 0: stable.
     * Complexity: O(1). */
    return T_env_500 - T_parcel_500;
}

double k_index(double T_850, double T_700, double T_500,
               double Td_850, double Td_700)
{
    /* K = (T_850 - T_500) + Td_850 - (T_700 - Td_700)
     * K < 20: no TS; >35: numerous TS. Complexity: O(1). */
    return (T_850 - T_500) + Td_850 - (T_700 - Td_700);
}

double total_totals_index(double T_850, double Td_850, double T_500)
{
    /* TT = T_850 + Td_850 - 2*T_500.
     * TT < 44: unlikely; >55: tornadoes possible. Complexity: O(1). */
    return T_850 + Td_850 - 2.0 * T_500;
}

double showalter_index(double T_850, double Td_850, double T_500)
{
    /* SSI: lift parcel from 850 hPa to 500 hPa.
     * Simplified: use theta conservation (dry adiabatic) as approximation.
     * Complexity: O(1). */
    double p_850 = 85000.0;
    double p_500 = 50000.0;
    double theta_850 = potential_temperature(T_850, p_850, P0_STANDARD);
    double T_parcel_500 = theta_850 * pow(p_500 / P0_STANDARD, KAPPA_DRY);
    return T_500 - T_parcel_500;
}


/**
 * @brief Saturated mixing ratio at given temperature and pressure.
 *
 * r_s = epsilon * e_s(T) / (p - e_s(T))
 *
 * This is the maximum water vapor mass per unit mass of dry air
 * before condensation occurs.
 *
 * @param T Temperature [K]
 * @param p Pressure [Pa]
 * @return Saturation mixing ratio [kg/kg]
 */
double saturation_mixing_ratio(double T, double p)
{
    double e_s = saturation_vapor_pressure(T);
    if (e_s >= p) return 1.0;
    return EPSILON_MW * e_s / (p - e_s);
}

/**
 * @brief Vapor pressure from dew point temperature.
 *
 * e = e_s(T_dew), using Clausius-Clapeyron.
 *
 * @param T_dew Dew point temperature [K]
 * @return Vapor pressure [Pa]
 */
double vapor_pressure_from_dewpoint(double T_dew)
{
    return saturation_vapor_pressure(T_dew);
}

/**
 * @brief Wet-bulb potential temperature.
 *
 * theta_w = T_w * (p0/p)^(R/cp)
 *
 * Conserved under moist adiabatic processes.
 *
 * @param T_w Wet-bulb temperature [K]
 * @param p   Pressure [Pa]
 * @param p0  Reference pressure [Pa]
 * @return Wet-bulb potential temperature [K]
 */
double wet_bulb_potential_temperature(double T_w, double p, double p0)
{
    return potential_temperature(T_w, p, p0);
}

/**
 * @brief Pressure at a given height using the barometric formula.
 *
 * p(z) = p0 * exp(-z / H)
 * where H = R_d * T / g is the scale height.
 *
 * For T=288K: H ~ 8.4 km.
 * At z=5.5 km: p ~ p0 * exp(-5.5/8.4) ~ 0.52 p0 ~ 527 hPa.
 *
 * @param z   Height [m]
 * @param p0  Surface pressure [Pa]
 * @param T   Mean layer temperature [K]
 * @return Pressure at height z [Pa]
 */
double barometric_pressure(double z, double p0, double T)
{
    double H = R_DRY_AIR * T / GRAVITY_ACCEL;
    return p0 * exp(-z / H);
}

/**
 * @brief Height from pressure using the hypsometric equation.
 *
 * z = (R_d * T_v_avg / g) * ln(p0 / p)
 *
 * Uses virtual temperature for accuracy with moist air.
 *
 * @param p     Pressure [Pa]
 * @param p0    Reference pressure [Pa]
 * @param T_v   Mean virtual temperature [K]
 * @return Height above reference level [m]
 */
double height_from_pressure(double p, double p0, double T_v)
{
    if (p <= 0.0 || p0 <= 0.0) return 0.0;
    return R_DRY_AIR * T_v / GRAVITY_ACCEL * log(p0 / p);
}

/**
 * @brief Thickness of atmospheric layer between two pressure levels.
 *
 * Delta_z = (R_d * T_v_avg / g) * ln(p_lower / p_upper)
 *
 * The 1000-500 hPa thickness is a standard measure of layer-
 * mean temperature: thicker = warmer layer.
 * Typical values: 5400 m (polar), 5800 m (tropical).
 *
 * @param p_lower  Lower pressure [Pa]
 * @param p_upper  Upper pressure [Pa]
 * @param T_v_lower Virtual temperature at lower level [K]
 * @param T_v_upper Virtual temperature at upper level [K]
 * @return Layer thickness [m]
 */
double layer_thickness(double p_lower, double p_upper,
                       double T_v_lower, double T_v_upper)
{
    double T_v_avg = 0.5 * (T_v_lower + T_v_upper);
    if (p_lower <= p_upper || p_upper <= 0.0) return 0.0;
    return R_DRY_AIR * T_v_avg / GRAVITY_ACCEL * log(p_lower / p_upper);
}

/**
 * @brief Equivalent temperature.
 *
 * T_eq = T + (L_v / cp) * r
 *
 * The temperature an air parcel would have if all its water vapor
 * were condensed and the latent heat used to warm the air.
 *
 * @param T Temperature [K]
 * @param r Mixing ratio [kg/kg]
 * @return Equivalent temperature [K]
 */
double equivalent_temperature(double T, double r)
{
    return T + LATENT_HEAT_VAP / CP_DRY_AIR * r;
}

/**
 * @brief Density of moist air from ideal gas law.
 *
 * rho = p / (R_d * T_v)
 *
 * @param p  Pressure [Pa]
 * @param T  Temperature [K]
 * @param q  Specific humidity [kg/kg]
 * @return Density [kg/m^3]
 */
double moist_air_density(double p, double T, double q)
{
    double T_v = virtual_temperature(T, q);
    return p / (R_DRY_AIR * T_v);
}

/**
 * @brief Adiabatic compression warming.
 *
 * When air descends and is compressed, it warms at the
 * dry adiabatic lapse rate:
 *   T_new = T_old + Gamma_d * delta_z
 *
 * This creates rain shadows on the lee side of mountains
 * (Chinook/Foehn winds).
 *
 * @param T_init  Initial temperature [K]
 * @param dz      Descent distance [m] (positive = downward)
 * @return Warmed temperature [K]
 */
double adiabatic_compression_warming(double T_init, double dz)
{
    return T_init + GRAVITY_ACCEL / CP_DRY_AIR * dz;
}
