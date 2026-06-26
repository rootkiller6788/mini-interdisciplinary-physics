/**
 * carbon_cycle.c - Carbon Cycle and Biogeochemistry
 *
 * Implements carbon cycle models: atmospheric CO2 mass,
 * airborne fraction, Bern impulse response, ocean carbonate
 * chemistry, terrestrial NPP, and CH4 lifetime.
 *
 * Knowledge: L2 carbon cycle concept, L3 box models/chemical equilibria,
 * L4 Henry''s Law/mass balance, L5 Bern model, L6 ocean carbonate system
 *
 * References: IPCC AR6 WG1 Ch.5, Sarmiento & Gruber (2006)
 *             "Ocean Biogeochemical Dynamics",
 *             Archer (2010) "The Global Carbon Cycle"
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* ========================================================================
 * L2/L4: Atmospheric Carbon Mass and Airborne Fraction
 *
 * The atmospheric CO2 concentration [ppm] can be converted to
 * carbon mass [PgC] using: 1 ppm = 2.12 GtC = 2.12 PgC.
 *
 * This comes from:
 *   Total atmospheric mass = 5.15e18 kg
 *   Molar mass ratio: M_CO2/M_air = 44.01/28.97 = 1.519
 *   1 ppm CO2 = 5.15e18 * 1.519e-6 * 44.01/28.97 = 2.12e12 kg C = 2.12 PgC
 *
 * Airborne fraction AF = Delta_C_atm / total_emissions
 * Historically ~0.44: 44% of CO2 emissions remain airborne.
 * The rest is taken up by ocean (~26%) and land (~30%).
 * ======================================================================== */

double co2_mass_atmosphere(double C)
{
    /* Mass of atmospheric CO2 carbon [PgC].
     * Conversion: 1 ppm CO2 = 2.12 PgC.
     * Current (2025): C=420 ppm -> mass = 890 PgC.
     * Pre-industrial: C=277 ppm -> mass = 587 PgC.
     * Increase: 420-277=143 ppm = 303 PgC (matches anthropogenic emissions). */
    return C * 2.12;
}

double airborne_fraction(double delta_C_atm, double cumulative_emissions,
                         double land_use_emissions)
{
    /* AF = Delta_C_atm / (cumulative_fossil + land_use)
     *
     * The airborne fraction has remained remarkably constant
     * at ~0.44 since 1960 despite increasing emissions,
     * indicating that ocean and land sinks have grown
     * proportionally with emissions.
     *
     * However, models suggest AF may increase in the future
     * if sinks saturate (e.g., ocean CO2 uptake slows as
     * buffer capacity decreases with higher pCO2). */
    double total_emissions = cumulative_emissions + land_use_emissions;
    if (total_emissions <= 0.0) return 0.0;
    return delta_C_atm / total_emissions;
}

/* ========================================================================
 * L5: Bern Carbon Cycle Impulse Response
 *
 * The Bern model represents the atmospheric CO2 response to
 * a pulse emission as the sum of exponentials:
 *   R(t) = a_0 + sum_i a_i * exp(-t/tau_i)
 *
 * IPCC AR6 (Table 5.SM.5):
 *   a_0=0.2173  (permanent airborne fraction)
 *   a_1=0.2240, tau_1=394.4 yr
 *   a_2=0.2824, tau_2=36.54 yr
 *   a_3=0.2763, tau_3=4.304 yr
 *
 * The permanent fraction a_0 represents CO2 that remains for
 * millennia (>100,000 years!) because it takes that long for
 * silicate weathering to remove CO2.
 * ======================================================================== */

double bern_carbon_impulse_response(double t)
{
    /* Fraction of emitted CO2 remaining after t years.
     *
     * R(t) = a0 + a1*exp(-t/tau1) + a2*exp(-t/tau2) + a3*exp(-t/tau3)
     *
     * R(0)    = 1.0     (100% initially airborne)
     * R(100)  ~ 0.33    (33% after a century)
     * R(1000) ~ 0.22    (22% after a millennium)
     * R(inf)  = 0.2173  (permanent fraction)
     *
     * The different timescales correspond to:
     *   tau3 ~ 4 yr: mixed layer equilibration
     *   tau2 ~ 36 yr: thermocline invasion
     *   tau1 ~ 394 yr: deep ocean equilibration
     *   a0: carbonate-silicate weathering (millennial+)
     *
     * Reference: Joos et al. (2013); IPCC AR6 */
    if (t < 0.0) return 1.0;

    const double a[4] = {0.2173, 0.2240, 0.2824, 0.2763};
    const double tau[3] = {394.4, 36.54, 4.304};

    double R = a[0];
    for (int i = 0; i < 3; i++) {
        R += a[i + 1] * exp(-t / tau[i]);
    }
    return R;
}

/**
 * @brief Cumulative CO2 concentration from emission scenario.
 *
 * Uses the Bern impulse response to convolve emissions with
 * the atmospheric response function.
 *
 * C(t) = C0 + integral_0^t E(s) * R(t-s) * ds
 *
 * Simplified using yearly time steps.
 *
 * @param emissions  Annual emissions [PgC/yr], size nyears
 * @param nyears     Number of years
 * @param C0         Initial CO2 concentration [ppm]
 * @return Final CO2 concentration [ppm]
 */
double bern_co2_from_emissions(const double *emissions, int nyears, double C0)
{
    double C = C0;
    /* Pre-compute impulse response for efficient convolution */
    for (int i = 0; i < nyears; i++) {
        double delta_C = 0.0;
        for (int j = 0; j <= i; j++) {
            double dt = (double)(i - j);
            delta_C += emissions[j] * bern_carbon_impulse_response(dt);
        }
        C += delta_C / 2.12; /* Convert PgC to ppm */
    }
    return C;
}


/* ========================================================================
 * L6: Ocean Carbonate Chemistry
 * CO2 + H2O <-> H2CO3 <-> H+ + HCO3- <-> 2H+ + CO3^2-
 * Revelle factor: R = (dpCO2/pCO2) / (dDIC/DIC), typical R~10.
 * ======================================================================== */

double henry_co2_solubility(double pCO2, double T, double S)
{
    /* Henry''s Law: CO2 solubility in seawater (Weiss 1974).
     * ln(K0) = A1 + A2*(100/T) + A3*ln(T/100) + S*(B1 + B2*(T/100) + B3*(T/100)^2)
     * For T=298K, S=35: K0 ~ 0.028 mol/kg/atm.
     * Reference: Weiss (1974) Marine Chemistry */
    const double A1 = -58.0931, A2 = 90.5069, A3 = 22.2940;
    const double B1 = 0.027766, B2 = -0.025888, B3 = 0.0050578;
    double T100 = T / 100.0;
    double lnK0 = A1 + A2/T100 + A3*log(T100)
                + S * (B1 + B2*T100 + B3*T100*T100);
    return exp(lnK0);
}

double revelle_factor(double DIC, double Alk, double T, double S)
{
    /* Revelle factor approximation. R ~ 3*Alk/DIC.
     * Tropical: 8-10; High latitude: 12-14.
     * Higher R means weaker buffering. As CO2 rises, ocean sink efficiency drops.
     * Reference: Revelle & Suess (1957) */
    if (DIC <= 0.0) return 1.0;
    double R = 3.0 * Alk / DIC;
    if (R < 8.0) R = 8.0; if (R > 16.0) R = 16.0;
    return R;
}

double ocean_ph_from_carbonate(double DIC, double Alk, double T, double S)
{
    /* Simplified seawater pH via carbonate system equilibrium.
     * Current surface pH ~ 8.1 (PI ~8.17). 2100: pH ~7.7-7.9 (RCP8.5).
     * Ocean acidification threatens calcifying organisms. */
    double pK1 = 6.35 - 0.0013*(T-298.15);
    double pK2 = 10.33 - 0.0045*(T-298.15);
    double K1 = pow(10.0, -pK1), K2 = pow(10.0, -pK2);
    double b = Alk, c = -K1*K2*DIC;
    double disc = b*b - 4.0*c;
    if (disc < 0.0) return 8.1;
    double H_plus = (-b + sqrt(disc))/2.0;
    if (H_plus <= 0.0) return 8.1;
    return -log10(H_plus);
}

double net_primary_production(double T_annual, double P_annual)
{
    /* Miami model (Lieth 1975). NPP_T=3000/(1+exp(1.315-0.119*T)) [gC/m^2/yr]
     * NPP_P=3000*(1-exp(-0.000664*P)). Global mean ~500 gC/m^2/yr. */
    double NPP_T = 3000.0/(1.0 + exp(1.315 - 0.119*T_annual));
    double NPP_P = 3000.0*(1.0 - exp(-0.000664*P_annual));
    return (NPP_T < NPP_P) ? NPP_T : NPP_P;
}

double soil_carbon_turnover_rate(double C_soil, double T, double moisture)
{
    /* Soil respiration: dC/dt = -k(T,moisture)*C_soil.
     * k(T) = k_ref*Q10^((T-T_ref)/10), Q10~2. Moisture factor: 4*m*(1-m).
     * Permafrost carbon (~1700 PgC) vulnerable to thaw. */
    const double k_ref = 0.02, T_ref = 15.0, Q10 = 2.0;
    double k_T = k_ref * pow(Q10, (T - T_ref)/10.0);
    double m_factor = 4.0*moisture*(1.0 - moisture);
    if (m_factor < 0.0) m_factor = 0.0; if (m_factor > 1.0) m_factor = 1.0;
    return k_T * m_factor * C_soil;
}

double methane_lifetime(double CH4, double CH4_ref, double tau_ref)
{
    /* tau_CH4 = tau_ref*(CH4/CH4_ref)^s, s=-0.32 (OH feedback).
     * Higher CH4 reduces OH, lengthening its own lifetime.
     * tau_ref ~ 9.1 yr. Reference: Prather et al. (2012) */
    if (CH4_ref <= 0.0) return tau_ref;
    return tau_ref * pow(CH4/CH4_ref, -0.32);
}

double carbon_climate_feedback_gamma(double dC_dT)
{
    /* gamma = (5.35/C)*dC_dT [W/m^2/K]. dC/dT ~ 7-25 ppm/K.
     * C=420 ppm: gamma ~ 0.01-0.03 W/m^2/K. */
    return 5.35/420.0 * dC_dT;
}
