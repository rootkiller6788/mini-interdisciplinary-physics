/**
 * carbon_budget_demo.c - Carbon Cycle and Budget Demo
 *
 * Demonstrates CO2 forcing, carbon budget estimation,
 * Bern impulse response, and basic carbon cycle calculations.
 */
#include "climate_physics.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Carbon Budget and Climate Demo ===\n\n");

    /* CO2 mass */
    printf("Atmospheric CO2 inventory:\n");
    double C_vals[] = {277, 350, 420, 560};
    for (int i = 0; i < 4; i++) {
        double mass = co2_mass_atmosphere(C_vals[i]);
        printf("  CO2=%.0f ppm -> %.0f PgC\n", C_vals[i], mass);
    }
    printf("\n");

    /* Bern impulse response */
    printf("Bern carbon cycle impulse response:\n");
    printf("  Years   Fraction remaining\n");
    double times[] = {0, 20, 50, 100, 200, 500, 1000};
    for (int i = 0; i < 7; i++) {
        double R = bern_carbon_impulse_response(times[i]);
        printf("  %.0f      %.4f\n", times[i], R);
    }
    printf("  (Permanent airborne fraction: ~21.7%% after millennia)\n\n");

    /* Carbon budgets */
    printf("Remaining carbon budgets (IPCC AR6 framework):\n");
    double TCR_val = 1.8;
    double cum_emiss_2x = 4400.0;
    double TCRE_val = tcre(TCR_val, cum_emiss_2x);
    printf("  TCRE = %.4f K/PgC = %.2f K/1000PgC\n", TCRE_val, TCRE_val*1000);

    double T_hist = 1.15;
    double committed = 0.10;
    double targets[] = {1.5, 2.0, 2.5, 3.0};
    for (int i = 0; i < 4; i++) {
        double budget = remaining_carbon_budget(targets[i], T_hist, TCRE_val, committed);
        printf("  %.1f C target: %.0f PgC remaining\n", targets[i], budget);
    }
    printf("\n");

    /* Methane lifetime */
    printf("Methane atmospheric lifetime (OH feedback):\n");
    double CH4_vals[] = {730, 1200, 1900, 3000};
    for (int i = 0; i < 4; i++) {
        double tau = methane_lifetime(CH4_vals[i], 730, 9.1);
        printf("  CH4=%4.0f ppb: tau=%.1f yr\n", CH4_vals[i], tau);
    }
    printf("\n");

    /* Climate-carbon feedback */
    printf("Carbon-climate feedback (dC/dT sensitivity):\n");
    double dC_dT_vals[] = {5, 10, 15, 25};
    for (int i = 0; i < 4; i++) {
        double gamma = carbon_climate_feedback_gamma(dC_dT_vals[i]);
        printf("  dC/dT=%.0f ppm/K -> gamma=%.4f W/m^2/K\n", dC_dT_vals[i], gamma);
    }
    printf("\n");

    /* Ocean chemistry */
    printf("Ocean carbonate chemistry (T=298K, S=35):\n");
    printf("  Henry solubility K0 = %.4f mol/kg/atm\n",
           henry_co2_solubility(400, 298, 35));
    printf("  Revelle factor (DIC=2000, Alk=2300) = %.1f\n",
           revelle_factor(2000, 2300, 298, 35));
    printf("  Surface pH (DIC=2000, Alk=2300) = %.2f\n",
           ocean_ph_from_carbonate(2000, 2300, 298, 35));
    printf("  Future pH (DIC=2100, Alk=2300) = %.2f (ocean acidification)\n",
           ocean_ph_from_carbonate(2100, 2300, 298, 35));
    printf("\n");

    /* Sea level rise */
    printf("Sea level rise components:\n");
    printf("  Thermosteric (1e24 J uptake): %.2f m\n",
           sea_level_rise_thermal(1e24, 3.618e14));
    printf("  Ice loss (500 Gt/yr for 50yr = 2.5e16 kg): %.2f m\n",
           sea_level_from_ice_volume_approx(-2.5e16));
    printf("\n");

    /* Extreme precipitation */
    printf("Extreme precipitation scaling (CC rate ~7%%/K):\n");
    double base_P = 50.0;
    for (int dT_int = 0; dT_int <= 4; dT_int++) {
        double dT = (double)dT_int;
        double P = extreme_precipitation_scaling(dT, base_P);
        printf("  +%.0f K warming: %.1f -> %.1f mm/day (+%.0f%%)\n",
               dT, base_P, P, (P/base_P-1)*100);
    }

    printf("\n=== Demo Complete ===\n");
    return 0;
}
