/**
 * ebm_demo.c - Zero-Dimensional Energy Balance Model Demo
 *
 * Demonstrates the simplest climate model and explores
 * climate sensitivity, greenhouse effect, and radiative forcing.
 */
#include "climate_physics.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Zero-Dimensional Energy Balance Model ===\n\n");

    /* Earth baseline */
    double S0 = SOLAR_CONSTANT;
    double albedo = 0.30;
    double emiss = 0.62;
    double forcing = 0.0;

    double Teff = effective_temperature(S0, albedo, 1.0, 0.0);
    double Ts = effective_temperature(S0, albedo, emiss, forcing);

    printf("Earth climate parameters:\n");
    printf("  Solar constant:       %.1f W/m^2\n", S0);
    printf("  Planetary albedo:     %.2f\n", albedo);
    printf("  LW emissivity:        %.2f\n", emiss);
    printf("  Effective temperature: %.1f K (%.1f C)\n", Teff, Teff - 273.15);
    printf("  Surface temperature:   %.1f K (%.1f C)\n", Ts, Ts - 273.15);
    printf("  Greenhouse effect:    %.1f K\n", greenhouse_effect(Ts, Teff));
    printf("\n");

    /* CO2 sensitivity */
    printf("CO2 Radiative Forcing:\n");
    double C0 = 277.0;
    double C_vals[] = {277, 350, 420, 560, 840, 1120};
    int nC = sizeof(C_vals)/sizeof(C_vals[0]);
    for (int i = 0; i < nC; i++) {
        double rf = radiative_forcing_co2(C_vals[i], C0);
        double dT = climate_sensitivity_equilibrium(rf, 1.2);
        printf("  CO2=%4.0f ppm: forcing=%+.2f W/m^2, dT=%+.2f K\n",
               C_vals[i], rf, dT);
    }
    printf("\n");

    /* Climate sensitivity exploration */
    printf("Climate Sensitivity (ECS) for 2xCO2 (RF=3.7 W/m^2):\n");
    double lambda_vals[] = {3.2, 2.0, 1.5, 1.2, 0.8, 0.5};
    int nlam = sizeof(lambda_vals)/sizeof(lambda_vals[0]);
    const char *labels[] = {"Planck only","Planck+WV","+Albedo","IPCC best","+Cloud+","High sens"};
    for (int i = 0; i < nlam; i++) {
        double ecs = climate_sensitivity_equilibrium(3.7, lambda_vals[i]);
        printf("  lambda=%.1f (%-15s): ECS=%.1f K\n",
               lambda_vals[i], labels[i], ecs);
    }
    printf("\n");

    /* TOA energy imbalance and committed warming */
    printf("Committed warming (current imbalance ~0.7 W/m^2):\n");
    for (int i = 0; i <= 5; i++) {
        double imbalance = 0.7 - 0.2 * i;
        double committed = climate_sensitivity_equilibrium(imbalance, 1.2);
        printf("  Imbalance=%.1f W/m^2: committed warming=%.2f K\n",
               imbalance, committed);
    }
    printf("\n");

    /* Ice-albedo feedback */
    printf("Ice-albedo feedback hysteresis:\n");
    printf("  T(K)   Albedo\n");
    for (int T = 250; T <= 310; T += 10) {
        double alb = planetary_albedo_parameterization((double)T, 263.0);
        printf("  %3d    %.3f\n", T, alb);
    }

    printf("\n=== Demo Complete ===\n");
    return 0;
}
