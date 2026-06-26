/**
 * Example 3: Geothermal Energy Resource Assessment
 *
 * Demonstrates the geophysical workflow for assessing a
 * geothermal prospect:
 *   1. Surface heat flow mapping
 *   2. Geotherm calculation (1D steady-state)
 *   3. Reservoir temperature estimation (silica geothermometer)
 *   4. Thermal power potential
 *
 * This is L7 (Application): geothermal exploration and
 * development, as done at sites like The Geysers (CA),
 * Larderello (Italy), and Wairakei (NZ).
 *
 * Run: make && build/example_geothermal_energy
 */

#include <stdio.h>
#include <math.h>
#include "geophysics_core.h"
#include "geothermal.h"

int main(void)
{
    printf("=== Geothermal Resource Assessment ===\n");
    printf("Prospect: Basin and Range, Western US\n\n");

    /* --- Site Characterization --- */
    printf("--- Site Parameters ---\n");
    double surface_temp = 288.0;     /* 15 C, mean annual */
    double heat_flow_surface = 0.120; /* 120 mW/m^2 (elevated) */
    double k_crust_upper = 3.0;      /* W/(m*K) ? granitic */
    double k_crust_lower = 2.5;      /* W/(m*K) ? more mafic */
    double rho_crust = 2700.0;       /* kg/m^3 */
    double Cp = 1000.0;              /* J/(kg*K) */
    double A_upper = 2.5e-6;         /* W/m^3 radiogenic */
    double A_lower = 0.5e-6;         /* W/m^3 radiogenic */

    printf("  Surface temperature:  %.0f K (%.0f C)\n",
           surface_temp, surface_temp - 273.15);
    printf("  Surface heat flow:    %.0f mW/m^2\n",
           heat_flow_surface * 1000.0);
    printf("  Thermal conductivity: %.1f W/(m*K)\n", k_crust_upper);

    /* Thermal diffusivity */
    double kappa = thermal_diffusivity(k_crust_upper, rho_crust, Cp);
    printf("  Thermal diffusivity:  %.2e m^2/s\n", kappa);

    /* Geothermal gradient */
    double grad = geothermal_gradient(heat_flow_surface, k_crust_upper);
    printf("  Geothermal gradient:  %.1f K/km\n\n", grad * 1000.0);

    /* --- 1D Geotherm --- */
    printf("--- 1D Crustal Geotherm ---\n");
    printf("Depth (km) | Temperature (C)\n");
    printf("-----------|----------------\n");

    for (int z_km = 0; z_km <= 30; z_km += 5) {
        double z = z_km * 1000.0;
        /* Two-layer: upper 15km granite, lower 15km diorite */
        double T;
        if (z <= 15000.0) {
            T = steady_state_geotherm(z, surface_temp, heat_flow_surface,
                                       k_crust_upper, A_upper);
        } else {
            /* Compute T at layer boundary first */
            double T_boundary = steady_state_geotherm(15000.0, surface_temp,
                               heat_flow_surface, k_crust_upper, A_upper);
            double q_boundary = heat_flow_surface - A_upper * 15000.0;
            T = steady_state_geotherm(z - 15000.0, T_boundary, q_boundary,
                                       k_crust_lower, A_lower);
        }
        printf("   %3d       |   %6.0f\n", z_km, T - 273.15);
    }

    /* --- Reservoir Temperature --- */
    printf("\n--- Geothermometry ---\n");
    printf("Hot spring chemistry:\n");

    double SiO2_samples[] = {80.0, 150.0, 250.0, 400.0, 600.0};
    const char *descriptions[] = {
        "Warm spring (low-T)",
        "Hot spring (moderate)",
        "Boiling spring (high-T)",
        "Superheated reservoir",
        "Magmatic brine (very high-T)"
    };

    printf("SiO2 (mg/L) | Reservoir T (C) | Classification\n");
    printf("------------|-----------------|----------------\n");
    for (int i = 0; i < 5; i++) {
        double T_res = silica_geothermometer_quartz(SiO2_samples[i]);
        printf("   %6.1f   |     %6.0f      | %s\n",
               SiO2_samples[i], T_res, descriptions[i]);
    }

    /* --- Power Potential --- */
    printf("\n--- Power Potential Estimate ---\n");
    double T_reservoir = silica_geothermometer_quartz(250.0);
    printf("Estimated reservoir temperature: %.0f C\n", T_reservoir);

    /* Simple power estimate: P ? ?*Cp*Q*(T_res - T_rej) * ?
     * With typical flow rate Q=100 kg/s, rejection T=50 C, efficiency ?=0.12 */
    double Q_flow = 100.0;        /* kg/s production */
    double T_reject = 50.0;       /* C, rejection temperature */
    double efficiency = 0.12;     /* typical binary cycle */

    double thermal_power = rho_crust * Cp * Q_flow * (T_reservoir - T_reject);
    double electric_power = thermal_power * efficiency;

    printf("Flow rate:          %.0f kg/s (single well)\n", Q_flow);
    printf("Thermal power:      %.1f MW_th\n", thermal_power / 1e6);
    printf("Electric power:     %.1f MW_e (at %.0f%% efficiency)\n",
           electric_power / 1e6, efficiency * 100);
    printf("\nTypical commercial geothermal plant:\n");
    printf("  20-50 MW_e from 3-5 production wells\n");

    /* --- Oceanic Lithosphere Analogy --- */
    printf("\n--- Oceanic Lithosphere Cooling ---\n");
    printf("(Reference: plate model explains why geothermal\n");
    printf(" gradients are highest in young tectonic settings)\n");
    printf("Age (Myr) | Heat Flow (mW/m^2) | Subsidence (m)\n");
    printf("----------|--------------------|---------------\n");

    double Tm = 1623.0;      /* K, asthenosphere */
    double T0 = 275.0;       /* K, seabed */
    double k_mantle = 3.3;   /* W/(m*K) */
    double kappa_mantle = 1e-6; /* m^2/s */
    double alpha = 3.1e-5;   /* 1/K */
    double rho_m = 3330.0;   /* kg/m^3 */
    double rho_w = 1030.0;   /* kg/m^3 */

    double ages_Myr[] = {1.0, 10.0, 50.0, 100.0, 150.0};
    for (int i = 0; i < 5; i++) {
        double t = ages_Myr[i] * 1e6 * 365.25 * 24.0 * 3600.0;
        double q = halfspace_cooling_heatflow(t, Tm, T0, k_mantle, kappa_mantle);
        double subs = oceanic_subsidence_halfspace(t, alpha, Tm, T0,
                                                    rho_m, rho_w, kappa_mantle);
        printf("   %4.0f    |      %5.1f        |   %6.0f\n",
               ages_Myr[i], q * 1000.0, subs);
    }

    printf("\nConclusion: Young tectonic settings (Basin and Range,\n");
    printf("East African Rift, Iceland) have the best geothermal\n");
    printf("potential due to thin lithosphere and high heat flow.\n");

    return 0;
}
