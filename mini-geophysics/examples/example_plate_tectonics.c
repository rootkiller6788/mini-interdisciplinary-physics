/**
 * Example 4: Plate Tectonics and Global Geodynamics
 *
 * Demonstrates plate kinematics and global-scale geophysical
 * processes:
 *   1. Plate velocity from Euler pole theory
 *   2. Seafloor spreading rates
 *   3. Subduction zone thermal structure
 *   4. Mantle convection and Rayleigh number
 *   5. Stress analysis at plate boundaries
 *
 * L6 (Canonical Systems): plate tectonic theory is the
 * unifying paradigm of solid Earth geophysics.
 *
 * Run: make && build/example_plate_tectonics
 */

#include <stdio.h>
#include <math.h>
#include "geophysics_core.h"
#include "tectonics.h"
#include "geothermal.h"

int main(void)
{
    printf("=== Plate Tectonics & Geodynamics ===\n\n");

    /* --- Plate Velocities --- */
    printf("--- Plate Velocities at Key Locations ---\n");
    printf("Location          | Angular Dist | Velocity\n");
    printf("-------------------|-------------|----------\n");

    /* Pacific Plate: Euler pole at 63 S, 107 E, omega=0.75 deg/Myr */
    double omega_pacific = 0.75 * DEG2RAD / (1e6 * 365.25 * 24.0 * 3600.0);
    /* Hawaii: 19 N, 155 W, angular distance from Euler pole ~85? */
    double ang_dist_hawaii = 85.0 * DEG2RAD;
    double v_hawaii = plate_velocity_at_point(omega_pacific,
                                                ang_dist_hawaii, GEO_RE);
    printf("Hawaii (Pacific)   |    85 deg    | %.1f cm/yr\n",
           v_hawaii * 100.0 * 365.25 * 24 * 3600);

    /* East Pacific Rise: angular distance ~45? */
    double ang_dist_epr = 45.0 * DEG2RAD;
    double v_epr = plate_velocity_at_point(omega_pacific,
                                            ang_dist_epr, GEO_RE);
    printf("E. Pacific Rise    |    45 deg    | %.1f cm/yr\n",
           v_epr * 100.0 * 365.25 * 24 * 3600);

    /* --- Seafloor Spreading --- */
    printf("\n--- Global Spreading Rates ---\n");
    printf("Ridge              | Rate (cm/yr) | Classification\n");
    printf("-------------------|--------------|----------------\n");

    struct { const char *name; double rate_cm_yr; const char *cls; }
    ridges[] = {
        {"East Pacific Rise",  15.0, "Ultra-fast"},
        {"Pacific-Antarctic",   8.0, "Fast"},
        {"Mid-Atlantic Ridge",  2.5, "Slow"},
        {"Southwest Indian",    1.5, "Ultra-slow"},
        {"Gakkel (Arctic)",     1.0, "Ultra-slow"}
    };

    for (int i = 0; i < 5; i++) {
        double age_10km_s = 10000.0 /
            (ridges[i].rate_cm_yr / 100.0 / (365.25 * 24 * 3600));
        double age_Myr = age_10km_s / (1e6 * 365.25 * 24 * 3600);
        printf("%-19s| %6.1f       | %s (10km in %.2f Myr)\n",
               ridges[i].name, ridges[i].rate_cm_yr,
               ridges[i].cls, age_Myr);
    }

    /* --- Subduction Zone Analysis --- */
    printf("\n--- Subduction Zone Parameters ---\n");
    printf("Zone               | Age (Myr) | Dip (deg) | Therm Param\n");
    printf("-------------------|-----------|-----------|-------------\n");

    struct { const char *name; double age; double dip_km; double dist_km; double v_mm_yr; }
    zones[] = {
        {"Tonga-Kermadec",  110.0, 600.0, 800.0, 80.0},
        {"Japan Trench",    130.0, 500.0, 700.0, 90.0},
        {"Cascadia",         8.0,  100.0, 200.0, 40.0},
        {"Chile (central)", 40.0,  300.0, 400.0, 70.0},
        {"Marianas",        150.0, 700.0, 700.0, 40.0}
    };

    for (int i = 0; i < 5; i++) {
        double dip = slab_dip_angle(zones[i].dip_km, zones[i].dist_km);
        double phi = thermal_parameter_slab(zones[i].age,
                                             zones[i].v_mm_yr, dip);
        printf("%-19s| %4.0f      | %5.1f     | %6.0f\n",
               zones[i].name, zones[i].age,
               dip * RAD2DEG, phi);
    }

    /* --- Mantle Convection --- */
    printf("\n--- Mantle Convection ---\n");
    double Ra_upper = rayleigh_number(
        3400.0,     /* density kg/m^3 */
        9.81,       /* gravity m/s^2 */
        3e-5,       /* alpha 1/K */
        1500.0,     /* dT K */
        660000.0,   /* upper mantle thickness m */
        1e21,       /* viscosity Pa*s */
        1e-6        /* kappa m^2/s */
    );
    double Ra_whole = rayleigh_number(
        4500.0, 9.81, 2e-5, 2500.0, 2890000.0, 1e22, 1e-6
    );
    printf("Upper mantle Ra = %.1e\n", Ra_upper);
    printf("Whole mantle Ra = %.1e\n", Ra_whole);
    printf("Critical Ra     = 1.7e3\n");
    printf("? Mantle is %.0fx supercritical ? vigorous convection\n",
           Ra_whole / 1708.0);

    /* --- Stress State at a Subduction Interface --- */
    printf("\n--- Stress at Subduction Megathrust (10 km depth) ---\n");

    double depth = 10000.0;
    double sigma_v = lithostatic_pressure(2800.0, 9.81, depth);
    double Pp_hydrostatic = 1000.0 * 9.81 * depth / 3.0; /* ~1/3 lithostatic */
    double sigma_eff = effective_normal_stress(sigma_v, Pp_hydrostatic);
    double tau_mc = mohr_coulomb_shear_strength(10e6, 30.0*DEG2RAD, sigma_eff);

    printf("  Lithostatic pressure:       %.1f MPa\n", sigma_v / 1e6);
    printf("  Hydrostatic pore pressure:  %.1f MPa\n", Pp_hydrostatic / 1e6);
    printf("  Effective normal stress:    %.1f MPa\n", sigma_eff / 1e6);
    printf("  Mohr-Coulomb shear strength: %.1f MPa\n", tau_mc / 1e6);

    /* Stress drop during earthquake */
    double stress_drop_eq = 5e6; /* 5 MPa */
    printf("\n  Typical earthquake stress drop: %.1f MPa\n",
           stress_drop_eq / 1e6);
    printf("  Stress drop / strength ratio:   %.1f%%\n",
           100.0 * stress_drop_eq / tau_mc);
    printf("  ? Earthquakes release only a small fraction\n");
    printf("    of the total fault strength.\n");

    /* Coulomb stress change from neighbor earthquake */
    double delta_tau = 0.5e6; /* 0.5 MPa shear increase */
    double delta_sigma = -0.2e6; /* -0.2 MPa unclamping */
    double cfs = coulomb_stress_change(delta_tau, delta_sigma, 0.4);
    printf("\n  Coulomb stress change from M7 neighbor:\n");
    printf("    ?CFS = %.2f MPa %s\n",
           cfs / 1e6,
           (cfs > 0) ? "(PROMOTED ? triggered)" : "(INHIBITED)");

    /* Optimal fault orientation */
    double theta_opt = optimal_fault_angle(30.0 * DEG2RAD);
    printf("\n  Optimal fault plane angle (from sigma1): %.1f deg\n",
           theta_opt * RAD2DEG);
    printf("  Anderson theory: thrust faults ? 30? dip,\n");
    printf("  normal faults ? 60? dip, strike-slip = vertical.\n");

    return 0;
}
