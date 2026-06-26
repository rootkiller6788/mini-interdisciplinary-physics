/**
 * radiative_demo.c - Radiative Transfer Demo
 *
 * Demonstrates Planck function, Beer-Lambert, grey atmosphere,
 * and semi-grey greenhouse calculations.
 */
#include "climate_physics.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Atmospheric Radiative Transfer Demo ===\n\n");

    /* Planck function at solar and terrestrial temperatures */
    printf("Planck function at key wavelengths:\n");
    printf("  lambda(um)   B_sun(5778K)    B_earth(288K)\n");
    double wavelengths[] = {0.3e-6, 0.5e-6, 1.0e-6, 4.0e-6, 10.0e-6, 15.0e-6, 100e-6};
    for (int i = 0; i < 7; i++) {
        double B_sun = planck_function_lambda(wavelengths[i], 5778.0);
        double B_earth = planck_function_lambda(wavelengths[i], 288.0);
        printf("  %.1f         %.3e     %.3e\n",
               wavelengths[i]*1e6, B_sun, B_earth);
    }
    printf("\n");

    /* Wien displacement */
    printf("Wien displacement law:\n");
    printf("  T_sun=5778 K: lambda_max = %.1f nm (visible)\n",
           wien_peak_wavelength(5778.0) * 1e9);
    printf("  Earth=288 K:  lambda_max = %.1f um (thermal IR)\n",
           wien_peak_wavelength(288.0) * 1e6);
    printf("\n");

    /* Grey atmosphere profile */
    printf("Grey atmosphere temperature profile (T_eff=255 K):\n");
    printf("  tau    T(K)\n");
    double tau_vals[] = {0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0};
    for (int i = 0; i < 7; i++) {
        double T = grey_atmosphere_temperature(tau_vals[i], 255.0);
        printf("  %.1f   %.1f\n", tau_vals[i], T);
    }
    printf("\n");

    /* Semi-grey greenhouse */
    printf("Semi-grey surface temperature:\n");
    double T_eff = 255.0;
    printf("  tau_SW  tau_LW   T_s(K)   Greenhouse(K)\n");
    for (int i = 1; i <= 5; i++) {
        double tau_LW = (double)i;
        double T_s = semi_grey_surface_temperature(T_eff, 0.2, tau_LW, 0.3);
        printf("  0.2     %.1f     %.1f     %.1f\n",
               tau_LW, T_s, T_s - T_eff);
    }
    printf("\n");

    /* Schwarzschild equation */
    printf("Schwarzschild grey solution (tau_surf=4, T_s=288 K):\n");
    printf("  tau     F_up(W/m2)   F_down(W/m2)   Net\n");
    for (int i = 0; i <= 8; i++) {
        double tau = i * 0.5;
        double F_up, F_down;
        schwarzschild_grey_solution(tau, 4.0, 288.0, 240.0, &F_up, &F_down);
        printf("  %.1f    %.1f       %.1f        %.1f\n",
               tau, F_up, F_down, F_down - F_up);
    }
    printf("\n");

    /* Solar zenith angle effect */
    printf("Daily-mean insolation at solstice (declination=23.44 deg):\n");
    printf("  Lat(deg)  Insolation(W/m2)\n");
    double dec = 23.44 * M_PI / 180.0;
    for (int lat_deg = -90; lat_deg <= 90; lat_deg += 30) {
        double lat = lat_deg * M_PI / 180.0;
        double Q = daily_mean_insolation(lat, dec);
        printf("  %+4d      %.1f\n", lat_deg, Q);
    }
    printf("\n");

    /* Rayleigh scattering */
    printf("Rayleigh optical depth (surface):\n");
    printf("  lambda(nm)   tau_Rayleigh\n");
    double lam_vis[] = {400, 500, 600, 700};
    for (int i = 0; i < 4; i++) {
        double tau = scattering_optical_depth_rayleigh(lam_vis[i]*1e-9, P0_STANDARD);
        printf("  %.0f          %.4f\n", lam_vis[i], tau);
    }
    printf("  (Blue light scatters ~5x more than red -> blue sky)\n");

    printf("\n=== Demo Complete ===\n");
    return 0;
}
