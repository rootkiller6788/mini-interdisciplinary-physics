/**
 * Example 2: Seismic Hazard Assessment for a City
 *
 * Demonstrates earthquake magnitude-frequency analysis and
 * ground motion prediction for urban seismic risk.
 *
 * Uses Gutenberg-Richter statistics and a simplified
 * ground motion prediction equation to estimate:
 *   1. Annual rate of damaging earthquakes (M >= 5)
 *   2. PGA at 10% probability in 50 years
 *   3. Arias intensity for landslide susceptibility
 *
 * This is L7 (Application): real-world seismic hazard,
 * as used by USGS for the National Seismic Hazard Maps.
 *
 * Run: make && build/example_seismic_hazard
 */

#include <stdio.h>
#include <math.h>
#include "seismology.h"

int main(void)
{
    printf("=== Seismic Hazard Assessment ===\n");
    printf("City: San Francisco Bay Area\n");
    printf("Source: San Andreas Fault System\n\n");

    /* Regional seismicity parameters (from USGS NSHM) */
    double a_value = 4.5;    /* productivity */
    double b_value = 0.95;   /* typical for strike-slip */
    double max_mag  = 8.0;   (void)max_mag;

    printf("--- Earthquake Rates (Gutenberg-Richter) ---\n");
    printf("Parameters: a=%.2f, b=%.2f\n\n", a_value, b_value);
    printf("Magnitude  Annual Rate (N>=M)  Return Period\n");
    printf("---------  ------------------  -------------\n");

    for (int M = 4; M <= 8; M++) {
        double rate = gutenberg_richter_rate((double)M, a_value, b_value);
        double return_period = (rate > 0.0) ? 1.0 / rate : 1e99;
        printf("  M >= %d      %.4f / yr        %.0f years\n",
               M, rate, return_period);
    }

    /* Check b-value implications */
    double rat_M5 = gutenberg_richter_rate(5.0, a_value, b_value);
    double rat_M6 = gutenberg_richter_rate(6.0, a_value, b_value);
    printf("\nM>=5 to M>=6 ratio: %.1f (expect ~10^(0.95)=%.1f)\n",
           rat_M5/rat_M6, pow(10.0, b_value));

    /* --- Ground Motion Prediction --- */
    printf("\n--- Peak Ground Acceleration ---\n");
    printf("Distance |  M=6.0  |  M=7.0  |  M=8.0\n");
    printf("---------|---------|---------|---------\n");

    double distances[] = {10.0, 30.0, 50.0, 100.0};
    for (int i = 0; i < 4; i++) {
        double R = distances[i];
        double pga6 = peak_ground_acceleration(6.0, R);
        double pga7 = peak_ground_acceleration(7.0, R);
        double pga8 = peak_ground_acceleration(8.0, R);
        printf(" %3.0f km  |  %.3f g |  %.3f g |  %.3f g\n",
               R, pga6, pga7, pga8);
    }

    /* 1906 San Francisco: M?7.9, distance ~20km from downtown */
    double pga_1906 = peak_ground_acceleration(7.9, 20.0);
    printf("\n1906 San Francisco earthquake (M?7.9, R?20 km):\n");
    printf("  Estimated PGA: %.3f g\n", pga_1906);
    printf("  Historical: ~0.3-0.5 g (estimated from damage)\n");

    /* Arias Intensity for landslide assessment */
    printf("\n--- Arias Intensity (Landslide Triggering) ---\n");
    printf("Threshold Ia = 0.1 m/s for landslide initiation\n\n");
    printf("Distance |  M=6.0  |  M=7.0  |  M=8.0  | Landslide?\n");
    printf("---------|---------|---------|---------|----------\n");

    for (int i = 0; i < 4; i++) {
        double R = distances[i];
        double Ia6 = arias_intensity_approx(6.0, R);
        double Ia7 = arias_intensity_approx(7.0, R);
        double Ia8 = arias_intensity_approx(8.0, R);
        printf(" %3.0f km  |  %.3f  |  %.3f  |  %.3f  | %s\n",
               R, Ia6, Ia7, Ia8,
               (Ia7 > 0.1) ? "YES for M7+" : "NO");
    }

    /* Moment magnitude check */
    printf("\n--- Moment Magnitude Verification ---\n");
    printf("Seismic Moment (N?m)  |  Mw\n");
    printf("-----------------------|------\n");
    double M0_vals[] = {1e15, 1e17, 1e19, 1e21, 1e23};
    for (int i = 0; i < 5; i++) {
        double Mw = moment_magnitude(M0_vals[i]);
        printf("  %8.1e           |  %.1f\n", M0_vals[i], Mw);
    }

    return 0;
}
