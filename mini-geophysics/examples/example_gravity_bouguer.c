/**
 * Example 1: Complete Bouguer Gravity Reduction Pipeline
 *
 * Demonstrates the full workflow of a gravity survey:
 *   meter reading ? drift correction ? absolute gravity ?
 *   latitude correction ? free-air ? Bouguer ? terrain ?
 *   complete Bouguer anomaly
 *
 * This is L6 (Canonical System): the standard reduction taught
 * in all exploration geophysics courses.
 *
 * Run: make && build/example_gravity_bouguer
 */

#include <stdio.h>
#include <math.h>
#include "geophysics_core.h"
#include "gravity.h"

int main(void)
{
    printf("=== Complete Bouguer Gravity Reduction ===\n\n");

    /* Survey parameters */
    double lat_station = 40.0 * DEG2RAD;    /* 40 N */
    double lon_station = -105.0 * DEG2RAD;  (void)lon_station;  /* 105 W (Colorado) */
    double elevation    = 2650.0;             /* m (approx Denver area) */
    double rho_reduction = 2.67;             /* g/cm^3 (standard Bouguer) */

    /* Observed gravity (hypothetical calibrated meter reading) */
    double g_obs = 979500.0;  /* mgal */

    /* Step 1: Normal gravity at station latitude (WGS 84 Somigliana) */
    double g_norm = normal_gravity_wgs84(lat_station);
    printf("Step 1: Normal gravity at %.1f N = %.1f mgal\n",
           40.0, g_norm);

    /* Step 2: Free-air correction */
    double fac = 0.3086 * elevation;
    printf("Step 2: Free-air correction   = +%.2f mgal (elev %.0f m)\n",
           fac, elevation);

    /* Step 3: Bouguer slab correction */
    double bc = bouguer_slab_correction(rho_reduction, elevation);
    printf("Step 3: Bouguer correction    = -%.2f mgal (rho=%.2f)\n",
           bc, rho_reduction);

    /* Step 4: Terrain correction (Hammer chart, simplified) */
    double zone_radius[] = {0.0, 2.0, 17.0, 53.0, 170.0, 390.0};
    double zone_elev[]   = {2655.0, 2640.0, 2620.0, 2680.0, 2700.0};
    int    zone_seg[]    = {4, 4, 6, 8, 8};
    double tc = hammer_terrain_correction(elevation,
                    zone_radius, zone_elev, zone_seg, 5, 2670.0);
    printf("Step 4: Terrain correction     = +%.2f mgal\n", tc);

    /* Step 5: Complete Bouguer anomaly */
    double cba = complete_bouguer_anomaly(g_obs, g_norm, elevation,
                                           rho_reduction, tc);
    printf("\nStep 5: Complete Bouguer Anomaly = %.2f mgal\n", cba);

    /* Interpretation */
    printf("\n=== Interpretation ===\n");
    if (cba < -50.0) {
        printf("Large negative CBA (>-50 mgal): suggests deep\n");
        printf("sedimentary basin or crustal root. Typical of\n");
        printf("the Denver Basin (Precambrian basement ~3-4 km deep).\n");
    } else if (cba > 50.0) {
        printf("Large positive CBA (>50 mgal): suggests dense\n");
        printf("basement uplift or mafic intrusion.\n");
    } else {
        printf("Moderate CBA: near isostatic equilibrium.\n");
    }

    /* Isostatic check */
    double airy_root = airy_root_thickness(elevation,
                                            RHO_CRUST_MEAN, RHO_MANTLE_UPPER);
    double crustal_thick = airy_crustal_thickness(elevation,
                                                   RHO_CRUST_MEAN,
                                                   RHO_MANTLE_UPPER, 35000.0);
    printf("\nIsostatic analysis:\n");
    printf("  Airy root thickness  = %.0f m\n", airy_root);
    printf("  Total crustal thick  = %.0f m (%.1f km)\n",
           crustal_thick, crustal_thick/1000.0);
    printf("  (Expected: ~45-50 km for Colorado Rockies)\n");

    return 0;
}
