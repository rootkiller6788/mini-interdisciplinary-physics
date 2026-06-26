/**
 * example_ct_dose.c — CT Dose Calculation Example
 *
 * Demonstrates: Hounsfield unit calculation, CTDI, DLP,
 * effective dose estimation from CT scan parameters.
 */

#include <stdio.h>
#include <math.h>
#include "radiology_physics.h"

/* Forward declarations from modules without headers */
double hvl_shielding_material_mm(ShieldingMaterial material, double kVp);

int main(void) {
    printf("=== CT Dose Calculation Example ===\n\n");

    /* ============================================================
     * Part 1: Hounsfield Units for common tissues
     * ============================================================ */
    printf("--- Hounsfield Units (at ~70 keV) ---\n");
    double mu_water = MU_WATER_70KEV_PER_CM;

    double mu_vals[] = {0.001, 0.035, 0.160, mu_water, 0.208, 0.25, 0.38};
    const char *tissues[] = {"Air", "Lung", "Fat", "Water",
                              "Muscle", "WhiteMatter", "CorticalBone"};

    int i;
    for (i = 0; i < 7; i++) {
        HounsfieldUnit hu = hounsfield_unit_calc(mu_vals[i], mu_water);
        printf("  %-13s: mu=%.4f cm⁻¹  HU=%.0f\n",
               tissues[i], mu_vals[i], hu.HU);
    }

    /* ============================================================
     * Part 2: Half-Value Layer and Beam Quality
     * ============================================================ */
    printf("\n--- Half-Value Layer ---\n");
    double kVp_vals[] = {80.0, 100.0, 120.0, 140.0};
    for (i = 0; i < 4; i++) {
        double hvl_mm = hvl_shielding_material_mm(SHIELD_ALUMINUM, kVp_vals[i]);
        double mu_eff = mu_from_HVL(hvl_mm * 0.1);
        printf("  %3.0f kVp: HVL_Al = %.2f mm (mu_eff = %.3f cm⁻¹)\n",
               kVp_vals[i], hvl_mm, mu_eff);
    }

    /* ============================================================
     * Part 3: CTDI for an Abdominal CT Protocol
     * ============================================================ */
    printf("\n--- CTDI Calculation (Abdominal CT, 120 kVp) ---\n");

    double ctdi_center = 12.0;   /* mGy, measured in 32-cm phantom */
    double ctdi_periph = 16.5;
    double pitch = 1.375;
    double scan_length = 40.0;   /* cm, diaphragm to iliac crest */

    double ctdi_w = ctdi_weighted_mGy(ctdi_center, ctdi_periph);
    double ctdi_v = ctdi_vol_mGy(ctdi_w, pitch);
    double dlp = dose_length_product_mGy_cm(ctdi_v, scan_length);

    printf("  CTDI_center     = %.1f mGy\n", ctdi_center);
    printf("  CTDI_periphery  = %.1f mGy\n", ctdi_periph);
    printf("  CTDI_w          = %.2f mGy\n", ctdi_w);
    printf("  Pitch           = %.3f\n", pitch);
    printf("  CTDI_vol        = %.2f mGy\n", ctdi_v);
    printf("  Scan length     = %.1f cm\n", scan_length);
    printf("  DLP             = %.1f mGy·cm\n", dlp);

    double k_abdomen = 0.015; /* mSv/(mGy·cm) */
    double E_mSv = effective_dose_from_dlp_mSv(dlp, k_abdomen);
    printf("  Effective Dose  ≈ %.2f mSv (k=%.4f)\n", E_mSv, k_abdomen);

    /* ============================================================
     * Part 4: CT Noise and Contrast-Detail
     * ============================================================ */
    printf("\n--- CT Image Quality vs Dose ---\n");
    double mAs_levels[] = {50.0, 100.0, 200.0, 400.0};
    printf("  %6s  %10s  %10s\n", "mAs", "Noise(HU)", "C_min(2mm)");
    for (i = 0; i < 4; i++) {
        double noise = ct_noise_hu(mAs_levels[i], 7.0); /* 7 HU at 100 mAs */
        double c_min = ct_contrast_detail_CNR(1.0, 3.14, mAs_levels[i]);
        printf("  %6.0f  %10.2f  %10.4f\n", mAs_levels[i], noise, c_min);
    }

    /* ============================================================
     * Part 5: Beam Hardening Correction
     * ============================================================ */
    printf("\n--- Beam Hardening Correction ---\n");
    double hu_measured[] = {0.0, 100.0, 500.0, 1000.0};
    double b_coeff = 1.0e-3;
    for (i = 0; i < 4; i++) {
        double hu_corr = beam_hardening_correction_HU(hu_measured[i], b_coeff);
        printf("  HU_measured=%.0f  →  HU_corrected=%.1f (shift=%.1f)\n",
               hu_measured[i], hu_corr, hu_corr - hu_measured[i]);
    }

    printf("\n=== CT Dose Example Complete ===\n");
    return 0;
}
