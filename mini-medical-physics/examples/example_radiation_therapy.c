/**
 * example_radiation_therapy.c — Radiation Therapy Physics Example
 *
 * Demonstrates: Bethe-Bloch stopping power, Bragg peak calculation,
 * proton range vs energy, PDD/TMR for photon beams, monitor unit
 * calculation, and ICRP effective dose for typical radiotherapy.
 */

#include <stdio.h>
#include <math.h>
#include "radiation_dosimetry.h"
#include "radiology_physics.h"

/* Forward declarations */
double collimator_scatter_factor(double field_size_cm, double a_coeff);
double mu_eff_photon_beam(double energy_MV, double field_size_cm);
void effective_dose_report(const double H_T_Sv[], const TissueType types[],
                           int n, double *E_Sv);

int main(void) {
    printf("=== Radiation Therapy Physics Example ===\n\n");

    /* ============================================================
     * Part 1: Bethe-Bloch Stopping Power for Protons
     * ============================================================ */
    printf("--- Proton Stopping Power in Water ---\n");
    double E_MeV[] = {1.0, 10.0, 50.0, 100.0, 200.0, 250.0};
    double m_proton_MeV = 938.272;

    int i;
    printf("  %8s  %8s  %12s  %12s\n",
           "E(MeV)", "Beta", "S/rho(MeVcm2/g)", "LET(keV/um)");
    for (i = 0; i < 6; i++) {
        double beta = beta_from_kinetic_energy_MeV(E_MeV[i], m_proton_MeV);
        double S = bethe_bloch_simplified(1.0, beta, 7.42, 18.0, I_WATER_EV);
        double LET_val = S * RHO_WATER_G_PER_CM3 * 0.1;
        printf("  %8.1f  %8.4f  %12.2f  %12.3f\n",
               E_MeV[i], beta, S, LET_val);
    }

    /* ============================================================
     * Part 2: Proton Range and Bragg Peak
     * ============================================================ */
    printf("\n--- Proton Range in Water (Bragg-Kleeman) ---\n");
    printf("  %8s  %10s  %8s\n", "E(MeV)", "Range(cm)", "Depth(cm)");

    double energies[] = {50.0, 75.0, 100.0, 150.0, 200.0, 250.0};
    for (i = 0; i < 6; i++) {
        double R_cm = proton_range_water_cm(energies[i]);
        BraggPeak bp = bragg_peak_calc(energies[i], 1.0, 0.0022, 1.77);
        printf("  %8.1f  %10.2f  %8.2f\n", energies[i], R_cm, bp.depth_cm);
    }

    /* ============================================================
     * Part 3: Photon Percentage Depth Dose (6 MV)
     * ============================================================ */
    printf("\n--- 6 MV Photon PDD (SSD=100 cm) ---\n");
    double E_MV = 6.0;
    double z_max = z_max_photon_beam(E_MV);
    double mu_eff = mu_eff_photon_beam(E_MV, 10.0);
    double SSD = 100.0;

    printf("  z_max = %.1f cm, mu_eff = %.4f cm⁻¹\n\n", z_max, mu_eff);

    double depths[] = {1.5, 3.0, 5.0, 10.0, 15.0, 20.0, 25.0};
    printf("  %8s  %8s  %8s  %8s\n",
           "d(cm)", "PDD(%)", "TMR", "TPR(z,10)");
    for (i = 0; i < 7; i++) {
        double pdd = pdd_photon(depths[i], z_max, SSD, mu_eff);
        double tmr = tmr_calc(depths[i], z_max, SSD, mu_eff);
        double tpr = tpr_calc(depths[i], 10.0, z_max, mu_eff);
        printf("  %8.1f  %8.1f  %8.4f  %8.4f\n",
               depths[i], pdd, tmr, tpr);
    }

    /* ============================================================
     * Part 4: Monitor Unit Calculation
     * ============================================================ */
    printf("\n--- Monitor Unit Calculation (6 MV, Isocentric) ---\n");
    double D_pres = 2.0;       /* 2 Gy per fraction */
    double D_dot_0 = 1.0;      /* 1 cGy/MU at d_max, 10×10, SAD */
    double TMR_tumor = tmr_calc(10.0, z_max, SSD, mu_eff);
    double Sc = collimator_scatter_factor(12.0, 0.012);
    double Sp = 1.005;
    double OAF = 1.0;          /* on-axis */
    double WF = 1.0;           /* no wedge */
    double TF = 1.0;           /* no tray */
    double SAD = 100.0;
    double ISF = 1.0;          /* isocentric */

    double MU = monitor_units_photon(D_pres, D_dot_0, TMR_tumor,
                                      Sc, Sp, OAF, WF, TF, ISF);

    printf("  Prescribed dose: %.1f Gy\n", D_pres);
    printf("  Depth: 10.0 cm, TMR = %.4f\n", TMR_tumor);
    printf("  Sc = %.4f, Sp = %.4f\n", Sc, Sp);
    printf("  Monitor Units = %.1f MU\n", MU);

    /* ============================================================
     * Part 5: ICRP Effective Dose for a Treatment Course
     * ============================================================ */
    printf("\n--- ICRP 103 Effective Dose (Prostate RT) ---\n");
    /* Example: prostate treatment, estimating scattered dose to OARs */
    double H_T_mSv[] = {
        20.0,   /* Bone marrow */
        50.0,   /* Colon (rectum) */
        5.0,    /* Lung */
        15.0,   /* Stomach */
        2.0,    /* Breast */
        200.0,  /* Gonads (prostate target area) */
        300.0,  /* Bladder (adjacent) */
        10.0,   /* Oesophagus */
        15.0,   /* Liver */
        4.0,    /* Thyroid */
        30.0,   /* Bone surface */
        1.0,    /* Brain */
        1.0,    /* Salivary */
        2.0,    /* Skin */
        8.0     /* Remainder */
    };
    /* Convert mSv to Sv for the function */
    double H_T_Sv[15];
    for (i = 0; i < 15; i++) H_T_Sv[i] = H_T_mSv[i] * 1e-3;

    TissueType all_tissues[] = {
        TISSUE_BONE_MARROW, TISSUE_COLON, TISSUE_LUNG,
        TISSUE_STOMACH, TISSUE_BREAST, TISSUE_GONADS,
        TISSUE_BLADDER, TISSUE_OESOPHAGUS, TISSUE_LIVER,
        TISSUE_THYROID, TISSUE_BONE_SURFACE, TISSUE_BRAIN,
        TISSUE_SALIVARY, TISSUE_SKIN, TISSUE_REMAINDER
    };

    double E_total_Sv;
    effective_dose_report(H_T_Sv, all_tissues, 15, &E_total_Sv);

    printf("\n=== Radiation Therapy Example Complete ===\n");
    return 0;
}
