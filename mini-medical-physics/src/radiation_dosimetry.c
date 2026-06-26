/**
 * radiation_dosimetry.c — Radiation Dosimetry and Treatment Planning
 *
 * Implements: absorbed dose, KERMA, equivalent/effective dose (ICRP 103),
 * Bethe-Bloch stopping power, Bragg peak, quality factor Q(L),
 * percentage depth dose (PDD), TMR/TPR, and monitor unit calculation.
 *
 * References:
 *   - Attix, Introduction to Radiological Physics and Radiation Dosimetry
 *   - ICRP Publication 103 (2007)
 *   - AAPM TG-43, TG-51, TG-71
 *   - Khan, The Physics of Radiation Therapy (5th Ed.)
 *   - PDG, Review of Particle Physics (2022)
 *
 * Knowledge Coverage:
 *   L1 Definitions — AbsorbedDose, LET, KERMA, BraggPeak
 *   L4 Fundamental Laws — Bethe-Bloch, Bragg-Kleeman, ICRP weighting
 *   L5 Algorithms — PDD, TMR/TPR, monitor unit, ISF, scatter factors
 *   L6 Canonical — Co-60 / 6 MV / 18 MV reference dosimetry
 */

#include "radiation_dosimetry.h"
#include <stdio.h>

/* ================================================================
 * L1: KERMA Calculation
 * ================================================================ */

KERMA kerma_calculate(double E_transferred_J, double mass_kg) {
    KERMA k;
    k.E_transferred_J = E_transferred_J;
    k.mass_kg = mass_kg;
    if (mass_kg <= 0.0) {
        k.kerma_Gy = 0.0 / 0.0;
    } else {
        k.kerma_Gy = E_transferred_J / mass_kg;
    }
    return k;
}

/* ================================================================
 * L1: Exposure in Air
 * ================================================================ */

double exposure_to_roentgen(double exposure_C_per_kg) {
    /* 1 R = 2.58 × 10⁻⁴ C/kg (in air) */
    return exposure_C_per_kg / 2.58e-4;
}

double roentgen_to_exposure(double roentgen) {
    /* Convert R → C/kg */
    return roentgen * 2.58e-4;
}

double exposure_from_charge_mass(double charge_C, double mass_kg) {
    if (mass_kg <= 0.0) return 0.0 / 0.0;
    return charge_C / mass_kg;
}

/* ================================================================
 * L1: Absorbed Dose
 * ================================================================ */

AbsorbedDose absorbed_dose_calc(double E_dep_J, double mass_kg) {
    AbsorbedDose dose;
    dose.E_dep_J = E_dep_J;
    dose.mass_kg = mass_kg;
    if (mass_kg <= 0.0) {
        dose.dose_Gy = 0.0 / 0.0;
    } else {
        dose.dose_Gy = E_dep_J / mass_kg;
    }
    return dose;
}

double gray_to_rad(double dose_Gy) { return dose_Gy * 100.0; }
double rad_to_gray(double dose_rad) { return dose_rad / 100.0; }

/* ================================================================
 * L1: Radiation Weighting Factor (w_R) — ICRP 103
 * ================================================================ */

double radiation_weighting_factor(RadiationType type, double neutron_energy_MeV) {
    /* ICRP Publication 103 (2007), Table 2.
     *
     * Photons (x-ray, γ):          w_R = 1
     * Electrons, muons:            w_R = 1
     * Protons (non-recoil):        w_R = 2
     * Alpha particles:             w_R = 20
     * Heavy ions, fission frags:   w_R = 20
     *
     * Neutrons: continuous function of energy:
     *   E_n < 1 MeV:    w_R = 2.5 + 18.2·e^{−[ln(E_n)]²/6}
     *   1 ≤ E_n ≤ 50:   w_R = 5.0 + 17.0·e^{−[ln(2E_n)]²/6}
     *   E_n > 50:       w_R = 2.5 +  3.25·e^{−[ln(0.04E_n)]²/6}
     */
    switch (type) {
        case RADIATION_XRAY:
        case RADIATION_GAMMA:
        case RADIATION_ELECTRON:
            return 1.0;
        case RADIATION_PROTON:
            return 2.0;
        case RADIATION_ALPHA:
        case RADIATION_HEAVY_ION:
            return 20.0;
        case RADIATION_NEUTRON: {
            double En = neutron_energy_MeV;
            if (En <= 0.0) return 2.5;
            if (En < 1.0) {
                double lnE = log(En);
                return 2.5 + 18.2 * exp(-lnE * lnE / 6.0);
            } else if (En <= 50.0) {
                double ln2E = log(2.0 * En);
                return 5.0 + 17.0 * exp(-ln2E * ln2E / 6.0);
            } else {
                double ln004E = log(0.04 * En);
                return 2.5 + 3.25 * exp(-ln004E * ln004E / 6.0);
            }
        }
        default: return 1.0;
    }
}

double equivalent_dose_calc(double absorbed_dose_Gy, RadiationType type,
                            double neutron_energy_MeV) {
    /* H_T = w_R × D_T  [Sv]
     * Ref: ICRP Pub. 103, Eq.(4.1)
     */
    double wR = radiation_weighting_factor(type, neutron_energy_MeV);
    return wR * absorbed_dose_Gy;
}

/* ================================================================
 * L1: Tissue Weighting Factor (w_T) — ICRP 103
 * ================================================================ */

double tissue_weighting_factor(TissueType tissue) {
    /* ICRP Publication 103 (2007), Table 3.
     * Sum of w_T for all tissues = 1.0.
     */
    switch (tissue) {
        case TISSUE_BONE_MARROW:   return 0.12;
        case TISSUE_COLON:         return 0.12;
        case TISSUE_LUNG:          return 0.12;
        case TISSUE_STOMACH:       return 0.12;
        case TISSUE_BREAST:        return 0.12;
        case TISSUE_GONADS:        return 0.08;
        case TISSUE_BLADDER:       return 0.04;
        case TISSUE_OESOPHAGUS:    return 0.04;
        case TISSUE_LIVER:         return 0.04;
        case TISSUE_THYROID:       return 0.04;
        case TISSUE_BONE_SURFACE:  return 0.01;
        case TISSUE_BRAIN:         return 0.01;
        case TISSUE_SALIVARY:      return 0.01;
        case TISSUE_SKIN:          return 0.01;
        case TISSUE_REMAINDER:     return 0.12; /* sum for 14 others */
        default:                   return 0.0;
    }
}

double effective_dose_calc(const double H_T_Sv[], const TissueType tissues[],
                           int n_tissues) {
    /* E = Σ w_T[i] × H_T[i]  [Sv]
     * Ref: ICRP Pub. 103, Eq.(5.1)
     */
    double E = 0.0;
    int i;
    for (i = 0; i < n_tissues; i++) {
        double wT = tissue_weighting_factor(tissues[i]);
        E += wT * H_T_Sv[i];
    }
    return E;
}

void effective_dose_report(const double H_T_Sv[], const TissueType types[],
                           int n, double *E_Sv) {
    const char *tissue_names[] = {
        "Bone_Marrow", "Colon", "Lung", "Stomach", "Breast",
        "Gonads", "Bladder", "Oesophagus", "Liver", "Thyroid",
        "Bone_Surf", "Brain", "Salivary", "Skin", "Remainder"
    };
    *E_Sv = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        double wT = tissue_weighting_factor(types[i]);
        double contrib = wT * H_T_Sv[i];
        *E_Sv += contrib;
        printf("  %-14s: H_T=%8.4f mSv  w_T=%.2f  E_contrib=%8.4f mSv\n",
               tissue_names[(int)types[i]],
               H_T_Sv[i] * 1e3, wT, contrib * 1e3);
    }
    printf("  Effective Dose E = %.4f mSv\n", *E_Sv * 1e3);
}

/* ================================================================
 * L4: Bethe-Bloch Stopping Power
 * ================================================================ */

double beta_from_kinetic_energy_MeV(double E_kin_MeV, double rest_mass_MeV) {
    /* β = v/c = √(1 − 1/γ²)
     * where γ = 1 + E_kin/rest_mass.
     */
    if (E_kin_MeV < 0.0 || rest_mass_MeV <= 0.0) return 0.0;
    double gamma = 1.0 + E_kin_MeV / rest_mass_MeV;
    if (gamma < 1.0) gamma = 1.0;
    double beta2 = 1.0 - 1.0 / (gamma * gamma);
    if (beta2 <= 0.0) return 0.0;
    return sqrt(beta2);
}

double gamma_from_beta(double beta) {
    if (beta <= 0.0 || beta >= 1.0) return 1.0;
    return 1.0 / sqrt(1.0 - beta * beta);
}

double density_effect_correction(double beta, double gamma,
                                 double hnu_p_eV, double I_eV) {
    /* Sternheimer density effect correction δ(βγ).
     *
     * δ = 0   for  βγ < S₀
     * δ = 2 ln(βγ) + C + a·(X₁ − ln(βγ))^m  for  S₀ ≤ βγ ≤ S₁
     * δ = 2 ln(βγ) − 1 + C   for  βγ > S₁
     *
     * Ref: Sternheimer et al., At. Data Nucl. Data Tables 30:261 (1984)
     *
     * For water: hν_p ≈ 21.5 eV, I ≈ 75 eV.
     * Fitted parameters: a=0.09116, m=3.4773, X₀=0.2400, X₁=2.8004
     */
    double beta_gamma = beta * gamma;
    double X = log10(beta_gamma);
    double C = -2.0 * log(I_eV / hnu_p_eV) - 1.0;
    /* Water parameters from Sternheimer (1984) */
    double a = 0.09116;
    double m = 3.4773;
    double X0 = 0.2400;
    double X1 = 2.8004;

    if (X < X0) return 0.0;
    if (X <= X1) {
        return 2.0 * log(beta_gamma) + C
               + a * pow(X1 - X, m);
    }
    return 2.0 * log(beta_gamma) + C;
}

double bethe_bloch_stopping_power(double z, double beta,
                                  double Z, double A,
                                  double I_eV) {
    /* Full Bethe-Bloch mass stopping power (MeV·cm²/g):
     *
     * S/ρ = K·(z²/β²)·(Z/A)·[
     *      ½ ln(2mₑc²·β²·γ²·T_max / I²) − β² − δ/2 − C/Z
     * ]
     *
     * K = 4π N_A r_e² m_e c² = 0.307075 MeV·cm²/g
     *
     * T_max = 2mₑc²·β²·γ² / [1 + 2γ·m_e/M + (m_e/M)²]
     *       ≈ 2mₑc² β² γ²  (for heavy particles)
     *
     * Ref: PDG (2022), Eq.(34.5); ICRU Report 37
     */
    if (beta <= 0.0 || beta >= 1.0) return 0.0;
    if (Z <= 0.0 || A <= 0.0 || I_eV <= 0.0) return 0.0;

    double K = 0.307075; /* MeV·cm²/g */
    double gamma = gamma_from_beta(beta);
    double beta2 = beta * beta;
    double gamma2 = gamma * gamma;

    /* T_max for heavy projectile (M >> m_e): */
    double T_max = 2.0 * MEC2_MEV * beta2 * gamma2;

    /* Density effect for water-like medium */
    double hnu_p_eV = 21.5; /* water plasma energy */
    double delta = density_effect_correction(beta, gamma, hnu_p_eV, I_eV);

    /* Shell correction (approximate for light ions) */
    double C_shell = 0.5e-3; /* small for therapeutic protons */

    double log_term = 0.5 * log(2.0 * MEC2_MEV * 1e6 * beta2 * gamma2
                                 * T_max / (I_eV * I_eV));
    double bracket = log_term - beta2 - delta * 0.5 - C_shell / Z;
    if (bracket < 0.0) bracket = 0.0;

    return K * (z * z / beta2) * (Z / A) * bracket;
}

double bethe_bloch_simplified(double z, double beta, double Z, double A,
                              double I_eV) {
    /* Simplified Bethe-Bloch (PDG approximate form):
     * S/ρ ≈ 0.3071·(z²/β²)·(Z/A)·[ln(2mₑc²β²γ²/I) − β²]
     *
     * Omits density effect correction and shell correction.
     * Valid for βγ < 100 where these corrections are small.
     *
     * Ref: PDG Eq.(34.6)
     */
    if (beta <= 0.0 || beta >= 1.0) return 0.0;
    if (Z <= 0.0 || A <= 0.0 || I_eV <= 0.0) return 0.0;

    double K = 0.307075;
    double gamma = gamma_from_beta(beta);
    double beta2 = beta * beta;
    double gamma2 = gamma * gamma;

    double log_term = log(2.0 * MEC2_MEV * 1e6 * beta2 * gamma2 / I_eV);
    double bracket = log_term - beta2;
    if (bracket < 0.0) bracket = 0.0;

    return K * (z * z / beta2) * (Z / A) * bracket;
}

/* ================================================================
 * L4: Bragg-Kleeman Range-Energy Relation
 * ================================================================ */

BraggPeak bragg_peak_calc(double E_MeV, double rho_g_per_cm3,
                           double alpha, double p_exponent) {
    /* Bragg-Kleeman: R = α · E^p / ρ  [cm]
     *
     * The Bragg peak is the characteristic maximum of stopping power
     * near the end of a charged particle's range.
     *
     * Peak depth ≈ 0.98 × R  (shifted slightly from the very end).
     *
     * Ref: Bragg & Kleeman (1905); ICRU Report 49
     */
    BraggPeak bp;
    if (rho_g_per_cm3 <= 0.0 || E_MeV <= 0.0) {
        bp.depth_cm = 0.0;
        bp.range_cm = 0.0;
        bp.dE_dx_peak = 0.0;
        bp.entrance_plateau = 0.0;
        return bp;
    }
    bp.range_cm = alpha * pow(E_MeV, p_exponent) / rho_g_per_cm3;
    bp.depth_cm = bp.range_cm * 0.98; /* Bragg peak slightly before range end */
    /* Stopping power at peak is ~3-4× the entrance plateau stopping power */
    double beta_entrance = beta_from_kinetic_energy_MeV(E_MeV,
                                                         938.272); /* proton mass */
    double dE_dx_entrance = bethe_bloch_simplified(1.0, beta_entrance,
                                                    7.42, 18.0, I_WATER_EV);
    bp.dE_dx_peak = dE_dx_entrance * 3.5 / rho_g_per_cm3;
    /* Stopping power scales as 1/ρ */
    bp.entrance_plateau = dE_dx_entrance / rho_g_per_cm3;
    return bp;
}

double proton_range_water_cm(double E_MeV) {
    /* Proton range in water (empirical fit, ICRU Report 49):
     * R [cm] ≈ 0.0022 × E^1.77  (E in MeV)
     *
     * For therapeutic range (50-250 MeV):
     *   50 MeV → ~2.3 cm
     *   100 MeV → ~8.0 cm
     *   150 MeV → ~15.8 cm
     *   200 MeV → ~26.0 cm
     *   250 MeV → ~38.0 cm
     *
     * Ref: ICRU Report 49, Fig. 4.2; Knopf & Lomax, PMB (2013)
     */
    if (E_MeV <= 0.0) return 0.0;
    return 0.0022 * pow(E_MeV, 1.77);
}

double proton_range_medium_cm(double E_MeV, double rho_g_per_cm3) {
    /* Water-equivalent scaling: R_medium = R_water / ρ_medium
     * Ref: ICRU Report 49
     */
    double R_water = proton_range_water_cm(E_MeV);
    if (rho_g_per_cm3 <= 0.0) return INFINITY;
    return R_water / rho_g_per_cm3;
}

double alpha_range_air_cm(double E_MeV) {
    /* Alpha range in air (STP), empirical:
     * R [cm] ≈ 0.32 × E^(3/2)  for E ≈ 4–8 MeV
     *
     * More precise: R = 0.31 × E^1.5 (E in MeV)
     *
     * Ref: Evans, The Atomic Nucleus (1955), Ch.18;
     *      Knoll, Radiation Detection and Measurement (4th Ed.), Ch.2
     */
    if (E_MeV <= 0.0) return 0.0;
    return 0.31 * pow(E_MeV, 1.5);
}

/* ================================================================
 * L4: Linear Energy Transfer (LET) and Quality Factor Q(L)
 * ================================================================ */

LinearEnergyTransfer let_from_stopping_power(double S_MeV_cm2_per_g,
                                              double rho_g_per_cm3,
                                              double delta_eV) {
    /* Convert mass stopping power to LET:
     * LET (keV/μm) = S (MeV·cm²/g) × ρ (g/cm³) × 0.1
     *
     * 1 MeV·cm²/g × 1 g/cm³ = 1 MeV/cm = 0.1 keV/μm
     *
     * Ref: ICRU Report 16
     */
    LinearEnergyTransfer let;
    let.dE_dx_MeV_per_cm = S_MeV_cm2_per_g;
    let.delta_eV = delta_eV;
    if (rho_g_per_cm3 < 0.0) rho_g_per_cm3 = 0.0;
    let.LET_keV_per_um = S_MeV_cm2_per_g * rho_g_per_cm3 * 0.1;
    /* Restricted LET: particles depositing > delta_eV are excluded.
     * Simplified scaling: LET_Δ = LET_∞ × (1 − Δ/E_max)^α  */
    if (delta_eV <= 0.0) {
        let.restricted_LET = let.LET_keV_per_um;
    } else {
        let.restricted_LET = let.LET_keV_per_um * 0.85; /* approximate */
    }
    return let;
}

double quality_factor_from_let(double LET_keV_per_um) {
    /* ICRP Publication 60/103: Quality factor Q(L) as a function of
     * unrestricted LET in water (L∞).
     *
     *   L ≤ 10 keV/μm:     Q(L) = 1
     *   10 < L ≤ 100:      Q(L) = 0.32 × L − 2.2
     *   L > 100:           Q(L) = 300 / √L
     *
     * Ref: ICRP Pub. 103 (2007), Annex B, Eq.(B.1); Fig. B.1
     */
    double L = LET_keV_per_um;
    if (L <= 10.0) return 1.0;
    if (L <= 100.0) return 0.32 * L - 2.2;
    return 300.0 / sqrt(L);
}

/* ================================================================
 * L5: Percentage Depth Dose (PDD) — Photon Beams
 * ================================================================ */

double z_max_photon_beam(double energy_MV) {
    /* Depth of maximum dose (d_max) for MV photon beams.
     * Linear interpolation from reference data:
     *
     *   Co-60 (1.25 MV):  0.5 cm
     *   4 MV:              1.0 cm
     *   6 MV:              1.5 cm
     *   10 MV:             2.5 cm
     *   15 MV:             3.0 cm
     *   18 MV:             3.2 cm
     *
     * Ref: Khan Ch.10, Table 10.1; TG-51
     */
    if (energy_MV <= 1.25) return 0.5;
    if (energy_MV <= 4.0) return lerp(energy_MV, 1.25, 4.0, 0.5, 1.0);
    if (energy_MV <= 6.0) return lerp(energy_MV, 4.0, 6.0, 1.0, 1.5);
    if (energy_MV <= 10.0) return lerp(energy_MV, 6.0, 10.0, 1.5, 2.5);
    if (energy_MV <= 15.0) return lerp(energy_MV, 10.0, 15.0, 2.5, 3.0);
    if (energy_MV <= 18.0) return lerp(energy_MV, 15.0, 18.0, 3.0, 3.2);
    return 3.5; /* > 18 MV */
}

double pdd_photon(double z_cm, double z_max_cm, double SSD_cm,
                  double mu_eff_per_cm) {
    /* PDD(z) = 100 × (SSD + z_max)²/(SSD + z)² × exp(−μ_eff·(z−z_max))
     *
     * This model accounts for:
     *   1. Inverse-square falloff: (SSD + d_max)²/(SSD + d)²
     *   2. Exponential attenuation: exp(−μ_eff·(d − d_max))
     *
     * Valid for depths ≥ z_max (beyond the build-up region).
     *
     * Ref: Khan Ch.10, Eq.(10.1–10.3); AAPM TG-51
     */
    if (z_cm < z_max_cm) z_cm = z_max_cm; /* No build-up modeling */
    if ((SSD_cm + z_cm) <= 0.0) return 0.0;
    double isf = (SSD_cm + z_max_cm) / (SSD_cm + z_cm);
    isf = isf * isf; /* inverse square */
    double att = exp(-mu_eff_per_cm * (z_cm - z_max_cm));
    return 100.0 * isf * att;
}

/* ================================================================
 * L5: Tissue Maximum Ratio (TMR) / Tissue Phantom Ratio (TPR)
 * ================================================================ */

double tmr_calc(double z_cm, double z_max_cm, double SSD_cm,
                double mu_eff_per_cm) {
    /* TMR(z) = D(z, SSD) / D(z_max, SSD) · (SSD + z)²/(SSD + z_max)²
     *
     * TMR removes the inverse-square dependence from PDD,
     * leaving only the tissue attenuation characteristics.
     *
     * TMR(z) = exp(−μ_eff·(z − z_max)) for z ≥ z_max
     *
     * Ref: Khan Ch.10, Eq.(10.13–10.16)
     */
    if (z_cm < z_max_cm) z_cm = z_max_cm;
    return exp(-mu_eff_per_cm * (z_cm - z_max_cm));
}

double tpr_calc(double z_cm, double z_ref_cm, double z_max_cm,
                double mu_eff_per_cm) {
    /* TPR(z, z_ref) = TMR(z) / TMR(z_ref) = exp(−μ_eff·(z − z_ref))
     *
     * Ref: Khan Ch.10, Eq.(10.20)
     */
    double tmr_z = tmr_calc(z_cm, z_max_cm, 0.0, mu_eff_per_cm);
    double tmr_ref = tmr_calc(z_ref_cm, z_max_cm, 0.0, mu_eff_per_cm);
    if (tmr_ref <= 0.0) return 0.0;
    return tmr_z / tmr_ref;
}

/* ================================================================
 * L5: Monitor Unit Calculation
 * ================================================================ */

double inverse_square_factor(double SAD_cm, double SSD_cm, double d_max_cm) {
    /* ISF = [SAD / (SSD + d_max)]²
     *
     * For isocentric setup: SSD = SAD − d_max
     *   ISF = [SAD / (SAD − d_max + d_max)]² = 1.0
     *
     * For extended SSD: ISF corrects the dose rate.
     *
     * Ref: Khan Ch.10
     */
    double denom = SSD_cm + d_max_cm;
    if (denom <= 0.0) return INFINITY;
    double ratio = SAD_cm / denom;
    return ratio * ratio;
}

double collimator_scatter_factor(double field_size_cm, double a_coeff) {
    /* Collimator scatter factor S_c:
     * S_c ≈ 1 + a·(FS − 10) / 10
     *
     * where FS is the equivalent square field size at isocenter (cm),
     * and a is a machine-specific coefficient (~0.02 for 6 MV).
     *
     * Ref: Khan Ch.10, Table 10.4; Storchi & Woudstra, PMB (1996)
     */
    if (field_size_cm < 0.0) field_size_cm = 0.0;
    return 1.0 + a_coeff * (field_size_cm - 10.0) / 10.0;
}

double output_factor_photon(double field_size_cm, double energy_MV) {
    /* Total scatter output factor (S_cp) = S_c × S_p  (approximate).
     *
     * At 10×10 cm² reference field: S_cp = 1.0 by definition.
     *
     * For 6 MV:
     *   5×5:  S_cp ≈ 0.940
     *   15×15: S_cp ≈ 1.030
     *   20×20: S_cp ≈ 1.045
     *   30×30: S_cp ≈ 1.060
     *
     * Ref: Khan Ch.10, Table 10.5; AAPM TG-74
     */
    double a;
    if (energy_MV <= 4.0) a = 0.015;
    else if (energy_MV <= 6.0) a = 0.012;
    else if (energy_MV <= 10.0) a = 0.010;
    else a = 0.008;
    return collimator_scatter_factor(field_size_cm, a);
}

double monitor_units_photon(double D_pres_Gy, double dose_rate_ref_cGy_per_MU,
                            double TMR, double Sc, double Sp,
                            double OAF, double WF, double TF, double ISF) {
    /* MU = D_pres / (Ḋ'₀ × TMR × S_c × S_p × OAF × WF × TF × ISF)
     *
     * D_pres_Gy:           prescribed dose per fraction (Gy)
     * dose_rate_ref:       cGy/MU at d_max, 10×10 cm², SAD reference
     * TMR:                 tissue maximum ratio at treatment depth
     * Sc, Sp:              collimator and phantom scatter factors
     * OAF:                 off-axis factor (1.0 on central axis)
     * WF:                  wedge factor (1.0 if no wedge)
     * TF:                  tray factor (1.0 if no tray/block)
     * ISF:                 inverse square factor
     *
     * Ref: Khan Ch.12, Eq.(12.1–12.3); AAPM TG-71
     */
    double denom = dose_rate_ref_cGy_per_MU * TMR * Sc * Sp
                   * OAF * WF * TF * ISF;
    if (denom <= 0.0) return INFINITY;
    return (D_pres_Gy * 100.0) / denom; /* Gy → cGy */
}

/* ================================================================
 * L5: Equivalent Square Field Size (Sterling's formula)
 * ================================================================ */

double equivalent_square_field(double width_cm, double length_cm) {
    /* Sterling's approximation for equivalent square field size:
     *
     *   FS_eq = 4 × Area / Perimeter = 2·W·L / (W + L)
     *
     * This gives the square field that has approximately the same
     * scatter characteristics as a rectangular field.
     *
     * Ref: Sterling, El Deeb & Hranitzky, Radiology (1967)
     */
    if (width_cm <= 0.0 || length_cm <= 0.0) return 0.0;
    return 4.0 * width_cm * length_cm / (2.0 * (width_cm + length_cm));
}

/* ================================================================
 * L5: Effective μ for photon beams (empirical)
 * ================================================================ */

double mu_eff_photon_beam(double energy_MV, double field_size_cm) {
    /* Effective attenuation coefficient for photon beams.
     * μ_eff decreases with increasing energy (more penetrating).
     *
     * Co-60:    μ_eff ≈ 0.063 cm⁻¹ (HVL ≈ 11 cm)
     * 4 MV:     μ_eff ≈ 0.055 cm⁻¹
     * 6 MV:     μ_eff ≈ 0.049 cm⁻¹
     * 10 MV:    μ_eff ≈ 0.040 cm⁻¹
     * 18 MV:    μ_eff ≈ 0.033 cm⁻¹
     *
     * Smaller fields have less scatter, effectively higher μ_eff.
     *
     * Ref: Khan Ch.10, Table 10.1; BJR Supplement 25
     */
    double mu_baseline;
    if (energy_MV <= 1.25) mu_baseline = 0.063;
    else if (energy_MV <= 4.0) mu_baseline = lerp(energy_MV, 1.25, 4.0,
                                                    0.063, 0.055);
    else if (energy_MV <= 6.0) mu_baseline = lerp(energy_MV, 4.0, 6.0,
                                                    0.055, 0.049);
    else if (energy_MV <= 10.0) mu_baseline = lerp(energy_MV, 6.0, 10.0,
                                                     0.049, 0.040);
    else if (energy_MV <= 18.0) mu_baseline = lerp(energy_MV, 10.0, 18.0,
                                                     0.040, 0.033);
    else mu_baseline = 0.030;
    /* Field size correction (larger field → more scatter → lower μ_eff) */
    double fs_corr = 1.0 - 0.003 * (field_size_cm - 10.0);
    if (fs_corr < 0.7) fs_corr = 0.7;
    return mu_baseline * fs_corr;
}
