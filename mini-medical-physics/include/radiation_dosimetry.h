/**
 * radiation_dosimetry.h — Radiation Dosimetry API
 *
 * Absorbed dose, equivalent dose, effective dose, Bragg peak,
 * Bethe-Bloch stopping power, treatment planning metrics.
 *
 * References:
 *   - Attix, Introduction to Radiological Physics and Radiation Dosimetry
 *   - AAPM TG-43 (brachytherapy), TG-51 (photon calibration)
 *   - ICRU Reports 33, 50, 62 (dose specification)
 *   - Khan, The Physics of Radiation Therapy (5th Ed.)
 *
 * Knowledge Coverage:
 *   L1 Definitions — Dose, LET, Bragg Peak, KERMA structs
 *   L4 Fundamental Laws — Bethe-Bloch, Bragg-Kleeman, TMR formula
 *   L5 Algorithms — Depth-dose curves, TMR/TPR tables, MU calc
 */

#ifndef RADIATION_DOSIMETRY_H
#define RADIATION_DOSIMETRY_H

#include "medical_physics.h"

/* ================================================================
 * L1: KERMA (Kinetic Energy Released per Unit Mass)
 * ================================================================ */

/**
 * Calculate KERMA from energy transferred to charged particles.
 * K = dE_tr / dm  [Gy]
 *
 * Ref: Attix Ch.2, Eq.(2.3)
 */
typedef struct {
    double kerma_Gy;
    double E_transferred_J;
    double mass_kg;
} KERMA;

KERMA kerma_calculate(double E_transferred_J, double mass_kg);

/* ================================================================
 * L1: Exposure (X-ray/gamma in air)
 * ================================================================ */

/**
 * Calculate exposure in air: X = dQ/dm [C/kg].
 * Convert to Roentgen: 1 R = 2.58×10⁻⁴ C/kg.
 *
 * Ref: Attix Ch.2, ICRU Report 33
 */
double exposure_to_roentgen(double exposure_C_per_kg);
double roentgen_to_exposure(double roentgen);
double exposure_from_charge_mass(double charge_C, double mass_kg);

/* ================================================================
 * L1: Absorbed Dose
 * ================================================================ */

/**
 * D = E_dep / m [Gy]
 * 1 Gy = 1 J/kg = 100 rad
 *
 * Ref: ICRU Report 85
 */
AbsorbedDose absorbed_dose_calc(double E_dep_J, double mass_kg);
double gray_to_rad(double dose_Gy);
double rad_to_gray(double dose_rad);

/* ================================================================
 * L1: Equivalent Dose — H_T = Σ w_R · D_{T,R}
 * ================================================================ */

/**
 * Radiation weighting factor w_R per ICRP Publication 103.
 *
 *   Photons, electrons, muons:          w_R = 1
 *   Protons (non-recoil):               w_R = 2
 *   Alpha particles, fission fragments: w_R = 20
 *   Neutrons: continuous function of energy
 *
 * Ref: ICRP Publication 103, Table 2
 */
double radiation_weighting_factor(RadiationType type, double neutron_energy_MeV);

/**
 * Equivalent dose for one radiation type on one tissue:
 *   H_T = w_R × D_T  [Sv]
 *
 * Ref: ICRP Pub. 103, Eq.(4.1)
 */
double equivalent_dose_calc(double absorbed_dose_Gy, RadiationType type,
                            double neutron_energy_MeV);

/* ================================================================
 * L1: Effective Dose — E = Σ w_T · H_T
 * ================================================================ */

/**
 * Tissue weighting factor w_T per ICRP Publication 103.
 *
 * Ref: ICRP Pub. 103, Table 3
 */
double tissue_weighting_factor(TissueType tissue);

/**
 * Effective dose: E = Σ_i w_T[i] × H_T[i]  [Sv]
 *
 * Ref: ICRP Pub. 103, Eq.(5.1)
 */
double effective_dose_calc(const double H_T_Sv[], const TissueType tissues[],
                           int n_tissues);

/**
 * Print summary of equivalent and effective dose for all tissues.
 */
void effective_dose_report(const double H_T_Sv[], const TissueType types[],
                           int n, double *E_Sv);

/* ================================================================
 * L4: Bethe-Bloch Stopping Power
 * ================================================================ */

/**
 * Mass collision stopping power for heavy charged particles.
 *
 * Bethe-Bloch formula (MeV·cm²/g):
 *
 *   S/ρ = 4π N_A r_e² m_e c² (z²/β²) (Z/A) ·
 *         [ ln(2m_e c² β² γ² / I) - β² - δ/2 - C/Z ]
 *
 * where:
 *   z      — charge of incident particle (in units of e)
 *   beta   — v/c of the particle
 *   Z      — atomic number of absorber
 *   A      — atomic mass of absorber (g/mol)
 *   I_eV   — mean excitation energy of absorber (eV)
 *   delta  — density effect correction (Barkas-Sternheimer)
 *   C      — shell correction
 *
 * Returns: mass stopping power in MeV·cm²/g
 *
 * Ref: PDG Review of Particle Physics (2022), Ch.34;
 *      ICRU Report 37, Eq.(2.5)
 */
double bethe_bloch_stopping_power(double z, double beta,
                                  double Z, double A,
                                  double I_eV);

/**
 * Simplified Bethe-Bloch without density/shell corrections,
 * suitable for protons in water at therapeutic energies.
 *
 * S/ρ ≈ 0.3071 (z²/β²) (Z/A) [ln(2m_e c² β² γ² / I) - β²]
 *
 * where 0.3071 = 4π N_A r_e² m_e c² in MeV·cm²/g
 *
 * Ref: PDG (2022) Eq.(34.5); Attix Ch.8
 */
double bethe_bloch_simplified(double z, double beta, double Z, double A,
                              double I_eV);

/* ---- Beta and gamma from kinetic energy ---- */
double beta_from_kinetic_energy_MeV(double E_kin_MeV, double rest_mass_MeV);
double gamma_from_beta(double beta);

/* ---- Density effect correction (Sternheimer parameterization) ---- */
double density_effect_correction(double beta, double gamma,
                                 double hnu_p_eV, double I_eV);

/* ================================================================
 * L4: Bragg-Kleeman Rule — Proton/ion range
 * ================================================================ */

/**
 * Bragg-Kleeman empirical range-energy relation:
 *
 *   R = α · E^p  [cm]  (in water-equivalent)
 *
 * where α ≈ 0.0022 cm/MeV^p and p ≈ 1.77 for protons in water.
 * For other media, scale by ρ⁻¹.
 *
 * Ref: Bragg & Kleeman, Phil. Mag. (1905);
 *      ICRU Report 49 (protons), Report 73 (carbon ions)
 */
BraggPeak bragg_peak_calc(double E_MeV, double rho_g_per_cm3,
                          double alpha, double p_exponent);

/**
 * Proton range in water (ICRU Report 49):
 *   Range [cm] ≈ 0.0022 × E^1.77  for E ~ 10–250 MeV
 *   More accurate: R = a·E^p with a=0.00243, p=1.75
 */
double proton_range_water_cm(double E_MeV);

/**
 * Proton range in arbitrary material using water-equivalent scaling:
 *   R_medium = R_water / ρ_medium
 */
double proton_range_medium_cm(double E_MeV, double rho_g_per_cm3);

/**
 * Alpha particle range in air:
 *   R_air [cm] ≈ 0.32 × E^(3/2)  for E ≈ 4–8 MeV
 *
 * Ref: Evans, The Atomic Nucleus, Ch.18
 */
double alpha_range_air_cm(double E_MeV);

/* ================================================================
 * L4: Linear Energy Transfer (LET) and Quality Factor
 * ================================================================ */

/**
 * Unrestricted LET from Bethe-Bloch stopping power.
 *
 *   LET_∞ = S(E)  (keV/μm)
 *
 * Conversion: S [MeV·cm²/g] × ρ[g/cm³] × 10⁻¹ [keV/MeV] × [cm²→μm]
 *           = S × ρ × 0.1  →  keV/μm
 *
 * Ref: ICRU Report 16
 */
LinearEnergyTransfer let_from_stopping_power(double S_MeV_cm2_per_g,
                                              double rho_g_per_cm3,
                                              double delta_eV);

/**
 * Radiation quality factor Q(LET) per ICRP Publication 60, modified in
 * Pub. 103.  Q(L) is a function of unrestricted LET in water.
 *
 *   L ≤ 10 keV/μm:          Q = 1
 *   10 < L ≤ 100 keV/μm:    Q = 0.32 L − 2.2
 *   L > 100 keV/μm:         Q = 300 / √L
 *
 * Ref: ICRP Pub. 103, Annex B, Eq.(B.1)
 */
double quality_factor_from_let(double LET_keV_per_um);

/* ================================================================
 * L5: Percentage Depth Dose (PDD)
 * ================================================================ */

/**
 * Percentage Depth Dose curve for photon beams.
 *
 *   PDD(z, A, E) = 100 × D(z, A, E) / D(z_max, A, E)
 *
 * Empirical model using exponential attenuation + inverse-square:
 *
 *   PDD(z) = 100 × [(SSD + z_max) / (SSD + z)]² ×
 *            exp(−μ_eff (z − z_max))
 *
 * where:
 *   z        — depth (cm)
 *   z_max    — depth of maximum dose (cm), depends on beam energy
 *   SSD      — Source-to-surface distance (cm)
 *   mu_eff   — Effective attenuation coefficient (cm⁻¹)
 *
 * Ref: Khan Ch.10; AAPM TG-51
 */
double pdd_photon(double z_cm, double z_max_cm, double SSD_cm,
                  double mu_eff_per_cm);

/**
 * Depth of maximum dose (z_max) for MV photon beams.
 *
 * Empirical values:
 *   Co-60 (1.25 MeV avg):  z_max ≈ 0.5 cm
 *   4 MV:                   z_max ≈ 1.0 cm
 *   6 MV:                   z_max ≈ 1.5 cm
 *   10 MV:                  z_max ≈ 2.5 cm
 *   18 MV:                  z_max ≈ 3.2 cm
 *
 * Ref: Khan Ch.10, Table 10.1; TG-51
 */
double z_max_photon_beam(double energy_MV);

/* ================================================================
 * L5: Tissue Maximum Ratio (TMR)
 * ================================================================ */

/**
 * TMR(z, A, E) = D(z, A, E) / D(z_max, A, E)
 *
 * TMR removes inverse-square falloff from PDD:
 *   TMR(z) = PDD(z) × [(SSD + z) / (SSD + z_max)]² / 100
 *
 * Ref: Khan Ch.10, Eq.(10.16)
 */
double tmr_calc(double z_cm, double z_max_cm, double SSD_cm,
                double mu_eff_per_cm);

/**
 * Tissue Phantom Ratio: TPR(z, z_ref) = D(z) / D(z_ref)
 *   TPR(z, z_ref) = TMR(z) / TMR(z_ref)
 *
 * Ref: Khan Ch.10, Eq.(10.20)
 */
double tpr_calc(double z_cm, double z_ref_cm, double z_max_cm,
                double mu_eff_per_cm);

/* ================================================================
 * L5: Monitor Unit Calculation
 * ================================================================ */

/**
 * Photon monitor unit calculation for isocentric setup.
 *
 *   MU = D_pres / (Ḋ'₀ × TMR × S_c × S_p × OAF × WF × TF × ISF)
 *
 * where:
 *   D_pres_Gy     — Prescribed dose per fraction (Gy)
 *   dose_rate_ref  — Reference dose rate, Ḋ'₀ (cGy/MU at d_max, 10×10, SAD)
 *   TMR            — Tissue maximum ratio at treatment depth
 *   Sc             — Collimator scatter factor
 *   Sp             — Phantom scatter factor
 *   OAF            — Off-axis factor
 *   WF             — Wedge factor
 *   TF             — Tray factor
 *   ISF            — Inverse square factor
 *
 * Ref: Khan Ch.12; AAPM TG-71
 */
double monitor_units_photon(double D_pres_Gy, double dose_rate_ref_cGy_per_MU,
                            double TMR, double Sc, double Sp,
                            double OAF, double WF, double TF, double ISF);

/**
 * Inverse square factor for extended SSD/SAD:
 *   ISF = [SAD / (SSD + d_max)]²
 */
double inverse_square_factor(double SAD_cm, double SSD_cm, double d_max_cm);

/**
 * Collimator scatter factor (Sc) empirical model.
 *   Sc ≈ 1 + a·(FS - 10) / 10   for FS in cm
 *
 * Ref: Khan Ch.10
 */
double collimator_scatter_factor(double field_size_cm, double a_coeff);

/**
 * Output factor (Scp = Sc × Sp) for photon beams.
 * Tabulated representative values at SAD setup.
 */
double output_factor_photon(double field_size_cm, double energy_MV);

#endif /* RADIATION_DOSIMETRY_H */
