/**
 * radiology_physics.h — Diagnostic Radiology and X-ray Physics API
 *
 * X-ray production, photon-matter interactions (photoelectric, Compton,
 * pair production), attenuation, beam quality, CT principles.
 *
 * References:
 *   - Bushberg, Seibert, Leidholdt & Boone, The Essential Physics of
 *     Medical Imaging (3rd Ed., 2012)
 *   - Johns & Cunningham, The Physics of Radiology (4th Ed., 1983)
 *   - Hounsfield (1973), Nobel Prize Lecture — Computed Tomography
 *   - NIST XCOM Photon Cross Sections Database
 *
 * Knowledge Coverage:
 *   L1 Definitions — HVL, TVL, HU, CT number, attenuation coefficients
 *   L4 Fundamental Laws — Beer-Lambert law, Klein-Nishina Compton formula
 *   L5 Algorithms — Beam hardening correction, effective energy, CT noise
 *   L6 Canonical — Standard CT dose index (CTDI), tube loading
 */

#ifndef RADIOLOGY_PHYSICS_H
#define RADIOLOGY_PHYSICS_H

#include "medical_physics.h"

/* ================================================================
 * L4: Exponential Attenuation (Beer-Lambert Law)
 * ================================================================ */

/**
 * Photon transmission through homogeneous medium:
 *
 *   I(x) = I₀ · exp(−μx)
 *
 * Broad-beam geometry with build-up factor B:
 *   I(x) = I₀ · B(μx, E) · exp(−μx)
 *
 * Ref: Beer (1852); Bushberg Ch.3, Eq.(3-1)
 */
double xray_attenuation(double I0, double mu_per_cm, double x_cm);

/**
 * Broad-beam transmission with build-up factor.
 *   I(x) = I₀ · B · exp(−μx)
 *
 * Build-up factor depends on beam energy and penetration depth.
 * Approximate Berger form: B = 1 + a·μx/(b + μx)
 */
double xray_attenuation_broad_beam(double I0, double mu_per_cm, double x_cm,
                                    double build_up_factor);

/**
 * Transmission factor: T = I/I₀ = exp(−μx)
 */
double transmission_factor(double mu_per_cm, double x_cm);

/* ================================================================
 * L1: Half-Value Layer and Tenth-Value Layer
 * ================================================================ */

/**
 * HVL = ln(2) / μ     ≈ 0.693 / μ
 * TVL = ln(10) / μ    ≈ 2.303 / μ
 *
 * The HVL is the most common beam quality specifier in diagnostic
 * radiology (mm Al for < 120 kVp, mm Cu for MV beams).
 *
 * Ref: Bushberg Ch.5; NCRP Report 147
 */
HalfValueLayer half_value_layer_calc(double mu_per_cm);

/**
 * Beam quality index from measured HVL (mm Al) vs kVp.
 *
 *   kVp ≈ a + b·ln(HVL_mm_Al)
 *
 * Ref: Trout, Kelley & Lucas, Radiology (1961)
 */
double beam_quality_from_HVL_mm_Al(double HVL_mm_Al);

/**
 * Linear attenuation coefficient from HVL:
 *   μ = ln(2) / HVL
 */
double mu_from_HVL(double HVL_cm);

/* ================================================================
 * L1: Mass Attenuation Coefficient
 * ================================================================ */

/**
 * Mass attenuation coefficient: (μ/ρ) = μ_linear / ρ  [cm²/g]
 *
 * The mass attenuation coefficient is approximately independent
 * of physical state and density for a given element.
 *
 * Ref: NIST XCOM; Bushberg Ch.3, Table 3-1
 */
double mass_attenuation_coefficient(double mu_per_cm, double rho_g_per_cm3);

/* ================================================================
 * L1: Hounsfield Unit / CT Number
 * ================================================================ */

/**
 * HU = 1000 × (μ_tissue − μ_water) / μ_water
 *
 * Standard HU ranges at clinical CT energies (~70 keV):
 *   Air:          −1000
 *   Lung:         −700 to −800
 *   Fat:          −100 to −50
 *   Water:          0
 *   CSF:           0 to 15
 *   White matter:  20 to 30
 *   Gray matter:   35 to 45
 *   Blood:         40 to 60
 *   Muscle:        40 to 60
 *   Trabecular bone: 100 to 300
 *   Cortical bone: 300 to 1900
 *
 * Ref: Hounsfield (1973); Bushberg Ch.10, Table 10-2
 */
HounsfieldUnit hounsfield_unit_calc(double mu_tissue_per_cm,
                                     double mu_water_per_cm);

/**
 * Convert HU back to linear attenuation coefficient:
 *   μ = μ_water × (1 + HU/1000)
 */
double mu_from_hounsfield(double HU, double mu_water_per_cm);

/* ================================================================
 * L4: Photon-Matter Interactions
 * ================================================================ */

/**
 * Photoelectric effect cross section (approximate):
 *
 *   τ ∝ Z^{4–5} / E^{3–4}    [cm²/g]
 *
 * Empirical fit for diagnostic energies:
 *   τ ≈ C_pe · (Z_eff)⁴ · E⁻³  [cm²/g per electron]
 *
 * Photoelectric effect dominates at low energies and high Z.
 * It produces characteristic x-rays (K-edge discontinuities).
 *
 * Ref: Bushberg Ch.3; NIST XCOM
 */
double photoelectric_mass_attenuation(double Z, double E_keV);

/**
 * Effective atomic number for a compound/mixture:
 *
 *   Z_eff = [Σ w_i Z_i^{3.5}]^{1/3.5}
 *
 * where w_i is the electron fraction fraction of element i.
 *
 * Ref: Mayneord (1937); Johns & Cunningham Ch.5
 */
double effective_atomic_number(const double Z[], const double weight_fraction[],
                               int n_elements);

/**
 * Compton scattering — Klein-Nishina differential cross section:
 *
 *   dσ/dΩ = (r_e²/2) · (k₀/k)² · (k₀/k + k/k₀ − sin²θ)
 *
 * where k₀ = incident photon energy, k = scattered photon energy.
 *
 * Energy of scattered photon:
 *   E' = E / [1 + (E/mₑc²)(1 − cos θ)]
 *
 * Ref: Klein & Nishina, Z. Physik (1929);
 *      Bushberg Ch.3, Eq.(3-17–3-20)
 */
double compton_scattered_energy_keV(double E_incident_keV, double theta_rad);

/**
 * Compton scattering angle from random number (Monte Carlo sampling).
 * Uses Kahn's rejection method for the Klein-Nishina distribution.
 *
 * Returns scattering angle θ in radians.
 */
double compton_sample_angle_kahn(double E_incident_keV, double rand_u1,
                                  double rand_u2);

/**
 * Energy transfer to electron in Compton scattering:
 *   E_e = E − E' = E · [(E/mₑc²)(1−cosθ)] / [1 + (E/mₑc²)(1−cosθ)]
 *
 * Ref: Bushberg Ch.3, Eq.(3.19)
 */
double compton_electron_energy_keV(double E_incident_keV, double theta_rad);

/**
 * Pair production cross section (approximate, per atom):
 *
 *   κ ∝ Z² · ln(E)   for E >> 1.022 MeV
 *
 * Threshold: E_γ ≥ 2mₑc² = 1.022 MeV
 *
 * Ref: Bushberg Ch.3; Evans, The Atomic Nucleus, Ch.21
 */
double pair_production_cross_section(double Z, double E_MeV);

/**
 * Coherent (Rayleigh) scattering cross section (approximate):
 *
 *   σ_R ∝ Z² / E²
 *
 * Important for low energies (<30 keV) and high Z materials.
 * No energy is deposited — only direction changes.
 *
 * Ref: NIST XCOM; Hubbell et al., JPCRD (1975)
 */
double rayleigh_scattering_cross_section(double Z, double E_keV);

/* ================================================================
 * L4: Total Attenuation and Interaction Probabilities
 * ================================================================ */

/**
 * Total mass attenuation coefficient:
 *   μ/ρ = τ + σ_C + κ + σ_R   (all in cm²/g)
 *
 * where τ = photoelectric, σ_C = Compton, κ = pair, σ_R = Rayleigh.
 *
 * Ref: NIST XCOM Database
 */
double total_mass_attenuation_water(double E_keV);

/**
 * Determine the dominant photon interaction at given Z and energy.
 *   E < 50 keV, high Z   → Photoelectric dominant
 *   50 keV < E < 10 MeV   → Compton dominant
 *   E > 10 MeV            → Pair dominant
 *
 * Ref: Bushberg Ch.3, Fig.3-4
 */
PhotonInteraction dominant_interaction(double Z, double E_keV);

/**
 * Probability of each interaction type given total attenuation.
 * Returns the fraction of interactions that are of each type:
 *   p_p = μ_pe/μ_total, p_c = μ_compton/μ_total, p_pp = μ_pair/μ_total
 */
void interaction_probabilities(double E_keV, double Z,
                               double *p_photo, double *p_compton,
                               double *p_pair);

/* ================================================================
 * L5: Beam Hardening
 * ================================================================ */

/**
 * Beam hardening: as a polyenergetic beam passes through material,
 * lower-energy photons are preferentially absorbed, increasing the
 * effective beam energy.
 *
 * Effective energy after thickness x:
 *   E_eff(x) ≈ E₀ · (1 + a·μ_low·x) / (1 + a·μ_high·x)
 *
 * where a is a beam-hardening coefficient.
 *
 * Ref: Johns & Cunningham Ch.12; Herman, CT (1979)
 */
double beam_hardening_effective_energy_keV(double E0_keV,
                                            double mu_low_keV,
                                            double mu_high_keV,
                                            double x_cm, double a_coeff);

/**
 * Water-based beam-hardening correction for CT.
 *
 * Simplified polynomial correction:
 *   μ_corrected = μ_measured + b·(μ_measured)²
 *
 * Ref: Brooks & Di Chiro, JCAT (1976)
 */
double beam_hardening_correction_HU(double HU_measured, double b_coeff);

/* ================================================================
 * L5: X-ray Tube Physics
 * ================================================================ */

/**
 * X-ray production efficiency (bremsstrahlung):
 *
 *   η ≈ k · Z · V  [fraction]
 *
 * k ≈ 10⁻⁹ for conventional x-ray tubes.
 * For tungsten (Z=74) at 100 kVp: η ≈ 0.74%
 *
 * Ref: Bushberg Ch.4; Kramers (1923)
 */
double xray_tube_efficiency(double Z_anode, double V_kVp);

/**
 * Heel effect: x-ray intensity varies with anode angle because
 * self-absorption is greater on the anode side.
 *
 *   I(θ) ∝ I₀ · exp(−μ · t(θ))
 *
 * where t(θ) is the effective anode thickness the x-ray must traverse.
 *
 * Ref: Bushberg Ch.4, Fig.4-13
 */
double heel_effect_intensity(double theta_deg, double anode_angle_deg,
                              double mu_anode_per_cm, double d_focal_cm);

/**
 * Focal spot magnification blur:
 *
 *   Blur = f · (M − 1) = f · (SID/SOD − 1)
 *
 * where f = focal spot size, M = magnification, SID = source-image dist,
 * SOD = source-object distance.
 *
 * Ref: Bushberg Ch.4
 */
double focal_spot_blur_mm(double focal_spot_mm, double SID_cm, double SOD_cm);

/* ================================================================
 * L6: Computed Tomography Dose Index (CTDI)
 * ================================================================ */

/**
 * CTDI₁₀₀ (mGy) — integral of dose profile over 100 mm:
 *
 *   CTDI₁₀₀ = (1/nT) ∫₋₅₀ₘₘ^{₅₀ₘₘ} D(z) dz
 *
 * where n = number of slices, T = nominal slice thickness (mm).
 *
 * Ref: AAPM Report 96; IEC 60601-2-44
 */
double ctdi_100_mGy(const double dose_profile_gy[], const double z_mm[],
                    int n_points, int n_slices, double slice_thickness_mm);

/**
 * Weighted CTDI (CTDI_w) for body imaging:
 *
 *   CTDI_w = (1/3) CTDI_center + (2/3) CTDI_periphery
 *
 * where CTDI_periphery is the average of 4 peripheral positions at
 * 1 cm depth in a standard 32-cm PMMA phantom.
 *
 * Ref: IEC 60601-2-44
 */
double ctdi_weighted_mGy(double ctdi_center, double ctdi_periphery);

/**
 * Volume CTDI:
 *
 *   CTDI_vol = CTDI_w / pitch
 *
 * Typical values: 10–80 mGy for adult abdomen, higher for pediatric.
 *
 * Ref: AAPM Report 96
 */
double ctdi_vol_mGy(double ctdi_w, double pitch);

/**
 * Dose-length product:
 *
 *   DLP = CTDI_vol · scan_length  [mGy·cm]
 *
 * Effective dose estimation: E ≈ k · DLP  [mSv]
 *  k_head=0.0023, k_chest=0.014, k_abdomen=0.015
 *
 * Ref: AAPM Report 96; ICRP Pub. 103
 */
double dose_length_product_mGy_cm(double ctdi_vol, double scan_length_cm);
double effective_dose_from_dlp_mSv(double DLP_mGy_cm, double k_factor);

/* ================================================================
 * L5: CT Image Quality and Noise
 * ================================================================ */

/**
 * CT noise (standard deviation in HU):
 *
 *   σ_HU ∝ 1/√(mAs) ∝ 1/√(N_photons)
 *
 * Empirical: σ ≈ k / √(mAs)
 *
 * Ref: Brooks & Di Chiro (1976); Bushberg Ch.10
 */
double ct_noise_hu(double mAs, double reference_noise_at_100mAs);

/**
 * CT contrast-detail relationship:
 *
 *   CNR² · detail_area · dose = constant
 *
 * This is the Rose model: a feature of area A and contrast C
 * can be detected when CNR ≥ k ≈ 3–5.
 *
 * Ref: Rose, JOSA (1948); Bushberg Ch.10
 */
double ct_contrast_detail_CNR(double contrast_percent, double detail_area_mm2,
                               double dose_mGy);

/* ================================================================
 * L5: Spectral CT — Dual-Energy Material Decomposition
 * ================================================================ */

/**
 * Dual-energy material decomposition (basis material method):
 *
 *   μ(E)_voxel = a₁·μ(E)_material₁ + a₂·μ(E)_material₂
 *
 * Solve for a₁, a₂ using low- and high-energy measurements:
 *
 *   H₁ = a₁ μ₁(E_L) + a₂ μ₂(E_L)  →  solve linear system
 *   H₂ = a₁ μ₁(E_H) + a₂ μ₂(E_H)
 *
 * Ref: Alvarez & Macovski, PMB (1976); Bushberg Ch.10
 */
int dual_energy_decomposition(double HU_low_energy, double HU_high_energy,
                              double mu1_low, double mu2_low,
                              double mu1_high, double mu2_high,
                              double *a1, double *a2);

#endif /* RADIOLOGY_PHYSICS_H */
