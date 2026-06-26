/**
 * nuclear_medicine.h — Nuclear Medicine Physics API
 *
 * Radioactive decay, activity, SPECT/PET imaging physics,
 * internal dosimetry (MIRD schema), and radiopharmaceutical kinetics.
 *
 * References:
 *   - Cherry, Sorenson & Phelps, Physics in Nuclear Medicine (4th Ed., 2012)
 *   - MIRD Pamphlet No. 21 — Generalized Schema for Radiopharmaceutical
 *     Dosimetry
 *   - ICRP Publications 30, 128
 *   - Phelps, PET: Physics, Instrumentation, and Scanners (2006)
 *
 * Knowledge Coverage:
 *   L1 Definitions — Radionuclide, activity, half-life, SUV
 *   L4 Fundamental Laws — Radioactive decay law, exponential statistics
 *   L5 Algorithms — MIRD internal dosimetry, PET coincidence timing
 *   L6 Canonical — Tc-99m generator, common SPECT/PET protocols
 */

#ifndef NUCLEAR_MEDICINE_H
#define NUCLEAR_MEDICINE_H

#include "medical_physics.h"

/* ================================================================
 * L4: Radioactive Decay Law
 * ================================================================ */

/**
 * Exponential decay of activity:
 *
 *   A(t) = A₀ · exp(−λ t)
 *
 * where λ = ln(2) / T₁/₂.
 *
 * Ref: Cherry Ch.4, Eq.(4.2)
 */
double radioactive_decay_activity(double A0_Bq, double lambda_per_s, double t_s);
double radioactive_decay_atoms(double N0, double lambda_per_s, double t_s);

/* ---- Decay constant from half-life ---- */
/**
 * λ = ln(2) / T₁/₂   [s⁻¹]
 *
 * Ref: Cherry Ch.4, Eq.(4.3)
 */
double decay_constant_from_half_life_s(double half_life_s);

/**
 * Activity: A = λ N   [Bq = decays/s]
 *
 * 1 Bq = 1 decay/s
 * 1 Ci = 3.7 × 10¹⁰ Bq
 *
 * Ref: Cherry Ch.4, Eq.(4.1)
 */
double activity_from_N_lambda(double N_atoms, double lambda_per_s);
double bq_to_ci(double Bq);
double ci_to_bq(double Ci);

/* ---- Cumulative activity (time-integrated activity) ---- */
/**
 * Ã = ∫₀ᵗ A(τ) dτ = (A₀/λ) · (1 − e^{−λt})
 *
 * For t → ∞:  Ã∞ = A₀ / λ = 1.44 · T₁/₂ · A₀
 *
 * Ref: Cherry Ch.17, Eq.(17.4)
 */
double cumulative_activity(double A0_Bq, double lambda_per_s, double t_s);

/* ================================================================
 * L1: Effective Half-Life
 * ================================================================ */

/**
 * Combined physical and biological decay:
 *
 *   1/T_eff = 1/T_physical + 1/T_biological
 *
 *   λ_eff = λ_physical + λ_biological
 *
 * Effective half-life is always shorter than either physical or
 * biological half-life individually.
 *
 * Ref: ICRP Pub. 30; Cherry Ch.17, Eq.(17.6)
 */
EffectiveDecay effective_half_life_calc(double T_physical_s,
                                         double T_biological_s);

/* ================================================================
 * L5: Radionuclide Generators (e.g., Mo-99 → Tc-99m)
 * ================================================================ */

/**
 * Activity of daughter nuclide in a generator (secular equilibrium):
 *
 *   A₂(t) = A₁(t) · λ₂/(λ₂ − λ₁) · (1 − e^{−(λ₂−λ₁)t})
 *
 * For typical Tc-99m generator:
 *   Mo-99: T½ = 66 h;   Tc-99m: T½ = 6.02 h
 *
 * Ref: Cherry Ch.5, Eq.(5.10–5.14)
 */
double daughter_activity_generator(double A0_parent_Bq,
                                   double lambda_parent, double lambda_daughter,
                                   double t_s, double branching_ratio);

/**
 * Maximum daughter activity occurs at:
 *   t_max = ln(λ₂ / λ₁) / (λ₂ − λ₁)
 */
double time_of_max_daughter_activity(double lambda_parent, double lambda_daughter);

/* ================================================================
 * L5: MIRD Internal Dosimetry
 * ================================================================ */

/**
 * Mean absorbed dose to target organ from source organ:
 *
 *   D(target ← source) = Ã_source × S(target ← source)
 *
 * where:
 *   Ã      — cumulated activity in source organ (Bq·s)
 *   S      — S-value = Σ_i Δ_i Φ_i / m_target  (Gy/Bq·s)
 *
 * Δ_i is the mean energy emitted per nuclear transition for
 * radiation type i, and Φ_i is the absorbed fraction.
 *
 * Ref: MIRD Pamphlet 21; Cherry Ch.17, Eq.(17.1–17.8)
 */
double mird_organ_dose_Gy(double cumulated_activity_Bq_s,
                          double S_value_Gy_per_Bq_s);

/**
 * S-value for photons (simplified isotropic model):
 *
 *   S = (Δ · Φ) / m_target
 *
 * where Δ = mean photon energy per decay (Gy·kg/Bq·s converted),
 * Φ = absorbed fraction (≈ 1 for non-penetrating, < 1 for penetrating).
 *
 * Ref: Cherry Ch.17
 */
double mird_S_value_photon(double energy_per_decay_MeV,
                           double absorbed_fraction,
                           double target_mass_kg);

/**
 * MIRD S-value for beta particles (non-penetrating radiation):
 *
 *   S_beta = (E_avg_beta_MeV × 1.602e-13) / m_target_kg
 *
 * Absorbed fraction Φ ≈ 1.0 for beta particles (local deposition).
 *
 * Ref: Cherry Ch.17, Table 17.2
 */
double mird_S_value_beta(double E_avg_beta_MeV, double target_mass_kg);

/**
 * Residence time in source organ:
 *
 *   τ = Ã / A_administered  [s]
 *
 * Ref: Cherry Ch.17, Eq.(17.5)
 */
double residence_time_s(double cumulated_activity_Bq_s,
                        double administered_activity_Bq);

/* ================================================================
 * L6: Standardized Uptake Value (SUV) — PET
 * ================================================================ */

/**
 * SUV = (measured activity / injected activity) × body_weight
 *
 *   SUV = A_voxel [Bq/mL] / (A_inj [Bq] / W [g]) ≈ g/mL
 *
 * Standard reference:
 *   SUV_max  — maximum voxel value in ROI
 *   SUV_peak — average of 1 cm³ sphere around max
 *   SUV_mean — average over ROI
 *
 * Typical values: liver SUV ≈ 2–3, tumor SUV > 2.5 cutoff
 *
 * Ref: Wahl et al., JNM (2009) PERCIST criteria
 */
double suv_calc(double measured_activity_Bq_per_ml,
                double injected_activity_Bq,
                double body_weight_kg);

/**
 * SUV corrected for lean body mass (SUL):
 *
 *   SUL = SUV × body_weight / lean_body_mass
 *
 * Lean body mass (male): LBM = 1.10 × W − 128 × (W/H)²
 * Lean body mass (female): LBM = 1.07 × W − 148 × (W/H)²
 *
 * Ref: Sugawara et al., Radiology (1999)
 */
double sul_calc(double suv, double body_weight_kg, double lean_body_mass_kg);
double lean_body_mass_male_kg(double weight_kg, double height_cm);
double lean_body_mass_female_kg(double weight_kg, double height_cm);

/* ================================================================
 * L5: PET Physics — Coincidence and Attenuation
 * ================================================================ */

/**
 * True coincidence rate in PET:
 *
 *   R_true = A · (Ω/4π) · ε² · exp(−μD)
 *
 * where:
 *   ε     — single detector efficiency
 *   Ω     — solid angle subtended by detector pair
 *   e^{-μD} — attenuation factor across patient diameter D
 *
 * Ref: Phelps, PET, Ch.4; Cherry Ch.18
 */
double pet_true_coincidence_rate(double activity_Bq,
                                  double geometric_efficiency,
                                  double detector_efficiency,
                                  double mu_per_cm, double diameter_cm);

/**
 * PET randoms rate (single photon coincidences):
 *
 *   R_rand = 2 · τ · (ε · A₁) · (ε · A₂)
 *
 * where τ is the coincidence timing window (~5 ns).
 *
 * Ref: Cherry Ch.18
 */
double pet_randoms_rate(double A1_Bq, double A2_Bq, double epsilon,
                        double timing_window_ns);

/**
 * Scatter fraction in PET:
 *
 *   SF = R_scatter / (R_true + R_scatter)
 *
 * Typical: SF ≈ 30–40% (2D), higher in 3D.
 *
 * Ref: Cherry Ch.18
 */
double pet_scatter_fraction(double R_trues, double R_scatter);

/**
 * Noise-equivalent count rate (NECR) for PET image quality:
 *
 *   NECR = R_true² / (R_true + R_scatter + k·R_randoms)
 *
 * NECR peaks at an optimal injected dose.
 *
 * Ref: Strother et al., IEEE TNS (1990); Cherry Ch.18
 */
double pet_NECR(double R_true, double R_scatter, double R_randoms, double k);

/* ================================================================
 * L6: Typical SPECT and PET Radiopharmaceuticals
 * ================================================================ */

/* Common SPECT isotopes */
#define TC99M_HALF_LIFE_S (6.0067 * 3600.0)    /* 6.0067 h */
#define I131_HALF_LIFE_S  (8.0252 * 86400.0)   /* 8.03 d */
#define I123_HALF_LIFE_S  (13.22 * 3600.0)     /* 13.22 h */
#define IN111_HALF_LIFE_S (2.8047 * 86400.0)   /* 2.80 d */
#define TL201_HALF_LIFE_S (3.04 * 86400.0)     /* 3.04 d */

/* Common PET isotopes */
#define F18_HALF_LIFE_S   (109.77 * 60.0)      /* 109.77 min */
#define C11_HALF_LIFE_S   (20.364 * 60.0)      /* 20.4 min */
#define N13_HALF_LIFE_S   (9.965 * 60.0)       /* 10.0 min */
#define O15_HALF_LIFE_S   (122.24)             /* 122.24 s */
#define GA68_HALF_LIFE_S  (67.71 * 60.0)       /* 67.7 min */
#define RB82_HALF_LIFE_S  (75.0)               /* 75 s */

/**
 * Calculate administered activity for a PET scan given patient weight.
 *
 * Typical: F-18 FDG: 370–555 MBq (10–15 mCi) for 70 kg patient
 *         ≈ 5.3 MBq/kg
 *
 * Ref: SNMMI/EANM Procedure Guidelines
 */
double pet_administered_activity_MBq(double weight_kg,
                                     double activity_per_kg_MBq_per_kg);

#endif /* NUCLEAR_MEDICINE_H */
