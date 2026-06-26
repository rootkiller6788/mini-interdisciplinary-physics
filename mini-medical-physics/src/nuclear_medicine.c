/**
 * nuclear_medicine.c — Nuclear Medicine and Molecular Imaging Physics
 *
 * Implements: radioactive decay law, activity calculations,
 * effective half-life, radionuclide generator kinetics (Mo-99/Tc-99m),
 * MIRD internal dosimetry, SUV/SUL for PET, coincidence detection.
 *
 * References:
 *   - Cherry, Sorenson & Phelps, Physics in Nuclear Medicine (4th Ed., 2012)
 *   - MIRD Pamphlet No. 21 (SNMMI, 2012)
 *   - ICRP Publications 30, 128
 *   - Phelps, PET: Physics, Instrumentation, and Scanners (2006)
 *
 * Knowledge Coverage:
 *   L1 Definitions — Radionuclide, EffectiveDecay, PET/SPECT metrics
 *   L4 Fundamental Laws — Radioactive decay, generator equilibrium
 *   L5 Algorithms — MIRD organ dosimetry, NECR analysis
 *   L7 Applications — PET/CT administered activity, SUV quantification
 */

#include "nuclear_medicine.h"
#include <stdio.h>

/* ================================================================
 * L4: Radioactive Decay Law
 * ================================================================ */

double radioactive_decay_activity(double A0_Bq, double lambda_per_s, double t_s) {
    /* A(t) = A₀ · e^{−λt}
     * Ref: Cherry Ch.4, Eq.(4.2)
     */
    return A0_Bq * exp(-lambda_per_s * t_s);
}

double radioactive_decay_atoms(double N0, double lambda_per_s, double t_s) {
    /* N(t) = N₀ · e^{−λt}
     * Ref: Cherry Ch.4, Eq.(4.1)
     */
    return N0 * exp(-lambda_per_s * t_s);
}

double decay_constant_from_half_life_s(double half_life_s) {
    /* λ = ln(2) / T₁/₂
     * Ref: Cherry Ch.4, Eq.(4.3)
     */
    if (half_life_s <= 0.0) return INFINITY;
    return log(2.0) / half_life_s;
}

double activity_from_N_lambda(double N_atoms, double lambda_per_s) {
    /* A = λ N
     * Ref: Cherry Ch.4, Eq.(4.1)
     */
    return N_atoms * lambda_per_s;
}

double bq_to_ci(double Bq) {
    /* 1 Ci = 3.7 × 10¹⁰ Bq */
    return Bq / 3.7e10;
}

double ci_to_bq(double Ci) {
    return Ci * 3.7e10;
}

double cumulative_activity(double A0_Bq, double lambda_per_s, double t_s) {
    /* Ã = ∫₀ᵗ A(τ) dτ = (A₀/λ) · (1 − e^{−λt})
     *
     * For infinite time: Ã∞ = A₀/λ = 1.44 × T₁/₂ × A₀
     *
     * Ref: Cherry Ch.17, Eq.(17.4)
     */
    if (lambda_per_s <= 0.0) return A0_Bq * t_s; /* stable, linear accumulation */
    return (A0_Bq / lambda_per_s) * (1.0 - exp(-lambda_per_s * t_s));
}

/* ================================================================
 * L1: Effective Half-Life
 * ================================================================ */

EffectiveDecay effective_half_life_calc(double T_physical_s,
                                         double T_biological_s) {
    /* 1/T_eff = 1/T_physical + 1/T_biological
     *
     * T_eff is always shorter than either component.
     * When T_biological >> T_physical: T_eff ≈ T_physical
     * When T_physical >> T_biological: T_eff ≈ T_biological
     *
     * Ref: ICRP Pub. 30; Cherry Ch.17, Eq.(17.6)
     */
    EffectiveDecay ed;
    ed.T_physical_s = T_physical_s;
    ed.T_biological_s = T_biological_s;

    if (T_physical_s <= 0.0 && T_biological_s <= 0.0) {
        ed.T_eff_s = 0.0;
        ed.lambda_eff = INFINITY;
        return ed;
    }
    if (T_physical_s <= 0.0) {
        ed.T_eff_s = T_biological_s;
        ed.lambda_eff = log(2.0) / T_biological_s;
        return ed;
    }
    if (T_biological_s <= 0.0) {
        ed.T_eff_s = T_physical_s;
        ed.lambda_eff = log(2.0) / T_physical_s;
        return ed;
    }

    ed.T_eff_s = 1.0 / (1.0 / T_physical_s + 1.0 / T_biological_s);
    ed.lambda_eff = log(2.0) / ed.T_eff_s;
    return ed;
}

/* ================================================================
 * L5: Radionuclide Generator — Mo-99 → Tc-99m
 * ================================================================ */

double daughter_activity_generator(double A0_parent_Bq,
                                   double lambda_parent, double lambda_daughter,
                                   double t_s, double branching_ratio) {
    /* Bateman equation for daughter activity in a generator:
     *
     * A_d(t) = A_p(0) × {λ_d / (λ_d − λ_p)} ×
     *          (e^{−λ_p t} − e^{−λ_d t}) × BR
     *
     * where BR is the branching ratio of parent decay to this daughter.
     *
     * For Mo-99 (T½=66 h, λ_p=0.0105 h⁻¹) → Tc-99m (T½=6 h, λ_d=0.1155 h⁻¹):
     * λ_d >> λ_p, transient equilibrium after ~4 daughter half-lives (~24 h).
     *
     * At equilibrium: A_d ≈ A_p × λ_d/(λ_d−λ_p) × BR  (slightly exceeds parent).
     *
     * Ref: Cherry Ch.5, Eq.(5.10–5.14)
     */
    double diff = lambda_daughter - lambda_parent;
    if (fabs(diff) < 1e-30) {
        /* Equal decay constants (secular equilibrium or identical isotopes) */
        return A0_parent_Bq * lambda_daughter * t_s
               * exp(-lambda_parent * t_s) * branching_ratio;
    }
    double parent_term = exp(-lambda_parent * t_s);
    double daughter_term = exp(-lambda_daughter * t_s);
    return A0_parent_Bq * (lambda_daughter / diff)
           * (parent_term - daughter_term) * branching_ratio;
}

double time_of_max_daughter_activity(double lambda_parent, double lambda_daughter) {
    /* t_max = ln(λ_d / λ_p) / (λ_d − λ_p)
     *
     * For Mo-99/Tc-99m: t_max ≈ 23.3 hours after elution.
     *
     * Ref: Cherry Ch.5, Eq.(5.16)
     */
    double diff = lambda_daughter - lambda_parent;
    if (fabs(diff) < 1e-30) return 0.0;
    double ratio = lambda_daughter / lambda_parent;
    if (ratio <= 0.0) return 0.0;
    return log(ratio) / diff;
}

/* ================================================================
 * L5: MIRD Internal Dosimetry
 * ================================================================ */

double mird_organ_dose_Gy(double cumulated_activity_Bq_s,
                          double S_value_Gy_per_Bq_s) {
    /* D(target ← source) = Ã × S  [Gy]
     *
     * This is the fundamental MIRD dose equation.
     *
     * Ref: MIRD Pamphlet 21, Eq.(2); Cherry Ch.17, Eq.(17.3)
     */
    return cumulated_activity_Bq_s * S_value_Gy_per_Bq_s;
}

double mird_S_value_photon(double energy_per_decay_MeV,
                           double absorbed_fraction,
                           double target_mass_kg) {
    /* S = (Δ · Φ) / m_target  [Gy/Bq·s]
     *
     * Δ = E_avg × 1.602×10⁻¹³ J/MeV × 1 Gy/(J/kg)
     *   = E_avg_MeV × 1.602×10⁻¹³  [Gy·kg/Bq·s]
     *
     * Ref: Cherry Ch.17, Eq.(17.7–17.9)
     */
    if (target_mass_kg <= 0.0) return INFINITY;
    double delta_Gy_kg_per_decay = energy_per_decay_MeV * 1.602176634e-13;
    return delta_Gy_kg_per_decay * absorbed_fraction / target_mass_kg;
}

double mird_S_value_beta(double E_avg_beta_MeV, double target_mass_kg) {
    /* S_beta = E_avg / m_target  (absorbed fraction Φ ≈ 1.0)
     *
     * Beta particles deposit energy locally (range << organ dimensions
     * for most beta emitters).
     *
     * Ref: Cherry Ch.17, Table 17.2
     */
    if (target_mass_kg <= 0.0) return INFINITY;
    double delta_Gy_kg_per_decay = E_avg_beta_MeV * 1.602176634e-13;
    return delta_Gy_kg_per_decay / target_mass_kg;
}

double residence_time_s(double cumulated_activity_Bq_s,
                        double administered_activity_Bq) {
    /* τ = Ã / A₀  [s]
     *
     * The residence time is the effective time the radiopharmaceutical
     * resides in the source organ, normalized to administered activity.
     *
     * For pure physical decay without biological elimination:
     *   τ = 1.44 × T₁/₂  (in seconds)
     *
     * Ref: Cherry Ch.17, Eq.(17.5)
     */
    if (administered_activity_Bq <= 0.0) return 0.0;
    return cumulated_activity_Bq_s / administered_activity_Bq;
}

/* ================================================================
 * L6: Standardized Uptake Value (SUV) — PET
 * ================================================================ */

double suv_calc(double measured_activity_Bq_per_ml,
                double injected_activity_Bq,
                double body_weight_kg) {
    /* SUV = A_m / (A_inj / W_body)
     *     = A_m [Bq/mL] × W_body [g] / A_inj [Bq]
     *
     * Since tissue density ≈ 1 g/mL, Bq/mL ≈ Bq/g.
     * W_body in grams: multiply kg by 1000.
     *
     * For a uniform distribution: SUV ≈ 1.0 g/mL.
     * SUV > 2.5–3.0 is often used as a threshold for malignancy (F-18 FDG).
     *
     * Ref: Wahl et al., JNM (2009), PERCIST 1.0
     */
    if (injected_activity_Bq <= 0.0 || body_weight_kg <= 0.0) return 0.0;
    double body_weight_g = body_weight_kg * 1000.0;
    return measured_activity_Bq_per_ml * body_weight_g / injected_activity_Bq;
}

double sul_calc(double suv, double body_weight_kg, double lean_body_mass_kg) {
    /* SUL = SUV × body_weight / lean_body_mass
     *
     * SUL corrects for the fact that FDG uptake in fat is lower than
     * in lean tissue, reducing body weight dependence.
     *
     * Ref: Sugawara et al., Radiology 213:521 (1999)
     */
    if (lean_body_mass_kg <= 0.0) return suv;
    return suv * body_weight_kg / lean_body_mass_kg;
}

double lean_body_mass_male_kg(double weight_kg, double height_cm) {
    /* James formula for lean body mass (male):
     * LBM = 1.10 × W − 128 × (W/H)²
     *
     * Ref: James, Research on Obesity (1976)
     */
    double W_over_H = weight_kg / height_cm;
    return 1.10 * weight_kg - 128.0 * W_over_H * W_over_H;
}

double lean_body_mass_female_kg(double weight_kg, double height_cm) {
    /* James formula for lean body mass (female):
     * LBM = 1.07 × W − 148 × (W/H)²
     */
    double W_over_H = weight_kg / height_cm;
    return 1.07 * weight_kg - 148.0 * W_over_H * W_over_H;
}

/* ================================================================
 * L5: PET Detection Physics
 * ================================================================ */

double pet_true_coincidence_rate(double activity_Bq,
                                  double geometric_efficiency,
                                  double detector_efficiency,
                                  double mu_per_cm, double diameter_cm) {
    /* True coincidence rate in a PET scanner:
     *
     * R_true = A · (Ω/4π) · ε² · e^{−μD}
     *
     * where:
     *   A      — activity in the FOV (Bq)
     *   Ω      — solid angle subtended by detector ring
     *   ε      — single-photon detection efficiency
     *   e^{−μD} — total attenuation through patient
     *
     * Ω/4π ≈ 0.5–0.8 for a modern PET ring.
     * ε ≈ 0.3–0.5 for LSO/LYSO detectors.
     *
     * Ref: Phelps, PET, Ch.4; Cherry Ch.18
     */
    return activity_Bq * geometric_efficiency
           * detector_efficiency * detector_efficiency
           * exp(-mu_per_cm * diameter_cm);
}

double pet_randoms_rate(double A1_Bq, double A2_Bq, double epsilon,
                        double timing_window_ns) {
    /* Random (accidental) coincidence rate:
     *
     * R_rand = 2τ · (εA₁) · (εA₂)  =  2τ · R_singles₁ · R_singles₂
     *
     * where τ is the coincidence timing window (~3–6 ns).
     *
     * Randoms increase quadratically with activity, dominating at
     * high injected doses. This is a primary limitation in 3D PET.
     *
     * Ref: Cherry Ch.18, Eq.(18.13); Phelps Ch.4
     */
    double tau_s = timing_window_ns * 1e-9;
    double R_s1 = epsilon * A1_Bq;
    double R_s2 = epsilon * A2_Bq;
    return 2.0 * tau_s * R_s1 * R_s2;
}

double pet_scatter_fraction(double R_trues, double R_scatter) {
    /* SF = R_scatter / (R_true + R_scatter)
     *
     * Scatter in PET arises primarily from Compton scattering of
     * annihilation photons within the patient.
     *
     * Typical SF: 30–50% in 3D PET without scatter correction.
     *
     * Ref: Cherry Ch.18
     */
    double total = R_trues + R_scatter;
    if (total <= 0.0) return 0.0;
    return R_scatter / total;
}

double pet_NECR(double R_true, double R_scatter, double R_randoms, double k) {
    /* Noise-Equivalent Count Rate:
     *
     * NECR = R_true² / (R_true + R_scatter + k·R_randoms)
     *
     * k depends on randoms correction method:
     *   k = 1 for noiseless randoms correction
     *   k = 2 for online subtraction (delayed window)
     *
     * NECR is the primary image quality metric for PET.
     * The peak NECR determines the optimal injected dose.
     *
     * Ref: Strother et al., IEEE TNS 37:783 (1990); Cherry Ch.18
     */
    double denom = R_true + R_scatter + k * R_randoms;
    if (denom <= 0.0) return 0.0;
    return R_true * R_true / denom;
}

/* ================================================================
 * L7: PET Administered Activity
 * ================================================================ */

double pet_administered_activity_MBq(double weight_kg,
                                     double activity_per_kg_MBq_per_kg) {
    /* Typical administered activities:
     *   F-18 FDG whole-body: ~3.7–5.5 MBq/kg (0.1–0.15 mCi/kg)
     *   F-18 FDG brain:      ~185–370 MBq (5–10 mCi)
     *
     * For a 70 kg patient at 5.18 MBq/kg:
     *   A = 362.6 MBq ≈ 9.8 mCi
     *
     * Ref: SNMMI/EANM Procedure Guidelines for Tumor Imaging
     */
    return weight_kg * activity_per_kg_MBq_per_kg;
}

/* ================================================================
 * L5: Gamma Camera Sensitivity (SPECT)
 * ================================================================ */

double gamma_camera_sensitivity_cps_per_MBq(double geometric_eff,
                                              double detector_eff,
                                              double energy_window_eff,
                                              double collimator_eff) {
    /* System sensitivity for planar/SPECT gamma camera:
     *
     * S = G × ε_det × ε_energy × ε_coll  [cps/MBq]
     *
     * Typical: ~100–200 cps/MBq for Tc-99m with LEHR collimator.
     *
     * Ref: Cherry Ch.13–14
     */
    return 1e6 * geometric_eff * detector_eff
           * energy_window_eff * collimator_eff;
}

/* ================================================================
 * L5: SPECT Attenuation Correction (Chang method)
 * ================================================================ */

double chang_attenuation_factor(int n_projections,
                                 const double mu_estimates[],
                                 int n_pixels) {
    /* Chang's first-order attenuation correction factor:
     *
     * C(x,y) = (1/N) · Σ_{i=1}^N  exp(μ · L_i(x,y,θ_i))
     *
     * where L_i is the path length from pixel (x,y) to the detector
     * at projection angle θ_i.
     *
     * Simplified: C ≈ exp(μ · L_avg) for approximately circular
     * body cross-section.
     *
     * Ref: Chang, IEEE TNS 25:638 (1978); Cherry Ch.15
     */
    if (n_projections <= 0) return 1.0;
    double sum = 0.0;
    int i;
    for (i = 0; i < n_projections; i++) {
        if (mu_estimates[i] > 0.0) {
            sum += exp(mu_estimates[i]);
        }
    }
    return sum / (double)n_projections;
}
