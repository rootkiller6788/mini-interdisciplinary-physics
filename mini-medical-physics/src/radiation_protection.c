/**
 * radiation_protection.c — Radiation Protection and Shielding Physics
 *
 * Implements: shielding calculations (HVL/TVL method), ALARA dose
 * constraints, inverse square law, workload/shielding for diagnostic
 * and therapy facilities, barrier design (NCRP 147/151), and skyshine.
 *
 * References:
 *   - NCRP Report 147: Structural Shielding Design for Medical X-ray
 *     Imaging Facilities (2004)
 *   - NCRP Report 151: Structural Shielding Design for Megavoltage
 *     Radiotherapy Facilities (2005)
 *   - ICRP Publication 103 (2007), Publication 60 (1990)
 *   - Bushberg Ch.23 — Radiation Protection
 *
 * Knowledge Coverage:
 *   L1 Definitions — HalfValueLayer, occupancy, workload, use factor
 *   L4 Fundamental Laws — Inverse square law, exponential shielding
 *   L5 Algorithms — Barrier thickness, scatter fractions, skyshine
 *   L7 Applications — Facility shielding design, dose constraint calc
 */

#include "medical_physics.h"
#include "radiology_physics.h"
#include <stdio.h>

/* ================================================================
 * L4: Shielding with HVL/TVL Method
 * ================================================================ */

double shielding_transmission_hvl(double thickness_cm, double HVL_cm) {
    /* T = (1/2)^{x/HVL} = e^{−ln(2)·x/HVL} = e^{-μx}
     *
     * Number of HVLs required for attenuation factor T:
     *   n_HVL = log₂(1/T) = −log₂(T) = log₁₀(1/T) / log₁₀(2)
     *
     * Ref: Bushberg Ch.23; NCRP Report 147, Eq.(2.1)
     */
    if (HVL_cm <= 0.0) return 0.0;
    return pow(0.5, thickness_cm / HVL_cm);
}

double shielding_transmission_tvl(double thickness_cm, double TVL_cm) {
    /* T = (1/10)^{x/TVL} = 10^{-x/TVL}
     *
     * TVL = ln(10)/μ ≈ 2.303/μ ≈ 3.32 × HVL
     */
    if (TVL_cm <= 0.0) return 0.0;
    return pow(0.1, thickness_cm / TVL_cm);
}

double required_thickness_hvl(double transmission_factor, double HVL_cm) {
    /* x = HVL × log₂(1/T) = HVL × ln(1/T)/ln(2)
     *
     * Required barrier thickness to achieve transmission T.
     */
    if (transmission_factor <= 0.0) return INFINITY;
    if (transmission_factor >= 1.0) return 0.0;
    return HVL_cm * log(1.0 / transmission_factor) / log(2.0);
}

double required_thickness_tvl(double transmission_factor, double TVL_cm) {
    /* x = TVL × log₁₀(1/T)
     */
    if (transmission_factor <= 0.0) return INFINITY;
    if (transmission_factor >= 1.0) return 0.0;
    return TVL_cm * log10(1.0 / transmission_factor);
}

/* ================================================================
 * L1: Half-Value Layer for Common Shielding Materials
 * ================================================================ */

double hvl_shielding_material_mm(ShieldingMaterial material, double kVp) {
    /* HVL for common shielding materials at diagnostic kVp.
     *
     * Values in mm for 100 kVp (typical):
     *   Lead:     0.25 mm
     *   Concrete: 15 mm (standard density)
     *   Aluminum: 8 mm
     *   Copper:   2.5 mm
     *
     * HVL energy dependence is strong for low energies:
     *   Lead HVL at 50 kVp ≈ 0.06 mm
     *   Lead HVL at 150 kVp ≈ 0.35 mm
     *
     * Ref: NCRP Report 147, Tables 4.4–4.8; Bushberg Ch.23, Table 23-4
     */
    double base_hvl, energy_power;
    switch (material) {
        case SHIELD_LEAD:
            base_hvl = 0.16;
            energy_power = 0.5; /* HVL ∝ kVp^0.5 */
            break;
        case SHIELD_CONCRETE:
            base_hvl = 10.0;
            energy_power = 0.8;
            break;
        case SHIELD_ALUMINUM:
            base_hvl = 5.0;
            energy_power = 0.7;
            break;
        case SHIELD_COPPER:
            base_hvl = 1.5;
            energy_power = 0.6;
            break;
        case SHIELD_TUNGSTEN:
            base_hvl = 0.12;
            energy_power = 0.5;
            break;
        default:
            return 1.0;
    }
    return base_hvl * pow(kVp / 100.0, energy_power);
}

/* ================================================================
 * L4: Inverse Square Law
 * ================================================================ */

double dose_at_distance(double dose_ref, double dist_ref, double dist) {
    /* D₂ = D₁ × (d₁/d₂)²
     *
     * The dose rate decreases with the square of the distance
     * from a point source.
     *
     * Ref: Bushberg Ch.23, Eq.(23.3)
     */
    if (dist <= 0.0) return INFINITY;
    double ratio = dist_ref / dist;
    return dose_ref * ratio * ratio;
}

double dose_rate_from_activity(double activity_MBq, double gamma_constant,
                                double distance_cm) {
    /* Dose rate from a gamma-emitting source:
     *
     * Ḋ = Γ × A / d²  [μSv/h or mR/h depending on Γ units]
     *
     * Gamma constants (μSv·m²/GBq·h):
     *   Tc-99m:  Γ ≈ 0.02
     *   I-131:   Γ ≈ 0.07
     *   F-18:    Γ ≈ 0.16
     *   Co-60:   Γ ≈ 0.35
     *   Cs-137:  Γ ≈ 0.09
     *
     * Ref: Bushberg Ch.23; UNSCEAR 2000
     */
    if (distance_cm <= 0.0) return INFINITY;
    double distance_m = distance_cm * 0.01;
    return gamma_constant * (activity_MBq * 1e-3) /* GBq */
           / (distance_m * distance_m);
}

/* ================================================================
 * L5: Occupancy, Workload, and Use Factor
 * ================================================================ */

/**
 * Occupancy factor T:
 *   T = 1.0 for full occupancy (nurses' station, offices)
 *   T = 0.5 for partial occupancy (corridors)
 *   T = 0.05–0.1 for occasional occupancy (stairwells, outside)
 *
 * Annual dose limit for public: 1 mSv/year (ICRP 103).
 * Annual dose constraint for controlled: 20 mSv/year averaged over 5 years.
 *
 * Ref: NCRP Report 147, Table 2.1
 */
double occupancy_factor_calc(double hours_per_day) {
    /* T ≈ hours_per_day / 24
     * Design occupancy factors from NCRP 147.
     */
    if (hours_per_day >= 20.0) return 1.0;
    if (hours_per_day >= 10.0) return 0.5;
    if (hours_per_day >= 4.0)  return 0.25;
    if (hours_per_day >= 1.0)  return 0.1;
    return 0.05;
}

/* ================================================================
 * L5: Barrier Design — Primary and Secondary
 * ================================================================ */

double primary_barrier_transmission(double P_mSv_per_week,
                                     double W_mA_min_per_week,
                                     double U, double T,
                                     double distance_m) {
    /* Required barrier transmission for primary beam:
     *
     * B = P × d² / (W × U × T)
     *
     * P: weekly dose limit (mSv/wk)
     * W: weekly workload (mA·min/wk)
     * U: use factor (fraction of time beam points at barrier)
     * T: occupancy factor
     * d: distance from source to protected area (m)
     *
     * Ref: NCRP Report 147, Eq.(2.2); NCRP 151, Eq.(3.1)
     */
    if (W_mA_min_per_week <= 0.0 || U <= 0.0 || T <= 0.0) return INFINITY;
    return P_mSv_per_week * distance_m * distance_m / (W_mA_min_per_week * U * T);
}

double secondary_barrier_transmission(double P_mSv_per_week,
                                       double W_mA_min_per_week,
                                       double U, double T,
                                       double distance_m,
                                       double leakage_fraction) {
    /* Secondary barrier for leakage and scatter radiation.
     * Modified from primary to account for leakage fraction.
     *
     * Ref: NCRP Report 147, Eq.(4.23–4.24)
     */
    if (W_mA_min_per_week <= 0.0 || U <= 0.0 || T <= 0.0) return INFINITY;
    return P_mSv_per_week * distance_m * distance_m /
           (W_mA_min_per_week * U * T * leakage_fraction);
}

double barrier_thickness_from_transmission(double B, double mu_per_mm) {
    /* x = −ln(B) / μ  [mm]
     * using narrow-beam (exponential) attenuation.
     *
     * For broad-beam conditions, the first TVL (TVL₁) and
     * equilibrium TVL (TVL_eq) method is preferred.
     *
     * Ref: NCRP Report 147, Section 4.3
     */
    if (mu_per_mm <= 0.0) return INFINITY;
    if (B <= 0.0) return INFINITY;
    if (B >= 1.0) return 0.0;
    return -log(B) / mu_per_mm;
}

/* ================================================================
 * L5: Scatter Fraction for X-ray/CT
 * ================================================================ */

double scatter_primary_ratio_3mm(double field_size_cm, double kVp) {
    /* Scatter-to-primary ratio (SPR) at the patient surface.
     *
     * Approximate: SPR ≈ a × field_area^0.5
     *
     * For 100 kVp: SPR ≈ 2–4 at 30×30 cm² field.
     *
     * Ref: Boone & Seibert, Med Phys 27:1292 (2000);
     *      NCRP Report 147, Section 4.4
     */
    if (field_size_cm <= 0.0) return 0.0;
    double a = 0.1 * pow(kVp / 100.0, 0.5);
    return a * sqrt(field_size_cm * field_size_cm);
}

double scatter_fraction_at_distance(double scatter_at_patient,
                                     double FOV_cm2, double distance_cm) {
    /* Scatter radiation at a given distance from the patient:
     *
     *   S = a · FOV / d²
     *
     * Ref: NCRP Report 147, Eq.(4.18)
     */
    if (distance_cm <= 0.0) return INFINITY;
    return scatter_at_patient * FOV_cm2 / (distance_cm * distance_cm);
}

/* ================================================================
 * L5: Skyshine Radiation
 * ================================================================ */

double skyshine_dose_rate(double D0_uSv_per_h, double d1_m, double d2_m) {
    /* Skyshine: radiation that scatters off the air and reaches
     * areas not in direct line-of-sight of the source.
     *
     * Ḋ_sky ≈ Ḋ₀ × (d₁ / d₂)² × e^{−μ_air(d₂−d₁)}
     *
     * For MV therapy: skyshine can be significant at distances
     * > 10 m from the facility.
     *
     * Ref: NCRP Report 151, Section 5.6; McGinley (2002)
     */
    if (d2_m <= 0.0) return INFINITY;
    double air_attenuation = exp(-0.0057 * (d2_m - d1_m)); /* μ_air at MV ≈ 0.0057 m⁻¹ */
    return D0_uSv_per_h * (d1_m / d2_m) * air_attenuation;
}

/* ================================================================
 * L5: ALARA Dose Constraints and Optimization
 * ================================================================ */

double alara_annual_dose_constraint_mSv(double annual_limit_mSv,
                                         double fraction) {
    /* ALARA (As Low As Reasonably Achievable) dose constraint:
     *
     * P_ALARA = fraction × annual_limit
     *
     * Typical fractions:
     *   Public: 0.3 × 1 mSv/yr = 0.3 mSv/yr
     *   Staff:  0.3 × 20 mSv/yr = 6 mSv/yr
     *
     * Ref: ICRP Pub. 103; NCRP Report 147
     */
    return annual_limit_mSv * fraction;
}

double cumulative_dose_remaining_mSv(double annual_limit_mSv,
                                      double dose_so_far_mSv,
                                      int month) {
    /* Remaining allowable dose for the year:
     *
     * D_remaining = D_limit × (12 − month) / 12
     *
     * This uses a simple monthly prorating approach for
     * managing cumulative dose.
     *
     * Ref: ICRP Pub. 103
     */
    if (month < 1 || month > 12) month = 6; /* default mid-year */
    double remaining = annual_limit_mSv * (12.0 - month) / 12.0
                       - dose_so_far_mSv;
    return (remaining < 0.0) ? 0.0 : remaining;
}

/* ================================================================
 * L7: CT Shielded Room Design
 * ================================================================ */

double ct_room_weekly_workload_mA_min(double patients_per_week,
                                       double mAs_per_scan,
                                       double slices_per_scan,
                                       double rotation_time_s) {
    /* Weekly workload for CT:
     *
     * W = N_patients × mAs_per_scan / (60 s/min) × number_of_scans
     *
     * The workload is expressed in mA·min/week, consistent with
     * the NCRP 147 formalism.
     *
     * Ref: NCRP Report 147, Appendix C
     */
    return patients_per_week * mAs_per_scan * slices_per_scan
           * rotation_time_s / 60.0;
}

double ct_isodose_contour_mGy(double ctdi_vol, double distance_cm,
                               double scan_length_cm) {
    /* Approximate scatter isodose contour for CT:
     *
     * D(z, r) ≈ CTDI_vol × L_scan / (r² + (z/2)²) × scatter_factor
     *
     * At distances beyond 2 m, scatter dose from CT is usually
     * negligible (<0.01 mGy/week).
     *
     * Ref: NCRP Report 147, Appendix C
     */
    if (distance_cm <= 0.0) return INFINITY;
    double z_half = scan_length_cm * 0.5;
    return ctdi_vol * scan_length_cm * 0.1
           / (distance_cm * distance_cm + z_half * z_half);
}

/* ================================================================
 * L5: Personal Protective Equipment (Lead Apron)
 * ================================================================ */

double lead_apron_attenuation(double lead_thickness_mm_Pb,
                               double kVp) {
    /* Attenuation provided by a lead apron:
     *
     *   T = e^{−μ_Pb · x}  at effective beam energy
     *
     * 0.25 mm Pb at 100 kVp: ~95% attenuation
     * 0.50 mm Pb at 100 kVp: ~99% attenuation
     *
     * Ref: Bushberg Ch.23, Table 23-6
     */
    double mu_per_mm = log(2.0) / hvl_shielding_material_mm(SHIELD_LEAD, kVp);
    return 1.0 - exp(-mu_per_mm * lead_thickness_mm_Pb);
}

/* ================================================================
 * L7: Radiopharmaceutical Therapy Dose Constraint
 * ================================================================ */

double radiopharm_therapy_release_criteria(double retained_activity_MBq,
                                            double release_limit_MBq,
                                            double dose_rate_at_1m_uSv_per_h) {
    /* ICRP and IAEA release criteria for radiopharmaceutical therapy
     * patients: dose rate at 1 m from patient must be < threshold
     * (e.g., 5 μSv/h in EU, 7 μSv/h in USA) or retained activity
     * below specified limits.
     *
     * Example limits for I-131:
     *   Release if retained activity < 1100 MBq (30 mCi) or
     *   dose rate at 1 m < 7 μSv/h (USA, NRC).
     *
     * Ref: IAEA Safety Reports Series No. 63; ICRP Pub. 94
     */
    double meets_activity = (retained_activity_MBq <= release_limit_MBq) ? 1.0 : 0.0;
    double meets_dose_rate = (dose_rate_at_1m_uSv_per_h <= 7.0) ? 1.0 : 0.0;
    return (meets_activity > 0.5 || meets_dose_rate > 0.5) ? 1.0 : 0.0;
}
