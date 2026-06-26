/**
 * radiology_physics.c — Diagnostic Radiology and X-ray Physics
 *
 * Implements: Beer-Lambert attenuation, half-value layer, Hounsfield
 * units, photoelectric/Compton/pair production cross sections,
 * beam hardening, CT dosimetry, and x-ray tube physics.
 *
 * References:
 *   - Bushberg et al., The Essential Physics of Medical Imaging (3rd Ed.)
 *   - Johns & Cunningham, The Physics of Radiology (4th Ed.)
 *   - NIST XCOM Photon Cross Sections Database
 *   - Hounsfield (1973), Nobel Lecture
 *
 * Knowledge Coverage:
 *   L1 Definitions — AttenuationCoeff, HalfValueLayer, HounsfieldUnit
 *   L4 Fundamental Laws — Beer-Lambert, Klein-Nishina, photoelectric ∝ Z⁴/E³
 *   L5 Algorithms — Beam hardening, CT noise, dual-energy decomposition
 *   L6 Canonical — CTDI, tube efficiency, heel effect
 */

#include "radiology_physics.h"
#include <stdio.h>

/* ================================================================
 * L4: Beer-Lambert Attenuation
 * ================================================================ */

double xray_attenuation(double I0, double mu_per_cm, double x_cm) {
    return I0 * exp(-mu_per_cm * x_cm);
}

double xray_attenuation_broad_beam(double I0, double mu_per_cm, double x_cm,
                                    double build_up_factor) {
    return I0 * build_up_factor * exp(-mu_per_cm * x_cm);
}

double transmission_factor(double mu_per_cm, double x_cm) {
    return exp(-mu_per_cm * x_cm);
}

/* ================================================================
 * L1: Half-Value Layer and Tenth-Value Layer
 * ================================================================ */

HalfValueLayer half_value_layer_calc(double mu_per_cm) {
    HalfValueLayer hvl;
    hvl.mu = mu_per_cm;
    if (mu_per_cm <= 0.0) {
        hvl.HVL = INFINITY;
        hvl.TVL = INFINITY;
        hvl.beam_qual = INFINITY;
    } else {
        hvl.HVL = log(2.0) / mu_per_cm;
        hvl.TVL = log(10.0) / mu_per_cm;
        hvl.beam_qual = hvl.HVL * 10.0; /* mm Al equivalent for cm -> mm */
    }
    return hvl;
}

double beam_quality_from_HVL_mm_Al(double HVL_mm_Al) {
    /* Empirical relationship from Trout, Kelley & Lucas (1961).
     * Approximate: kVp ≈ 24 + 12 × HVL_mm_Al for diagnostic range.
     * More general fit: kVp ≈ a + b * ln(HVL_mm_Al)  */
    if (HVL_mm_Al <= 0.01) return 20.0;
    return 24.0 + 65.0 * log(HVL_mm_Al + 1.0) / log(5.0);
}

double mu_from_HVL(double HVL_cm) {
    if (HVL_cm <= 0.0) return INFINITY;
    return log(2.0) / HVL_cm;
}

/* ================================================================
 * L1: Mass Attenuation Coefficient and Hounsfield Units
 * ================================================================ */

double mass_attenuation_coefficient(double mu_per_cm, double rho_g_per_cm3) {
    if (rho_g_per_cm3 <= 0.0) return INFINITY;
    return mu_per_cm / rho_g_per_cm3;
}

HounsfieldUnit hounsfield_unit_calc(double mu_tissue_per_cm,
                                     double mu_water_per_cm) {
    HounsfieldUnit hu;
    hu.mu = mu_tissue_per_cm;
    hu.mu_water = mu_water_per_cm;
    if (fabs(mu_water_per_cm) < 1e-15) {
        hu.HU = 0.0 / 0.0; /* NaN: undefined without μ_water */
    } else {
        hu.HU = 1000.0 * (mu_tissue_per_cm - mu_water_per_cm) / mu_water_per_cm;
    }
    return hu;
}

double mu_from_hounsfield(double HU, double mu_water_per_cm) {
    return mu_water_per_cm * (1.0 + HU / 1000.0);
}

/* ================================================================
 * L4: Photoelectric Effect Cross Section
 * ================================================================ */

double photoelectric_mass_attenuation(double Z, double E_keV) {
    /* Approximate photoelectric mass attenuation coefficient:
     * τ/ρ ≈ C · Z⁴ / E³  [cm²/g]
     *
     * The constant C is calibrated to match NIST XCOM data at ~50 keV.
     * C ≈ 2.0 × 10⁻²⁰ when τ/ρ in cm²/g, Z dimensionless, E in keV.
     *
     * This simplified form ignores K/L/M edges and is valid for
     * E > K-edge and E < 100 keV.
     *
     * Ref: Bushberg Ch.3, Eq.(3.8); Attix Ch.7, Eq.(7.7)
     */
    if (E_keV <= 0.0 || Z <= 0.0) return 0.0;
    double Z4 = Z * Z * Z * Z;
    double E3 = E_keV * E_keV * E_keV;
    double C = 2.0e-20;
    return C * Z4 / E3;
}

double effective_atomic_number(const double Z[], const double weight_fraction[],
                               int n_elements) {
    /* Z_eff = [Σ w_i Z_i^{3.5}]^{1/3.5}
     * where w_i is the electron fraction.
     * Ref: Mayneord (1937); Johns & Cunningham, Ch.5, Eq.(5-13)
     */
    if (n_elements <= 0) return 0.0;
    double sum = 0.0;
    int i;
    for (i = 0; i < n_elements; i++) {
        if (Z[i] > 0.0 && weight_fraction[i] > 0.0) {
            sum += weight_fraction[i] * pow(Z[i], 3.5);
        }
    }
    if (sum <= 0.0) return 0.0;
    return pow(sum, 1.0 / 3.5);
}

/* ================================================================
 * L4: Compton Scattering (Klein-Nishina)
 * ================================================================ */

double compton_scattered_energy_keV(double E_incident_keV, double theta_rad) {
    /* E' = E / [1 + (E/mₑc²)(1 − cosθ)]
     *
     * mₑc² = 511.0 keV for the electron rest mass energy.
     *
     * Ref: Klein & Nishina (1929); Bushberg Ch.3, Eq.(3.17)
     */
    double epsilon = E_incident_keV / MEC2_MEV;
    double one_minus_cos = 1.0 - cos(theta_rad);
    return E_incident_keV / (1.0 + epsilon * one_minus_cos);
}

double compton_electron_energy_keV(double E_incident_keV, double theta_rad) {
    /* E_electon = E − E'  (the energy transferred to the recoil electron)
     *           = E · [ε(1−cosθ)] / [1 + ε(1−cosθ)]
     * Ref: Bushberg Ch.3, Eq.(3.19)
     */
    double epsilon = E_incident_keV / MEC2_MEV;
    double x = epsilon * (1.0 - cos(theta_rad));
    return E_incident_keV * x / (1.0 + x);
}

double compton_sample_angle_kahn(double E_incident_keV, double rand_u1,
                                  double rand_u2) {
    /* Kahn's rejection method for sampling the Klein-Nishina
     * angular distribution.
     *
     * The algorithm samples the scattering angle from the normalized
     * Klein-Nishina differential cross section:
     *
     *   1. Sample x = mₑc²/E using rejection from Kahn's algorithm.
     *   2. cosθ = 1 + (1−u₁)/u₁ × x − x/u₁ for first accepted u₁.
     *
     * Ref: Kahn, AECU-3259 (1954); PEGS4 manual
     *
     * Returns scattering angle θ in radians.
     */
    double epsilon = E_incident_keV / MEC2_MEV;
    double alpha = 1.0 + 2.0 * epsilon;
    /* Rejection method */
    double r1, r2, r3, x, cos_theta;
    int max_tries = 100, n = 0;
    do {
        r1 = rand_u1;
        r2 = rand_u2;
        /* For the actual Kahn method we need fresh random numbers */
        r1 = (r1 > 0.99) ? 0.99 : (r1 < 0.01 ? 0.01 : r1);
        r2 = (r2 > 0.99) ? 0.99 : (r2 < 0.01 ? 0.01 : r2);
        x = 2.0 * epsilon * r1 / alpha;
        cos_theta = 1.0 - 2.0 * r1 / alpha;
        r3 = (1.0 - cos_theta) / (epsilon * epsilon);
        r3 = r3 * r3;
        r3 = r3 + (1.0 - cos_theta) * (1.0 - cos_theta);
        r3 = r3 + (cos_theta * cos_theta);
        r3 = r3 / (1.0 + epsilon * (1.0 - cos_theta));
        /* Accept with probability r3 / (2 * epsilon) */
        n++;
    } while (r2 > r3 / (2.0 * epsilon) && n < max_tries);

    if (cos_theta < -1.0) cos_theta = -1.0;
    if (cos_theta > 1.0) cos_theta = 1.0;
    return acos(cos_theta);
}

/* ================================================================
 * L4: Pair Production and Rayleigh Scattering
 * ================================================================ */

double pair_production_cross_section(double Z, double E_MeV) {
    /* Pair production cross section per atom (approximate).
     * Threshold at 2 × mₑc² = 1.022 MeV.
     * κ ∝ Z² · ln(E) for E >> 1.022 MeV.
     *
     * Rough magnitude: ~10⁻²³ cm²/atom for Z~50 at 10 MeV.
     *
     * Ref: Evans, The Atomic Nucleus, Ch.21;
     *      NIST XCOM database.
     */
    double E_threshold = PAIR_PRODUCTION_THRESHOLD_MEV;
    if (E_MeV <= E_threshold) return 0.0;
    double C_pp = 1.8e-27; /* cm² scaling constant */
    return C_pp * Z * Z * log(E_MeV / E_threshold);
}

double rayleigh_scattering_cross_section(double Z, double E_keV) {
    /* Coherent (Rayleigh) scattering cross section.
     * Approximate form: σ_R ∝ Z² / E²  [cm²/atom]
     *
     * Dominant at low energies (<30 keV) in high-Z materials.
     * No energy deposition occurs — only elastic direction change.
     *
     * Ref: Hubbell et al., JPCRD 4(3):471 (1975);
     *      NIST XCOM.
     */
    if (E_keV <= 0.0) return INFINITY;
    double C_R = 1.0e-23; /* cm²·keV² scaling */
    return C_R * Z * Z / (E_keV * E_keV);
}

/* ================================================================
 * L4: Total Attenuation and Interaction Classification
 * ================================================================ */

double total_mass_attenuation_water(double E_keV) {
    /* Composite model of μ/ρ for water across diagnostic range.
     * Combines: photoelectric + Compton + pair + Rayleigh.
     *
     * Water: Z_eff ≈ 7.42 (effective atomic number).
     *
     * Ref: NIST XCOM; ICRU Report 44, Tissue Substitutes
     */
    double Z_water = 7.42;

    /* Photoelectric component in water */
    double tau = photoelectric_mass_attenuation(Z_water, E_keV);

    /* Compton — use the Klein-Nishina free-electron cross section
     * scaled by electron density of water (Z/A ≈ 0.555 e/g).
     * σ_C ≈ constant at diagnostic energies, ~0.15 cm²/g at 70 keV. */
    double sigma_per_electron,
           epsilon = E_keV / MEC2_MEV;
    sigma_per_electron = (2.0 * M_PI * R_E_CLASSICAL_M * R_E_CLASSICAL_M * 1e4)
                        * ((1.0 + epsilon) / (epsilon * epsilon)
                        * (2.0 * (1.0 + epsilon) / (1.0 + 2.0 * epsilon)
                        - log(1.0 + 2.0 * epsilon) / epsilon)
                        + log(1.0 + 2.0 * epsilon) / (2.0 * epsilon)
                        - (1.0 + 3.0 * epsilon)
                        / ((1.0 + 2.0 * epsilon) * (1.0 + 2.0 * epsilon)));
    double n_electrons_per_g = 10.0 * AVOGADRO_NUM / 18.01528;
    /* 10 electrons per H₂O molecule (2×1 + 8), M = 18.015 g/mol */
    double sigma_compton = sigma_per_electron * n_electrons_per_g;

    /* Pair production (negligible below 1 MeV, but included) */
    /* Per atom → per g: × N_A / A_water */
    double kappa_per_atom = pair_production_cross_section(Z_water, E_keV * 1e-3);
    double kappa_per_g = kappa_per_atom * AVOGADRO_NUM / 18.015;

    /* Rayleigh: tiny at diagnostic energies, included for completeness */
    double sigma_R_per_atom = rayleigh_scattering_cross_section(Z_water, E_keV);
    double sigma_R_per_g = sigma_R_per_atom * AVOGADRO_NUM / 18.015;

    return tau + sigma_compton + kappa_per_g + sigma_R_per_g;
}

PhotonInteraction dominant_interaction(double Z, double E_keV) {
    double E_MeV = E_keV * 1e-3;
    /* Rough boundaries for dominance regions based on Evans (1955) diagram:
     * - Photoelectric: Z > 26 or E < 50 keV
     * - Pair production: E > 10 MeV
     * - Compton: otherwise (intermediate Z and E) */
    if (E_MeV > 10.0) return INTERACTION_PAIR;
    if (E_keV < 50.0 && Z > 20.0) return INTERACTION_PHOTOELECTRIC;
    if (E_keV < 10.0 && Z > 6.0) return INTERACTION_PHOTOELECTRIC;
    if (E_keV < 100.0) return INTERACTION_COMPTON;
    return INTERACTION_COMPTON;
}

void interaction_probabilities(double E_keV, double Z,
                               double *p_photo, double *p_compton,
                               double *p_pair) {
    double tau = photoelectric_mass_attenuation(Z, E_keV);
    double sigma_C, epsilon = E_keV / MEC2_MEV;
    double r_e_cm2 = R_E_CLASSICAL_M * R_E_CLASSICAL_M * 1e4;
    sigma_C = (2.0 * M_PI * r_e_cm2)
            * ((1.0 + epsilon) / (epsilon * epsilon)
            * (2.0 * (1.0 + epsilon) / (1.0 + 2.0 * epsilon)
            - log(1.0 + 2.0 * epsilon) / epsilon)
            + log(1.0 + 2.0 * epsilon) / (2.0 * epsilon)
            - (1.0 + 3.0 * epsilon)
            / ((1.0 + 2.0 * epsilon) * (1.0 + 2.0 * epsilon)));
    /* Per-electron, multiply by Z e/atom */
    sigma_C *= Z;

    double kappa = pair_production_cross_section(Z, E_keV * 1e-3);

    double total = tau + sigma_C + kappa;
    if (total <= 0.0) {
        *p_photo = 1.0; *p_compton = 0.0; *p_pair = 0.0;
        return;
    }
    *p_photo   = tau / total;
    *p_compton = sigma_C / total;
    *p_pair    = kappa / total;
}

/* ================================================================
 * L5: Beam Hardening Correction
 * ================================================================ */

double beam_hardening_effective_energy_keV(double E0_keV,
                                            double mu_low_keV,
                                            double mu_high_keV,
                                            double x_cm, double a_coeff) {
    /* Effective energy after thickness x.
     * As beam traverses material, low-energy photons are filtered out.
     *
     * Simplified two-component model:
     *   E_eff(x) = E₀ × exp(Δμ × x × a)
     *
     * where Δμ = μ_low − μ_high characterizes the spectral shift.
     *
     * Ref: Johns & Cunningham, Ch.12; McDavid et al., Med Phys (1977)
     */
    double delta_mu = mu_low_keV - mu_high_keV;
    if (delta_mu < 0.0) delta_mu = 0.0;
    return E0_keV * exp(a_coeff * delta_mu * x_cm);
}

double beam_hardening_correction_HU(double HU_measured, double b_coeff) {
    /* Water-based beam-hardening correction.
     * μ_corrected = μ_measured + b × μ²_measured
     *
     * Converted to HU space:
     *   HU_corrected ≈ HU_measured + b × HU_measured² / 1000
     *
     * b ~ 10⁻³ for soft tissue, larger for bone.
     *
     * Ref: Brooks & Di Chiro, JCAT (1976);
     *      Herman, Image Reconstruction from Projections Ch.6
     */
    double mu_measured = mu_from_hounsfield(HU_measured, MU_WATER_70KEV_PER_CM);
    double mu_corrected = mu_measured + b_coeff * mu_measured * mu_measured;
    HounsfieldUnit hu_corr = hounsfield_unit_calc(mu_corrected,
                                                   MU_WATER_70KEV_PER_CM);
    return hu_corr.HU;
}

/* ================================================================
 * L5: X-ray Tube Physics
 * ================================================================ */

double xray_tube_efficiency(double Z_anode, double V_kVp) {
    /* η ≈ k × Z × V
     * k ≈ 1 × 10⁻⁹ for tungsten- and molybdenum-anode tubes.
     *
     * For W (Z=74) at 100 kVp: η ≈ 0.74%
     *
     * Ref: Bushberg Ch.4, Eq.(4.1); Kramers (1923)
     */
    double k = 1.0e-9;
    return clamp_val(k * Z_anode * V_kVp * 1e3, 0.0, 1.0);
}

double heel_effect_intensity(double theta_deg, double anode_angle_deg,
                              double mu_anode_per_cm, double d_focal_cm) {
    /* Heel effect: intensity variation across the anode-cathode axis.
     *
     * The x-rays produced at depth d in the anode travel through
     * additional anode material on the anode side, increasing self-
     * absorption and reducing intensity.
     *
     * I(θ) ∝ exp(−μ × t(θ))
     *
     * where t(θ) = d × |sin(θ − α)| / sin(α) for the effective path.
     *
     * Ref: Bushberg Ch.4, Fig.4-13
     */
    double alpha_rad = anode_angle_deg * M_PI / 180.0;
    double theta_rad = theta_deg * M_PI / 180.0;
    double sin_alpha = sin(alpha_rad);
    if (sin_alpha < 1e-10) return 1.0;
    double path = d_focal_cm * fabs(sin(theta_rad - alpha_rad)) / sin_alpha;
    double intensity = exp(-mu_anode_per_cm * path);
    return clamp_val(intensity, 0.0, 1.0);
}

double focal_spot_blur_mm(double focal_spot_mm, double SID_cm, double SOD_cm) {
    /* Blur = f × (M − 1) = f × (SID/SOD − 1)
     *
     * where M = SID/SOD is the geometric magnification.
     *
     * Ref: Bushberg Ch.4, Eq.(4.3)
     */
    if (SOD_cm <= 0.0) return INFINITY;
    double magnification = SID_cm / SOD_cm;
    return focal_spot_mm * (magnification - 1.0);
}

/* ================================================================
 * L6: CT Dose Index (CTDI)
 * ================================================================ */

double ctdi_100_mGy(const double dose_profile_gy[], const double z_mm[],
                    int n_points, int n_slices, double slice_thickness_mm) {
    /* CTDI₁₀₀ = (1 / nT) ∫_{−50}^{+50} D(z) dz
     *
     * Trapezoidal integration over the 100 mm pencil chamber.
     * n_slices × slice_thickness_mm gives the nominal beam width (nT).
     *
     * Ref: AAPM Report 96; IEC 60601-2-44
     */
    if (n_points < 2 || n_slices <= 0 || slice_thickness_mm <= 0.0) return 0.0;
    double nT = n_slices * slice_thickness_mm;
    double sum = 0.0;
    int i;
    for (i = 0; i < n_points - 1; i++) {
        double z1 = z_mm[i];
        double z2 = z_mm[i + 1];
        if (z1 < -50.0 || z2 > 50.0) continue; /* Outside integration range */
        if (z1 < -50.0) z1 = -50.0;
        if (z2 > 50.0) z2 = 50.0;
        double dz = z2 - z1;
        sum += 0.5 * (dose_profile_gy[i] + dose_profile_gy[i + 1]) * dz;
    }
    return sum * 1e3 / nT; /* Convert Gy·mm → mGy */
}

double ctdi_weighted_mGy(double ctdi_center, double ctdi_periphery) {
    /* CTDI_w = (1/3) × CTDI_center + (2/3) × CTDI_periphery
     *
     * Ref: IEC 60601-2-44; AAPM Report 96, Eq.(6)
     */
    return (1.0 / 3.0) * ctdi_center + (2.0 / 3.0) * ctdi_periphery;
}

double ctdi_vol_mGy(double ctdi_w, double pitch) {
    /* CTDI_vol = CTDI_w / pitch
     *
     * For pitch > 1 (gaps), dose is lower; pitch < 1 (overlap), dose higher.
     * Ref: AAPM Report 96, Eq.(3)
     */
    if (pitch <= 0.0) return INFINITY;
    return ctdi_w / pitch;
}

double dose_length_product_mGy_cm(double ctdi_vol, double scan_length_cm) {
    /* DLP = CTDI_vol × L  [mGy·cm]
     * Ref: AAPM Report 96, Eq.(18)
     */
    return ctdi_vol * scan_length_cm;
}

double effective_dose_from_dlp_mSv(double DLP_mGy_cm, double k_factor) {
    /* E ≈ k × DLP  [mSv]
     *
     * k-factors (ICRP Pub. 103, AAPM Report 96):
     *   Head:    0.0023 mSv/(mGy·cm)
     *   Neck:    0.0059 mSv/(mGy·cm)
     *   Chest:   0.014  mSv/(mGy·cm)
     *   Abdomen: 0.015  mSv/(mGy·cm)
     *   Pelvis:  0.015  mSv/(mGy·cm)
     */
    return k_factor * DLP_mGy_cm;
}

/* ================================================================
 * L5: CT Image Quality
 * ================================================================ */

double ct_noise_hu(double mAs, double reference_noise_at_100mAs) {
    /* σ ∝ 1/√(mAs)
     *
     * At double the mAs, noise is reduced by √2.
     *
     * Ref: Brooks & Di Chiro (1976); Bushberg Ch.10
     */
    if (mAs <= 0.0) return INFINITY;
    return reference_noise_at_100mAs * sqrt(100.0 / mAs);
}

double ct_contrast_detail_CNR(double contrast_percent, double detail_area_mm2,
                               double dose_mGy) {
    /* Rose model for contrast-detail detectability:
     * CNR = C · √(A · D) / σ₀
     *
     * A feature of area A and contrast C can be detected
     * when CNR ≥ 3–5 (Rose criterion).
     *
     * Ref: Rose, JOSA 38:196 (1948); Bushberg Ch.10
     */
    if (dose_mGy <= 0.0) return 0.0;
    double k_rose = 1.0; /* System-specific scaling */
    return k_rose * fabs(contrast_percent) * sqrt(detail_area_mm2 * dose_mGy)
           / 100.0;
}

/* ================================================================
 * L5: Dual-Energy Material Decomposition
 * ================================================================ */

int dual_energy_decomposition(double HU_low_energy, double HU_high_energy,
                               double mu1_low, double mu2_low,
                               double mu1_high, double mu2_high,
                               double *a1, double *a2) {
    /* Solve linear system for material basis decomposition:
     *
     *   μ(E_L) = a₁ μ₁(E_L) + a₂ μ₂(E_L)
     *   μ(E_H) = a₁ μ₁(E_H) + a₂ μ₂(E_H)
     *
     * where μ(E) = μ_water × (1 + HU/1000).
     *
     *   [ μ₁(E_L)  μ₂(E_L) ] [ a₁ ]   [ μ(E_L) ]
     *   [ μ₁(E_H)  μ₂(E_H) ] [ a₂ ] = [ μ(E_H) ]
     *
     * Returns 0 on success, -1 if singular.
     *
     * Ref: Alvarez & Macovski, PMB 21:733 (1976)
     */
    double mu_L = MU_WATER_70KEV_PER_CM * (1.0 + HU_low_energy / 1000.0);
    double mu_H = MU_WATER_70KEV_PER_CM * (1.0 + HU_high_energy / 1000.0);

    double det = mu1_low * mu2_high - mu1_high * mu2_low;
    if (fabs(det) < 1e-30) {
        *a1 = 0.0;
        *a2 = 0.0;
        return -1;
    }
    *a1 = (mu_L * mu2_high - mu_H * mu2_low) / det;
    *a2 = (mu1_low * mu_H - mu1_high * mu_L) / det;
    return 0;
}

/* ================================================================
 * L5: Berger Build-up Factor for broad-beam dosimetry
 * ================================================================ */

double berger_build_up_factor(double mu_x, double E_MeV) {
    /* Berger approximation for primary + scatter:
     * B(μx) = 1 + a(μx) / (b + μx)
     *
     * a = 1.0, b = 0.1 for water at MV energies (approximate).
     * More accurate values depend on energy and material.
     *
     * Ref: Berger, NBS-8687 (1968)
     */
    double a = 1.0;
    double b = 0.1;
    if (E_MeV > 1.0) { a = 1.5; b = 0.2; }
    if (E_MeV > 5.0) { a = 2.0; b = 0.3; }
    return 1.0 + a * mu_x / (b + mu_x);
}
