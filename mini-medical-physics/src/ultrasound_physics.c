/**
 * ultrasound_physics.c — Diagnostic Ultrasound Physics
 *
 * Implements: acoustic impedance, reflection/transmission coefficients
 * at tissue interfaces, attenuation with frequency, axial/lateral
 * resolution, Doppler frequency shift, near-field length, and
 * speckle SNR.
 *
 * References:
 *   - Szabo, Diagnostic Ultrasound Imaging: Inside Out (2nd Ed., 2014)
 *   - Cobbold, Foundations of Biomedical Ultrasound (2007)
 *   - Jensen, Estimation of Blood Velocities Using Ultrasound (1996)
 *   - Duck, Physical Properties of Tissue (1990)
 *
 * Knowledge Coverage:
 *   L1 Definitions — UltrasoundWave, DopplerShift, acoustic impedance
 *   L4 Fundamental Laws — Snell's law, Doppler equation, Rayleigh scattering
 *   L5 Algorithms — Resolution calculations, attenuation compensation (TGC)
 *   L7 Applications — Blood flow velocity estimation, tissue characterization
 */

#include "medical_physics.h"
#include <stdio.h>

/* ================================================================
 * L1: Sound Speed in Biological Tissues
 * ================================================================ */

/**
 * Speed of sound characteristic values for common tissues.
 *
 * Ref: Duck (1990); Szabo Ch.4, Table 4.2
 */
double sound_speed_tissue_m_s(int tissue_code) {
    switch (tissue_code) {
        case 0:  return 1540.0; /* Soft tissue (avg) */
        case 1:  return 1482.0; /* Water */
        case 2:  return 1570.0; /* Blood */
        case 3:  return 1585.0; /* Muscle */
        case 4:  return 1450.0; /* Fat */
        case 5:  return 1570.0; /* Liver */
        case 6:  return 1560.0; /* Kidney */
        case 7:  return 3500.0; /* Bone (cortical) */
        case 8:  return 1540.0; /* Brain */
        case 9:  return 1565.0; /* Spleen */
        case 10: return 343.0;  /* Air */
        default: return 1540.0;
    }
}

/* ================================================================
 * L1: Acoustic Impedance
 * ================================================================ */

double acoustic_impedance_MRayl(double rho_kg_per_m3, double c_m_per_s) {
    /* Z = ρ · c  [Rayl = kg·m⁻²·s⁻¹]
     *
     * 1 MRayl = 10⁶ Rayl.
     * Soft tissue: Z ≈ 1.63 MRayl
     * Bone:        Z ≈ 7.8 MRayl
     * Air:         Z ≈ 0.0004 MRayl
     *
     * The large impedance mismatch at tissue-air interfaces limits
     * ultrasound penetration (≈ 99.9% reflection at soft-tissue/air).
     *
     * Ref: Szabo Ch.3, Eq.(3.22)
     */
    return rho_kg_per_m3 * c_m_per_s * 1e-6;
}

/* ================================================================
 * L4: Reflection and Transmission at Planar Interfaces
 * ================================================================ */

double pressure_reflection_coefficient(double Z1_MRayl, double Z2_MRayl) {
    /* R_p = (Z₂ − Z₁) / (Z₂ + Z₁)
     *
     * For normal incidence. The intensity reflection coefficient is R_I = R_p².
     *
     * Ref: Szabo Ch.3, Eq.(3.35)
     */
    double denom = Z2_MRayl + Z1_MRayl;
    if (denom <= 0.0) return 0.0;
    return (Z2_MRayl - Z1_MRayl) / denom;
}

double intensity_reflection_coefficient(double Z1_MRayl, double Z2_MRayl) {
    /* R_I = [(Z₂ − Z₁) / (Z₂ + Z₁)]²
     *
     * Fraction of incident intensity reflected at normal incidence.
     *
     * Typical values:
     *   Water/Muscle:     R_I ≈ 0.0008  (<0.1% reflected)
     *   Muscle/Fat:       R_I ≈ 0.0018  (<0.2% reflected)
     *   Soft tissue/Bone: R_I ≈ 0.35    (35% reflected)
     *   Soft tissue/Air:  R_I ≈ 0.999   (>99.9% reflected)
     *
     * Ref: Szabo Ch.3, Table 3.2
     */
    double Rp = pressure_reflection_coefficient(Z1_MRayl, Z2_MRayl);
    return Rp * Rp;
}

double intensity_transmission_coefficient(double Z1_MRayl, double Z2_MRayl) {
    /* T_I = 4·Z₁·Z₂ / (Z₁ + Z₂)²
     *
     * Conservation of energy: R_I + T_I = 1
     *
     * Ref: Szabo Ch.3, Eq.(3.40)
     */
    double denom = Z1_MRayl + Z2_MRayl;
    if (denom <= 0.0) return 0.0;
    return 4.0 * Z1_MRayl * Z2_MRayl / (denom * denom);
}

/* ================================================================
 * L1: Ultrasound Attenuation in Tissue
 * ================================================================ */

double ultrasound_attenuation_dB(double f_MHz, double depth_cm,
                                  double alpha_dB_per_cm_per_MHz) {
    /* A(dB) = α · f · depth
     *
     * α ≈ 0.5 dB/cm/MHz for soft tissue (average).
     *
     * Attenuation is approximately linear with frequency:
     *   Muscle:    α ≈ 1.2 dB/cm/MHz
     *   Fat:       α ≈ 0.6 dB/cm/MHz
     *   Liver:     α ≈ 0.7 dB/cm/MHz
     *   Water:     α ≈ 0.002 dB/cm/MHz (negligible)
     *   Bone:      α ≈ 20  dB/cm/MHz (very high)
     *
     * Ref: Duck (1990); Szabo Ch.4, Table 4.3
     */
    return alpha_dB_per_cm_per_MHz * f_MHz * depth_cm;
}

double ultrasound_pressure_amplitude_after_attenuation(double P0_Pa,
                                                        double f_MHz,
                                                        double depth_cm,
                                                        double alpha_dB_cm_MHz) {
    /* Attenuation in pressure: P = P₀ × 10^{−A/20}
     *
     * Loss in dB = 20 log₁₀(P₀/P) ⇒ P = P₀ × 10^{−dB/20}
     *
     * Ref: Szabo Ch.4, Eq.(4.5)
     */
    double att_dB = ultrasound_attenuation_dB(f_MHz, depth_cm, alpha_dB_cm_MHz);
    return P0_Pa * pow(10.0, -att_dB / 20.0);
}

/* ================================================================
 * L5: Axial and Lateral Resolution
 * ================================================================ */

double axial_resolution_mm(double c_m_per_s, double pulse_duration_us) {
    /* Δz = c × τ / 2   [mm]
     *
     * The factor 1/2 accounts for round-trip travel time.
     *
     * Typical: τ ≈ 0.5 μs, c ≈ 1540 m/s → Δz ≈ 0.39 mm
     *         5 MHz transducer with 3-cycle pulse: τ ≈ 0.6 μs → Δz ≈ 0.46 mm
     *
     * Ref: Szabo Ch.8, Eq.(8.2)
     */
    return c_m_per_s * pulse_duration_us * 1e-6 * 0.5 * 1e3; /* m/s·s → mm */
}

double lateral_resolution_mm(double wavelength_mm, double f_number) {
    /* Δx = λ × F#
     *
     * F# = focal_length / aperture_diameter
     *
     * At the focal zone: lateral resolution = beam width ≈ λ × focal_depth/D
     *
     * Ref: Szabo Ch.8, Eq.(8.10b)
     */
    return wavelength_mm * f_number;
}

/* ================================================================
 * L5: Near-Field Length
 * ================================================================ */

double near_field_length_mm(double transducer_diameter_mm,
                             double wavelength_mm) {
    /* NF = D² / (4λ)
     *
     * The near field (Fresnel zone) is the region of complex
     * interference patterns. Beyond NF, the beam diverges.
     *
     * For a 12-mm transducer at 5 MHz (λ=0.31 mm):
     * NF = 144 / 1.24 ≈ 116 mm → focal depth should be within NF.
     *
     * Ref: Szabo Ch.6, Eq.(6.17a)
     */
    if (wavelength_mm <= 0.0) return INFINITY;
    return transducer_diameter_mm * transducer_diameter_mm
           / (4.0 * wavelength_mm);
}

/* ================================================================
 * L4: Doppler Frequency Shift
 * ================================================================ */

DopplerShift doppler_shift_calc(double f0_Hz, double v_blood_cm_per_s,
                                  double theta_deg, double c_m_per_s) {
    /* Δf = 2·f₀·v·cos(θ) / c  [Hz]
     *
     * The factor of 2 accounts for the round-trip:
     * transmit → scatter off RBC → receive.
     *
     * For blood flow:
     *   f₀ = 5 MHz, v = 30 cm/s, θ = 60°, c = 1540 m/s
     *   Δf ≈ 2×5×10⁶×0.3×0.5/1540 ≈ 974 Hz (audible range)
     *
     * Ref: Doppler (1842); Jensen Ch.3, Eq.(3.1)
     */
    DopplerShift doppler;
    doppler.f0_Hz = f0_Hz;
    doppler.v_blood_cm_s = v_blood_cm_per_s;
    doppler.cos_theta = cos(theta_deg * M_PI / 180.0);
    doppler.fd_Hz = 2.0 * f0_Hz * (v_blood_cm_per_s * 0.01)
                    * doppler.cos_theta / c_m_per_s;
    return doppler;
}

double blood_velocity_from_doppler_Hz(double fd_Hz, double f0_Hz,
                                       double theta_deg, double c_m_per_s) {
    /* v = c·f_d / (2·f₀·cosθ)
     *
     * Ref: Jensen Ch.3, Eq.(3.3)
     */
    double cos_theta = cos(theta_deg * M_PI / 180.0);
    if (fabs(cos_theta) < 0.01) return INFINITY; /* cosθ ≈ 0 gives unreliable estimates */
    return fabs(c_m_per_s * fd_Hz / (2.0 * f0_Hz * cos_theta)) * 100.0; /* m/s → cm/s */
}

/* ================================================================
 * L5: Wavelength Calculation
 * ================================================================ */

double wavelength_from_frequency_mm(double f_MHz, double c_m_per_s) {
    /* λ = c / f
     *
     * Typical values (c=1540 m/s):
     *   f = 2  MHz → λ = 0.77 mm
     *   f = 5  MHz → λ = 0.31 mm
     *   f = 10 MHz → λ = 0.15 mm
     *
     * Ref: Szabo Ch.3, Eq.(3.2)
     */
    if (f_MHz <= 0.0) return INFINITY;
    return c_m_per_s / (f_MHz * 1e6) * 1e3; /* → mm */
}

/* ================================================================
 * L5: Time-Gain Compensation (TGC) Curve
 * ================================================================ */

double tgc_gain_dB(double depth_cm, double f_MHz,
                    double alpha_dB_per_cm_per_MHz) {
    /* TGC compensates for frequency-dependent attenuation by applying
     * depth-dependent gain:
     *
     *   G_TGC(d) = 2αf · d  [dB]
     *
     * The factor of 2 is for round-trip.
     *
     * Ref: Szabo Ch.10
     */
    return 2.0 * ultrasound_attenuation_dB(f_MHz, depth_cm,
                                            alpha_dB_per_cm_per_MHz);
}

/* ================================================================
 * L5: Ultrasound Beam Profile (Gaussian approximation)
 * ================================================================ */

double beam_width_at_depth_mm(double depth_mm, double transducer_diameter_mm,
                               double wavelength_mm) {
    /* Beam width as function of depth (Gaussian beam model):
     *
     * w(z) = w₀ × √(1 + (z/z_R)²)
     *
     * where w₀ ≈ D/2 (near focus), z_R = π·w₀²/λ (Rayleigh range).
     *
     * Ref: Szabo Ch.6, Eq.(6.18)
     */
    double w0 = transducer_diameter_mm * 0.5; /* approximate waist */
    if (wavelength_mm <= 0.0) return INFINITY;
    double z_R = M_PI * w0 * w0 / wavelength_mm; /* Rayleigh range */
    return w0 * sqrt(1.0 + (depth_mm / z_R) * (depth_mm / z_R));
}

/* ================================================================
 * L1: Full Ultrasound Wave Description
 * ================================================================ */

UltrasoundWave ultrasound_wave_init(double f_MHz, int tissue_code) {
    UltrasoundWave uw;
    uw.frequency_MHz = f_MHz;
    uw.sound_speed_m_s = sound_speed_tissue_m_s(tissue_code);
    uw.wavelength_mm = wavelength_from_frequency_mm(f_MHz, uw.sound_speed_m_s);
    /* Tissue density (kg/m³) */
    double rho[] = {1050, 1000, 1060, 1070, 950, 1060, 1050,
                    1900, 1040, 1060, 1.2};
    double density_kg_m3 = rho[tissue_code];
    uw.impedance_MRayl = acoustic_impedance_MRayl(density_kg_m3,
                                                   uw.sound_speed_m_s);
    /* Attenuation coefficients (dB/cm/MHz) */
    double alpha[] = {0.5, 0.002, 0.18, 1.2, 0.6, 0.7, 0.8,
                      20.0, 0.6, 0.4, 12.0};
    uw.attenuation_dB_cm = alpha[tissue_code];
    uw.pulse_duration_us = 3.0 / f_MHz; /* Assume 3-cycle pulse */
    if (uw.pulse_duration_us < 0.2) uw.pulse_duration_us = 0.2;
    return uw;
}

/* ================================================================
 * L5: Speckle SNR in Ultrasound
 * ================================================================ */

double ultrasound_speckle_snr(void) {
    /* Fully developed speckle has SNR = 1.91 in envelope-detected
     * signal due to Rayleigh statistics.
     *
     * SNR_speckle = mean / std ≈ 1.91
     *
     * This is a fundamental limit — it is not improved by increasing
     * transmit power. Spatial compounding can improve SNR by √N.
     *
     * Ref: Burckhardt (1978); Wagner et al., IEEE TUFFC (1983)
     */
    return 1.91;
}

/* ================================================================
 * L7: Estimated Attenuation Coefficient (Spectral Log-Difference)
 * ================================================================ */

double spectral_log_difference_alpha(double P1, double P2,
                                      double f_MHz, double d1_cm,
                                      double d2_cm) {
    /* Spectral log-difference method for in-vivo attenuation estimation.
     *
     * α(f) = [20×log₁₀(P₂/P₁)] / [2 × f × (d₂ − d₁)]  [dB/cm/MHz]
     *
     * where P₁ and P₂ are the received signal powers at depths d₁ and d₂.
     *
     * Ref: Kuc & Schwartz, IEEE TUFFC (1979); Parker et al., UMB (1988)
     */
    double diff_cm = d2_cm - d1_cm;
    if (diff_cm <= 0.0 || f_MHz <= 0.0) return 0.0;
    double dB_loss = 20.0 * log10(P2 / P1);
    double round_trip_factor = 2.0;
    return fabs(dB_loss) / (round_trip_factor * f_MHz * diff_cm);
}
