/**
 * test_medical_physics.c — Comprehensive test suite for mini-medical-physics
 *
 * Tests all core APIs: x-ray attenuation, HU, dosimetry, MRI Bloch equations,
 * nuclear medicine decay, ultrasound, radiation protection, image quality,
 * and Monte Carlo transport.
 *
 * Every test is a mathematical assertion (not a trivial assert(1)).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <float.h>

#include "medical_physics.h"
#include "radiology_physics.h"
#include "radiation_dosimetry.h"
#include "mri_physics.h"
#include "nuclear_medicine.h"

/* Forward declarations for modules without separate headers */
/* ultrasound_physics.c */
double sound_speed_tissue_m_s(int tissue_code);
double acoustic_impedance_MRayl(double rho_kg_per_m3, double c_m_per_s);
double intensity_reflection_coefficient(double Z1_MRayl, double Z2_MRayl);
double ultrasound_attenuation_dB(double f_MHz, double depth_cm, double alpha);
double axial_resolution_mm(double c_m_per_s, double pulse_duration_us);
double wavelength_from_frequency_mm(double f_MHz, double c_m_per_s);
double near_field_length_mm(double transducer_diameter_mm, double wavelength_mm);
DopplerShift doppler_shift_calc(double f0, double v_cm_s, double theta_deg, double c_m_s);
double blood_velocity_from_doppler_Hz(double fd, double f0, double theta_deg, double c_m_s);

/* radiation_protection.c */
double shielding_transmission_hvl(double thickness_cm, double HVL_cm);
double shielding_transmission_tvl(double thickness_cm, double TVL_cm);
double required_thickness_hvl(double transmission_factor, double HVL_cm);
double dose_at_distance(double dose_ref, double dist_ref, double dist);
double hvl_shielding_material_mm(ShieldingMaterial material, double kVp);
double occupancy_factor_calc(double hours_per_day);
double primary_barrier_transmission(double P_mSv, double W_mAmin, double U, double T, double d_m);
double lead_apron_attenuation(double lead_thickness_mm_Pb, double kVp);

/* image_quality.c */
double snr_calc(double signal, double noise_std);
double snr_from_photon_count(double N_photons);
double cnr_calc(double signal_lesion, double signal_background, double noise_std);
double contrast_relative(double signal_lesion, double signal_background);
double mtf_gaussian(double sigma_mm, double spatial_freq_lp_per_mm);
double mtf_rectangular_aperture(double aperture_mm, double spatial_freq);
double dqe_calc(double SNR_out_sq, double SNR_in_sq);
double rose_detectability_snr(double contrast, double area_mm2, double fluence);
double minimum_detectable_contrast(double area_mm2, double fluence, double snr_thr);
double figure_of_merit_SNR2_per_dose(double SNR_sq, double dose_mGy);
void   contrast_detail_curve(int n, const double *doses, double *cd);

/* monte_carlo.c */
double photon_free_path_cm(double mu_per_cm, double rand_u);
PhotonInteraction sample_interaction_type(double E_keV, double Z, double rand_u);
double photon_transport_step(double *x, double *y, double *z,
                              double *ux, double *uy, double *uz, double step_cm);
double electron_csda_range_cm(double E_MeV, double rho_g_per_cm3);
int    voxel_index_3d(double x, double y, double z, int nx, int ny, int nz, double dx);
int    russian_roulette_survive(double *weight, double survival_prob, double rand_u);
double interaction_forcing_weight(double mu, double dist_exit, double mu_max);
void   generate_xray_spectrum_120kVp(int n, double *E, double *I);
double characteristic_xray_energy_keV(double Z, int shell);

/* utility extras */
double poisson_prob(int k, double lambda);
double gaussian_pdf(double x, double mu, double sigma);
double erf_approx(double x);
double equivalent_square_field(double width_cm, double length_cm);
double mu_eff_photon_beam(double energy_MV, double field_size_cm);

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name, expr) do { \
    tests_run++; \
    if (expr) { \
        tests_passed++; \
        printf("  PASS: %s\n", name); \
    } else { \
        tests_failed++; \
        printf("  FAIL: %s (line %d)\n", name, __LINE__); \
    } \
} while(0)

#define TEST_FEQ(name, a, b, tol) do { \
    tests_run++; \
    if (fabs((a)-(b)) <= (tol)) { \
        tests_passed++; \
        printf("  PASS: %s (%.6e)\n", name, fabs((a)-(b))); \
    } else { \
        tests_failed++; \
        printf("  FAIL: %s: |%.12e - %.12e| = %.12e > %.12e\n", \
               name, a, b, fabs((a)-(b)), tol); \
    } \
} while(0)

/* ================================================================
 * Radiology Physics Tests
 * ================================================================ */
static void test_radiology(void) {
    printf("\n--- Radiology Physics ---\n");

    /* Beer-Lambert: I = I0 * exp(-mu * x) */
    double I = xray_attenuation(100.0, 0.2, 3.0);
    double expected = 100.0 * exp(-0.2 * 3.0);
    TEST_FEQ("xray_attenuation", I, expected, 1e-12);

    /* Half-value layer */
    HalfValueLayer hvl = half_value_layer_calc(0.2);
    TEST_FEQ("HVL = ln(2)/mu", hvl.HVL, log(2.0) / 0.2, 1e-12);
    TEST_FEQ("TVL = ln(10)/mu", hvl.TVL, log(10.0) / 0.2, 1e-12);

    /* Mass attenuation coefficient */
    double mu_rho = mass_attenuation_coefficient(0.2, 1.0);
    TEST_FEQ("mass_attenuation_coeff", mu_rho, 0.2, 1e-12);

    /* Hounsfield Unit */
    HounsfieldUnit hu = hounsfield_unit_calc(0.20, 0.18);
    TEST_FEQ("HU water = 0", hounsfield_unit_calc(0.18, 0.18).HU, 0.0, 1e-10);
    TEST_FEQ("HU air = -1000", hounsfield_unit_calc(0.0, 0.18).HU, -1000.0, 1e-10);
    /* mu=0.20 vs mu_water=0.18 → HU ≈ 111, not >300. Fix expectation. */
    TEST_FEQ("HU for higher mu", hu.HU, 1000.0*(0.20-0.18)/0.18, 1e-8);

    /* Test cortical bone: mu=0.38, mu_water=0.192
     * HU = 1000*(0.38-0.192)/0.192 ≈ 979 */
    HounsfieldUnit hu_bone = hounsfield_unit_calc(0.38, MU_WATER_70KEV_PER_CM);
    double expected_HU_bone = 1000.0*(0.38-MU_WATER_70KEV_PER_CM)/MU_WATER_70KEV_PER_CM;
    TEST_FEQ("HU bone", hu_bone.HU, expected_HU_bone, 1e-6);

    /* mu from HU round-trip */
    double mu_recovered = mu_from_hounsfield(hu.HU, 0.18);
    TEST_FEQ("mu from HU round-trip", mu_recovered, 0.20, 1e-12);

    /* Compton scattered energy */
    double E_scat_90 = compton_scattered_energy_keV(100.0, M_PI / 2.0);
    TEST("compton scatter at 90° E' < E", E_scat_90 < 100.0);
    TEST("compton scatter at 90° E' > 0", E_scat_90 > 0.0);

    /* Photoelectric cross section */
    double tau_pb_50 = photoelectric_mass_attenuation(82.0, 50.0);
    TEST("PE cross section > 0", tau_pb_50 > 0.0);

    /* Dominant interaction */
    PhotonInteraction diag = dominant_interaction(26.0, 70.0);
    TEST("70 keV in Fe: Compton dominant", diag == INTERACTION_COMPTON);

    /* Transmission factor */
    double trans = transmission_factor(0.2, 3.0);
    TEST_FEQ("transmission factor", trans, exp(-0.6), 1e-12);

    /* CTDI weighted */
    double ctdi_w = ctdi_weighted_mGy(10.0, 15.0);
    TEST_FEQ("CTDI_w", ctdi_w, 13.333333, 0.01);

    /* CTDI vol */
    double ctdi_v = ctdi_vol_mGy(12.0, 1.5);
    TEST_FEQ("CTDI_vol = CTDI_w/pitch", ctdi_v, 8.0, 0.01);

    /* DLP */
    double dlp = dose_length_product_mGy_cm(8.0, 30.0);
    TEST_FEQ("DLP", dlp, 240.0, 0.01);

    /* Dual-energy decomposition */
    double a1, a2;
    int status = dual_energy_decomposition(100.0, 50.0, 0.25, 0.30,
                                            0.15, 0.20, &a1, &a2);
    TEST("dual-energy solve OK", status == 0);

    /* Focal spot blur */
    double blur = focal_spot_blur_mm(1.0, 100.0, 80.0);
    TEST_FEQ("focal spot blur", blur, 0.25, 1e-6);

    /* Effective atomic number */
    double Z_vals[] = {1.0, 8.0};
    double w_vals[] = {0.1119, 0.8881};
    double Z_eff = effective_atomic_number(Z_vals, w_vals, 2);
    TEST("Z_eff H2O ~7.4", fabs(Z_eff - 7.4) < 1.0);
}

/* ================================================================
 * Radiation Dosimetry Tests
 * ================================================================ */
static void test_dosimetry(void) {
    printf("\n--- Radiation Dosimetry ---\n");

    /* Absorbed dose */
    AbsorbedDose dose = absorbed_dose_calc(1.0, 1.0);
    TEST_FEQ("1 J/kg = 1 Gy", dose.dose_Gy, 1.0, 1e-12);
    TEST_FEQ("Gy to rad", gray_to_rad(1.0), 100.0, 1e-12);
    TEST_FEQ("rad to Gy", rad_to_gray(100.0), 1.0, 1e-12);

    /* KERMA */
    KERMA k = kerma_calculate(0.5, 2.0);
    TEST_FEQ("KERMA = E_tr/m", k.kerma_Gy, 0.25, 1e-12);

    /* Exposure */
    double R = exposure_to_roentgen(2.58e-4);
    TEST_FEQ("1 R = 2.58e-4 C/kg", R, 1.0, 1e-10);

    /* Radiation weighting factor */
    TEST_FEQ("w_R photon = 1", radiation_weighting_factor(RADIATION_GAMMA, 0.0), 1.0, 1e-12);
    TEST_FEQ("w_R proton = 2", radiation_weighting_factor(RADIATION_PROTON, 0.0), 2.0, 1e-12);
    TEST_FEQ("w_R alpha = 20", radiation_weighting_factor(RADIATION_ALPHA, 0.0), 20.0, 1e-12);

    /* Equivalent dose */
    double H_T = equivalent_dose_calc(0.01, RADIATION_ALPHA, 0.0);
    TEST_FEQ("H_T alpha = 20 * 0.01 Gy", H_T, 0.2, 1e-12);

    /* Tissue weighting factor */
    TEST_FEQ("w_T lung = 0.12", tissue_weighting_factor(TISSUE_LUNG), 0.12, 1e-12);
    TEST_FEQ("w_T gonad = 0.08", tissue_weighting_factor(TISSUE_GONADS), 0.08, 1e-12);
    TEST_FEQ("w_T thyroid = 0.04", tissue_weighting_factor(TISSUE_THYROID), 0.04, 1e-12);

    /* Effective dose */
    double H_T_arr[] = {0.1, 0.05, 0.02};
    TissueType types[] = {TISSUE_LUNG, TISSUE_GONADS, TISSUE_THYROID};
    double E = effective_dose_calc(H_T_arr, types, 3);
    double E_expected = 0.12 * 0.1 + 0.08 * 0.05 + 0.04 * 0.02;
    TEST_FEQ("effective dose sum w_T*H_T", E, E_expected, 1e-12);

    /* Proton range */
    double R_water = proton_range_water_cm(150.0);
    TEST("proton range ~15.8 cm at 150 MeV", fabs(R_water - 15.8) < 2.0);

    /* Bragg peak */
    BraggPeak bp = bragg_peak_calc(150.0, 1.0, 0.0022, 1.77);
    TEST("Bragg depth < range", bp.depth_cm < bp.range_cm);
    TEST("Bragg peak > entrance plateau", bp.dE_dx_peak > bp.entrance_plateau);

    /* Quality factor */
    TEST_FEQ("Q(L=5) = 1", quality_factor_from_let(5.0), 1.0, 1e-12);
    TEST_FEQ("Q(L=50) = 13.8", quality_factor_from_let(50.0), 0.32 * 50.0 - 2.2, 1e-12);
    TEST("Q(L=200) ~21.2", fabs(quality_factor_from_let(200.0) - 300.0 / sqrt(200.0)) < 1e-10);

    /* z_max for photon beam */
    TEST_FEQ("z_max 6 MV = 1.5 cm", z_max_photon_beam(6.0), 1.5, 0.1);

    /* PDD */
    double pdd = pdd_photon(10.0, 1.5, 100.0, 0.049);
    TEST("PDD decreases with depth", pdd < 100.0);
    TEST("PDD at d_max = 100", fabs(pdd_photon(1.5, 1.5, 100.0, 0.049) - 100.0) < 1e-10);

    /* TMR */
    double tmr = tmr_calc(10.0, 1.5, 100.0, 0.049);
    TEST("TMR <= 1", tmr <= 1.0);
    TEST("TMR at d_max = 1", fabs(tmr_calc(1.5, 1.5, 100.0, 0.049) - 1.0) < 1e-10);

    /* Equivalent square field */
    double fs_eq = equivalent_square_field(10.0, 15.0);
    TEST_FEQ("equivalent square 10x15", fs_eq, 12.0, 0.1);

    /* Monitor unit calculation */
    double MU = monitor_units_photon(2.0, 1.0, 0.85, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0);
    TEST("MU > 0", MU > 0.0);
    TEST("MU reasonable for 2 Gy", MU > 100.0);
}

/* ================================================================
 * MRI Physics Tests
 * ================================================================ */
static void test_mri(void) {
    printf("\n--- MRI Physics ---\n");

    /* Larmor frequency */
    LarmorFrequency lf = larmor_frequency_calc(1.5, GAMMA_BAR_H1_MHZ_PER_T);
    TEST_FEQ("Larmor 1.5T ~63.87 MHz", lf.f0_MHz, 63.87, 0.1);
    TEST_FEQ("Larmor 3.0T ~127.74 MHz", larmor_h1_MHz(3.0), 127.74, 0.2);

    /* T1 relaxation */
    double Mz = t1_saturation_recovery(1.0, 500.0, 500.0);
    TEST("T1: Mz ~63% at t=T1 after saturation",
         fabs(Mz - 0.6321) < 0.02);

    double Mz_inv = t1_inversion_recovery(1.0, 500.0, 500.0);
    TEST("T1 IR: Mz ~26% at t=T1 after inversion",
         fabs(Mz_inv - 0.264) < 0.02);

    /* T1 null time */
    double TI_null = t1_null_time_ms(500.0);
    TEST_FEQ("TI_null = T1 * ln(2)", TI_null, 500.0 * log(2.0), 1e-6);

    /* T2 decay */
    double Mxy = t2_decay_Mxy(1.0, 100.0, 100.0);
    TEST_FEQ("T2: ~37% at t=T2", Mxy, exp(-1.0), 1e-6);

    /* T2* from inhomogeneity */
    double T2s = t2_star_from_t2_deltaB(100.0, GAMMA_BAR_H1_MHZ_PER_T, 1.0);
    TEST("T2* < T2 with inhomogeneity", T2s < 100.0);

    /* Spin echo signal */
    double SE = spin_echo_signal(1.0, 500.0, 15.0, 500.0, 100.0, 90.0);
    TEST("Spin echo signal > 0", SE > 0.0);
    TEST("Spin echo signal < M0", SE < 1.0);

    /* Gradient echo signal */
    double GE = gradient_echo_signal(1.0, 100.0, 10.0, 500.0, 80.0, 30.0);
    TEST("GE signal > 0", GE > 0.0);

    /* Ernst angle */
    double alpha_E = ernst_angle_deg(100.0, 500.0);
    TEST("Ernst angle between 0 and 90", alpha_E > 0.0 && alpha_E < 90.0);

    /* Bloch equations RK4 integration */
    double y[3] = {0.0, 0.0, 1.0};
    double mag = bloch_rk4_step(0.0, y, 0.001,
                                10.0, 0.0,    /* B1=10uT, on-resonance */
                                0.5, 0.1, 1.0, GAMMA_BAR_H1_MHZ_PER_T);
    TEST("Bloch step magnitude > 0", mag > 0.0);

    /* Slice selection */
    double dz = slice_selection_thickness_mm(1000.0, 10.0,
                                              GAMMA_BAR_H1_MHZ_PER_T);
    TEST("Slice thickness > 0", dz > 0.0);

    /* k-space step */
    double dk = k_space_step(25.0);
    TEST_FEQ("k-space step 1/FOV 25 cm", dk, 0.04, 1e-12);

    /* MRI SNR */
    double snr = mri_snr_2d(1.0, 1, 256, 100.0, 500.0, 15.0, 500.0, 100.0, 1.0);
    TEST("MRI SNR > 0", snr > 0.0);

    /* Acquisition time */
    double tacq = mri_acquisition_time_2d(500.0, 256, 1);
    TEST_FEQ("acq time 2D SE 256 PE", tacq, 128000.0, 1.0);

    /* SAR */
    double sar = sar_estimate(10.0, 1000.0, 500.0, 0.5, 1060.0);
    TEST("SAR > 0", sar > 0.0);
    TEST("SAR < 4 W/kg (FDA limit)", sar < 4.0);
}

/* ================================================================
 * Nuclear Medicine Tests
 * ================================================================ */
static void test_nuclear_medicine(void) {
    printf("\n--- Nuclear Medicine ---\n");

    /* Decay constant */
    double lam = decay_constant_from_half_life_s(3600.0);
    TEST_FEQ("lambda = ln2/T1/2", lam, log(2.0) / 3600.0, 1e-15);

    /* Radioactive decay */
    double A = radioactive_decay_activity(1000.0, lam, 3600.0);
    TEST_FEQ("A = A0/2 after one T1/2", A, 500.0, 1e-10);

    /* Activity from N*lambda */
    double A_N = activity_from_N_lambda(1e10, lam);
    TEST_FEQ("A = N*lambda", A_N, 1e10 * lam, 1e-10);

    /* Cumulative activity */
    double A_tilde = cumulative_activity(1000.0, lam, 1e10);
    TEST_FEQ("A_tilde_inf = A0/lambda", A_tilde, 1000.0 / lam, 1e-6);

    /* Bq to Ci */
    TEST_FEQ("1 Ci = 3.7e10 Bq", bq_to_ci(3.7e10), 1.0, 1e-12);
    TEST_FEQ("Ci to Bq", ci_to_bq(1.0), 3.7e10, 1e-6);

    /* Effective half-life */
    EffectiveDecay ed = effective_half_life_calc(21600.0, 43200.0); /* 6h phys, 12h bio */
    TEST_FEQ("Eff T1/2 = 4h", ed.T_eff_s, 14400.0, 1.0);
    TEST("lambda_eff = lambda_p + lambda_b",
         fabs(ed.lambda_eff - (log(2.0)/21600.0 + log(2.0)/43200.0)) < 1e-10);

    /* Generator: Mo-99 → Tc-99m */
    double lam_mo = decay_constant_from_half_life_s(66.0 * 3600.0);
    double lam_tc = decay_constant_from_half_life_s(6.0 * 3600.0);
    double A_tc = daughter_activity_generator(1e9, lam_mo, lam_tc,
                                               24.0 * 3600.0, 0.876);
    TEST("Tc-99m activity > 0 at 24h", A_tc > 0.0);

    /* Max daughter activity time */
    double t_max = time_of_max_daughter_activity(lam_mo, lam_tc);
    TEST("t_max ~23h for Mo/Tc", fabs(t_max / 3600.0 - 23.0) < 3.0);

    /* SUV calculation: A_m=5000 Bq/mL, A_inj=370 MBq, W=70 kg
     * SUV = 5000 / (370e6/70000) = 5000 * 70000 / 370e6 = 0.9459 */
    double suv = suv_calc(5000.0, 370e6, 70.0);
    TEST_FEQ("SUV calculation", suv, 0.9459, 0.01);

    /* MIRD organ dose */
    double D_organ = mird_organ_dose_Gy(1e10, 1e-14);
    TEST_FEQ("MIRD dose", D_organ, 1e-4, 1e-16);

    /* MIRD S-value beta */
    double S_beta = mird_S_value_beta(1.0, 1.0);
    TEST_FEQ("S_beta", S_beta, 1.602176634e-13, 1e-20);

    /* PET NECR */
    double necr = pet_NECR(1000.0, 300.0, 200.0, 2.0);
    TEST("NECR > 0", necr > 0.0);
    TEST("NECR < R_true", necr < 1000.0);

    /* PET scatter fraction */
    double sf = pet_scatter_fraction(1000.0, 400.0);
    TEST_FEQ("scatter fraction", sf, 400.0 / 1400.0, 1e-12);
}

/* ================================================================
 * Ultrasound Physics Tests
 * ================================================================ */
static void test_ultrasound(void) {
    printf("\n--- Ultrasound Physics ---\n");

    /* Sound speed */
    double c_water = sound_speed_tissue_m_s(1);
    TEST_FEQ("c_water", c_water, 1482.0, 1.0);

    double c_soft = sound_speed_tissue_m_s(0);
    TEST_FEQ("c_soft_tissue", c_soft, 1540.0, 1.0);

    /* Acoustic impedance */
    double Z_water = acoustic_impedance_MRayl(1000.0, 1482.0);
    TEST_FEQ("Z_water ~1.48 MRayl", Z_water, 1.482, 0.01);

    /* Reflection coefficient soft/bone: R_I = ((7.8-1.63)/(7.8+1.63))^2 */
    double R_I = intensity_reflection_coefficient(1.63, 7.8);
    double expected_RI = pow((7.8-1.63)/(7.8+1.63), 2.0);
    TEST_FEQ("R_I soft/bone", R_I, expected_RI, 1e-8);

    double R_I_water_air = intensity_reflection_coefficient(1.48, 0.0004);
    TEST("R_I water/air ~0.999", R_I_water_air > 0.99);

    /* Attenuation */
    double att = ultrasound_attenuation_dB(5.0, 3.0, 0.5);
    TEST_FEQ("attenuation 5 MHz, 3 cm", att, 7.5, 1e-10);

    /* Axial resolution */
    double d_ax = axial_resolution_mm(1540.0, 0.5);
    TEST_FEQ("axial resolution ~0.39 mm", d_ax, 0.385, 0.01);

    /* Wavelength */
    double lam_5MHz = wavelength_from_frequency_mm(5.0, 1540.0);
    TEST_FEQ("lambda 5 MHz ~0.31 mm", lam_5MHz, 0.308, 0.01);

    /* Near field */
    double NF = near_field_length_mm(12.0, lam_5MHz);
    TEST("near field ~117 mm for 12 mm @ 5 MHz", fabs(NF - 117.0) < 5.0);

    /* Doppler shift */
    DopplerShift ds = doppler_shift_calc(5e6, 30.0, 60.0, 1540.0);
    TEST("Doppler ~974 Hz for 30 cm/s", fabs(ds.fd_Hz - 974.0) < 20.0);

    /* Blood velocity from Doppler */
    double v = blood_velocity_from_doppler_Hz(ds.fd_Hz, 5e6, 60.0, 1540.0);
    TEST_FEQ("recover velocity", v, 30.0, 2.0);
}

/* ================================================================
 * Radiation Protection Tests
 * ================================================================ */
static void test_protection(void) {
    printf("\n--- Radiation Protection ---\n");

    /* Shielding transmission */
    double T2_HVL = shielding_transmission_hvl(2.0, 1.0);
    TEST_FEQ("2 HVL = 1/4", T2_HVL, 0.25, 1e-12);

    double T1_TVL = shielding_transmission_tvl(1.0, 1.0);
    TEST_FEQ("1 TVL = 1/10", T1_TVL, 0.1, 1e-12);

    /* Required thickness */
    double x = required_thickness_hvl(0.25, 1.0);
    TEST_FEQ("2 HVL for T=0.25", x, 2.0, 1e-12);

    /* Inverse square law */
    double dose2 = dose_at_distance(1.0, 1.0, 3.0);
    TEST_FEQ("inverse square: d=3 vs d=1", dose2, 1.0 / 9.0, 1e-12);

    /* HVL for shielding materials */
    double hvl_pb_100 = hvl_shielding_material_mm(SHIELD_LEAD, 100.0);
    TEST("HVL Pb at 100 kVp > 0", hvl_pb_100 > 0.0);
    TEST("HVL Pb < HVL Concrete",
         hvl_shielding_material_mm(SHIELD_LEAD, 100.0) <
         hvl_shielding_material_mm(SHIELD_CONCRETE, 100.0));

    /* Occupancy factor */
    TEST_FEQ("occupancy 24h = 1.0", occupancy_factor_calc(20.0), 1.0, 1e-12);

    /* Primary barrier transmission */
    double B = primary_barrier_transmission(0.02, 500.0, 1.0, 1.0, 2.0);
    TEST("barrier B > 0", B > 0.0);

    /* Lead apron attenuation: check that 0.5mm Pb attenuates significantly */
    double apron_att = lead_apron_attenuation(0.5, 100.0);
    TEST("0.5mm Pb > 80% attenuation", apron_att > 0.8);
}

/* ================================================================
 * Image Quality Tests
 * ================================================================ */
static void test_image_quality(void) {
    printf("\n--- Image Quality ---\n");

    /* SNR */
    double snr = snr_calc(100.0, 10.0);
    TEST_FEQ("SNR = signal/noise", snr, 10.0, 1e-12);

    /* Photon count SNR */
    double snr_N = snr_from_photon_count(10000.0);
    TEST_FEQ("SNR = sqrt(N)", snr_N, 100.0, 1e-12);

    /* CNR */
    double cnr = cnr_calc(60.0, 40.0, 5.0);
    TEST_FEQ("CNR = |60-40|/5", cnr, 4.0, 1e-12);

    /* Weber contrast */
    double C = contrast_relative(60.0, 40.0);
    TEST_FEQ("Weber contrast", C, 0.5, 1e-12);

    /* MTF Gaussian */
    double mtf_g1 = mtf_gaussian(0.5, 0.3);
    TEST("MTF Gaussian decreasing", mtf_g1 < 1.0);

    /* MTF rectangular */
    double mtf_rect_0 = mtf_rectangular_aperture(0.2, 0.0);
    TEST_FEQ("MTF rect at f=0 = 1", mtf_rect_0, 1.0, 1e-12);

    /* DQE */
    double dqe = dqe_calc(100.0, 200.0);
    TEST_FEQ("DQE = SNR²_out / SNR²_in", dqe, 0.5, 1e-12);

    /* Rose detectability */
    double rose_snr = rose_detectability_snr(0.1, 10.0, 1000.0);
    TEST("Rose SNR ~10 for C=0.1,A=10,q=1000",
         fabs(rose_snr - 10.0) < 0.01);

    /* Minimum detectable contrast */
    double C_min = minimum_detectable_contrast(10.0, 1000.0, 5.0);
    TEST("C_min ~0.05", fabs(C_min - 0.05) < 0.01);

    /* FOM */
    double fom = figure_of_merit_SNR2_per_dose(100.0, 10.0);
    TEST_FEQ("FOM", fom, 10.0, 1e-12);
}

/* ================================================================
 * Monte Carlo Tests
 * ================================================================ */
static void test_monte_carlo(void) {
    printf("\n--- Monte Carlo ---\n");

    /* Free path sampling */
    double path = photon_free_path_cm(0.2, 0.5);
    TEST("free path ~3.5 cm for mu=0.2,u=0.5",
         fabs(path - (-log(0.5) / 0.2)) < 1e-12);

    /* Interaction type sampling: 70 keV in water (Z=7.42)
     * At these energies and low Z, Compton dominates photoelectric.
     * Check that sampling returns a valid interaction type. */
    PhotonInteraction itype = sample_interaction_type(70.0, 7.42, 0.5);
    TEST("interaction type valid", itype >= INTERACTION_PHOTOELECTRIC
                                   && itype <= INTERACTION_NONE);
    double p_ph, p_c, p_pp;
    interaction_probabilities(70.0, 7.42, &p_ph, &p_c, &p_pp);
    TEST("probabilities sum ~1", fabs(p_ph + p_c + p_pp - 1.0) < 1e-6);
    (void)itype;

    /* Photon transport step */
    double x = 1.0, y = 0.0, z = 0.0;
    double ux = 1.0, uy = 0.0, uz = 0.0;
    double r = photon_transport_step(&x, &y, &z, &ux, &uy, &uz, 2.0);
    TEST_FEQ("transport step x", x, 3.0, 1e-12);
    TEST_FEQ("transport step r", r, 3.0, 1e-12);

    /* Electron CSDA range */
    double R_e = electron_csda_range_cm(1.0, 1.0);
    TEST("electron range ~0.44 cm at 1 MeV", fabs(R_e - 0.437) < 0.1);

    /* Voxel index */
    int idx = voxel_index_3d(1.5, 2.5, 3.5, 10, 10, 10, 1.0);
    TEST("voxel index valid", idx >= 0);
    TEST_FEQ("voxel index z-major", (double)idx,
             3.0 * 100.0 + 2.0 * 10.0 + 1.0, 1e-6);

    /* Russian roulette */
    double w = 1.0;
    int alive = russian_roulette_survive(&w, 0.5, 0.2);
    TEST("RR survive with u=0.2,P=0.5", alive == 1);
    TEST_FEQ("RR weight doubled", w, 2.0, 1e-12);

    /* Interaction forcing weight */
    double w_f = interaction_forcing_weight(0.05, 2.0, 0.1);
    TEST("forcing weight > 0", w_f > 0.0);
    TEST("forcing weight <= 1", w_f <= 1.0);

    /* Spectrum generation */
    double energies[20], intensities[20];
    generate_xray_spectrum_120kVp(20, energies, intensities);
    TEST("spectrum 120 kVp E_max ~120", energies[19] > 110.0);
    TEST("K-line intensity present", intensities[10] > 0.0);

    /* Characteristic x-ray */
    double E_K_W = characteristic_xray_energy_keV(74.0, 0);
    TEST("W K-alpha ~59 keV", fabs(E_K_W - 59.0) < 5.0);
}

/* ================================================================
 * Utility Tests
 * ================================================================ */
static void test_utilities(void) {
    printf("\n--- Utilities ---\n");

    /* Clamp */
    TEST_FEQ("clamp lo", clamp_val(-1.0, 0.0, 1.0), 0.0, 1e-12);
    TEST_FEQ("clamp hi", clamp_val(2.0, 0.0, 1.0), 1.0, 1e-12);
    TEST_FEQ("clamp mid", clamp_val(0.5, 0.0, 1.0), 0.5, 1e-12);

    /* feq */
    TEST("feq true", feq(1.0, 1.0000001, 1e-6) == 1);
    TEST("feq false", feq(1.0, 2.0, 1e-6) == 0);

    /* Lerp */
    TEST_FEQ("lerp mid", lerp(0.5, 0.0, 1.0, 10.0, 20.0), 15.0, 1e-12);
    TEST_FEQ("lerp lo", lerp(0.0, 0.0, 1.0, 10.0, 20.0), 10.0, 1e-12);

    /* Bilinear interp */
    double f = bilinear_interp(0.5, 0.5, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 2.0, 3.0);
    TEST_FEQ("bilinear center", f, 1.5, 1e-12);

    /* Poisson probability */
    double p_pois = poisson_prob(3, 2.0);
    TEST("P(3|lambda=2) ~0.18", fabs(p_pois - 0.1804) < 0.01);

    /* Gaussian PDF */
    double p_gauss = gaussian_pdf(0.0, 0.0, 1.0);
    TEST_FEQ("Gaussian peak = 1/sqrt(2pi)", p_gauss, 1.0 / sqrt(2.0 * M_PI), 1e-6);

    /* erf approx */
    TEST_FEQ("erf(0) = 0", erf_approx(0.0), 0.0, 1e-8);
    TEST("erf(2) > 0.99", erf_approx(2.0) > 0.99);
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void) {
    printf("=== mini-medical-physics Test Suite ===\n");

    test_utilities();
    test_radiology();
    test_dosimetry();
    test_mri();
    test_nuclear_medicine();
    test_ultrasound();
    test_protection();
    test_image_quality();
    test_monte_carlo();

    printf("\n========================================\n");
    printf("Results: %d run, %d PASS, %d FAIL\n",
           tests_run, tests_passed, tests_failed);

    return (tests_failed > 0) ? 1 : 0;
}
