/**
 * medical_physics.h — Core Data Types and Constants for Medical Physics
 *
 * Defines fundamental data structures for radiological physics, radiation
 * dosimetry, MRI physics, nuclear medicine, and ultrasound imaging.
 *
 * References:
 *   - Bushberg, Seibert, Leidholdt & Boone, The Essential Physics of
 *     Medical Imaging (3rd Ed., 2012)
 *   - Cherry, Sorenson & Phelps, Physics in Nuclear Medicine (4th Ed., 2012)
 *   - AAPM TG-43, TG-51, TG-119 reports
 *   - Attix, Introduction to Radiological Physics and Radiation Dosimetry (1986)
 *   - Haacke, Brown, Thompson & Venkatesan, Magnetic Resonance Imaging:
 *     Physical Principles and Sequence Design (2nd Ed., 2014)
 *
 * Knowledge Coverage:
 *   L1 Definitions — All core struct/typedef/enum definitions
 *   L2 Core Concepts — Attenuation, dose, NMR, acoustic propagation
 *   L3 Math Structures — Complex numbers, 3D grids, convolution kernels
 */

#ifndef MEDICAL_PHYSICS_H
#define MEDICAL_PHYSICS_H

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * Fundamental Physical Constants
 * ================================================================ */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define TWOPI     (2.0 * M_PI)
#define HALFPI    (M_PI / 2.0)

/* ---- Speed of light (m/s) ---- */
#define C_LIGHT_M_S      2.99792458e8

/* ---- Electron rest mass (kg) ---- */
#define M_ELECTRON_KG    9.10938356e-31

/* ---- Electron rest energy (MeV) ---- */
#define MEC2_MEV         0.510998950

/* ---- Elementary charge (C) ---- */
#define E_CHARGE_C       1.602176634e-19

/* ---- Planck constant (J·s) ---- */
#define H_PLANCK_JS      6.62607015e-34
#define HBAR_PLANCK_JS   1.054571817e-34

/* ---- Classical electron radius (m) ---- */
#define R_E_CLASSICAL_M  2.8179403227e-15

/* ---- Avogadro's number ---- */
#define AVOGADRO_NUM     6.02214076e23

/* ---- Boltzmann constant (J/K) ---- */
#define K_BOLTZMANN_JK   1.380649e-23

/* ================================================================
 * Radiological Constants
 * ================================================================ */

/* Gyromagnetic ratio for Hydrogen-1: γ/(2π) in MHz/T
 * Ref: CODATA 2018 */
#define GAMMA_BAR_H1_MHZ_PER_T 42.57747892

/* Gyromagnetic ratio for Hydrogen-1: γ in rad/s/T
 * γ = 2π × γ̄ ≈ 2.675221874 × 10^8 rad/s/T */
#define GAMMA_H1_RAD_S_T 2.6752218744e8

/* Mass attenuation coefficient of water at CT energies (~70 keV) in cm²/g
 * Ref: NIST XCOM database */
#define MU_RHO_WATER_70KEV_CM2_PER_G 0.192

/* Linear attenuation coefficient of water at ~70 keV in cm⁻¹
 * μ = (μ/ρ) × ρ ≈ 0.192 × 1.0 = 0.192 cm⁻¹ */
#define MU_WATER_70KEV_PER_CM 0.192

/* Density of water (g/cm³) */
#define RHO_WATER_G_PER_CM3 1.0

/* Density of air (g/cm³ at STP) */
#define RHO_AIR_G_PER_CM3 0.001205

/* Pair production threshold: 2 × m_e c² (MeV) */
#define PAIR_PRODUCTION_THRESHOLD_MEV (2.0 * MEC2_MEV)

/* ---- K-edge energies of common contrast agents (keV) ---- */
#define K_EDGE_IODINE_KEV   33.17
#define K_EDGE_BARIUM_KEV   37.44
#define K_EDGE_GADOLINIUM_KEV 50.24

/* ================================================================
 * Radiation Dosimetry Constants
 * ================================================================ */

/* Mean excitation energy of water (eV)
 * Ref: ICRU Report 37, Bethe-Bloch formalism */
#define I_WATER_EV 75.0

/* Mean excitation energy of air (eV) */
#define I_AIR_EV   85.7

/* W-value for air: average energy to produce an ion pair (eV/ion pair) */
#define W_AIR_EV_PER_ION 33.97

/* ================================================================
 * MRI/NMR Constants
 * ================================================================ */

/* Gyromagnetic ratios γ/(2π) for common nuclei in MHz/T
 * Ref: CRC Handbook of Chemistry and Physics */
#define GAMMA_BAR_31P_MHZ_PER_T 17.235
#define GAMMA_BAR_23NA_MHZ_PER_T 11.262
#define GAMMA_BAR_13C_MHZ_PER_T 10.708
#define GAMMA_BAR_19F_MHZ_PER_T 40.078
#define GAMMA_BAR_3HE_MHZ_PER_T 32.434

/* ================================================================
 * Ultrasound Constants
 * ================================================================ */

/* Speed of sound in soft tissue (m/s, average) */
#define C_SOFT_TISSUE_M_S  1540.0

/* Speed of sound in water (m/s at 20°C) */
#define C_WATER_M_S        1482.0

/* Speed of sound in bone (m/s, average) */
#define C_BONE_M_S         3500.0

/* Speed of sound in air (m/s at 20°C) */
#define C_AIR_M_S          343.0

/* Ultrasound attenuation coefficient in soft tissue (dB/cm/MHz)
 * Approximate: α ≈ 0.5 dB/cm/MHz */
#define ALPHA_SOFT_TISSUE_DB_PER_CM_PER_MHZ 0.5

/* ================================================================
 * Data Structures
 * ================================================================ */

/* ---- L1: Attenuation Model Parameters ---- */
/**
 * AttenuationCoeff — Linear and mass attenuation coefficients.
 *
 *   mu_linear  — Linear attenuation coefficient (cm⁻¹)
 *   mu_mass    — Mass attenuation coefficient = μ/ρ (cm²/g)
 *   rho        — Material density (g/cm³)
 *   energy_keV — Photon energy at which coefficients are evaluated
 *
 * Ref: Bushberg Ch.3, Eq.(3-1); ICRU Report 44
 */
typedef struct {
    double mu_linear;
    double mu_mass;
    double rho;
    double energy_keV;
} AttenuationCoeff;

/* ---- L1: Half-Value Layer ---- */
/**
 * HalfValueLayer — Shielding characterization.
 *
 *   HVL       — Half-value layer (cm): thickness reducing intensity by 1/2
 *   TVL       — Tenth-value layer (cm): thickness reducing by 1/10
 *   mu        — Effective linear attenuation coefficient (cm⁻¹)
 *   beam_qual — Beam quality index (HVL in mm Al or mm Cu)
 *
 * Ref: Bushberg Ch.5; NCRP Report 147
 */
typedef struct {
    double HVL;
    double TVL;
    double mu;
    double beam_qual;
} HalfValueLayer;

/* ---- L1: Hounsfield Unit ---- */
/**
 * HounsfieldUnit — CT number for a voxel.
 *
 *   HU       — Hounsfield Unit = 1000 × (μ - μ_water) / μ_water
 *   mu       — Linear attenuation coefficient of material (cm⁻¹)
 *   mu_water — Linear attenuation coefficient of water (cm⁻¹)
 *
 * Ref: Hounsfield (1973), Nobel Lecture; Bushberg Ch.10
 */
typedef struct {
    double HU;
    double mu;
    double mu_water;
} HounsfieldUnit;

/* ---- L1: Absorbed Dose ---- */
/**
 * AbsorbedDose — Energy deposited per unit mass.
 *
 *   dose_Gy — Absorbed dose in Gray (J/kg)
 *   E_dep_J — Energy deposited (J)
 *   mass_kg — Mass of absorbing medium (kg)
 *
 * Ref: ICRU Report 85; Attix Ch.2
 */
typedef struct {
    double dose_Gy;
    double E_dep_J;
    double mass_kg;
} AbsorbedDose;

/* ---- L1: Linear Energy Transfer ---- */
/**
 * LinearEnergyTransfer — Stopping power of charged particle.
 *
 *   LET_keV_per_um — Linear energy transfer (keV/μm)
 *   dE_dx_MeV_per_cm — Mass stopping power (MeV·cm²/g) (Bethe-Bloch)
 *   restricted_LET — LET with energy cutoff Δ
 *   delta_eV       — Energy cutoff for restricted LET (eV)
 *
 * Ref: ICRU Report 16; Attix Ch.8
 */
typedef struct {
    double LET_keV_per_um;
    double dE_dx_MeV_per_cm;
    double restricted_LET;
    double delta_eV;
} LinearEnergyTransfer;

/* ---- L1: Bragg Peak ---- */
/**
 * BraggPeak — Depth-dose characteristics of charged particle beam.
 *
 *   depth_cm   — Depth of Bragg peak maximum (cm)
 *   range_cm   — Particle range in medium (cm)
 *   dE_dx_peak — Peak stopping power
 *   entrance_plateau — Surface dose relative to peak
 *
 * Ref: Bragg & Kleeman (1905); Wilson (1946) Radiology 47:487
 */
typedef struct {
    double depth_cm;
    double range_cm;
    double dE_dx_peak;
    double entrance_plateau;
} BraggPeak;

/* ---- L1: MRI Signal Parameters ---- */
/**
 * MRISignal — Spin relaxation and signal model.
 *
 *   T1_ms  — Longitudinal (spin-lattice) relaxation time (ms)
 *   T2_ms  — Transverse (spin-spin) relaxation time (ms)
 *   T2s_ms — T2* including field inhomogeneity (ms)
 *   M0     — Equilibrium magnetization
 *   TR_ms  — Repetition time (ms)
 *   TE_ms  — Echo time (ms)
 *
 * Ref: Haacke et al., MRI: Physical Principles, Ch.4
 */
typedef struct {
    double T1_ms;
    double T2_ms;
    double T2s_ms;
    double M0;
    double TR_ms;
    double TE_ms;
} MRISignal;

/* ---- L1: Larmor Frequency ---- */
/**
 * LarmorFrequency — Nuclear precession under external B field.
 *
 *   f0_MHz    — Larmor frequency in MHz
 *   omega_rad — Angular frequency (rad/s)
 *   B0_T      — Static magnetic field strength (T)
 *   gamma_bar — Gyromagnetic ratio γ/(2π) (MHz/T)
 *
 * Ref: Larmor (1897); Abragam, Principles of Nuclear Magnetism, Ch.1
 */
typedef struct {
    double f0_MHz;
    double omega_rad;
    double B0_T;
    double gamma_bar;
} LarmorFrequency;

/* ---- L1: Bloch Equation State ---- */
/**
 * BlochState — Magnetization vector at a time point.
 *
 *   Mx, My, Mz — Magnetization components (normalized or absolute)
 *   t_ms       — Time (ms)
 *   B1_uT      — RF field amplitude (μT)
 *
 * Ref: Bloch (1946) Phys. Rev. 70:460; Haacke Ch.5
 */
typedef struct {
    double Mx, My, Mz;
    double t_ms;
    double B1_uT;
} BlochState;

/* ---- L1: Ultrasound Wave Parameters ---- */
/**
 * UltrasoundWave — Acoustic wave in biological tissue.
 *
 *   frequency_MHz   — Center frequency (MHz)
 *   wavelength_mm   — Wavelength = c/f (mm)
 *   sound_speed_m_s — Speed of sound in medium (m/s)
 *   impedance_MRayl — Acoustic impedance = ρc (MRayl = 10⁶ kg/m²/s)
 *   attenuation_dB_cm — Attenuation coefficient (dB/cm)
 *   pulse_duration_us — Pulse duration (μs)
 *
 * Ref: Szabo, Diagnostic Ultrasound Imaging, Ch.3-5
 */
typedef struct {
    double frequency_MHz;
    double wavelength_mm;
    double sound_speed_m_s;
    double impedance_MRayl;
    double attenuation_dB_cm;
    double pulse_duration_us;
} UltrasoundWave;

/* ---- L1: Doppler Shift ---- */
/**
 * DopplerShift — Frequency shift from moving scatterer.
 *
 *   fd_Hz     — Doppler shift frequency (Hz)
 *   f0_Hz     — Transmitted frequency (Hz)
 *   v_blood_cm_s — Blood velocity (cm/s)
 *   cos_theta — Cosine of Doppler angle
 *
 * Ref: Doppler (1842); Jensen, Estimation of Blood Velocities, Ch.3
 */
typedef struct {
    double fd_Hz;
    double f0_Hz;
    double v_blood_cm_s;
    double cos_theta;
} DopplerShift;

/* ---- L1: Radioactive Decay Parameters ---- */
/**
 * Radionuclide — Decay properties of a radioisotope.
 *
 *   T_half_s      — Physical half-life (s)
 *   lambda_per_s  — Decay constant λ = ln(2)/T½ (s⁻¹)
 *   activity_Bq   — Current activity (Bq = decays/s)
 *   N_atoms       — Number of radioactive atoms present
 *   branching_ratio — Fraction of decays in this mode
 *
 * Ref: Cherry et al., Physics in Nuclear Medicine, Ch.4
 */
typedef struct {
    double T_half_s;
    double lambda_per_s;
    double activity_Bq;
    double N_atoms;
    double branching_ratio;
} Radionuclide;

/* ---- L1: Biological Half-Life and Effective Decay ---- */
/**
 * EffectiveDecay — Combined physical and biological clearance.
 *
 *   T_eff_s       — Effective half-life (s):
 *                   1/T_eff = 1/T_physical + 1/T_biological
 *   T_physical_s  — Physical half-life (s)
 *   T_biological_s — Biological half-life (s)
 *   lambda_eff    — Effective decay constant (s⁻¹)
 *
 * Ref: ICRP Publication 30; Cherry et al. Ch.17
 */
typedef struct {
    double T_eff_s;
    double T_physical_s;
    double T_biological_s;
    double lambda_eff;
} EffectiveDecay;

/* ---- L1: Image Quality Metrics ---- */
/**
 * ImageQuality — Objective image quality measures.
 *
 *   SNR       — Signal-to-noise ratio
 *   CNR       — Contrast-to-noise ratio
 *   MTF_value — Modulation transfer function at given spatial frequency
 *   NEQ       — Noise-equivalent quanta
 *   DQE       — Detective quantum efficiency
 *
 * Ref: ICRU Report 54; Barrett & Myers, Foundations of Image Science, Ch.3
 */
typedef struct {
    double SNR;
    double CNR;
    double MTF_value;
    double NEQ;
    double DQE;
} ImageQuality;

/* ---- L1: Spatial Frequency ---- */
typedef struct {
    double fx_lp_per_mm;  /* Line pairs per mm */
    double fy_lp_per_mm;
} SpatialFrequency;

/* ---- L1: 3D Dose Grid for treatment planning ---- */
/**
 * DoseGrid3D — 3-dimensional dose distribution.
 *
 *   nx, ny, nz  — Number of voxels in each dimension
 *   dx_cm       — Voxel size (cm)
 *   data        — Flat array of dose values (Gy), row-major
 *                  index = iz*(nx*ny) + iy*nx + ix
 *
 * Ref: AAPM TG-119; Khan, The Physics of Radiation Therapy, Ch.12
 */
#define DOSE_GRID_MAX_DIM 256
typedef struct {
    int    nx, ny, nz;
    double dx_cm;
    double data[DOSE_GRID_MAX_DIM * DOSE_GRID_MAX_DIM * DOSE_GRID_MAX_DIM / 8];
} DoseGrid3D;

/* ---- L1: Photon Interaction Type ---- */
typedef enum {
    INTERACTION_PHOTOELECTRIC = 0,
    INTERACTION_COMPTON       = 1,
    INTERACTION_PAIR          = 2,
    INTERACTION_RAYLEIGH      = 3,
    INTERACTION_NONE          = 4
} PhotonInteraction;

/* ---- L1: Radiation Type for weighting factors ---- */
typedef enum {
    RADIATION_XRAY        = 0,
    RADIATION_GAMMA       = 1,
    RADIATION_ELECTRON    = 2,
    RADIATION_PROTON      = 3,
    RADIATION_ALPHA       = 4,
    RADIATION_NEUTRON     = 5,
    RADIATION_HEAVY_ION   = 6
} RadiationType;

/* ---- L1: Tissue Type for ICRP weighting ---- */
typedef enum {
    TISSUE_BONE_MARROW    = 0,
    TISSUE_COLON          = 1,
    TISSUE_LUNG           = 2,
    TISSUE_STOMACH        = 3,
    TISSUE_BREAST         = 4,
    TISSUE_GONADS         = 5,
    TISSUE_BLADDER        = 6,
    TISSUE_OESOPHAGUS     = 7,
    TISSUE_LIVER          = 8,
    TISSUE_THYROID        = 9,
    TISSUE_BONE_SURFACE   = 10,
    TISSUE_BRAIN          = 11,
    TISSUE_SALIVARY       = 12,
    TISSUE_SKIN           = 13,
    TISSUE_REMAINDER      = 14,
    TISSUE_COUNT          = 15
} TissueType;

/* ---- L1: Voxelized Tissue Phantom ---- */
typedef struct {
    double mu_values[16];    /* Attenuation coefficient by tissue type */
    double rho_values[16];   /* Density by tissue type */
    int    label[DOSE_GRID_MAX_DIM]; /* Tissue label per voxel */
} TissuePhantom;

/* ---- L1: Radiation Protection - Shielding Material ---- */
typedef enum {
    SHIELD_LEAD     = 0,
    SHIELD_CONCRETE = 1,
    SHIELD_WATER    = 2,
    SHIELD_ALUMINUM = 3,
    SHIELD_COPPER   = 4,
    SHIELD_TUNGSTEN = 5,
    SHIELD_COUNT    = 6
} ShieldingMaterial;

/* ================================================================
 * Utility Functions — Numerical Helpers
 * ================================================================ */

/** Clamp value x to [lo, hi] */
double clamp_val(double x, double lo, double hi);

/** Floating-point equality with absolute tolerance */
int feq(double a, double b, double tol);

/** Linear interpolation: y = y0 + (y1-y0)*(x-x0)/(x1-x0) */
double lerp(double x, double x0, double x1, double y0, double y1);

/** Bilinear interpolation on a 2D grid */
double bilinear_interp(double x, double y,
                       double x0, double x1, double y0, double y1,
                       double f00, double f10, double f01, double f11);

/** Newton-Raphson root finding for f(x)=0, given f and f' */
double newton_raphson(double x0, double (*f)(double),
                      double (*fprime)(double),
                      double tol, int max_iter, int *iterations);

/** Trapezoidal integration of y = f(x) from a to b with n intervals */
double trapz_integral(double (*f)(double), double a, double b, int n);

#endif /* MEDICAL_PHYSICS_H */
