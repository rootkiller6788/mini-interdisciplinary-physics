/**
 * mri_physics.h — Magnetic Resonance Imaging Physics API
 *
 * Larmor precession, Bloch equations, RF pulse design, k-space encoding,
 * image contrast (T1, T2, T2*, PD), gradient echo and spin echo sequences.
 *
 * References:
 *   - Haacke, Brown, Thompson & Venkatesan, MRI: Physical Principles and
 *     Sequence Design (2nd Ed., 2014)
 *   - Bloch (1946), Phys. Rev. 70:460 — Nuclear Induction
 *   - Bernstein, King & Zhou, Handbook of MRI Pulse Sequences (2004)
 *   - Nishimura, Principles of Magnetic Resonance Imaging (2010)
 *
 * Knowledge Coverage:
 *   L1 Definitions — Larmor frequency, T1/T2/T2*, Bloch state vectors
 *   L4 Fundamental Laws — Larmor equation, Bloch equations
 *   L5 Algorithms — RK4 Bloch integration, spin/gradient echo signals
 *   L6 Canonical — Ernst angle, slice selection, k-space trajectory
 */

#ifndef MRI_PHYSICS_H
#define MRI_PHYSICS_H

#include "medical_physics.h"

/* ================================================================
 * L1: Larmor Frequency
 * ================================================================ */

/**
 * ν₀ = (γ/2π) × B₀      [MHz]
 * ω₀ = γ × B₀           [rad/s]
 *
 * The gyromagnetic ratio γ̄ = γ/(2π) = 42.577 MHz/T for ¹H.
 * This is the resonance frequency at which a nucleus precesses
 * in a static magnetic field B₀.
 *
 * Ref: Abragam, Principles of Nuclear Magnetism, Ch.1, Eq.(1.3)
 */
LarmorFrequency larmor_frequency_calc(double B0_T,
                                       double gamma_bar_MHz_per_T);

/**
 * Larmor frequency for ¹H at common B₀ field strengths:
 *   B₀ = 1.5 T  →  ν₀ = 63.87 MHz
 *   B₀ = 3.0 T  →  ν₀ = 127.74 MHz
 *   B₀ = 7.0 T  →  ν₀ = 298.04 MHz
 */
double larmor_h1_MHz(double B0_T);

/* ================================================================
 * L1: T1 Relaxation (Spin-Lattice)
 * ================================================================ */

/**
 * Longitudinal relaxation along B₀ (z-axis):
 *
 *   M_z(t) = M₀ (1 − e^{-t/T₁}) + M_z(0) e^{-t/T₁}
 *
 * T₁ is the characteristic time for spins to return to thermal
 * equilibrium with the lattice.
 *
 * Typical T₁ values at 1.5 T:
 *   CSF:        4000 ms
 *   Gray matter: 950 ms
 *   White matter: 600 ms
 *   Fat:         260 ms
 *   Muscle:      870 ms
 *
 * Ref: Haacke Ch.4, Eq.(4.9)
 */
double t1_recovery_Mz(double M0, double T1_ms, double t_ms, double Mz0);

/**
 * Saturation recovery: M_z(t) after a 90° pulse (Mz_0 = 0).
 *   M_z(t) = M₀ (1 − e^{-t/T₁})
 */
double t1_saturation_recovery(double M0, double T1_ms, double t_ms);

/**
 * Inversion recovery: M_z(t) after a 180° pulse (Mz_0 = −M₀).
 *   M_z(t) = M₀ (1 − 2 e^{-t/T₁})
 */
double t1_inversion_recovery(double M0, double T1_ms, double t_ms);

/**
 * T1 null point: the inversion time TI where M_z crosses zero.
 *   TI_null = T₁ · ln(2) ≈ 0.693 × T₁
 */
double t1_null_time_ms(double T1_ms);

/* ================================================================
 * L1: T2 Relaxation (Spin-Spin)
 * ================================================================ */

/**
 * Transverse relaxation in the xy-plane:
 *
 *   M_xy(t) = M_xy(0) × e^{-t/T₂}
 *
 * T₂ is always ≤ T₁. For biological tissues:
 *   T₂ ≈ 30–100 ms (muscle), 150–200 ms (CSF)
 *
 * Ref: Haacke Ch.4, Eq.(4.15)
 */
double t2_decay_Mxy(double Mxy0, double T2_ms, double t_ms);

/**
 * T₂* decay including static field inhomogeneity ΔB₀:
 *
 *   1/T₂* = 1/T₂ + γ̄ · ΔB₀
 *
 *   M_xy(t) = M_xy(0) × e^{-t/T₂*}
 *
 * Ref: Haacke Ch.4, Eq.(4.38–4.40)
 */
double t2_star_Mxy(double Mxy0, double T2_ms, double T2s_ms, double t_ms);
double t2_star_from_t2_deltaB(double T2_ms, double gamma_bar_MHz_per_T,
                              double delta_B0_uT);

/* ================================================================
 * L4: Bloch Equations (full coupled ODE system)
 * ================================================================ */

/**
 * Bloch equations in the laboratory frame:
 *
 *   dMx/dt = γ (M × B)_x − Mx/T₂
 *   dMy/dt = γ (M × B)_y − My/T₂
 *   dMz/dt = γ (M × B)_z − (Mz − M₀)/T₁
 *
 * External field: B = (B₁(t) cos(ωt), B₁(t) sin(ωt), B₀)
 *
 * In the rotating frame (at Larmor frequency), B₁ is effectively
 * stationary along x', eliminating the RF oscillation:
 *
 *   dMx'/dt =        + Δω·My'           − Mx'/T₂
 *   dMy'/dt = −Δω·Mx' + γ B₁·Mz        − My'/T₂
 *   dMz /dt =        − γ B₁·My' − (Mz−M₀)/T₁
 *
 * where Δω = ω₀ − ω_RF (off-resonance).
 *
 * Ref: Bloch (1946) Eq.(6–8); Haacke Ch.5, Eq.(5.1–5.14)
 */
void bloch_rhs_rotating_frame(double t, const double y[3], double dydt[3],
                              double B1_uT, double off_resonance_Hz,
                              double T1_s, double T2_s, double M0,
                              double gamma_bar_MHz_per_T);

/**
 * RK4 step for Bloch equations in the rotating frame.
 *
 * y[3] = {Mx', My', Mz}, t, dt in seconds.
 *
 * Returns magnetization magnitude for monitoring.
 */
double bloch_rk4_step(double t, double y[3], double dt_s,
                      double B1_uT, double off_resonance_Hz,
                      double T1_s, double T2_s, double M0,
                      double gamma_bar_MHz_per_T);

/**
 * Full RK4 simulation of a Bloch evolution over a time interval.
 *
 * Stores the trajectory at n_points evenly spaced time points.
 * For n_points=0, only the final state is returned.
 *
 * Returns the number of points actually computed.
 */
int bloch_simulate_trajectory(double t_start_s, double t_end_s,
                              double y[3], int n_points,
                              BlochState *trajectory,
                              double B1_uT, double off_resonance_Hz,
                              double T1_s, double T2_s, double M0,
                              double gamma_bar_MHz_per_T);

/* ================================================================
 * L5: Spin Echo and Gradient Echo Signal Equations
 * ================================================================ */

/**
 * Spin echo signal equation:
 *
 *   S_SE = M₀ · sin(α) · (1 − e^{-TR/T₁}) · e^{-TE/T₂} /
 *          (1 − cos(α)·e^{-TR/T₁})
 *
 * For α = 90°:
 *   S_SE = M₀ · (1 − e^{-TR/T₁}) · e^{-TE/T₂}
 *
 * Ref: Haacke Ch.6, Eq.(6.16b)
 */
double spin_echo_signal(double M0, double TR_ms, double TE_ms,
                        double T1_ms, double T2_ms, double flip_angle_deg);

/**
 * Gradient echo (spoiled) signal equation:
 *
 *   S_GE = M₀ · sin(α) · (1 − e^{-TR/T₁}) · e^{-TE/T₂*} /
 *          (1 − cos(α)·e^{-TR/T₁})
 *
 * Ref: Haacke Ch.6, Eq.(6.25)
 */
double gradient_echo_signal(double M0, double TR_ms, double TE_ms,
                            double T1_ms, double T2s_ms,
                            double flip_angle_deg);

/**
 * Ernst angle — optimal flip angle for maximum SNR at given TR.
 *
 *   α_Ernst = arccos(e^{-TR/T₁})
 *
 * This maximizes the steady-state transverse magnetization for
 * a given TR for the spoiled gradient echo sequence.
 *
 * Ref: Ernst & Anderson, Rev. Sci. Instrum. (1966)
 *      Haacke Ch.6, Eq.(6.26)
 */
double ernst_angle_rad(double TR_ms, double T1_ms);
double ernst_angle_deg(double TR_ms, double T1_ms);

/**
 * Steady-state signal for spoiled GE at Ernst angle:
 *
 *   S_SS = M₀ · (1 − e^{-TR/T₁}) / √(1 − e^{-2TR/T₁})  (approx for TE<<T2*)
 *
 * Ref: Haacke Ch.6
 */
double steady_state_signal_ge(double M0, double TR_ms, double TE_ms,
                              double T1_ms, double T2s_ms);

/* ================================================================
 * L5: Slice Selection
 * ================================================================ */

/**
 * Slice thickness from gradient strength and RF bandwidth:
 *
 *   Δz = Δf / (γ̄ · G_z)
 *
 * where:
 *   Δz        — slice thickness (mm)
 *   Δf        — RF pulse bandwidth (Hz ≈ 1/τ_RF for sinc pulse)
 *   γ̄         — gyromagnetic ratio (MHz/T)
 *   G_z       — slice-select gradient amplitude (mT/m)
 *
 * Typical: BW = 1 kHz, G_z = 10 mT/m, → Δz ≈ 2.35 mm
 *
 * Ref: Haacke Ch.7, Eq.(7.22)
 */
double slice_selection_thickness_mm(double bandwidth_Hz,
                                     double G_slice_mT_per_m,
                                     double gamma_bar_MHz_per_T);

/**
 * RF pulse bandwidth from time-bandwidth product.
 *
 * For a sinc pulse: BW ≈ N_lobes / τ_RF  (Hz)
 * where N_lobes is the number of zero-crossings.
 */
double rf_pulse_bandwidth_sinc(double pulse_duration_us, int n_lobes);

/* ================================================================
 * L5: Spatial Encoding — k-Space
 * ================================================================ */

/**
 * k-Space step per pixel:
 *
 *   Δk = 1 / FOV
 *
 * The k-space trajectory at time t is:
 *
 *   k_x(t) = (γ̄/2π) ∫₀ᵗ G_x(τ) dτ
 *   k_y(t) = (γ̄/2π) ∫₀ᵗ G_y(τ) dτ
 *
 * Ref: Haacke Ch.9; Ljunggren, JMR (1983)
 */
double k_space_step(double FOV_cm);

/**
 * Phase encode gradient amplitude for k_y step:
 *
 *   G_y = n · Δk_y / (γ̄ · τ_pe)
 *
 * where τ_pe is the phase-encode gradient duration.
 */
double phase_encode_gradient_mT_per_m(int n_phase, double FOV_cm,
                                       double tau_pe_us,
                                       double gamma_bar_MHz_per_T);

/**
 * Readout gradient amplitude for given BW/pixel:
 *
 *   G_x = BW / (γ̄ · FOV)
 *
 * Ref: Bernstein et al., Handbook, Ch.14
 */
double readout_gradient_mT_per_m(double BW_per_pixel_Hz, double FOV_cm,
                                  double gamma_bar_MHz_per_T);

/* ================================================================
 * L5: MRI Signal-to-Noise Ratio (SNR)
 * ================================================================ */

/**
 * MRI SNR model (simplified, 2D spin echo):
 *
 *   SNR ∝ Δx·Δy·Δz · √(NEX · Ny / BW)
 *
 * Including T1/T2 contrast dependence:
 *
 *   SNR = C · voxel_volume_mm³ · √(NEX · Ny / BW) ·
 *         (1 − e^{-TR/T₁}) · e^{-TE/T₂}
 *
 * Ref: Edelstein et al., JCAT (1986); Haacke Ch.13
 */
double mri_snr_2d(double voxel_volume_mm3, int NEX,
                  int Ny_readout, double BW_per_pixel_Hz,
                  double TR_ms, double TE_ms,
                  double T1_ms, double T2_ms, double M0);

/**
 * MRI acquisition time:
 *
 *   T_acq = TR · Ny · NEX  [for 2D SE]
 *
 * Ref: Haacke Ch.6
 */
double mri_acquisition_time_2d(double TR_ms, int Ny_phase, int NEX);

/* ================================================================
 * L5: Specific Absorption Rate (SAR)
 * ================================================================ */

/**
 * SAR (W/kg) from RF pulse:
 *
 *   SAR = σ · |E|² / (2ρ)
 *
 * Simplified: SAR ∝ (B₁)² · (flip angle)² · duty_cycle
 *
 * FDA limit: whole-body SAR ≤ 4 W/kg (15-min avg, normal mode)
 *
 * Ref: IEC 60601-2-33; Haacke Ch.27
 */
double sar_estimate(double B1_uT, double tau_RF_us, double TR_ms,
                    double conductivity_S_per_m, double density_kg_per_m3);

#endif /* MRI_PHYSICS_H */
