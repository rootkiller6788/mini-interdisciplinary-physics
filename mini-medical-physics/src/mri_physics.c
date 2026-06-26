/**
 * mri_physics.c — Magnetic Resonance Imaging Physics
 *
 * Implements: Larmor precession, T1/T2/T2* relaxation models,
 * Bloch equations (RK4 integration in the rotating frame),
 * spin echo / gradient echo signal equations, Ernst angle,
 * slice selection, k-space spatial encoding, SAR estimation.
 *
 * References:
 *   - Haacke, Brown, Thompson & Venkatesan, MRI (2nd Ed., 2014)
 *   - Bloch (1946), Phys. Rev. 70:460
 *   - Ernst & Anderson, Rev. Sci. Instrum. 37:93 (1966)
 *   - Bernstein, King & Zhou, Handbook of MRI Pulse Sequences (2004)
 *
 * Knowledge Coverage:
 *   L1 Definitions — LarmorFrequency, MRISignal, BlochState
 *   L4 Fundamental Laws — Larmor equation, Bloch equations (ODE system)
 *   L5 Algorithms — RK4 integration, signal equations, slice selection
 *   L6 Canonical — Spin echo, gradient echo, Ernst angle optimization
 */

#include "mri_physics.h"
#include <stdio.h>

/* ================================================================
 * L1: Larmor Frequency
 * ================================================================ */

LarmorFrequency larmor_frequency_calc(double B0_T,
                                       double gamma_bar_MHz_per_T) {
    LarmorFrequency lf;
    lf.B0_T = B0_T;
    lf.gamma_bar = gamma_bar_MHz_per_T;
    lf.f0_MHz = gamma_bar_MHz_per_T * B0_T;
    lf.omega_rad = lf.f0_MHz * 2.0 * M_PI * 1e6;
    return lf;
}

double larmor_h1_MHz(double B0_T) {
    return GAMMA_BAR_H1_MHZ_PER_T * B0_T;
}

/* ================================================================
 * L1: T1 Relaxation (Spin-Lattice)
 * ================================================================ */

double t1_recovery_Mz(double M0, double T1_ms, double t_ms, double Mz0) {
    /* M_z(t) = M₀ + (Mz₀ − M₀) × e^{−t/T₁}
     * Ref: Haacke Ch.4, Eq.(4.9)
     */
    if (T1_ms <= 0.0) return M0;
    return M0 + (Mz0 - M0) * exp(-t_ms / T1_ms);
}

double t1_saturation_recovery(double M0, double T1_ms, double t_ms) {
    /* After a 90° pulse: M_z(0) = 0.
     * M_z(t) = M₀ × (1 − e^{−t/T₁})
     */
    return t1_recovery_Mz(M0, T1_ms, t_ms, 0.0);
}

double t1_inversion_recovery(double M0, double T1_ms, double t_ms) {
    /* After a 180° inversion pulse: M_z(0) = −M₀.
     * M_z(t) = M₀ × (1 − 2 e^{−t/T₁})
     */
    return t1_recovery_Mz(M0, T1_ms, t_ms, -M0);
}

double t1_null_time_ms(double T1_ms) {
    /* TI = T₁ × ln(2) ≈ 0.693147 × T₁
     * At this inversion time, M_z crosses zero.
     *
     * Used in STIR (Short Tau Inversion Recovery) for fat suppression.
     * Ref: Haacke Ch.6
     */
    return T1_ms * log(2.0);
}

/* ================================================================
 * L1: T2 and T2* Relaxation
 * ================================================================ */

double t2_decay_Mxy(double Mxy0, double T2_ms, double t_ms) {
    /* M_xy(t) = M_xy(0) × e^{−t/T₂}
     * Ref: Haacke Ch.4, Eq.(4.15)
     */
    if (T2_ms <= 0.0) return Mxy0;
    return Mxy0 * exp(-t_ms / T2_ms);
}

double t2_star_Mxy(double Mxy0, double T2_ms, double T2s_ms, double t_ms) {
    /* M_xy(t) = M_xy(0) × e^{−t/T₂*}
     * where 1/T₂* = 1/T₂ + γ̄ × ΔB₀
     *
     * Ref: Haacke Ch.4, Eq.(4.38)
     */
    if (T2s_ms <= 0.0) return t2_decay_Mxy(Mxy0, T2_ms, t_ms);
    return Mxy0 * exp(-t_ms / T2s_ms);
}

double t2_star_from_t2_deltaB(double T2_ms, double gamma_bar_MHz_per_T,
                               double delta_B0_uT) {
    /* 1/T₂* = 1/T₂ + γ̄ · ΔB₀
     *
     * γ̄ in MHz/T = 10⁶ Hz/T
     * ΔB₀ in μT = 10⁻⁶ T
     * γ̄ · ΔB₀ ≈ 42.58 × 10⁶ × ΔB₀×10⁻⁶ = 42.58 × ΔB₀ (Hz)
     *
     * Convert to ms: R₂* = R₂ + γ̄·ΔB₀  (all in s⁻¹)
     *
     * Ref: Haacke Ch.4, Eq.(4.39–4.40)
     */
    if (T2_ms <= 0.0) return 0.0;
    double R2 = 1000.0 / T2_ms; /* s⁻¹ */
    double gamma_Hz_per_uT = gamma_bar_MHz_per_T * 1.0; /* MHz/T → Hz/μT */
    double R2_prime = gamma_Hz_per_uT * delta_B0_uT * 1e3; /* Hz → s⁻¹ */
    double R2_star = R2 + R2_prime;
    if (R2_star <= 0.0) return T2_ms; /* No broadening */
    return 1000.0 / R2_star;
}

/* ================================================================
 * L4: Bloch Equations — Rotating Frame RHS
 * ================================================================ */

void bloch_rhs_rotating_frame(double t, const double y[3], double dydt[3],
                              double B1_uT, double off_resonance_Hz,
                              double T1_s, double T2_s, double M0,
                              double gamma_bar_MHz_per_T) {
    /* Bloch equations in the rotating frame (x', y', z):
     *
     *   dMx'/dt =           + Δω·My'          − Mx'/T₂
     *   dMy'/dt = −Δω·Mx'  + γB₁·Mz          − My'/T₂
     *   dMz/dt  =           − γB₁·My' − (Mz−M₀)/T₁
     *
     * where:
     *   Δω = 2π × off_resonance_Hz    (rad/s)
     *   γB₁ = 2π × γ̄[MHz/T] × B₁[uT] × 1e-6  [Hz]
     *         = 2π × γ̄ × B₁[μT]  [rad/s]
     *
     * Ref: Haacke Ch.5, Eq.(5.9–5.14)
     */
    (void)t; /* Autonomous system, no explicit time dependence */
    double Mx = y[0], My = y[1], Mz = y[2];

    /* Convert off-resonance and B1 to rad/s */
    double dw = TWOPI * off_resonance_Hz;
    double omega1 = TWOPI * gamma_bar_MHz_per_T * B1_uT * 1e-6;
    /* gamma_bar in MHz/T, B1 in μT
     * MHz/T × μT = 10⁶ Hz/T × 10⁻⁶ T = Hz
     * × 2π = rad/s  ✓ */

    /* T1 and T2 relaxation rates */
    double R1 = (T1_s > 0.0) ? (1.0 / T1_s) : 0.0;
    double R2 = (T2_s > 0.0) ? (1.0 / T2_s) : 0.0;

    dydt[0] =           dw * My           - R2 * Mx;
    dydt[1] = -dw * Mx  + omega1 * Mz     - R2 * My;
    dydt[2] =           - omega1 * My     - R1 * (Mz - M0);
}

/* ================================================================
 * L5: RK4 Step for Bloch Equations
 * ================================================================ */

double bloch_rk4_step(double t, double y[3], double dt_s,
                      double B1_uT, double off_resonance_Hz,
                      double T1_s, double T2_s, double M0,
                      double gamma_bar_MHz_per_T) {
    /* Fourth-order Runge-Kutta integration step.
     *
     * Standard RK4 for a 3D ODE: y' = f(t, y)
     *   k1 = f(t_n, y_n) · h
     *   k2 = f(t_n + h/2, y_n + k1/2) · h
     *   k3 = f(t_n + h/2, y_n + k2/2) · h
     *   k4 = f(t_n + h, y_n + k3) · h
     *   y_{n+1} = y_n + (k1 + 2k2 + 2k3 + k4) / 6
     *
     * Ref: Press et al., Numerical Recipes, Ch.17.1
     */
    double y_temp[3], dydt[3];
    double k1[3], k2[3], k3[3], k4[3];
    double half_dt = 0.5 * dt_s;
    int i;

    /* k1 */
    bloch_rhs_rotating_frame(t, y, dydt,
                             B1_uT, off_resonance_Hz,
                             T1_s, T2_s, M0, gamma_bar_MHz_per_T);
    for (i = 0; i < 3; i++) k1[i] = dt_s * dydt[i];

    /* k2 */
    for (i = 0; i < 3; i++) y_temp[i] = y[i] + 0.5 * k1[i];
    bloch_rhs_rotating_frame(t + half_dt, y_temp, dydt,
                             B1_uT, off_resonance_Hz,
                             T1_s, T2_s, M0, gamma_bar_MHz_per_T);
    for (i = 0; i < 3; i++) k2[i] = dt_s * dydt[i];

    /* k3 */
    for (i = 0; i < 3; i++) y_temp[i] = y[i] + 0.5 * k2[i];
    bloch_rhs_rotating_frame(t + half_dt, y_temp, dydt,
                             B1_uT, off_resonance_Hz,
                             T1_s, T2_s, M0, gamma_bar_MHz_per_T);
    for (i = 0; i < 3; i++) k3[i] = dt_s * dydt[i];

    /* k4 */
    for (i = 0; i < 3; i++) y_temp[i] = y[i] + k3[i];
    bloch_rhs_rotating_frame(t + dt_s, y_temp, dydt,
                             B1_uT, off_resonance_Hz,
                             T1_s, T2_s, M0, gamma_bar_MHz_per_T);
    for (i = 0; i < 3; i++) k4[i] = dt_s * dydt[i];

    /* Update */
    for (i = 0; i < 3; i++) {
        y[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
    }
    return sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
}

int bloch_simulate_trajectory(double t_start_s, double t_end_s,
                              double y[3], int n_points,
                              BlochState *trajectory,
                              double B1_uT, double off_resonance_Hz,
                              double T1_s, double T2_s, double M0,
                              double gamma_bar_MHz_per_T) {
    /* Simulate Bloch evolution from t_start to t_end.
     *
     * n_points: number of output points including initial state.
     * dt is chosen adaptively based on the Nyquist criterion for
     * the fastest precession (off-resonance or B1).
     */
    if (n_points < 2) {
        /* Just return final state */
        double t = t_start_s;
        double dur = t_end_s - t_start_s;
        double dt_min = 1e-6; /* 1 μs minimum step */
        double B1_eff_Hz = gamma_bar_MHz_per_T * B1_uT * 1e-6;
        double max_freq = fmax(fabs(off_resonance_Hz), B1_eff_Hz);
        if (max_freq < 1.0) max_freq = 1.0;
        double dt = 1.0 / (20.0 * max_freq); /* 20 steps per period */
        if (dt < dt_min) dt = dt_min;
        if (dt > dur / 10.0) dt = dur / 10.0;
        while (t < t_end_s) {
            double step = dt;
            if (t + step > t_end_s) step = t_end_s - t;
            bloch_rk4_step(t, y, step,
                           B1_uT, off_resonance_Hz,
                           T1_s, T2_s, M0, gamma_bar_MHz_per_T);
            t += step;
        }
        return 0;
    }

    /* Store trajectory at n_points */
    double dt_out = (t_end_s - t_start_s) / (double)(n_points - 1);
    int pt;
    trajectory[0].Mx = y[0];
    trajectory[0].My = y[1];
    trajectory[0].Mz = y[2];
    trajectory[0].t_ms = t_start_s * 1e3;
    trajectory[0].B1_uT = B1_uT;

    for (pt = 1; pt < n_points; pt++) {
        double t_target = t_start_s + pt * dt_out;
        double t = t_start_s + (pt - 1) * dt_out;
        double B1_eff_Hz = gamma_bar_MHz_per_T * B1_uT * 1e-6;
        double max_freq = fmax(fabs(off_resonance_Hz), B1_eff_Hz);
        if (max_freq < 1.0) max_freq = 1.0;
        double dt_inner = 1.0 / (20.0 * max_freq);
        double dt_min = 1e-6;
        if (dt_inner < dt_min) dt_inner = dt_min;
        while (t < t_target) {
            double step = dt_inner;
            if (t + step > t_target) step = t_target - t;
            bloch_rk4_step(t, y, step,
                           B1_uT, off_resonance_Hz,
                           T1_s, T2_s, M0, gamma_bar_MHz_per_T);
            t += step;
        }
        trajectory[pt].Mx = y[0];
        trajectory[pt].My = y[1];
        trajectory[pt].Mz = y[2];
        trajectory[pt].t_ms = t_target * 1e3;
        trajectory[pt].B1_uT = B1_uT;
    }
    return n_points;
}

/* ================================================================
 * L5: Spin Echo Signal Equation
 * ================================================================ */

double spin_echo_signal(double M0, double TR_ms, double TE_ms,
                        double T1_ms, double T2_ms, double flip_angle_deg) {
    /* Spin echo signal (steady-state, SE sequence):
     *
     * S_SE = M₀ · sin(α) · (1 − e^{−TR/T₁}) · e^{−TE/T₂}
     *        / (1 − cos(α) · e^{−TR/T₁})
     *
     * For α = 90°:
     *   S_SE = M₀ · (1 − e^{−TR/T₁}) · e^{−TE/T₂}
     *
     * For α = 180°:
     *   S_SE = 0  (no transverse component after 180°)
     *
     * Ref: Haacke Ch.6, Eq.(6.16a)
     */
    if (T1_ms <= 0.0 || T2_ms <= 0.0) return 0.0;
    double alpha_rad = flip_angle_deg * M_PI / 180.0;
    double sin_alpha = sin(alpha_rad);
    double cos_alpha = cos(alpha_rad);
    double E1 = exp(-TR_ms / T1_ms);
    double E2 = exp(-TE_ms / T2_ms);
    double denom = 1.0 - cos_alpha * E1;
    if (fabs(denom) < 1e-30) return 0.0;
    return M0 * sin_alpha * (1.0 - E1) * E2 / denom;
}

/* ================================================================
 * L5: Gradient Echo Signal Equation (Spoiled)
 * ================================================================ */

double gradient_echo_signal(double M0, double TR_ms, double TE_ms,
                            double T1_ms, double T2s_ms,
                            double flip_angle_deg) {
    /* Spoiled gradient echo (steady-state, RF-spoiled):
     *
     * S_GE = M₀ · sin(α) · (1 − e^{−TR/T₁}) · e^{−TE/T₂*}
     *        / (1 − cos(α) · e^{−TR/T₁})
     *
     * T₂* replaces T₂ because gradient echoes do not refocus
     * static field inhomogeneity.
     *
     * Ref: Haacke Ch.6, Eq.(6.25)
     */
    if (T1_ms <= 0.0 || T2s_ms <= 0.0) return 0.0;
    double alpha_rad = flip_angle_deg * M_PI / 180.0;
    double sin_alpha = sin(alpha_rad);
    double cos_alpha = cos(alpha_rad);
    double E1 = exp(-TR_ms / T1_ms);
    double E2s = exp(-TE_ms / T2s_ms);
    double denom = 1.0 - cos_alpha * E1;
    if (fabs(denom) < 1e-30) return 0.0;
    return M0 * sin_alpha * (1.0 - E1) * E2s / denom;
}

/* ================================================================
 * L5: Ernst Angle — Optimal Flip Angle
 * ================================================================ */

double ernst_angle_rad(double TR_ms, double T1_ms) {
    /* α_Ernst = arccos(e^{−TR/T₁})
     *
     * This flip angle maximizes the steady-state signal for
     * a given TR in the spoiled gradient echo sequence.
     *
     * Ref: Ernst & Anderson (1966); Haacke Ch.6, Eq.(6.26)
     */
    if (T1_ms <= 0.0) return 0.0;
    double E1 = exp(-TR_ms / T1_ms);
    if (E1 > 1.0) E1 = 1.0;
    if (E1 < -1.0) E1 = -1.0;
    return acos(E1);
}

double ernst_angle_deg(double TR_ms, double T1_ms) {
    return ernst_angle_rad(TR_ms, T1_ms) * 180.0 / M_PI;
}

double steady_state_signal_ge(double M0, double TR_ms, double TE_ms,
                              double T1_ms, double T2s_ms) {
    /* Signal at Ernst angle for spoiled GE:
     * S_SS ≈ M₀ · (1 − e^{−TR/T₁}) / √(1 − e^{−2TR/T₁})  (TE << T₂* limit)
     *
     * More accurately using the Ernst formula:
     * S_SS(α=α_E) = M₀ · sin(α_E) · (1 − E₁) / (1 − cos(α_E)·E₁) · e^{−TE/T₂*}
     */
    double alpha_rad = ernst_angle_rad(TR_ms, T1_ms);
    return gradient_echo_signal(M0, TR_ms, TE_ms, T1_ms, T2s_ms,
                                alpha_rad * 180.0 / M_PI);
}

/* ================================================================
 * L5: Slice Selection
 * ================================================================ */

double slice_selection_thickness_mm(double bandwidth_Hz,
                                     double G_slice_mT_per_m,
                                     double gamma_bar_MHz_per_T) {
    /* Δz = Δf / (γ̄ · G_z)
     *
     * Δz: slice thickness (mm)
     * Δf: RF pulse bandwidth (Hz)
     * γ̄: gyromagnetic ratio (MHz/T) = 42.58 MHz/T for ¹H
     * G_z: slice-select gradient (mT/m) = 10⁻³ T/m per mT/m
     *
     * γ̄[MHz/T] × G_z[mT/m] = 10⁶ Hz/T × 10⁻³ T/m × G_z[mT/m]
     *                       = 10³ × G_z[mT/m]  Hz/m
     *                       = 10⁻³ × G_z  Hz/mm
     *
     * So Δf / (γ̄ × G_z) = Δf[Hz] / (γ̄[MHz/T] × G_z[mT/m])
     *
     * Δz[mm] = BW[Hz] / (γ̄[MHz/T] × G_z[mT/m] × 10⁻³)
     *
     * Ref: Haacke Ch.7, Eq.(7.22)
     */
    if (G_slice_mT_per_m <= 0.0 || gamma_bar_MHz_per_T <= 0.0) return INFINITY;
    double gamma_per_mT = gamma_bar_MHz_per_T * 1e-3; /* Hz/mm per mT/m */
    return bandwidth_Hz / (gamma_per_mT * G_slice_mT_per_m);
}

double rf_pulse_bandwidth_sinc(double pulse_duration_us, int n_lobes) {
    /* BW ≈ N_lobes / τ_RF  (Hz)
     *
     * For a sinc pulse with N_lobes zero-crossings:
     *   sinc(t) = sin(π N_lobes t/τ) / (π N_lobes t/τ)
     *
     * Time-bandwidth product TBW = N_lobes.
     * BW ≈ TBW / τ
     *
     * Ref: Haacke Ch.7; Bernstein et al., Handbook, Ch.14
     */
    if (pulse_duration_us <= 0.0) return INFINITY;
    return (double)n_lobes / pulse_duration_us * 1e6;
}

/* ================================================================
 * L5: k-Space Encoding
 * ================================================================ */

double k_space_step(double FOV_cm) {
    /* Δk = 1 / FOV  [cm⁻¹]
     *
     * Nyquist criterion: two samples per FOV cycle.
     * Ref: Haacke Ch.9, Eq.(9.1)
     */
    if (FOV_cm <= 0.0) return INFINITY;
    return 1.0 / FOV_cm;
}

double phase_encode_gradient_mT_per_m(int n_phase, double FOV_cm,
                                       double tau_pe_us,
                                       double gamma_bar_MHz_per_T) {
    /* Phase-encode gradient for k_y encoding:
     *
     * k_y = (γ̄/2π) × G_y × τ_pe  (the k-space position)
     *
     * For the n-th phase-encode step: Δk_y = 1 / FOV
     *   k_y(n) = (n − N/2) × Δk_y  for N encode steps
     *
     *   G_y = k_y(n) / (γ̄ × τ_pe)
     *
     * Ref: Bernstein et al., Handbook, Ch.14
     */
    if (FOV_cm <= 0.0 || tau_pe_us <= 0.0 || gamma_bar_MHz_per_T <= 0.0)
        return 0.0;
    double dky = 1.0 / FOV_cm; /* cm⁻¹ */
    double ky = (double)n_phase * dky;
    /* ky in cm⁻¹, convert to m⁻¹ */
    ky *= 100.0; /* m⁻¹ */
    /* G = ky / (γ̄ × τ)  [T/m] */
    double gamma_rad = gamma_bar_MHz_per_T * 2.0 * M_PI * 1e6; /* rad/s/T */
    double tau_s = tau_pe_us * 1e-6;
    double G_T_per_m = ky / (gamma_rad * tau_s);
    return G_T_per_m * 1e3; /* T/m → mT/m */
}

double readout_gradient_mT_per_m(double BW_per_pixel_Hz, double FOV_cm,
                                  double gamma_bar_MHz_per_T) {
    /* Readout gradient for frequency encoding:
     *
     * G_x = BW / (γ̄ × FOV)
     *
     * where γ̄ = γ/(2π) in Hz/T.
     *
     * Ref: Bernstein et al., Handbook, Ch.14; Haacke Ch.9
     */
    if (FOV_cm <= 0.0 || gamma_bar_MHz_per_T <= 0.0) return 0.0;
    double gamma_rad = gamma_bar_MHz_per_T * 1e6; /* Hz/T */
    double FOV_m = FOV_cm * 0.01;
    return BW_per_pixel_Hz / (gamma_rad * FOV_m) * 1e3; /* T/m → mT/m */
}

/* ================================================================
 * L5: MRI SNR
 * ================================================================ */

double mri_snr_2d(double voxel_volume_mm3, int NEX,
                  int Ny_readout, double BW_per_pixel_Hz,
                  double TR_ms, double TE_ms,
                  double T1_ms, double T2_ms, double M0) {
    /* MRI SNR model (2D spin echo, Edelstein et al. 1986):
     *
     * SNR ∝ ΔV · √(NEX · Ny / BW) · (1 − e^{−TR/T₁}) · e^{−TE/T₂}
     *
     * The voxel volume ΔV = Δx·Δy·Δz determines the number of
     * spins contributing to the signal.
     *
     * Noise bandwidth: BW_3dB = BW_per_pixel / Nx_readout.
     * Noise ∝ √BW, so SNR ∝ 1/√BW.
     *
     * Ref: Edelstein et al., JCAT 10:522 (1986); Haacke Ch.13
     */
    if (BW_per_pixel_Hz <= 0.0 || T1_ms <= 0.0 || T2_ms <= 0.0) return 0.0;
    double contrast = (1.0 - exp(-TR_ms / T1_ms)) * exp(-TE_ms / T2_ms);
    double snr = voxel_volume_mm3
                * sqrt((double)NEX * (double)Ny_readout / BW_per_pixel_Hz)
                * contrast * M0;
    return snr;
}

double mri_acquisition_time_2d(double TR_ms, int Ny_phase, int NEX) {
    /* T_acq = TR × Ny × NEX  [ms]
     *
     * Typical 2D SE: TR=500 ms, Ny=256, NEX=1 → T_acq ≈ 2.1 min
     *
     * Ref: Haacke Ch.6
     */
    return TR_ms * (double)Ny_phase * (double)NEX;
}

/* ================================================================
 * L5: SAR Estimation
 * ================================================================ */

double sar_estimate(double B1_uT, double tau_RF_us, double TR_ms,
                    double conductivity_S_per_m, double density_kg_per_m3) {
    /* SAR = σ · |E|² / (2ρ)  [W/kg]
     *
     * |E| relates to B₁ via the Faraday law:
     * |E| ≈ (ω₀ · B₁ · r) / 2
     *
     * For a cylindrical body of radius ~0.15 m at 3 T (128 MHz):
     * |E| ≈ 2π × 128×10⁶ × 10⁻⁵ T × 0.15 m / 2 ≈ 600 V/m
     *
     * Mean SAR over TR: SAR_avg = SAR_peak × (τ_RF / TR)
     *
     * Simplified: SAR ∝ B₁² · duty_cycle
     *
     * Ref: IEC 60601-2-33; Haacke Ch.27
     */
    if (TR_ms <= 0.0 || density_kg_per_m3 <= 0.0) return 0.0;
    /* B₁ in μT → T: × 10⁻⁶ */
    double B1_T = B1_uT * 1e-6;
    /* Approximate E field from B₁ (conservative body model):
     * E ≈ ω₀ · B₁ · r_eff,  r_eff ≈ 0.15 m for human torso
     * For ¹H: ω₀ ≈ 2π × 128 MHz at 3 T, scaling linearly with field.
     * Actually, let's use the simple: E ≈ σ·B₁ directly relies on
     * Faraday, but for our simplified model:
     *   SAR = (π · σ · r² · f² · B₁²) / ρ  (IEC simplified)
     */
    double r_eff_m = 0.18; /* effective body radius */
    double f_Hz = 128.0e6; /* typical B0 frequency, approximate */
    double E_rms_sq = M_PI * M_PI * f_Hz * f_Hz * r_eff_m * r_eff_m
                      * B1_T * B1_T;
    double sar_peak = conductivity_S_per_m * E_rms_sq
                     / (2.0 * density_kg_per_m3);
    double duty_cycle = tau_RF_us * 1e-6 / (TR_ms * 1e-3);
    return sar_peak * duty_cycle;
}
