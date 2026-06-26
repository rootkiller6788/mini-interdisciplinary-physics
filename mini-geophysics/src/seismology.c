/**
 * @file seismology.c
 * @brief Seismic wave propagation, earthquake mechanics, and
 *        magnitude-frequency statistics.
 *
 * Knowledge: L1 (Wave velocities), L2 (Elastic wave theory),
 *            L3 (Wave equation), L4 (Snell's law),
 *            L5 (Travel time, location), L6 (GR law, magnitude)
 *
 * Reference: Aki & Richards (2002), Quantitative Seismology.
 *            Shearer (2009), Introduction to Seismology.
 *            Hanks & Kanamori (1979), JGR 84, 2348-2350.
 */

#include "seismology.h"
#include <math.h>
#include <float.h>

/* ================================================================
 * L1: P-wave and S-wave velocities
 * ================================================================
 *
 * These are the most fundamental measurable quantities in
 * seismology. From them we infer Earth's internal composition,
 * temperature, and phase.
 *
 * P (primary): compressional, fastest, particles move || k
 * S (secondary): shear, slower, particles move ⊥ k
 *
 * Oldham (1906) identified P, S, and surface waves on seismograms,
 * and noted S-wave shadow → liquid outer core.
 */
double p_wave_velocity(double K, double mu, double rho)
{
    if (rho <= 0.0 || K < 0.0 || mu < 0.0) return -1.0;
    double modulus = K + (4.0 / 3.0) * mu;
    if (modulus <= 0.0) return 0.0;
    return sqrt(modulus / rho);
}

double s_wave_velocity(double mu, double rho)
{
    if (rho <= 0.0 || mu < 0.0) return -1.0;
    if (mu == 0.0) return 0.0; /* fluid — no shear waves */
    return sqrt(mu / rho);
}

/* ================================================================
 * L2: Poisson's ratio from Vp/Vs
 * ================================================================
 *
 * ν = ½ · [(Vp/Vs)² - 2] / [(Vp/Vs)² - 1]
 *
 * Poisson's ratio is a key lithology indicator:
 *   ν = 0.25: competent crystalline rock
 *   ν = 0.30: sandstone
 *   ν = 0.35: shale
 *   ν = 0.40: unconsolidated sediment
 *   ν = 0.50: fluid (incompressible)
 */
double poisson_ratio_from_vpvs(double vp, double vs)
{
    if (vs <= 0.0 || vp <= 0.0) return -1.0;
    double ratio = vp / vs;
    double ratio_sq = ratio * ratio;
    double denom = 2.0 * (ratio_sq - 1.0);
    if (denom <= 0.0) return -1.0;
    return (ratio_sq - 2.0) / denom;
}

double bulk_modulus_from_velocities(double vp, double vs, double rho)
{
    if (rho <= 0.0 || vp < 0.0 || vs < 0.0) return -1.0;
    return rho * (vp * vp - (4.0 / 3.0) * vs * vs);
}

double shear_modulus_from_vs(double vs, double rho)
{
    if (rho <= 0.0 || vs < 0.0) return -1.0;
    return rho * vs * vs;
}

/* ================================================================
 * L1+L6: Rayleigh and Love wave velocities
 * ================================================================
 *
 * Rayleigh waves: surface waves on a homogeneous half-space.
 * Vr/Vs = (0.87 + 1.12ν)/(1+ν)  approximate
 *
 * Love waves: SH surface waves trapped in a low-velocity layer
 * over a faster half-space. Phase velocity depends on frequency
 * (dispersive). At high frequency: V ≈ Vs_layer.
 * At low frequency: V ≈ Vs_substrate.
 */
double rayleigh_wave_velocity(double vs, double nu)
{
    if (vs <= 0.0 || nu < 0.0 || nu >= 0.5) return -1.0;
    double factor = (0.87 + 1.12 * nu) / (1.0 + nu);
    return vs * factor;
}

double love_wave_velocity_approx(double vs_layer, double vs_substrate,
                                  double f, double H)
{
    if (vs_layer <= 0.0 || vs_substrate < vs_layer || f <= 0.0 || H <= 0.0)
        return -1.0;

    /* For very high frequencies (small wavelength / H), V ≈ Vs_layer */
    /* For very low frequencies, V ≈ Vs_substrate */
    /* Transition controlled by dimensionless freq f* = f*H/Vs_layer */
    double fstar = f * H / vs_layer;

    /* Sigmoid-like interpolation between the two limits */
    double weight = 1.0 / (1.0 + fstar * fstar);
    return vs_substrate * (1.0 - weight) + vs_layer * weight;
}

/* ================================================================
 * L4: Snell's law for elastic waves
 * ================================================================
 *
 * sin(i₁)/V₁ = sin(i₂)/V₂  (Fermat's principle consequence)
 *
 * When V₂ < V₁, the refracted angle is less than incident.
 * When V₂ > V₁ and sin(i₁)·V₂/V₁ > 1 → total reflection
 *   → critical angle i_c = asin(V₁/V₂)
 *
 * This is the basis for seismic refraction surveys and
 * the discovery of the Moho (Mohorovicic 1909).
 */
double snell_refraction(double i1_rad, double v1, double v2)
{
    if (v1 <= 0.0 || v2 <= 0.0) return -1.0;
    double sin_i1 = sin(i1_rad);
    double sin_i2 = sin_i1 * v2 / v1;
    if (sin_i2 > 1.0) return -1.0; /* total reflection */
    return asin(sin_i2);
}

double critical_angle(double v1, double v2)
{
    if (v1 <= 0.0 || v2 <= v1) return -1.0;
    return asin(v1 / v2);
}

/* ================================================================
 * L5: Head wave travel time (two-layer case)
 * ================================================================
 *
 * Direct wave: t = x/V₁
 * Reflected wave: t = √(x² + 4h²) / V₁
 * Head wave: t = x/V₂ + 2h·cos(i_c)/V₁
 *
 * The intercept time t_i = 2h·cos(i_c)/V₁ gives layer thickness:
 *   h = t_i·V₁ / (2·cos(i_c))
 *
 * This was Mohorovicic's key insight for discovering the Moho.
 */
double head_wave_travel_time(double x, double h, double v1, double v2)
{
    if (v1 <= 0.0 || v2 <= v1 || h <= 0.0 || x < 0.0) return -1.0;
    double i_c = critical_angle(v1, v2);
    if (i_c < 0.0) return -1.0;
    return x / v2 + 2.0 * h * cos(i_c) / v1;
}

/* ================================================================
 * L5: NMO travel time
 * ================================================================
 *
 * For a flat horizontal reflector at zero-offset time t₀:
 *   t²(x) = t₀² + x²/Vrms²
 *
 * Vrms is the root-mean-square velocity down to the reflector.
 * The moveout Δt = t(x) - t₀ is used for velocity analysis
 * in reflection seismology.
 */
double nmo_travel_time(double t0, double x, double v_rms)
{
    if (t0 <= 0.0 || v_rms <= 0.0 || x < 0.0) return -1.0;
    return sqrt(t0 * t0 + (x * x) / (v_rms * v_rms));
}

/* ================================================================
 * L6: Earthquake source mechanics
 * ================================================================
 *
 * Seismic moment M₀ is the fundamental measure of earthquake size.
 * M₀ = μ · A · D_slip
 *
 * For the 2004 Sumatra earthquake:
 *   μ ≈ 4×10¹⁰ Pa, A ≈ 1300×150 km², D ≈ 15 m
 *   M₀ ≈ 1.2×10²³ N·m → Mw ≈ 9.3
 */
double seismic_moment(double mu, double area, double slip)
{
    if (mu <= 0.0 || area <= 0.0 || slip < 0.0) return -1.0;
    return mu * area * slip;
}

/* ================================================================
 * L6: Moment magnitude (Hanks & Kanamori 1979)
 * ================================================================
 *
 * Mw = (2/3)·log₁₀(M₀) - 6.07   (M₀ in N·m)
 *
 * The constant 6.07 arises from:
 *   Mw = (2/3)·(log₁₀(M₀ [dyne·cm]) - 16.1)
 *   = (2/3)·(log₁₀(M₀ [N·m]) + 7 - 16.1)
 *   = (2/3)·log₁₀(M₀ [N·m]) - 6.07
 *
 * For M₀ = 10¹⁸ N·m: Mw ≈ (2/3)·18 - 6.07 ≈ 5.93
 * (roughly magnitude 6)
 */
double moment_magnitude(double M0)
{
    if (M0 <= 0.0) return -DBL_MAX;
    return (2.0 / 3.0) * log10(M0) - 6.07;
}

/* ================================================================
 * L6: Gutenberg-Richter frequency-magnitude distribution
 * ================================================================
 *
 * log₁₀(N≥M) = a - b·M
 *
 * where:
 *   N≥M = number of earthquakes per year ≥ magnitude M
 *   a   = 10-year-a-value (productivity, regional)
 *   b   = b-value (typically ~1.0)
 *
 * Globally, about 1 M≥8, 15 M≥7, 150 M≥6, 1500 M≥5 per year.
 *
 * The b-value changes with differential stress:
 *   b ≈ 0.6-0.8 → compressional regimes
 *   b ≈ 1.0-1.3 → extensional regimes (Schorlemmer et al. 2005)
 */
double gutenberg_richter_logN(double M, double a, double b)
{
    if (b <= 0.0) return -DBL_MAX;
    return a - b * M;
}

double gutenberg_richter_rate(double M, double a, double b)
{
    if (b <= 0.0) return -1.0;
    return pow(10.0, a - b * M);
}

/* ================================================================
 * L5: Source corner frequency — Brune (1970) omega-squared model
 * ================================================================
 *
 * The source spectrum is flat below fc and decays as f⁻² above fc.
 * fc ≈ 4.9×10⁶ · β · (Δσ/M₀)^{1/3}  [β in km/s, M₀ in dyne·cm]
 *
 * Converted to SI: fc ≈ 0.49 · Vs · (Δσ/M₀)^{1/3}
 */
double source_corner_frequency(double vs_km_s, double stress_drop, double M0)
{
    if (vs_km_s <= 0.0 || stress_drop <= 0.0 || M0 <= 0.0) return -1.0;
    /* Convert M0 from N·m to dyne·cm */
    double M0_cgs = M0 * 1e7;
    double factor = pow(stress_drop / M0_cgs, 1.0 / 3.0);
    return 4.9e6 * vs_km_s * factor;
}

/* ================================================================
 * L6: Stress drop — circular crack (Eshelby 1957)
 * ================================================================
 *
 * Δσ = (7/16)·M₀ / r³
 *
 * This relates earthquake size to stress release.
 * Typical stress drops: 0.1-10 MPa (1-100 bars)
 * Intraplate earthquakes often have higher stress drops
 * than interplate ones.
 */
double stress_drop_circular(double M0, double r)
{
    if (M0 <= 0.0 || r <= 0.0) return -1.0;
    return (7.0 / 16.0) * M0 / (r * r * r);
}

/* ================================================================
 * L5: Earthquake location — predicted arrival time
 * ================================================================
 *
 * For a homogeneous half-space model:
 *   t_pred = t₀ + R/Vp
 *   R = √((x_s - x_e)² + (y_s - y_e)² + (z_s - z_e)²)
 *
 * Seismology convention: z positive downward.
 */
double predicted_arrival_time(double t0,
                               double stn_x, double stn_y, double stn_z,
                               double eq_x, double eq_y, double eq_z,
                               double vp)
{
    if (vp <= 0.0) return -1.0;
    double dx = stn_x - eq_x;
    double dy = stn_y - eq_y;
    double dz = stn_z - eq_z;
    double dist = sqrt(dx*dx + dy*dy + dz*dz);
    if (dist < 1e-10) return t0;
    return t0 + dist / vp;
}

double travel_time_residual(double t_obs, double t_pred)
{
    return t_obs - t_pred;
}

/* ================================================================
 * L5: Geiger partial derivatives for earthquake location
 * ================================================================
 *
 * ∂t/∂x = (x_eq - x_stn) / (Vp·R)
 * ∂t/∂y = (y_eq - y_stn) / (Vp·R)
 * ∂t/∂z = (z_eq - z_stn) / (Vp·R)
 * ∂t/∂t₀ = 1
 *
 * These are the elements of the Jacobian matrix G in
 * G·Δm = Δd, solved iteratively to locate earthquakes.
 */
void geiger_partial_derivatives(double stn_x, double stn_y, double stn_z,
                                 double eq_x, double eq_y, double eq_z,
                                 double vp,
                                 double *dtdx, double *dtdy, double *dtdz)
{
    double dx = eq_x - stn_x;
    double dy = eq_y - stn_y;
    double dz = eq_z - stn_z;
    double dist = sqrt(dx*dx + dy*dy + dz*dz);

    if (dist < 1e-10 || vp <= 0.0) {
        *dtdx = *dtdy = *dtdz = 0.0;
        return;
    }
    *dtdx = dx / (vp * dist);
    *dtdy = dy / (vp * dist);
    *dtdz = dz / (vp * dist);
}

/* ================================================================
 * L5: Attenuation — Quality factor Q
 * ================================================================
 *
 * Seismic waves lose energy as they propagate due to:
 *  - Intrinsic attenuation (heat, mineral physics)
 *  - Scattering (heterogeneities)
 *
 * A(f, t) = A₀·exp(-π·f·∫dt/Q)
 *
 * t* = ∫dt/Q is the path-integrated attenuation.
 * For body waves: t* ≈ 1 s for P, ≈ 4 s for S.
 * S-waves attenuate more because shear motion dissipates more.
 */
double seismic_attenuation(double A0, double f, double t, double Q)
{
    if (A0 < 0.0 || f < 0.0 || t < 0.0 || Q <= 0.0) return -1.0;
    return A0 * exp(-M_PI * f * t / Q);
}

double t_star(double travel_time, double Q_eff)
{
    if (travel_time < 0.0 || Q_eff <= 0.0) return -1.0;
    return travel_time / Q_eff;
}

/* ================================================================
 * L6: Normal-incidence reflection coefficient
 * ================================================================
 *
 * R = (Z₂ - Z₁)/(Z₂ + Z₁)
 * Z = ρVp  (acoustic impedance)
 *
 * This is the "bright spot" formula in hydrocarbon exploration.
 * Gas sands have low impedance → strong negative reflection.
 *
 * The sign convention: positive R means impedance increases
 * downward (hard layer below soft).
 */
double normal_reflection_coefficient(double rho1, double vp1,
                                      double rho2, double vp2)
{
    double Z1 = rho1 * vp1;
    double Z2 = rho2 * vp2;
    if (Z1 <= 0.0 || Z2 <= 0.0) return -2.0;
    return (Z2 - Z1) / (Z2 + Z1);
}

/* ================================================================
 * L5: Aki-Richards P-P reflection coefficient (linearized)
 * ================================================================
 *
 * Rₚₚ(θ) ≈ A + B·sin²θ + C·sin²θ·tan²θ
 *
 * A = (1/2)·(ΔVp/Vp + Δρ/ρ)         [intercept]
 * B = (1/2)·ΔVp/Vp - 4(Vs/Vp)²·ΔVs/Vs - 2(Vs/Vp)²·Δρ/ρ  [gradient]
 *
 * This is the foundation of AVO (amplitude-versus-offset) analysis
 * for direct hydrocarbon detection.
 *
 * Aki & Richards (1980, 2002), Quantitative Seismology, Ch. 5.
 */
double aki_richards_pp(double vp_avg, double vs_avg, double rho_avg,
                        double dvp, double dvs, double drho,
                        double theta_rad)
{
    if (vp_avg <= 0.0 || vs_avg <= 0.0 || rho_avg <= 0.0)
        return -2.0;

    double sin2 = sin(theta_rad) * sin(theta_rad);
    double tan2 = tan(theta_rad) * tan(theta_rad);

    double A = 0.5 * (dvp / vp_avg + drho / rho_avg);

    double vs_vp_ratio = vs_avg / vp_avg;
    double vs_vp_sq = vs_vp_ratio * vs_vp_ratio;

    double B = 0.5 * dvp / vp_avg
             - 4.0 * vs_vp_sq * dvs / vs_avg
             - 2.0 * vs_vp_sq * drho / rho_avg;

    double C = 0.5 * dvp / vp_avg;

    return A + B * sin2 + C * sin2 * tan2;
}

/* ================================================================
 * L6: SH reflection coefficient
 * ================================================================
 *
 * For pure SH waves at an interface, no P-SV conversion occurs.
 * R_SH ≈ -½·Δμ/μ ≈ -½·ΔVs/Vs
 *
 * This is the basis for S-wave splitting analysis (shear-wave
 * anisotropy reveals aligned cracks and mantle flow).
 */
double sh_reflection_coefficient(double vs_avg, double dvs)
{
    if (vs_avg <= 0.0) return -2.0;
    return -0.5 * dvs / vs_avg;
}

/* ================================================================
 * L7: Peak ground acceleration — simplified attenuation
 * ================================================================
 *
 * log₁₀(PGA) = c1 + c2·M - log₁₀(R) - c3·R   (simplified)
 *
 * Typical coefficients (Boore, Joyner & Fumal 1997, simplified):
 *   c1 = -1.0, c2 = 0.5, c3 = 0.002
 *
 * PGA is the key parameter for seismic hazard assessment and
 * building codes (e.g., USGS National Seismic Hazard Maps).
 */
double peak_ground_acceleration(double M, double R_hypocentral)
{
    if (R_hypocentral <= 0.0) return -1.0;

    /* Simplified Boore-Atkinson (2008) NGA coefficients */
    double c1 = -1.0;
    double c2 = 0.5;
    double c3 = 0.002;

    double log_pga = c1 + c2 * M - log10(R_hypocentral) - c3 * R_hypocentral;
    return pow(10.0, log_pga); /* PGA in g */
}

/* ================================================================
 * L7: Arias intensity approximation
 * ================================================================
 *
 * Ia = (π/2g)·∫ a²(t) dt  [m/s]
 *
 * Empirically: Ia ≈ 10^(0.9·Mw - 2·log₁₀(R) - 3)  (m/s)
 *
 * Arias intensity correlates well with:
 *  - Landslide triggering (Ia > 0.1 m/s)
 *  - Structural damage potential
 *  - Soil liquefaction susceptibility
 *
 * Keefer (1984), Harp & Wilson (1995)
 */
double arias_intensity_approx(double Mw, double R)
{
    if (R <= 0.0) return -1.0;
    double log_Ia = 0.9 * Mw - 2.0 * log10(R) - 3.0;
    return pow(10.0, log_Ia);
}