/**
 * @file seismology.h
 * @brief Seismic wave propagation, earthquake source mechanics, and
 *        seismic hazard quantification.
 *
 * Knowledge coverage:
 *   L1 - P-wave, S-wave, surface wave velocities and definitions
 *   L2 - Elastic wave propagation, reflection/transmission
 *   L3 - Hooke's law tensor form, Christoffel equation
 *   L4 - Wave equation in elastic media
 *   L5 - Travel-time computation, earthquake location
 *   L6 - Gutenberg-Richter relation, magnitude scales
 *   L7 - Seismic hazard (PGA, response spectrum)
 *
 * Reference: Aki & Richards (2002), Quantitative Seismology.
 *            Shearer (2009), Introduction to Seismology.
 * MIT: 12.510 Introduction to Seismology
 */

#ifndef SEISMOLOGY_H
#define SEISMOLOGY_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: Elastic wave velocities �?fundamental definitions
 * ================================================================ */

/**
 * @brief P-wave velocity in an isotropic elastic medium.
 * Vp = sqrt( (K + 4μ/3) / ρ )
 * where K = bulk modulus, μ = shear modulus, ρ = density.
 *
 * P-waves are compressional: particle motion parallel to propagation.
 * Always faster than S-waves; used first in earthquake location.
 *
 * @param K    bulk modulus (Pa)
 * @param mu   shear modulus (Pa)
 * @param rho  density (kg/m^3)
 * @return P-wave velocity (m/s), returns -1.0 for invalid inputs
 * Complexity: O(1)
 */
double p_wave_velocity(double K, double mu, double rho);

/**
 * @brief S-wave velocity in an isotropic elastic medium.
 * Vs = sqrt(μ / ρ)
 *
 * S-waves are shear: particle motion perpendicular to propagation.
 * S-waves do not propagate through fluids (μ=0 �?Vs=0).
 * This fact revealed Earth's liquid outer core (Oldham 1906).
 *
 * @param mu   shear modulus (Pa)
 * @param rho  density (kg/m^3)
 * @return S-wave velocity (m/s), returns 0.0 if mu<=0
 * Complexity: O(1)
 */
double s_wave_velocity(double mu, double rho);

/**
 * @brief Poisson's ratio from Vp/Vs ratio.
 * ν = ( (Vp/Vs)² - 2 ) / ( 2·(Vp/Vs)² - 2 )
 * = (1/2)·( (Vp/Vs)² - 2 ) / ( (Vp/Vs)² - 1 )
 *
 * Poisson's ratio characterizes rock competence:
 *   ν�?.25 typical crust, ν�?.30 sediment, ν�?.50 fluid.
 *
 * @param vp  P-wave velocity (m/s)
 * @param vs  S-wave velocity (m/s)
 * @return Poisson's ratio (dimensionless), -1 on invalid
 * Complexity: O(1)
 */
double poisson_ratio_from_vpvs(double vp, double vs);

/**
 * @brief Bulk modulus from Vp, Vs, and density.
 * K = ρ·(Vp² - (4/3)·Vs²)
 *
 * @param vp   P-wave velocity (m/s)
 * @param vs   S-wave velocity (m/s)
 * @param rho  density (kg/m^3)
 * @return bulk modulus (Pa)
 * Complexity: O(1)
 */
double bulk_modulus_from_velocities(double vp, double vs, double rho);

/**
 * @brief Shear modulus from Vs and density.
 * μ = ρ·Vs²
 *
 * @param vs   S-wave velocity (m/s)
 * @param rho  density (kg/m^3)
 * @return shear modulus (Pa)
 * Complexity: O(1)
 */
double shear_modulus_from_vs(double vs, double rho);

/**
 * @brief Rayleigh wave velocity approximation.
 * Vr �?0.862 + 1.14ν over 1+ν · Vs �?approximate formula
 * More precisely: Vr/Vs = (0.87 + 1.12ν)/(1+ν)
 *
 * Rayleigh waves are surface waves with retrograde elliptical motion.
 * Key for crustal studies and near-surface characterization.
 *
 * @param vs  S-wave velocity (m/s)
 * @param nu  Poisson's ratio
 * @return Rayleigh wave velocity (m/s)
 * Complexity: O(1)
 */
double rayleigh_wave_velocity(double vs, double nu);

/**
 * @brief Love wave velocity range [Vs_layer, Vs_substrate].
 * For a single layer over half-space: Vs_layer �?VL �?Vs_substrate.
 * This returns the asymptotic limits.
 *
 * @param vs_layer     S-wave velocity of surface layer (m/s)
 * @param vs_substrate S-wave velocity of half-space (m/s)
 * @param f            frequency (Hz)
 * @param H            layer thickness (m)
 * @return Love wave velocity (m/s) �?returns vs_layer for very high f
 * Complexity: O(1)
 */
double love_wave_velocity_approx(double vs_layer, double vs_substrate,
                                  double f, double H);

/* ================================================================
 * L4: Snell's law �?refraction at interfaces
 * ================================================================ */

/**
 * @brief Snell's law for seismic refraction.
 * sin(i1)/V1 = sin(i2)/V2
 *
 * Critical angle: i_c = asin(V1/V2) when V2 > V1.
 * Beyond critical angle, total reflection occurs (post-critical).
 *
 * @param i1_rad     incident angle (radians)
 * @param v1         velocity of upper layer (m/s)
 * @param v2         velocity of lower layer (m/s)
 * @return refracted angle (radians), -1.0 if total reflection
 * Complexity: O(1)
 */
double snell_refraction(double i1_rad, double v1, double v2);

/**
 * @brief Critical angle for seismic refraction.
 * @param v1  upper layer velocity (m/s)
 * @param v2  lower layer velocity (m/s, must be > v1)
 * @return critical angle (radians), -1.0 if invalid
 * Complexity: O(1)
 */
double critical_angle(double v1, double v2);

/**
 * @brief Head wave travel time for a two-layer case.
 * t = x/V2 + 2h·cos(i_c)/V1
 *
 * Intercept time: t_i = 2h·cos(i_c)/V1
 *
 * @param x    source-receiver offset (m)
 * @param h    layer thickness (m)
 * @param v1   upper layer P-velocity (m/s)
 * @param v2   lower layer P-velocity (m/s)
 * @return head wave travel time (s)
 * Complexity: O(1)
 */
double head_wave_travel_time(double x, double h, double v1, double v2);

/**
 * @brief Normal moveout (NMO) velocity for a horizontal reflector.
 * t²(x) = t₀² + x²/Vnmo²
 * Vnmo² = (1/t₀) Σ Vk²·Δtk  (RMS velocity)
 *
 * @param t0      zero-offset two-way time (s)
 * @param x       offset (m)
 * @param v_rms   RMS velocity (m/s)
 * @return travel time at offset x (s)
 * Complexity: O(1)
 */
double nmo_travel_time(double t0, double x, double v_rms);

/* ================================================================
 * L5+L6: Earthquake source mechanics and magnitude scales
 * ================================================================ */

/**
 * @brief Seismic moment from fault parameters.
 * M₀ = μ · A · D
 *
 * μ = shear modulus (rigidity)
 * A = fault rupture area
 * D = mean slip (displacement)
 *
 * Seismic moment is the most physical measure of earthquake size.
 * Units: N·m (SI) or dyne·cm (CGS)
 *
 * @param mu     shear modulus (Pa)
 * @param area   rupture area (m^2)
 * @param slip   mean slip (m)
 * @return seismic moment M0 (N·m)
 * Complexity: O(1)
 */
double seismic_moment(double mu, double area, double slip);

/**
 * @brief Moment magnitude Mw (Kanamori 1977, Hanks & Kanamori 1979).
 * Mw = (2/3)·log₁₀(M₀) - 6.07   (M₀ in N·m)
 *
 * This supersedes Richter magnitude for large earthquakes because
 * it does not saturate. The constant -6.07 converts from dyne·cm
 * to N·m (10.7 - 7 = 3.7 difference embedded in the formula).
 *
 * @param M0  seismic moment (N·m)
 * @return moment magnitude Mw
 * Complexity: O(1)
 */
double moment_magnitude(double M0);

/**
 * @brief Gutenberg-Richter frequency-magnitude distribution.
 * log₁₀(N) = a - b·M
 *
 * N = number of earthquakes �?magnitude M
 * b �?1.0 globally (Gutenberg & Richter 1944)
 * a = seismicity rate parameter (productivity)
 *
 * The b-value changes with stress regime: b�?.6-0.8 for thrust,
 * b�?.0-1.3 for normal faulting environments.
 *
 * @param M  magnitude
 * @param a  a-value (intercept, productivity)
 * @param b  b-value (slope, typically 0.8-1.2)
 * @return log10 of cumulative number N(M)
 * Complexity: O(1)
 */
double gutenberg_richter_logN(double M, double a, double b);

/**
 * @brief Gutenberg-Richter annual rate of earthquakes �?M.
 * N(M) = 10^(a - b·M)
 *
 * @param M       magnitude threshold
 * @param a       a-value
 * @param b       b-value
 * @return annual rate N(M)
 * Complexity: O(1)
 */
double gutenberg_richter_rate(double M, double a, double b);

/**
 * @brief Source corner frequency (omega-squared model, Brune 1970).
 * fc = 4.9e6 · Vs · (Δσ/M₀)^(1/3)   (Boore 1983)
 *
 * where Δσ = stress drop (bars), Vs in km/s, M₀ in dyne·cm
 *
 * @param vs_km_s      S-wave velocity at source (km/s)
 * @param stress_drop  stress drop (Pa)
 * @param M0           seismic moment (N·m)
 * @return corner frequency (Hz)
 * Complexity: O(1)
 */
double source_corner_frequency(double vs_km_s, double stress_drop, double M0);

/**
 * @brief Earthquake stress drop (circular crack model, Eshelby 1957).
 * Δσ = (7/16)·M₀ / r³
 *
 * where r = rupture radius, derived assuming uniform stress drop.
 *
 * @param M0    seismic moment (N·m)
 * @param r     rupture radius (m)
 * @return stress drop (Pa)
 * Complexity: O(1)
 */
double stress_drop_circular(double M0, double r);

/* ================================================================
 * L5: Earthquake location �?Geiger's method (single iteration)
 * ================================================================ */

/**
 * @brief Predicted P-wave arrival time at a station.
 * t_pred = t0 + dist / Vp  (homogeneous half-space)
 *
 * @param t0     origin time (s)
 * @param stn_x  station x coordinate (m)
 * @param stn_y  station y coordinate (m)
 * @param stn_z  station depth (m, negative up per seismology convention)
 * @param eq_x   earthquake x (m)
 * @param eq_y   earthquake y (m)
 * @param eq_z   earthquake depth (m)
 * @param vp     homogeneous P-wave velocity (m/s)
 * @return predicted arrival time (s)
 * Complexity: O(1)
 */
double predicted_arrival_time(double t0,
                               double stn_x, double stn_y, double stn_z,
                               double eq_x, double eq_y, double eq_z,
                               double vp);

/**
 * @brief Travel-time residual for one station.
 * r_i = t_obs,i - t_pred,i
 *
 * @param t_obs     observed arrival time (s)
 * @param t_pred    predicted arrival time (s)
 * @return residual (s), positive = late (model too fast)
 * Complexity: O(1)
 */
double travel_time_residual(double t_obs, double t_pred);

/**
 * @brief Partial derivatives ∂t/�?x,y,z) for Geiger's method.
 * ∂t/∂x = (x - x_stn) / (Vp·R)  where R = distance
 *
 * @param stn_x,stn_y,stn_z  station coordinates (m)
 * @param eq_x,eq_y,eq_z     earthquake coordinates (m)
 * @param vp                 P-wave velocity (m/s)
 * @param dtdx,dtdy,dtdz    output partial derivatives
 * Complexity: O(1)
 */
void geiger_partial_derivatives(double stn_x, double stn_y, double stn_z,
                                 double eq_x, double eq_y, double eq_z,
                                 double vp,
                                 double *dtdx, double *dtdy, double *dtdz);

/* ================================================================
 * L5: Attenuation �?Quality factor Q
 * ================================================================ */

/**
 * @brief Amplitude decay due to attenuation.
 * A = A₀ · exp(-π·f·t/Q)
 *
 * @param A0  initial amplitude
 * @param f   frequency (Hz)
 * @param t   travel time (s)
 * @param Q   quality factor (dimensionless, typical crust Q~200-1000)
 * @return attenuated amplitude
 * Complexity: O(1)
 */
double seismic_attenuation(double A0, double f, double t, double Q);

/**
 * @brief t* operator (path-averaged attenuation).
 * t* = �?dt/Q along ray path �?t/Q_eff
 *
 * @param travel_time  (s)
 * @param Q_eff        effective quality factor
 * @return t* (s)
 * Complexity: O(1)
 */
double t_star(double travel_time, double Q_eff);

/* ================================================================
 * L6: Reflection and transmission coefficients
 * ================================================================ */

/**
 * @brief Normal-incidence P-wave reflection coefficient.
 * R = (ρ₂V�?- ρ₁V�? / (ρ₂V�?+ ρ₁V�? = (Z�?- Z�?/(Z�?+ Z�?
 *
 * Z = ρV is acoustic impedance. This is the simplest AVA (amplitude
 * versus angle) parameter, used in bright-spot analysis.
 *
 * @param rho1, rho2  densities (kg/m^3)
 * @param vp1, vp2    P-wave velocities (m/s)
 * @return reflection coefficient (dimensionless, [-1,1])
 * Complexity: O(1)
 */
double normal_reflection_coefficient(double rho1, double vp1,
                                      double rho2, double vp2);

/**
 * @brief Aki-Richards approximation for P-P reflection coefficient.
 * R(θ) �?(1/2)·(ΔVp/Vp + Δρ/ρ) + [(1/2)·ΔVp/Vp - 2(Vs/Vp)²·(ΔVs/Vs + Δρ/ρ)]·sin²(θ)
 *
 * Valid for small contrasts (< 20%) and moderate angles (< 40°).
 *
 * @param vp_avg, vs_avg, rho_avg  average properties across interface
 * @param dvp, dvs, drho           property differences (lower - upper)
 * @param theta_rad                incidence angle (radians)
 * @return P-P reflection coefficient
 * Complexity: O(1)
 */
double aki_richards_pp(double vp_avg, double vs_avg, double rho_avg,
                        double dvp, double dvs, double drho,
                        double theta_rad);

/**
 * @brief SH-SH reflection coefficient (simplified Aki-Richards).
 * R_SH(θ) �?-(1/2)·ΔVs/Vs
 *
 * SH waves have no conversion at interfaces �?pure shear reflection.
 * @param vs_avg  average S-velocity
 * @param dvs     S-velocity difference
 * @return SH reflection coefficient
 * Complexity: O(1)
 */
double sh_reflection_coefficient(double vs_avg, double dvs);

/* ================================================================
 * L7: Ground motion prediction �?simplified attenuation
 * ================================================================ */

/**
 * @brief Peak ground acceleration (PGA) from a simplified attenuation relation.
 * log₁₀(PGA) = c1 + c2·M + c3·log₁₀(R + c4·exp(c5·M))   (g)
 *
 * Coefficients are from Boore, Joyner & Fumal (1997) or similar.
 * Simplified form: ln(PGA) = a + b·M - ln(R) - c·R
 *
 * @param M              magnitude
 * @param R_hypocentral  hypocentral distance (km)
 * @return PGA in g (fraction of gravity)
 * Complexity: O(1)
 */
double peak_ground_acceleration(double M, double R_hypocentral);

/**
 * @brief Arias intensity Ia �?measure of ground motion energy.
 * Ia = (π/2g) �?a²(t) dt
 *
 * Empirically: Ia �?M_w^2 / R² (simplified)
 * @param Mw     moment magnitude
 * @param R      distance (km)
 * @return Arias intensity (m/s)
 * Complexity: O(1)
 */
double arias_intensity_approx(double Mw, double R);

#endif /* SEISMOLOGY_H */