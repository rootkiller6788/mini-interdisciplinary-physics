/*
 * metasurface.c — Metasurface Optics Implementations
 *
 * Implements metalens phase profiles, beam steering, OAM generation,
 * Huygens' metasurface design, achromatic metalens, PB phase,
 * and metasurface holography.
 */

#include "../include/metasurface.h"
#include "../include/metamaterial_core.h"
#include <math.h>
#include <stdlib.h>

/* ==========================================================================
 * L6: Focusing metalens phase profile
 * ========================================================================== */

double metalens_phase_profile(double r, double lambda0, double f) {
    /* Φ(r) = -(2π/λ₀)·(√(r²+f²) - f)
     *
     * This is the exact hyperbolic phase profile for a diffraction-limited
     * spherical wavefront converging to a point at distance f.
     *
     * At r = 0: Φ = 0 (center)
     * At r → ∞: Φ ≈ -(2π/λ₀)·r (linear asymptote)
     *
     * The phase is negative (converging lens convention).
     *
     * Aieta et al. (2012) Nano Letters 12, 4932
     */
    if (lambda0 <= 0.0 || f <= 0.0) return 0.0;

    double optical_path = sqrt(r * r + f * f) - f;
    return -(2.0 * M_PI / lambda0) * optical_path;
}

double metalens_phase_paraxial(double r, double lambda0, double f) {
    /* Paraxial approximation (r << f):
     *
     * √(r²+f²) - f ≈ r²/(2f)
     *
     * Φ(r) ≈ -(π/λ₀f)·r²
     */
    if (lambda0 <= 0.0 || f <= 0.0) return 0.0;
    return -(M_PI / (lambda0 * f)) * r * r;
}

double metalens_phase_gradient(double r, double lambda0, double f) {
    /* dΦ/dr = - (2π/λ₀) · r / √(r²+f²)
     *
     * The local phase gradient determines the required density of
     * metasurface elements.
     *
     * Maximum at r = f·NA/√(1-NA²) (lens edge).
     */
    if (lambda0 <= 0.0) return 0.0;
    return -(2.0 * M_PI / lambda0) * r / sqrt(r * r + f * f);
}

double metalens_numerical_aperture(double R, double f, double n) {
    /* NA = n·sin(θ_max)
     *
     * sin(θ_max) = R / √(R²+f²)
     */
    double sin_theta_max = R / sqrt(R * R + f * f);
    return n * sin_theta_max;
}

double metalens_airy_radius(double lambda0, double NA) {
    /* Rayleigh criterion: r_Airy = 0.61·λ₀ / NA
     *
     * This is the radius of the first dark ring of the Airy pattern.
     * For a metalens, this gives the diffraction-limited spot size.
     */
    if (NA <= 0.0) return INFINITY;
    return 0.61 * lambda0 / NA;
}

/* ==========================================================================
 * L6: Beam steering
 * ========================================================================== */

double beam_steering_angle(double lambda0, double period_L) {
    /* sin(θ) = λ₀ / Λ
     *
     * For a phase gradient Φ(x) = (2π/Λ)·x,
     * the normally incident beam is deflected to angle θ.
     *
     * This follows from the generalized Snell law with dΦ/dx = 2π/Λ:
     *   sin(θ) = (λ₀/2π)·(2π/Λ) = λ₀/Λ
     */
    if (period_L <= 0.0) return NAN;

    double argument = lambda0 / period_L;
    if (argument > 1.0) return NAN; /* sub-wavelength period: no propagating diffraction order */

    return asin(argument);
}

double beam_steering_period(double theta_out, double lambda0) {
    /* Λ = λ₀ / sin(θ_out)
     *
     * For a desired steering angle θ_out.
     */
    double sin_theta = sin(theta_out);
    if (fabs(sin_theta) < 1e-15) return INFINITY; /* normal incidence */
    return lambda0 / sin_theta;
}

double beam_steering_phase(double x, double period_L) {
    /* Φ(x) = (2π/Λ)·x  (mod 2π for element design)
     *
     * Wrapped to [0, 2π) for practical metasurface element phases.
     */
    if (period_L <= 0.0) return 0.0;

    double phase = (2.0 * M_PI / period_L) * x;

    /* Wrap to [0, 2π) */
    phase = fmod(phase, 2.0 * M_PI);
    if (phase < 0.0) phase += 2.0 * M_PI;

    return phase;
}

/* ==========================================================================
 * L6: Orbital Angular Momentum (OAM)
 * ========================================================================== */

double oam_phase_profile(double phi, int l) {
    /* Φ(φ) = ℓ·φ
     *
     * Creates a helical wavefront exp(iℓφ) with topological charge ℓ.
     * At φ = 0 and φ = 2π, the phase discontinuity is 2πℓ.
     *
     * Allen et al. (1992) Phys. Rev. A 45, 8185
     */
    return (double)l * phi;
}

double oam_vortex_core_radius(double w0, int l) {
    /* Approximate vortex core radius.
     *
     * For a Laguerre-Gaussian beam with radial index p=0 and
     * azimuthal index ℓ:
     *
     * The intensity ring radius is r_max = w₀·√(|ℓ|/2)
     *
     * The dark core radius (HWHM of the null) is approximately r_max/2.
     */
    if (l == 0) return 0.0; /* no vortex, no dark core */
    return w0 * sqrt(fabs((double)l) / 2.0);
}

/* ==========================================================================
 * L6: Huygens' metasurface
 * ========================================================================== */

double huygens_kerker_condition(double alpha_e, double alpha_m) {
    /* Kerker condition for Huygens' source:
     *   α_e = α_m  (electric and magnetic polarizabilities balanced)
     *
     * Returns the normalized imbalance: |α_e - α_m| / max(|α_e|, |α_m|)
     * 0 = perfect Kerker (zero backscattering)
     *
     * Kerker, Wang, Giles (1983) J. Opt. Soc. Am. 73, 765
     */
    double max_val = fmax(fabs(alpha_e), fabs(alpha_m));
    if (max_val < 1e-30) return 0.0; /* both zero */
    return fabs(alpha_e - alpha_m) / max_val;
}

double huygens_transmission(double alpha_e, double alpha_m, double k0) {
    /* Transmission coefficient for a Huygens' metasurface.
     *
     * Using the polarizability model (Pfeiffer & Grbic 2013):
     *   T = 1 - (k₀²/2)·(α_e² + α_m²) / [1 + (k₀²/4)·(α_e·α_m)]
     *
     * When α_e = α_m (Kerker condition): T = 1 ideally.
     * The denominator accounts for coupling between electric and
     * magnetic responses.
     *
     * Simplified model: T ≈ 1 - |α_e - α_m| · k₀²
     */
    double imbalance = fabs(alpha_e - alpha_m);
    double loss = imbalance * k0 * k0 / 2.0;

    double T = 1.0 - loss;
    if (T < 0.0) T = 0.0;
    if (T > 1.0) T = 1.0;

    return T;
}

double huygens_element_phase(double omega, double omega_0, double gamma) {
    /* Transmission phase of a Huygens meta-atom (Lorentz resonator).
     *
     * φ = arg[ 1 + A·ω₀²/(ω₀² - ω² - iγω) ]
     *
     * where A is the oscillator strength (set to 1 here for simplicity).
     *
     * As ω sweeps from 0 to ∞: φ sweeps from 0 to -π (or 0 to 2π with
     * a second resonance), enabling full 2π phase coverage.
     *
     * Pfeiffer et al. (2014) IEEE Trans. Antennas Propag. 62, 2478
     */
    double omega_sq = omega * omega;
    double omega_0_sq = omega_0 * omega_0;

    double denom_re = omega_0_sq - omega_sq;
    double denom_im = -gamma * omega;
    double denom_abs2 = denom_re * denom_re + denom_im * denom_im;

    if (denom_abs2 < 1e-30) {
        return -M_PI / 2.0; /* at resonance: phase = -π/2 */
    }

    /* T = 1 + ω₀²/(ω₀²-ω²-iγω) = 1 + ω₀²(ω₀²-ω²+iγω)/((ω₀²-ω²)²+γ²ω²) */
    double re_T = 1.0 + omega_0_sq * denom_re / denom_abs2;
    double im_T = omega_0_sq * (-denom_im) / denom_abs2;
    /* Note: -denom_im = gamma*omega > 0 */

    return atan2(im_T, re_T);
}

/* ==========================================================================
 * L7: Achromatic metalens
 * ========================================================================== */

double achromatic_metalens_phase(double r, double f, double omega) {
    /* Φ(r, ω) = -(ω/c₀)·(√(r²+f²) - f)
     *
     * For an achromatic metalens, every frequency component must
     * experience the correct phase delay to focus at the same point.
     *
     * Unlike a diffractive lens (phase = 2π at design λ only), this
     * phase profile depends linearly on ω, equivalent to a true
     * time-delay lens.
     *
     * Chen et al. (2018) Nature Nanotechnology 13, 220
     */
    if (f <= 0.0) return 0.0;

    double optical_path = sqrt(r * r + f * f) - f;
    return -(omega / C_LIGHT) * optical_path;
}

double achromatic_metalens_group_delay(double r, double f) {
    /* τ_g(r) = -dΦ/dω = (√(r²+f²) - f) / c₀
     *
     * The group delay at each radial position is the time it takes
     * light to travel the extra path length. This is independent of ω,
     * which is why it works for all frequencies.
     *
     * Implementation: each meta-atom must provide this specific group delay.
     */
    if (f <= 0.0) return 0.0;
    return (sqrt(r * r + f * f) - f) / C_LIGHT;
}

double diffractive_metalens_bandwidth(double f, double lambda0, double R) {
    /* For a diffractive metalens, the bandwidth is limited by chromatic
     * aberration. The fractional bandwidth for which the focal spot
     * remains within the diffraction limit is:
     *
     * Δλ/λ₀ ≈ f / (f + R²/λ₀)  simplified as 1/N_zones
     *
     * where N_zones is the number of Fresnel zones ≈ R²/(2λ₀f).
     *
     * More precisely: Δλ/λ₀ ≈ λ₀f / (R²)
     */
    if (R <= 0.0 || f <= 0.0) return 0.0;

    double N_zones = R * R / (2.0 * lambda0 * f);
    if (N_zones < 1.0) N_zones = 1.0;

    return 1.0 / N_zones;
}

/* ==========================================================================
 * L6: Pancharatnam-Berry (PB) phase
 * ========================================================================== */

double pb_phase(double theta, bool is_LCP) {
    /* Φ_PB = ±2θ
     *
     * + sign for LCP incident light
     * - sign for RCP incident light
     *
     * This geometric phase arises from the spin-orbit interaction
     * of light with an anisotropic structure.
     *
     * Pancharatnam (1956), Berry (1984)
     * Hasman et al. (2002) Optics Letters 27, 577
     */
    return is_LCP ? 2.0 * theta : -2.0 * theta;
}

double pb_metalens_rotation(double r, double lambda0, double f) {
    /* For a PB-phase metalens:
     *
     * Φ_lens(r) = 2·θ(r)  (for one circular polarization)
     *
     * → θ(r) = Φ_lens(r) / 2 = -(π/λ₀)·(√(r²+f²) - f)
     *
     * The nanostructure rotation angle at each position determines
     * the geometric phase imparted to circularly polarized light.
     */
    double phi_lens = metalens_phase_profile(r, lambda0, f);
    return phi_lens / 2.0;
}

/* ==========================================================================
 * L7: Metasurface hologram
 * ========================================================================== */

double metasurface_hologram_phase(double x, double y,
                                   int n_points,
                                   const double *xi, const double *yi,
                                   const double *Ai, double lambda0) {
    /* Superposition of spherical wavefronts (target image points):
     *
     * U(x,y) = Σ_j A_j · exp(i·k₀·r_j)
     *
     * where r_j = √((x-x_j)² + (y-y_j)² + z²) and z is the reconstruction distance.
     *
     * Φ(x,y) = arg(U(x,y))
     *
     * This is a simple point-source CGH, equivalent to the first
     * iteration of the Gerchberg-Saxton algorithm.
     */
    if (n_points <= 0 || !xi || !yi || !Ai) return 0.0;

    double k0 = 2.0 * M_PI / lambda0;
    double sum_re = 0.0, sum_im = 0.0;

    for (int j = 0; j < n_points; j++) {
        double dx = x - xi[j];
        double dy = y - yi[j];
        /* Assume reconstruction plane at z = distance first point from origin.
         * In practice, the z-distance would be specified. We use a default
         * based on the scale of the coordinates. */
        double z = 1.0; /* reconstruction distance [m] — application-specific */
        double r_j = sqrt(dx * dx + dy * dy + z * z);

        double phase = k0 * r_j;
        sum_re += Ai[j] * cos(phase);
        sum_im += Ai[j] * sin(phase);
    }

    return atan2(sum_im, sum_re);
}
