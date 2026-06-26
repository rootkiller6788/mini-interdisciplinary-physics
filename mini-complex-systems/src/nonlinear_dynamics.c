/**
 * @file nonlinear_dynamics.c
 * @brief Implementation: logistic map, bifurcations, Lyapunov exponents,
 *        Lorenz/Rössler/Hénon systems, Feigenbaum constants
 *
 * Each function implements one knowledge point from nonlinear dynamics.
 * Reference: Strogatz "Nonlinear Dynamics and Chaos" (2015)
 */

#include "nonlinear_dynamics.h"
#include "complex_systems.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * 1D Discrete Maps — L5 implementation
 * ================================================================ */

double logistic_map_iterate(LogisticMap *map)
{
    /* x_{n+1} = r * x_n * (1 - x_n)
     * Theorem: for r ∈ [0,4], f maps [0,1] → [0,1].
     * Proof: max of f(x) = r/4 occurs at x = 1/2, and r/4 ≤ 1 for r ≤ 4.
     */
    map->x = map->r * map->x * (1.0 - map->x);
    map->n++;
    return map->x;
}

double discrete_map_1d_iterate(DiscreteMap1D *map)
{
    double x = map->x;
    double r = map->r;

    switch (map->map_type) {
    case 0: /* logistic */
        x = r * x * (1.0 - x);
        break;
    case 1: /* tent map: f(x) = r * min(x, 1-x) (normalized) */
        x = (x < 0.5) ? (2.0 * r * x) : (2.0 * r * (1.0 - x));
        /* Keep in [0, 1] */
        if (x > 1.0) x = 1.0;
        if (x < 0.0) x = 0.0;
        break;
    case 2: /* sine map: f(x) = r * sin(π x) */
        x = r * sin(M_PI * x);
        if (x < 0.0) x = 0.0;
        break;
    case 3: /* cubic map: f(x) = r * x * (1 - x^2) */
        x = r * x * (1.0 - x * x);
        break;
    default:
        return x; /* unknown map type, no change */
    }
    map->x = x;
    return x;
}

void logistic_map_orbit(LogisticMap *map, double *orbit,
                        size_t N_transient, size_t N_steady)
{
    /* Discard transient: the system needs time to settle onto attractor */
    for (size_t i = 0; i < N_transient; i++) {
        logistic_map_iterate(map);
    }
    /* Record steady-state iterations */
    for (size_t i = 0; i < N_steady; i++) {
        orbit[i] = logistic_map_iterate(map);
    }
}

void detect_period(const double *orbit, size_t len, int max_period,
                   double tolerance, PeriodResult *result)
{
    result->period = 0;
    result->tolerance = tolerance;
    result->orbit = (double *)orbit;
    result->orbit_len = len;

    if (len < 2) return;

    /* Look for smallest p such that |x_{i+p} - x_i| < tol for all i */
    for (int p = 1; p <= max_period && (size_t)p <= len / 2; p++) {
        int all_close = 1;
        for (size_t i = 0; i < len - (size_t)p; i++) {
            if (fabs(orbit[i + p] - orbit[i]) > tolerance) {
                all_close = 0;
                break;
            }
        }
        if (all_close) {
            result->period = p;
            return;
        }
    }
    /* Period 0 → aperiodic/chaotic within max_period */
}

void lyapunov_exponent_logistic(LogisticMap *map, size_t N, LyapunovData *data)
{
    /* λ = lim_{N→∞} (1/N) Σ_{n=0}^{N-1} ln|r(1 - 2x_n)|
     *
     * For logistic map: f'(x) = r(1 - 2x)
     *
     * Known values:
     *   r = 4.0: λ = ln 2 ≈ 0.693 (full chaos)
     *   r = 3.83: λ ≈ 0.17 (periodic window, near-zero)
     *   r = 2.5: λ < 0 (stable fixed point x* = 1 - 1/r = 0.6)
     *   r = 3.5699456: λ = 0 (onset of chaos)
     */
    if (N == 0) {
        data->lambda = 0.0;
        data->trajectory = NULL;
        data->derivatives = NULL;
        data->N = 0;
        return;
    }

    data->trajectory = malloc(N * sizeof(double));
    data->derivatives = malloc(N * sizeof(double));
    data->N = N;

    if (!data->trajectory || !data->derivatives) {
        data->lambda = 0.0;
        data->N = 0;
        return;
    }

    double sum_ln = 0.0;
    double x = map->x;
    double r = map->r;

    for (size_t i = 0; i < N; i++) {
        data->trajectory[i] = x;
        double deriv = r * (1.0 - 2.0 * x);
        double abs_deriv = fabs(deriv);

        /* Guard against ln(0) — happens at x = 0.5 for superstable orbits */
        if (abs_deriv < 1e-15) abs_deriv = 1e-15;

        data->derivatives[i] = abs_deriv;
        sum_ln += log(abs_deriv);

        x = r * x * (1.0 - x);
    }

    data->lambda = sum_ln / (double)N;
}

void feigenbaum_delta_compute(size_t n_levels, FeigenbaumConstants *fc)
{
    /* Algorithm: find superstable parameter values R_n for period-2^n
     *
     * Superstable condition: orbit passes through x = 0.5
     * (since f'(0.5) = 0 for logistic map).
     *
     * δ_n = (R_n - R_{n-1}) / (R_{n+1} - R_n)
     * δ → 4.669201609... as n → ∞
     *
     * Search method: bisection on r for each period.
     *
     * Known values:
     *   n=1 (period 2):  R_1 = 3.2360679...  (superstable 2-cycle)
     *   n=2 (period 4):  R_2 = 3.4985617...
     *   n=3 (period 8):  R_3 = 3.5546408...
     *   n=4 (period 16): R_4 = 3.5666672...
     *   n=5 (period 32): R_5 = 3.5692435...
     */

    fc->superstable_r = malloc(n_levels * sizeof(double));
    fc->n_levels = 0;
    fc->delta = 0.0;
    fc->alpha = 0.0;
    fc->r_inf = 0.0;

    if (!fc->superstable_r || n_levels < 1) return;

    /* Superstable period-2^n detection by bisection
     *
     * For each period level, we find the r where the orbit goes through x=0.5
     * and returns after exactly 2^n iterations within tolerance.
     *
     * Search window: known bounds for the period-doubling cascade
     * r ∈ [3.0, 3.57] for the first few bifurcations.
     */
    double r_lo = 3.0;
    double r_hi = 3.57;
    double epsilon = 1e-10;
    size_t max_bisect = 60;
    size_t N_transient = 2000;

    for (size_t level = 0; level < n_levels; level++) {
        size_t period = (size_t)1 << level; /* 2^n */

        /* Bisection search for superstable r */
        double lo = r_lo, hi = r_hi;
        for (size_t iter = 0; iter < max_bisect; iter++) {
            double mid = (lo + hi) / 2.0;
            LogisticMap map = {mid, 0.5, 0};

            /* Iterate through transient */
            for (size_t t = 0; t < N_transient; t++) {
                logistic_map_iterate(&map);
            }

            /* Check if orbit returns near 0.5 after 'period' steps */
            for (size_t t = 0; t < period - 1; t++) {
                logistic_map_iterate(&map);
            }
            double orbit_end = map.x;

            /* For superstable: we want x_{n+period} ≈ x_n and one of them = 0.5
             * We check if the fixed point of f^p crosses 0.5 → sign change
             * in (orbit_end - 0.5).
             * Actually, superstable = derivative of f^p at fixed point = 0.
             * For logistic map: this occurs when the orbit passes through x=0.5.
             * We search for r where |x_end - 0.5| is minimized.
             *
             * Approach: interpolate where x crosses 0.5
             */
            double diff = orbit_end - 0.5;
            if (fabs(diff) < epsilon) {
                break;
            }
            /* Determine which half contains the root */
            /* For superstable, we need to check if there's a sign change */
            if (level == 0) {
                /* Period 1: superstable means x* = 0.5 → r = 2.0
                 * Period 2: superstable means x passes through 0.5 → r ≈ 3.236
                 * We bracket the right range for each level. */
                if (diff > 0) hi = mid; else lo = mid;
            } else {
                if (diff > 0) hi = mid; else lo = mid;
            }
        }
        fc->superstable_r[level] = (lo + hi) / 2.0;

        /* Narrow search window for next level */
        /* Period-doubling accumulation is geometric with ratio ~ 1/δ */
        double width = hi - lo;
        r_lo = fc->superstable_r[level];
        r_hi = fc->superstable_r[level] + width * 0.3;
        if (r_hi > 3.6) r_hi = 3.6;
    }

    fc->n_levels = n_levels;

    /* Compute Feigenbaum δ from ratios of differences */
    if (n_levels >= 3) {
        double d1 = fc->superstable_r[1] - fc->superstable_r[0];
        double d2 = fc->superstable_r[2] - fc->superstable_r[1];
        fc->delta = d1 / d2;

        /* Better estimate using later levels if available */
        if (n_levels >= 4) {
            double d3 = fc->superstable_r[3] - fc->superstable_r[2];
            fc->delta = d2 / d3;
        }
        if (n_levels >= 5) {
            double d3 = fc->superstable_r[3] - fc->superstable_r[2];
            double d4 = fc->superstable_r[4] - fc->superstable_r[3];
            fc->delta = d3 / d4;
        }
    }

    /* Estimate r_∞ (accumulation point) using geometric series:
     * r_∞ ≈ R_n + (R_{n+1} - R_n) * δ / (δ - 1) */
    if (n_levels >= 4) {
        double d = fc->superstable_r[n_levels-1] - fc->superstable_r[n_levels-2];
        fc->r_inf = fc->superstable_r[n_levels-1] + d * fc->delta / (fc->delta - 1.0);
    } else if (n_levels >= 2) {
        fc->r_inf = fc->superstable_r[n_levels-1] +
                    (fc->superstable_r[n_levels-1] - fc->superstable_r[n_levels-2]) /
                    (1.0 - 1.0/fc->delta);
    }
}

/* ================================================================
 * Lorenz System — L5 RK4, L6 canonical system
 * ================================================================ */

void lorenz_derivative(const LorenzSystem *ls,
                       double *dxdt, double *dydt, double *dzdt)
{
    /* Lorenz (1963) equations:
     *   dx/dt = σ(y - x)
     *   dy/dt = x(ρ - z) - y
     *   dz/dt = xy - βz
     *
     * Symmetry: (x, y, z) → (-x, -y, z) leaves equations invariant.
     * Fixed points:
     *   (0, 0, 0) — saddle for ρ > 1
     *   (±√(β(ρ-1)), ±√(β(ρ-1)), ρ-1) for ρ > 1
     * Stability: stable for ρ < ρ_H = σ(σ+β+3)/(σ-β-1) ≈ 24.74 (for σ=10,β=8/3)
     *   unstable (chaotic) for ρ > ρ_H
     */
    *dxdt = ls->sigma * (ls->y - ls->x);
    *dydt = ls->x * (ls->rho - ls->z) - ls->y;
    *dzdt = ls->x * ls->y - ls->beta * ls->z;
}

void lorenz_rk4_step(LorenzSystem *ls, double dt)
{
    /* Classic 4th-order Runge-Kutta
     *
     * k1 = dt * f(y_n)
     * k2 = dt * f(y_n + k1/2)
     * k3 = dt * f(y_n + k2/2)
     * k4 = dt * f(y_n + k3)
     * y_{n+1} = y_n + (k1 + 2k2 + 2k3 + k4)/6
     *
     * Local truncation error: O(dt^5)
     * Global error: O(dt^4)
     */
    double k1x, k1y, k1z;
    double k2x, k2y, k2z;
    double k3x, k3y, k3z;
    double k4x, k4y, k4z;

    LorenzSystem ls1 = *ls;
    lorenz_derivative(&ls1, &k1x, &k1y, &k1z);

    ls1.x = ls->x + 0.5 * dt * k1x;
    ls1.y = ls->y + 0.5 * dt * k1y;
    ls1.z = ls->z + 0.5 * dt * k1z;
    lorenz_derivative(&ls1, &k2x, &k2y, &k2z);

    ls1.x = ls->x + 0.5 * dt * k2x;
    ls1.y = ls->y + 0.5 * dt * k2y;
    ls1.z = ls->z + 0.5 * dt * k2z;
    lorenz_derivative(&ls1, &k3x, &k3y, &k3z);

    ls1.x = ls->x + dt * k3x;
    ls1.y = ls->y + dt * k3y;
    ls1.z = ls->z + dt * k3z;
    lorenz_derivative(&ls1, &k4x, &k4y, &k4z);

    ls->x += (dt / 6.0) * (k1x + 2.0*k2x + 2.0*k3x + k4x);
    ls->y += (dt / 6.0) * (k1y + 2.0*k2y + 2.0*k3y + k4y);
    ls->z += (dt / 6.0) * (k1z + 2.0*k2z + 2.0*k3z + k4z);
}

size_t lorenz_integrate(LorenzSystem *ls, double dt, size_t Nsteps,
                        double *x_out, double *y_out, double *z_out)
{
    for (size_t i = 0; i < Nsteps; i++) {
        x_out[i] = ls->x;
        y_out[i] = ls->y;
        z_out[i] = ls->z;
        lorenz_rk4_step(ls, dt);
    }
    return Nsteps;
}

size_t lorenz_poincare_map(const double *z_traj, size_t len,
                           double *z_peaks, size_t max_peaks)
{
    /* Poincaré section: record z at successive local maxima of z(t)
     *
     * The resulting 1D map z_n → z_{n+1} approximates the Lorenz
     * dynamics on the attractor. Lorenz discovered the famous "tent-like"
     * map from this construction (Lorenz 1963, Fig. 2).
     *
     * Algorithm: detect peaks where z_{i-1} < z_i > z_{i+1}.
     */
    size_t n_peaks = 0;
    for (size_t i = 1; i < len - 1; i++) {
        if (z_traj[i] > z_traj[i-1] && z_traj[i] > z_traj[i+1]) {
            if (n_peaks < max_peaks) {
                z_peaks[n_peaks] = z_traj[i];
            }
            n_peaks++;
        }
    }
    if (n_peaks > max_peaks) n_peaks = max_peaks;
    return n_peaks;
}

/* ================================================================
 * Rössler System — L5 RK4
 * ================================================================ */

void rossler_derivative(const RosslerSystem *rs,
                        double *dxdt, double *dydt, double *dzdt)
{
    /* Rössler (1976) attractor:
     *   dx/dt = -y - z
     *   dy/dt = x + ay
     *   dz/dt = b + z(x - c)
     *
     * Simpler than Lorenz: only one nonlinear term (zx).
     * Chaos emerges from a period-doubling cascade for increasing c.
     * Standard chaotic: a=0.2, b=0.2, c=5.7
     *
     * Fixed points (two if c > 2√(ab)):
     *   z* = (c ± √(c²-4ab))/2, x* = -az*, y* = z* (approx for large c)
     */
    *dxdt = -rs->y - rs->z;
    *dydt = rs->x + rs->a * rs->y;
    *dzdt = rs->b + rs->z * (rs->x - rs->c);
}

void rossler_rk4_step(RosslerSystem *rs, double dt)
{
    double k1x, k1y, k1z, k2x, k2y, k2z, k3x, k3y, k3z, k4x, k4y, k4z;
    RosslerSystem rs1 = *rs;

    rossler_derivative(&rs1, &k1x, &k1y, &k1z);

    rs1.x = rs->x + 0.5 * dt * k1x;
    rs1.y = rs->y + 0.5 * dt * k1y;
    rs1.z = rs->z + 0.5 * dt * k1z;
    rossler_derivative(&rs1, &k2x, &k2y, &k2z);

    rs1.x = rs->x + 0.5 * dt * k2x;
    rs1.y = rs->y + 0.5 * dt * k2y;
    rs1.z = rs->z + 0.5 * dt * k2z;
    rossler_derivative(&rs1, &k3x, &k3y, &k3z);

    rs1.x = rs->x + dt * k3x;
    rs1.y = rs->y + dt * k3y;
    rs1.z = rs->z + dt * k3z;
    rossler_derivative(&rs1, &k4x, &k4y, &k4z);

    rs->x += (dt/6.0) * (k1x + 2.0*k2x + 2.0*k3x + k4x);
    rs->y += (dt/6.0) * (k1y + 2.0*k2y + 2.0*k3y + k4y);
    rs->z += (dt/6.0) * (k1z + 2.0*k2z + 2.0*k3z + k4z);
}

/* ================================================================
 * Hénon Map — L5 iteration
 * ================================================================ */

void henon_map_iterate(HenonMap *hm)
{
    /* Hénon (1976) map:
     *   x_{n+1} = 1 - a x_n^2 + y_n
     *   y_{n+1} = b x_n
     *
     * Jacobian: J = | -2ax   1 |  → det J = -b (area contraction rate = |b|)
     *                   |   b    0 |
     *
     * Standard values: a=1.4, b=0.3 → strange attractor, fractal dimension ≈ 1.26
     *
     * Fixed points:
     *   x* = (b-1 ± √((1-b)^2 + 4a)) / (2a),  y* = b x*
     */
    double x_new = 1.0 - hm->a * hm->x * hm->x + hm->y;
    hm->y = hm->b * hm->x;
    hm->x = x_new;
    hm->n++;
}

void henon_orbit(HenonMap *hm, size_t N, double *x_out, double *y_out)
{
    for (size_t i = 0; i < N; i++) {
        x_out[i] = hm->x;
        y_out[i] = hm->y;
        henon_map_iterate(hm);
    }
}

/* ================================================================
 * Return Map and Spectral Analysis — L7
 * ================================================================ */

void return_map(const double *orbit, size_t len,
                double *x_n, double *x_np1)
{
    /* First-order return map: plot x_{n+1} vs x_n
     *
     * For periodic orbits: finite set of points on the diagonal
     * For chaotic orbits: 1D curve structure (e.g., tent shape for logistic)
     * For noise: cloud of points
     *
     * Used in time series analysis to detect determinism.
     */
    for (size_t i = 0; i < len - 1; i++) {
        x_n[i] = orbit[i];
        x_np1[i] = orbit[i + 1];
    }
}

void power_spectrum_naive(const double *orbit, size_t len,
                          double *freqs, double *power, size_t n_freq)
{
    /* DFT: X_k = Σ_{n=0}^{N-1} x_n * exp(-2πi kn/N)
     * Power spectrum: P_k = |X_k|^2 / N^2
     *
     * For chaotic systems:
     *   Periodic → discrete peaks
     *   Quasiperiodic → discrete peaks at incommensurate frequencies
     *   Chaotic → broadband spectrum with exponential decay at high f
     *   Noise → flat spectrum (white) or power-law (colored)
     *
     * Naive O(N * n_freq) implementation.
     */
    if (len == 0 || n_freq == 0) return;

    for (size_t k = 0; k < n_freq; k++) {
        double freq = (double)k / (double)len;
        if (freqs) freqs[k] = freq;

        double re = 0.0, im = 0.0;
        for (size_t n = 0; n < len; n++) {
            double angle = -2.0 * M_PI * freq * n;
            re += orbit[n] * cos(angle);
            im += orbit[n] * sin(angle);
        }
        power[k] = (re * re + im * im) / ((double)len * (double)len);
    }
}

/* ================================================================
 * DFA (Detrended Fluctuation Analysis) — L7
 * ================================================================ */

double dfa_scaling_exponent(const double *signal, size_t len,
                            const size_t *scales, size_t n_scales)
{
    /* DFA algorithm:
     * 1. Compute integrated profile: Y(k) = Σ_{i=1}^{k} (x_i - <x>)
     * 2. For each scale s, divide Y into N_s = floor(N/s) segments
     * 3. In each segment ν, fit a linear trend (detrend)
     * 4. Compute fluctuation: F(s) = √[(1/N_s) Σ_ν (RMS of detrended)]
     * 5. α = d(log F) / d(log s)
     *
     * For discrete maps, the signal is the orbit itself.
     * Interpret α:
     *   α = 0.5: uncorrelated (white noise/map orbit with <k>=0)
     *   α = 1.0: 1/f noise (SOC systems, edge of chaos)
     *   α > 1.0: persistent long-range correlations
     *
     * Complexity: O(N * n_scales)
     */
    if (len < 4 || n_scales < 2) return 0.5;

    /* Step 1: Compute profile (integrated signal) */
    double *profile = malloc(len * sizeof(double));
    if (!profile) return 0.5;

    double mean = 0.0;
    for (size_t i = 0; i < len; i++) mean += signal[i];
    mean /= (double)len;

    profile[0] = signal[0] - mean;
    for (size_t i = 1; i < len; i++) {
        profile[i] = profile[i-1] + signal[i] - mean;
    }

    /* Step 2-4: Compute F(s) for each scale */
    double *log_s = malloc(n_scales * sizeof(double));
    double *log_F = malloc(n_scales * sizeof(double));
    if (!log_s || !log_F) {
        free(profile);
        free(log_s);
        free(log_F);
        return 0.5;
    }

    for (size_t si = 0; si < n_scales; si++) {
        size_t s = scales[si];
        if (s < 10) s = 10;  /* minimum scale for meaningful detrending */
        if (s > len / 4) s = len / 4;

        size_t N_s = len / s;
        if (N_s < 2) continue;

        double F2_sum = 0.0;
        for (size_t v = 0; v < N_s; v++) {
            /* Linear detrending in segment ν */
            size_t start = v * s;
            double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;

            for (size_t j = 0; j < s; j++) {
                double xj = (double)j;
                double yj = profile[start + j];
                sum_x += xj;
                sum_y += yj;
                sum_xx += xj * xj;
                sum_xy += xj * yj;
            }

            double slope = (s * sum_xy - sum_x * sum_y) /
                           (s * sum_xx - sum_x * sum_x);
            double intercept = (sum_y - slope * sum_x) / s;

            /* RMS of residuals */
            for (size_t j = 0; j < s; j++) {
                double trend = slope * j + intercept;
                double diff = profile[start + j] - trend;
                F2_sum += diff * diff;
            }
        }

        double F = sqrt(F2_sum / (double)(N_s * s));
        log_s[si] = log((double)s);
        log_F[si] = log(F > 1e-15 ? F : 1e-15);
    }

    /* Step 5: Linear regression log F vs log s → slope = α */
    double mean_ls = 0.0, mean_lF = 0.0;
    for (size_t i = 0; i < n_scales; i++) {
        mean_ls += log_s[i];
        mean_lF += log_F[i];
    }
    mean_ls /= (double)n_scales;
    mean_lF /= (double)n_scales;

    double cov = 0.0, var = 0.0;
    for (size_t i = 0; i < n_scales; i++) {
        double ds = log_s[i] - mean_ls;
        cov += ds * (log_F[i] - mean_lF);
        var += ds * ds;
    }

    double alpha = (var > 1e-15) ? (cov / var) : 0.5;

    free(profile);
    free(log_s);
    free(log_F);

    return alpha;
}
