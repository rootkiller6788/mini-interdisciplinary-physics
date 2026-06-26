/**
 * @file nonlinear_dynamics.h
 * @brief Chaos, bifurcations, and nonlinear dynamical systems
 *
 * Covers: L1 (LogisticMap, LorenzSystem, BifurcationData),
 *         L2 (deterministic chaos, bifurcation theory),
 *         L3 (discrete/continuous dynamical systems, stability analysis),
 *         L4 (Feigenbaum universality, Lyapunov exponent spectrum),
 *         L5 (RK4 integration for chaotic ODEs),
 *         L6 (Logistic map bifurcation diagram, Lorenz attractor)
 *
 * Reference: Strogatz "Nonlinear Dynamics and Chaos" (2015)
 *            Feigenbaum (1978) J. Stat. Phys. 19:25
 *            Lorenz (1963) J. Atmos. Sci. 20:130
 */

#ifndef NONLINEAR_DYNAMICS_H
#define NONLINEAR_DYNAMICS_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Type Definitions
 * ================================================================ */

/**
 * @brief Discrete 1D map: x_{n+1} = f(x_n; r)
 *
 * Generic form for logistic, tent, sine maps.
 */
typedef struct {
    double r;          /**< control parameter */
    double x;          /**< current state */
    double xmin;       /**< domain lower bound */
    double xmax;       /**< domain upper bound */
    int    map_type;   /**< 0=logistic, 1=tent, 2=sine, 3=cubic */
} DiscreteMap1D;

/**
 * @brief Logistic map specifically: x_{n+1} = r * x_n * (1 - x_n)
 */
typedef struct {
    double r;          /**< control parameter [0, 4] */
    double x;          /**< current state x_n */
    uint64_t n;        /**< iteration counter */
} LogisticMap;

/**
 * @brief Bifurcation analysis data
 *
 * Stores the orbit diagram for a range of control parameters.
 * Key observable: period-doubling route to chaos.
 */
typedef struct {
    double *r_values;      /**< array of control parameter values */
    double *x_values;      /**< array of asymptotic x values (r_values[i] -> x) */
    size_t  n_r;           /**< number of r values sampled */
    size_t *n_x_per_r;     /**< number of x points per r value (offsets) */
    size_t  transient;     /**< number of transient iterations discarded */
    size_t  steady;        /**< number of steady-state iterations kept */
} BifurcationData;

/**
 * @brief Lyapunov exponent computation data
 *
 * For map x_{n+1} = f(x_n): λ = lim_{N→∞} (1/N) Σ ln|f'(x_n)|
 * λ > 0: chaos; λ < 0: stable fixed point/cycle; λ = 0: bifurcation point.
 */
typedef struct {
    double lambda;         /**< computed Lyapunov exponent */
    double *trajectory;    /**< trajectory for which λ was computed */
    double *derivatives;   /**< |f'(x_n)| values along trajectory */
    size_t  N;             /**< number of iterations */
} LyapunovData;

/**
 * @brief Feigenbaum constants
 *
 * Universality in period-doubling cascades:
 *   δ = lim_{n→∞} (r_n - r_{n-1}) / (r_{n+1} - r_n) = 4.669201609...
 *   α = lim_{n→∞} d_n / d_{n+1} = 2.502907875...
 * where r_n is the parameter value at the nth period-doubling bifurcation
 * and d_n is the width of the nth period-2^n attractor.
 */
typedef struct {
    double delta;      /**< Feigenbaum δ (parameter scaling) */
    double alpha;      /**< Feigenbaum α (orbital scaling) */
    double r_inf;      /**< accumulation point r_∞ */
    /** Superstable cycle parameter values for periods 2^n */
    double *superstable_r;
    size_t  n_levels;  /**< number of period-doubling levels found */
} FeigenbaumConstants;

/**
 * @brief Period detection result for discrete maps
 */
typedef struct {
    int     period;       /**< detected period (0 = aperiodic/chaotic) */
    double  tolerance;    /**< tolerance used for period detection */
    double *orbit;        /**< the orbit points */
    size_t  orbit_len;    /**< length of orbit buffer */
} PeriodResult;

/* ================================================================
 * L1/L2: Continuous Dynamical Systems
 * ================================================================ */

/**
 * @brief Lorenz system (1963)
 *
 * Attractor parameters: σ = 10, ρ = 28, β = 8/3 (standard chaotic)
 *   dx/dt = σ(y - x)
 *   dy/dt = x(ρ - z) - y
 *   dz/dt = xy - βz
 *
 * Key properties:
 *  - Deterministic chaos
 *  - Strange attractor with fractal dimension ≈ 2.06
 *  - Sensitive dependence on initial conditions (butterfly effect)
 *  - Volume contraction: ∇·F = -(σ + 1 + β) < 0
 */
typedef struct {
    double sigma;      /**< Prandtl number (σ, typically 10) */
    double rho;        /**< Rayleigh number (ρ, typically 28) */
    double beta;       /**< Geometric factor (β, typically 8/3) */
    double x, y, z;    /**< state variables */
} LorenzSystem;

/**
 * @brief Rössler system (1976)
 *
 * Simpler chaotic attractor:
 *   dx/dt = -y - z
 *   dy/dt = x + ay
 *   dz/dt = b + z(x - c)
 *
 * Parameters: a = 0.2, b = 0.2, c = 5.7 (standard chaotic)
 */
typedef struct {
    double a, b, c;    /**< control parameters */
    double x, y, z;    /**< state variables */
} RosslerSystem;

/**
 * @brief Hénon map (1976)
 *
 * 2D discrete map:
 *   x_{n+1} = 1 - a x_n^2 + y_n
 *   y_{n+1} = b x_n
 *
 * Standard: a = 1.4, b = 0.3 → strange attractor
 * Area contraction: |det J| = |b|
 */
typedef struct {
    double a, b;       /**< control parameters */
    double x, y;       /**< state variables */
    uint64_t n;        /**< iteration count */
} HenonMap;

/* ================================================================
 * L4/L5: API — Discrete Maps
 * ================================================================ */

/**
 * @brief Iterate logistic map one step
 *
 * Theorem: For r in [0,4], the logistic map x→rx(1-x) maps [0,1]→[0,1].
 * Period-doubling bifurcations occur at:
 *   r_1 = 3.0 (period 2), r_2 ≈ 3.44949 (period 4), r_3 ≈ 3.54409 (period 8), ...
 * Chaos onset at r_∞ ≈ 3.5699456...
 *
 * Complexity: O(1)
 *
 * @param map  Pointer to LogisticMap (updated in place)
 * @return     New x value
 */
double logistic_map_iterate(LogisticMap *map);

/**
 * @brief Generic 1D discrete map iteration
 *
 * Supported map_type values:
 *   0: logistic  f(x) = r x (1-x)
 *   1: tent     f(x) = r * min(x, 1-x)  [actually r * (1 - 2|x-0.5|)]
 *   2: sine     f(x) = r sin(π x)
 *   3: cubic    f(x) = r x (1 - x^2)
 *
 * Complexity: O(1)
 */
double discrete_map_1d_iterate(DiscreteMap1D *map);

/**
 * @brief Compute logistic map orbit for N iterations
 *
 * Discards first transient points, stores steady iterations.
 *
 * Complexity: O(N)
 *
 * @param map        Initialized LogisticMap
 * @param orbit      Output array of length N_steady
 * @param N_transient Number of transient iterations to discard
 * @param N_steady   Number of steady-state iterations to store
 */
void logistic_map_orbit(LogisticMap *map, double *orbit,
                        size_t N_transient, size_t N_steady);

/**
 * @brief Detect period of a discrete map orbit
 *
 * Algorithm: find smallest p>0 such that |x_{i+p} - x_i| < tol.
 *
 * Complexity: O(len^2) worst case, O(len*max_period) typical
 *
 * @param orbit       Orbit array
 * @param len         Orbit length
 * @param max_period  Maximum period to check
 * @param tolerance   Tolerance for period matching
 * @param result      Output period result
 */
void detect_period(const double *orbit, size_t len, int max_period,
                   double tolerance, PeriodResult *result);

/**
 * @brief Compute Lyapunov exponent for 1D logistic map
 *
 * λ = (1/N) Σ_{n=0}^{N-1} ln|r(1 - 2x_n)|
 *
 * For the logistic map:
 *   λ = ln 2 for r = 4 (full chaos)
 *   λ = 0 for periodic windows
 *   λ < 0 for stable fixed points
 *
 * Complexity: O(N)
 *
 * @param map   Logistic map with initial condition
 * @param N     Number of iterations
 * @param data  Output LyapunovData (lambda, trajectory, derivatives stored)
 */
void lyapunov_exponent_logistic(LogisticMap *map, size_t N, LyapunovData *data);

/**
 * @brief Compute Feigenbaum δ from superstable cycle detection
 *
 * Algorithm:
 *   1. Find superstable parameter values R_n for period-2^n cycles
 *      (superstable: derivative product = 0, i.e., orbit includes x=0.5)
 *   2. δ_n = (R_n - R_{n-1}) / (R_{n+1} - R_n)
 *   3. Estimate δ_∞ as limit
 *
 * Complexity: O(n_levels * 2^n * N_iter) — exponential in period
 */
void feigenbaum_delta_compute(size_t n_levels, FeigenbaumConstants *fc);

/* ================================================================
 * L5: ODE Integrators for Chaotic Systems
 * ================================================================ */

/**
 * @brief Lorenz system derivative vector field
 *
 * Fills dxdt, dydt, dzdt with the Lorenz equations evaluated at (x,y,z).
 *
 * @param ls     Lorenz system parameters and state
 * @param dxdt   Output: dx/dt
 * @param dydt   Output: dy/dt
 * @param dzdt   Output: dz/dt
 */
void lorenz_derivative(const LorenzSystem *ls,
                       double *dxdt, double *dydt, double *dzdt);

/**
 * @brief Single RK4 step for the Lorenz system
 *
 * 4th-order Runge-Kutta integration.
 * Local truncation error: O(dt^5)
 * Global error: O(dt^4)
 *
 * Complexity: O(1) — 4 derivative evaluations
 */
void lorenz_rk4_step(LorenzSystem *ls, double dt);

/**
 * @brief Integrate Lorenz system for N steps with RK4
 *
 * Stores full trajectory.
 *
 * Complexity: O(N)
 *
 * @return Number of steps computed
 */
size_t lorenz_integrate(LorenzSystem *ls, double dt, size_t Nsteps,
                        double *x_out, double *y_out, double *z_out);

/**
 * @brief Compute Lorenz map (Poincaré map)
 *
 * Records (z_n, z_{n+1}) at successive maxima of z(t).
 * This 1D map approximates the Lorenz dynamics.
 *
 * Complexity: O(N_steps)
 */
size_t lorenz_poincare_map(const double *z_traj, size_t len,
                           double *z_peaks, size_t max_peaks);

/**
 * @brief Rössler system derivative
 */
void rossler_derivative(const RosslerSystem *rs,
                        double *dxdt, double *dydt, double *dzdt);

/**
 * @brief Single RK4 step for Rössler system
 */
void rossler_rk4_step(RosslerSystem *rs, double dt);

/**
 * @brief Hénon map iteration
 *
 * Complexity: O(1)
 */
void henon_map_iterate(HenonMap *hm);

/**
 * @brief Compute Hénon attractor orbit
 *
 * Complexity: O(N)
 */
void henon_orbit(HenonMap *hm, size_t N,
                 double *x_out, double *y_out);

/* ================================================================
 * L7: Advanced Analysis
 * ================================================================ */

/**
 * @brief Compute return map (Poincaré section) for discrete map
 *
 * x_{n+1} vs x_n plot reveals structure of dynamics.
 *
 * Complexity: O(N)
 */
void return_map(const double *orbit, size_t len,
                double *x_n, double *x_np1);

/**
 * @brief Power spectrum via discrete Fourier transform
 *
 * Detects periodic components in chaotic signals.
 * Computes |FFT|^2 of the orbit.
 *
 * Complexity: O(N^2) naive, O(N log N) if using FFT variant
 */
void power_spectrum_naive(const double *orbit, size_t len,
                          double *freqs, double *power, size_t n_freq);

/**
 * @brief Detrended Fluctuation Analysis (DFA) scaling exponent
 *
 * For time series x_i: compute fluctuation function F(s) ~ s^α
 * α = 0.5: uncorrelated (white noise)
 * α = 1.0: 1/f noise (pink noise)
 * α > 1.0: long-range correlations
 * α = 1.5: Brownian noise
 *
 * Complexity: O(N * n_scales)
 */
double dfa_scaling_exponent(const double *signal, size_t len,
                            const size_t *scales, size_t n_scales);

#endif /* NONLINEAR_DYNAMICS_H */
