/**
 * @file synchronization.h
 * @brief Kuramoto model and coupled oscillator synchronization
 *
 * Covers: L1 (KuramotoOscillator, OrderParameter, PhaseCoherence),
 *         L2 (synchronization transition, phase transition in coupled systems),
 *         L3 (coupled ODEs, mean-field theory, order parameter theory),
 *         L4 (Kuramoto self-consistency equation, critical coupling),
 *         L5 (RK4 for coupled oscillators, order parameter computation,
 *             frequency distribution sampling),
 *         L6 (Kuramoto model phase transition, chimera states)
 *
 * Reference: Kuramoto (1975) "Self-entrainment of a population of coupled
 *            nonlinear oscillators" in Int. Symp. Math. Problems Theor. Phys.
 *            Strogatz (2000) Physica D 143:1 — review
 *            Acebron et al. (2005) Rev. Mod. Phys. 77:137
 */

#ifndef SYNCHRONIZATION_H
#define SYNCHRONIZATION_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Type Definitions
 * ================================================================ */

/**
 * @brief Single Kuramoto oscillator
 *
 * Phase dynamics:
 *   dθ_i/dt = ω_i + (K/N) Σ_{j=1}^{N} sin(θ_j - θ_i)
 *
 * where ω_i is the natural frequency of oscillator i.
 *
 * In the thermodynamic limit N→∞ with Lorentzian frequency distribution
 * g(ω) = (γ/π)/(ω^2 + γ^2), the system undergoes a synchronization
 * transition at critical coupling:
 *   K_c = 2 / [π g(0)] = 2γ
 *
 * Above K_c, a macroscopic fraction of oscillators becomes synchronized
 * (phase-locked), measured by the complex order parameter.
 */
typedef struct {
    double theta;          /**< phase in [0, 2π) */
    double omega;          /**< natural frequency */
    double K;              /**< coupling strength (global for system) */
} KuramotoOscillator;

/**
 * @brief Array of N Kuramoto oscillators with global coupling
 *
 * Mean-field form: dθ_i/dt = ω_i + K * r * sin(ψ - θ_i)
 * where r*exp(iψ) = (1/N) Σ exp(iθ_j) is the complex order parameter.
 */
typedef struct {
    KuramotoOscillator *oscillators;  /**< array of N oscillators */
    size_t              N;           /**< number of oscillators */
    double              K;           /**< global coupling strength */
    double              r;           /**< current order parameter magnitude */
    double              psi;         /**< current mean phase */
    uint8_t             frequencies_set; /**< 1 if natural frequencies assigned */
} KuramotoSystem;

/**
 * @brief Frequency distribution types for Kuramoto model
 */
typedef enum {
    FREQ_LORENTZIAN = 0,   /**< g(ω) = (γ/π)/(ω^2 + γ^2) */
    FREQ_GAUSSIAN,         /**< g(ω) = exp(-ω^2/2σ^2)/√(2πσ²) */
    FREQ_UNIFORM,          /**< g(ω) = 1/(2Δ) for |ω| ≤ Δ */
    FREQ_BIMODAL,          /**< g(ω) = [δ(ω-ω0) + δ(ω+ω0)]/2 */
    FREQ_CUSTOM            /**< user-provided frequencies */
} FrequencyDistribution;

/**
 * @brief Order parameter time series
 *
 * r(t) = |(1/N) Σ_j e^{i θ_j(t)}|
 *
 * r ≈ 0: incoherent (desynchronized)
 * r ≈ 1: fully synchronized
 * 0 < r < 1: partially synchronized
 */
typedef struct {
    double  *r;           /**< r(t) time series */
    double  *psi;         /**< mean phase ψ(t) time series */
    double  *t;           /**< time points */
    size_t   n_points;    /**< number of measurement points */
    double   r_mean;      /**< time-averaged order parameter */
    double   r_std;       /**< standard deviation of r */
} OrderParameterHistory;

/**
 * @brief Synchronization phase transition data
 *
 * Measures r_∞(K) = lim_{t→∞} r(t) across a range of K values.
 *
 * For Lorentzian g(ω):
 *   r = sqrt(1 - K_c/K) for K > K_c  (mean-field theory, N→∞)
 *   r = 0 for K ≤ K_c
 * where K_c = 2γ.
 *
 * Near criticality: r ~ (K - K_c)^β  with β = 1/2 (mean-field).
 */
typedef struct {
    double  *K_values;    /**< coupling strengths sampled */
    double  *r_values;    /**< steady-state r for each K */
    size_t   n_K;         /**< number of K values */
    double   K_c;         /**< estimated critical coupling */
    double   beta;        /**< fitted order parameter exponent */
} SyncPhaseTransition;

/* ================================================================
 * L5: Kuramoto System Simulation
 * ================================================================ */

/**
 * @brief Initialize Kuramoto system with N oscillators and frequency distribution
 *
 * Complexity: O(N)
 *
 * @param freq_dist  Type of frequency distribution
 * @param param      Distribution parameter: γ for Lorentzian, σ for Gaussian,
 *                   Δ for uniform, ω0 for bimodal
 * @param seed       RNG seed
 */
KuramotoSystem *kuramoto_alloc(size_t N, FrequencyDistribution freq_dist,
                                double param, uint64_t seed);

void kuramoto_free(KuramotoSystem *ks);

/**
 * @brief Set custom natural frequencies (overrides distribution)
 *
 * Complexity: O(N)
 */
void kuramoto_set_frequencies(KuramotoSystem *ks, const double *omega);

/**
 * @brief Set global coupling strength
 *
 * Complexity: O(1)
 */
void kuramoto_set_coupling(KuramotoSystem *ks, double K);

/**
 * @brief Compute the complex order parameter
 *
 * r * exp(iψ) = (1/N) Σ exp(i θ_j)
 *
 * Complexity: O(N)
 */
void kuramoto_order_parameter(KuramotoSystem *ks, double *r, double *psi);

/**
 * @brief Derivative vector for the Kuramoto system
 *
 * dθ_i/dt = ω_i + (K/N) Σ_j sin(θ_j - θ_i)
 *
 * Using order parameter form (more efficient):
 * dθ_i/dt = ω_i + K * r * sin(ψ - θ_i)
 *
 * Complexity: O(N)
 *
 * @param dtheta  Output array of N derivatives
 */
void kuramoto_derivative(const KuramotoSystem *ks, double *dtheta);

/**
 * @brief Single RK4 step for all oscillators
 *
 * Complexity: O(N)
 */
void kuramoto_rk4_step(KuramotoSystem *ks, double dt);

/**
 * @brief Integrate Kuramoto system for total_time with measurement
 *
 * Records r(t) at regular intervals.
 *
 * Complexity: O(N * n_steps)
 */
void kuramoto_integrate(KuramotoSystem *ks, double dt, double total_time,
                        size_t measure_every, OrderParameterHistory *hist);

/* ================================================================
 * L6: Phase Transition Analysis
 * ================================================================ */

/**
 * @brief Sweep coupling strength K and measure steady-state r
 *
 * For each K, integrate to steady state and record r_∞.
 *
 * Complexity: O(n_K * N * n_steps_per_K)
 */
void kuramoto_phase_transition(size_t N, FrequencyDistribution freq_dist,
                                double param, const double *K_values,
                                size_t n_K, double dt, double transient_time,
                                double measure_time, uint64_t seed,
                                SyncPhaseTransition *spt);

/**
 * @brief Estimate critical coupling K_c from transition data
 *
 * Fits r^2 vs K near the transition: r^2 ≈ A (K - K_c) for K > K_c.
 * Uses linear regression on r^2(K) for r > threshold.
 *
 * Complexity: O(n_K)
 */
void kuramoto_estimate_Kc(const SyncPhaseTransition *spt,
                          double *K_c, double *beta);

/* ================================================================
 * L7: Advanced Synchronization Phenomena
 * ================================================================ */

/**
 * @brief Compute phase coherence matrix
 *
 * C_{ij} = <cos(θ_i - θ_j)>_t
 *
 * Reveals clusters of synchronized oscillators.
 *
 * Complexity: O(N^2 * n_t)
 */
void kuramoto_coherence_matrix(const double **theta_trajectories,
                               size_t N, size_t n_t,
                               double **C_out);

/**
 * @brief Detect frequency-entrained clusters
 *
 * Oscillators i and j are in the same cluster if |<dθ_i/dt> - <dθ_j/dt>| < tol.
 *
 * Complexity: O(N^2) naive, O(N log N) with sorting
 */
size_t kuramoto_detect_clusters(const double *mean_frequencies, size_t N,
                                double tol, size_t *cluster_labels);

/**
 * @brief Winfree model for biological oscillator populations
 *
 * dθ_i/dt = ω_i + (K/N) Σ_j P(θ_j) I(θ_i)
 *
 * where P(θ) is the phase response curve and I(θ) is the influence function.
 *
 * Complexity: O(N^2) per step (not mean-field reducible)
 */
void winfree_derivative(const double *theta, const double *omega,
                        size_t N, double K, double *dtheta);

#endif /* SYNCHRONIZATION_H */
