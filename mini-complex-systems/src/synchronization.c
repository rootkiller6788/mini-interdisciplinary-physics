/**
 * @file synchronization.c
 * @brief Kuramoto model of coupled oscillators, order parameter,
 *        phase transition analysis
 *
 * Reference: Kuramoto (1975), Strogatz (2000), Acebron et al. (2005)
 */

#include "synchronization.h"
#include "complex_systems.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * Kuramoto System Simulation — L5
 * ================================================================ */

KuramotoSystem *kuramoto_alloc(size_t N, FrequencyDistribution freq_dist,
                                double param, uint64_t seed)
{
    KuramotoSystem *ks = malloc(sizeof(KuramotoSystem));
    if (!ks) return NULL;

    ks->N = N;
    ks->K = 0.0;
    ks->r = 0.0;
    ks->psi = 0.0;
    ks->frequencies_set = 0;

    ks->oscillators = malloc(N * sizeof(KuramotoOscillator));
    if (!ks->oscillators) { free(ks); return NULL; }

    /* Initialize phases uniformly in [0, 2π) */
    double two_pi = 2.0 * M_PI;
    for (size_t i = 0; i < N; i++) {
        ks->oscillators[i].theta = rand_uniform(&seed) * two_pi;
        ks->oscillators[i].K = 0.0;
    }

    /* Set natural frequencies according to distribution */
    switch (freq_dist) {
    case FREQ_LORENTZIAN:
        /* g(ω) = (γ/π) / (ω^2 + γ^2)
         * Inverse CDF: ω = γ * tan(π(U - 0.5)) */
        for (size_t i = 0; i < N; i++) {
            double u = rand_uniform(&seed);
            ks->oscillators[i].omega = param * tan(M_PI * (u - 0.5));
        }
        break;
    case FREQ_GAUSSIAN:
        /* g(ω) = exp(-ω^2/2σ^2) / √(2πσ²) */
        for (size_t i = 0; i < N; i++) {
            double u1 = rand_uniform(&seed);
            double u2 = rand_uniform(&seed);
            ks->oscillators[i].omega = param *
                sqrt(-2.0 * log(u1 < 1e-15 ? 1e-15 : u1)) *
                cos(2.0 * M_PI * u2);
        }
        break;
    case FREQ_UNIFORM:
        /* g(ω) = 1/(2Δ) for |ω| ≤ Δ */
        for (size_t i = 0; i < N; i++) {
            ks->oscillators[i].omega = param * (2.0 * rand_uniform(&seed) - 1.0);
        }
        break;
    case FREQ_BIMODAL:
        /* Symmetric delta peaks at ±ω0 */
        for (size_t i = 0; i < N; i++) {
            ks->oscillators[i].omega = (rand_uniform(&seed) < 0.5) ? param : -param;
        }
        break;
    case FREQ_CUSTOM:
        /* Leave frequencies unset for user assignment */
        ks->frequencies_set = 0;
        return ks;
    }

    ks->frequencies_set = 1;
    return ks;
}

void kuramoto_free(KuramotoSystem *ks)
{
    if (!ks) return;
    free(ks->oscillators);
    free(ks);
}

void kuramoto_set_frequencies(KuramotoSystem *ks, const double *omega)
{
    for (size_t i = 0; i < ks->N; i++) {
        ks->oscillators[i].omega = omega[i];
    }
    ks->frequencies_set = 1;
}

void kuramoto_set_coupling(KuramotoSystem *ks, double K)
{
    ks->K = K;
    for (size_t i = 0; i < ks->N; i++) {
        ks->oscillators[i].K = K;
    }
}

void kuramoto_order_parameter(KuramotoSystem *ks, double *r, double *psi)
{
    /* Complex order parameter:
     *   r * exp(iψ) = (1/N) Σ_{j=1}^{N} exp(i θ_j)
     *
     * r ∈ [0, 1]: synchronization order parameter
     *   r = 0: uniform phase distribution (incoherent)
     *   r = 1: all oscillators in phase (fully synchronized)
     *
     * ψ: average phase of the population
     */
    double sum_re = 0.0, sum_im = 0.0;

    for (size_t i = 0; i < ks->N; i++) {
        sum_re += cos(ks->oscillators[i].theta);
        sum_im += sin(ks->oscillators[i].theta);
    }

    sum_re /= (double)ks->N;
    sum_im /= (double)ks->N;

    *r = sqrt(sum_re * sum_re + sum_im * sum_im);
    *psi = atan2(sum_im, sum_re);

    ks->r = *r;
    ks->psi = *psi;
}

void kuramoto_derivative(const KuramotoSystem *ks, double *dtheta)
{
    /* dθ_i/dt = ω_i + (K/N) Σ_j sin(θ_j - θ_i)
     *
     * Using order parameter form:
     * dθ_i/dt = ω_i + K * r * sin(ψ - θ_i)
     *
     * This is O(N) instead of O(N^2), using precomputed (r, ψ).
     */
    double r, psi;
    /* We need a non-const cast to compute order parameter */
    KuramotoSystem *ks_mut = (KuramotoSystem *)ks;
    kuramoto_order_parameter(ks_mut, &r, &psi);

    for (size_t i = 0; i < ks->N; i++) {
        dtheta[i] = ks->oscillators[i].omega + ks->K * r * sin(psi - ks->oscillators[i].theta);
    }
}

void kuramoto_rk4_step(KuramotoSystem *ks, double dt)
{
    /* RK4 for N coupled oscillators.
     *
     * Each step requires 4 derivative evaluations.
     * Using order parameter form, each evaluation is O(N).
     */
    size_t N = ks->N;
    double *k1 = malloc(N * sizeof(double));
    double *k2 = malloc(N * sizeof(double));
    double *k3 = malloc(N * sizeof(double));
    double *k4 = malloc(N * sizeof(double));
    double *theta_orig = malloc(N * sizeof(double));

    if (!k1 || !k2 || !k3 || !k4 || !theta_orig) {
        free(k1); free(k2); free(k3); free(k4); free(theta_orig);
        return;
    }

    /* Save original phases */
    for (size_t i = 0; i < N; i++) theta_orig[i] = ks->oscillators[i].theta;

    /* k1 */
    kuramoto_derivative(ks, k1);

    /* k2 */
    for (size_t i = 0; i < N; i++) {
        ks->oscillators[i].theta = theta_orig[i] + 0.5 * dt * k1[i];
    }
    kuramoto_derivative(ks, k2);

    /* k3 */
    for (size_t i = 0; i < N; i++) {
        ks->oscillators[i].theta = theta_orig[i] + 0.5 * dt * k2[i];
    }
    kuramoto_derivative(ks, k3);

    /* k4 */
    for (size_t i = 0; i < N; i++) {
        ks->oscillators[i].theta = theta_orig[i] + dt * k3[i];
    }
    kuramoto_derivative(ks, k4);

    /* Update phases */
    for (size_t i = 0; i < N; i++) {
        double update = (dt / 6.0) * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
        ks->oscillators[i].theta = theta_orig[i] + update;
        /* Keep phase in [0, 2π) */
        while (ks->oscillators[i].theta >= 2.0 * M_PI)
            ks->oscillators[i].theta -= 2.0 * M_PI;
        while (ks->oscillators[i].theta < 0.0)
            ks->oscillators[i].theta += 2.0 * M_PI;
    }

    free(k1); free(k2); free(k3); free(k4); free(theta_orig);
}

void kuramoto_integrate(KuramotoSystem *ks, double dt, double total_time,
                        size_t measure_every, OrderParameterHistory *hist)
{
    size_t n_steps = (size_t)(total_time / dt);
    size_t n_points = n_steps / measure_every + 1;

    hist->r = malloc(n_points * sizeof(double));
    hist->psi = malloc(n_points * sizeof(double));
    hist->t = malloc(n_points * sizeof(double));
    hist->n_points = n_points;

    if (!hist->r || !hist->psi || !hist->t) {
        hist->n_points = 0;
        return;
    }

    double r_sum = 0.0;
    double r2_sum = 0.0;
    size_t point = 0;

    for (size_t step = 0; step < n_steps; step++) {
        if (step % measure_every == 0) {
            double r, psi;
            kuramoto_order_parameter(ks, &r, &psi);
            hist->r[point] = r;
            hist->psi[point] = psi;
            hist->t[point] = (double)step * dt;
            r_sum += r;
            r2_sum += r * r;
            point++;
        }
        kuramoto_rk4_step(ks, dt);
    }

    hist->n_points = point;
    hist->r_mean = (point > 0) ? r_sum / (double)point : 0.0;
    double r2_mean = (point > 0) ? r2_sum / (double)point : 0.0;
    double var = r2_mean - hist->r_mean * hist->r_mean;
    hist->r_std = (var > 0.0) ? sqrt(var) : 0.0;
}

/* ================================================================
 * Phase Transition Analysis — L6
 * ================================================================ */

void kuramoto_phase_transition(size_t N, FrequencyDistribution freq_dist,
                                double param, const double *K_values,
                                size_t n_K, double dt, double transient_time,
                                double measure_time, uint64_t seed,
                                SyncPhaseTransition *spt)
{
    spt->n_K = n_K;
    spt->K_values = malloc(n_K * sizeof(double));
    spt->r_values = malloc(n_K * sizeof(double));
    if (!spt->K_values || !spt->r_values) { spt->n_K = 0; return; }

    for (size_t ki = 0; ki < n_K; ki++) {
        double K = K_values[ki];
        spt->K_values[ki] = K;

        KuramotoSystem *ks = kuramoto_alloc(N, freq_dist, param, seed + ki * 1000);
        if (!ks) continue;

        kuramoto_set_coupling(ks, K);

        /* Transient: let system settle */
        size_t n_transient = (size_t)(transient_time / dt);
        for (size_t step = 0; step < n_transient; step++) {
            kuramoto_rk4_step(ks, dt);
        }

        /* Measure steady-state r */
        size_t n_measure = (size_t)(measure_time / dt);
        double r_sum = 0.0;
        for (size_t step = 0; step < n_measure; step++) {
            double r, psi;
            kuramoto_order_parameter(ks, &r, &psi);
            r_sum += r;
            kuramoto_rk4_step(ks, dt);
        }

        spt->r_values[ki] = r_sum / (double)n_measure;

        kuramoto_free(ks);
    }
}

void kuramoto_estimate_Kc(const SyncPhaseTransition *spt,
                          double *K_c, double *beta)
{
    /* Estimate K_c from r^2 vs K data.
     *
     * Mean-field prediction: r^2 = 0 for K ≤ K_c
     *                        r^2 ~ (K - K_c) for K > K_c
     *
     * We fit: r^2 = A * (K - K_c) for r > threshold.
     * Linear regression on (K, r^2) for points with r > 0.1.
     */
    size_t n_points = 0;
    double *x = malloc(spt->n_K * sizeof(double));
    double *y = malloc(spt->n_K * sizeof(double));
    if (!x || !y) { free(x); free(y); return; }

    for (size_t i = 0; i < spt->n_K; i++) {
        if (spt->r_values[i] > 0.1) {
            x[n_points] = spt->K_values[i];
            y[n_points] = spt->r_values[i] * spt->r_values[i];
            n_points++;
        }
    }

    if (n_points < 3) {
        /* Not enough points; use heuristic */
        for (size_t i = 0; i < spt->n_K; i++) {
            if (spt->r_values[i] > 0.05) {
                *K_c = spt->K_values[i > 0 ? i-1 : 0];
                *beta = 0.5;
                free(x); free(y);
                return;
            }
        }
        *K_c = 0.0;
        *beta = 0.0;
        free(x); free(y);
        return;
    }

    /* Linear regression: y = beta * (x - K_c) = beta*x - beta*K_c */
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    for (size_t i = 0; i < n_points; i++) {
        sum_x += x[i];
        sum_y += y[i];
        sum_xx += x[i] * x[i];
        sum_xy += x[i] * y[i];
    }

    double denom = (double)n_points * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1e-15) {
        *K_c = 0.0; *beta = 0.5; free(x); free(y); return;
    }

    double slope = ((double)n_points * sum_xy - sum_x * sum_y) / denom;
    double intercept = (sum_y - slope * sum_x) / (double)n_points;
    *K_c = (-intercept / slope > 0.0) ? -intercept / slope : 0.0;
    *beta = 0.5; /* Mean-field β = 1/2 */

    free(x); free(y);
}

/* ================================================================
 * Advanced Synchronization — L7/L8
 * ================================================================ */

void kuramoto_coherence_matrix(const double **theta_trajectories,
                               size_t N, size_t n_t,
                               double **C_out)
{
    /* Coherence matrix: C_{ij} = <cos(θ_i - θ_j)>_t
     *
     * C_{ij} → 1: oscillators i and j are in phase
     * C_{ij} → -1: oscillators i and j are anti-phase
     * C_{ij} → 0: no correlation
     */
    for (size_t i = 0; i < N; i++) {
        for (size_t j = 0; j < N; j++) {
            double sum_cos = 0.0;
            for (size_t t = 0; t < n_t; t++) {
                double diff = theta_trajectories[t][i] -
                              theta_trajectories[t][j];
                sum_cos += cos(diff);
            }
            C_out[i][j] = sum_cos / (double)n_t;
        }
    }
}

size_t kuramoto_detect_clusters(const double *mean_frequencies, size_t N,
                                double tol, size_t *cluster_labels)
{
    /* Cluster oscillators by mean frequency.
     *
     * Two oscillators are in the same entrained cluster if their
     * average frequencies are within tolerance.
     */
    if (N == 0) return 0;

    /* Sort by frequency */
    size_t *order = malloc(N * sizeof(size_t));
    for (size_t i = 0; i < N; i++) order[i] = i;

    /* Insertion sort by mean frequency */
    for (size_t i = 1; i < N; i++) {
        size_t key_idx = order[i];
        double key_val = mean_frequencies[key_idx];
        size_t j = i;
        while (j > 0 && mean_frequencies[order[j-1]] > key_val) {
            order[j] = order[j-1];
            j--;
        }
        order[j] = key_idx;
    }

    /* Assign clusters */
    size_t cluster = 0;
    cluster_labels[order[0]] = 0;

    for (size_t i = 1; i < N; i++) {
        if (fabs(mean_frequencies[order[i]] - mean_frequencies[order[i-1]]) > tol) {
            cluster++;
        }
        cluster_labels[order[i]] = cluster;
    }

    free(order);
    return cluster + 1;
}

void winfree_derivative(const double *theta, const double *omega,
                        size_t N, double K, double *dtheta)
{
    /* Winfree model:
     * dθ_i/dt = ω_i + (K/N) Σ_j P(θ_j) I(θ_i)
     *
     * Standard choices:
     * P(θ) = 1 + cos(θ)  (phase response curve)
     * I(θ) = -sin(θ)     (influence function)
     *
     * This gives: dθ_i/dt = ω_i + (K/N) Σ_j (1+cos(θ_j)) * (-sin(θ_i))
     * = ω_i - K * sin(θ_i) * (1 + (1/N) Σ_j cos(θ_j))
     *
     * Unlike Kuramoto, this is NOT permutation-symmetric in the coupling term.
     * Complexity: O(N^2) per derivative evaluation.
     */
    double sum_cos = 0.0;
    for (size_t j = 0; j < N; j++) {
        sum_cos += cos(theta[j]);
    }
    double mean_cos = sum_cos / (double)N;

    for (size_t i = 0; i < N; i++) {
        dtheta[i] = omega[i] - K * sin(theta[i]) * (1.0 + mean_cos);
    }
}
