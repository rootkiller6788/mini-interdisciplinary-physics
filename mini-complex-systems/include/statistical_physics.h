/**
 * @file statistical_physics.h
 * @brief Self-organized criticality, percolation, and statistical physics
 *        of complex systems
 *
 * Covers: L1 (Sandpile, PercolationLattice, IsingModel2D),
 *         L2 (self-organized criticality, percolation transition, phase transitions),
 *         L3 (critical exponents, finite-size scaling, universality classes),
 *         L4 (power laws in SOC, scaling relations at criticality),
 *         L5 (Hoshen-Kopelman cluster algorithm, Metropolis Monte Carlo,
 *             avalanche statistics, sandpile simulation),
 *         L6 (BTW sandpile, 2D Ising model, 2D site percolation)
 *
 * Reference: Bak, Tang, Wiesenfeld (1987) PRL 59:381 — SOC sandpile
 *            Stauffer & Aharony "Introduction to Percolation Theory" (1994)
 *            Newman & Barkema "Monte Carlo Methods in Statistical Physics" (1999)
 *            Onsager (1944) Phys. Rev. 65:117 — Ising model exact solution
 */

#ifndef STATISTICAL_PHYSICS_H
#define STATISTICAL_PHYSICS_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Self-Organized Criticality — Sandpile (BTW Model)
 * ================================================================ */

/**
 * @brief Bak-Tang-Wiesenfeld sandpile on 2D lattice
 *
 * Rules:
 *   z(i,j) ≥ 4 → toppling:
 *     z(i,j) → z(i,j) - 4
 *     z(i±1,j) → z(i±1,j) + 1
 *     z(i,j±1) → z(i,j±1) + 1
 *
 * Boundary: open (energy dissipates at edges to z=0)
 *
 * Key observables:
 *   - Avalanche size distribution: P(s) ~ s^{-τ} with τ ≈ 1.1 (2D)
 *   - Avalanche duration distribution: P(t) ~ t^{-α} with α ≈ 0.9 (2D)
 *   - Power spectrum: 1/f noise
 *
 * The system self-organizes to the critical state without parameter tuning.
 */
typedef struct {
    size_t   L;            /**< lattice dimension (L×L) */
    size_t   N;            /**< total sites = L*L */
    int      *z;           /**< z[i] = energy/slope at site i (row-major) */
    int      z_crit;       /**< critical threshold (4 for 2D) */
    uint64_t n_topplings;  /**< total number of toppling events */
    uint64_t n_grains;     /**< total grains added */
    size_t   *avalanche_sizes;    /**< history of avalanche sizes */
    size_t   *avalanche_durations;/**< history of avalanche durations */
    size_t   n_avalanches; /**< number of avalanches recorded */
    size_t   max_avalanches;/**< capacity of history arrays */
} Sandpile2D;

/**
 * @brief Avalanche statistics from sandpile data
 *
 * After running N avalanches, analyze the distribution.
 */
typedef struct {
    double   tau;          /**< fitted power-law exponent for size distribution */
    double   alpha;        /**< fitted power-law exponent for duration distribution */
    double   size_mean;    /**< mean avalanche size */
    double   size_var;     /**< variance of avalanche size */
    size_t   size_max;     /**< maximum avalanche size observed */
    double   *size_pdf;    /**< binned PDF of avalanche sizes */
    double   *size_bins;   /**< bin centers for size PDF */
    size_t   n_bins;       /**< number of bins */
    double   *duration_pdf;/**< binned PDF of avalanche durations */
    double   *duration_bins;/**< bin centers for duration PDF */
} AvalancheStatistics;

/* ================================================================
 * L1: Percolation Theory
 * ================================================================ */

/**
 * @brief 2D percolation lattice
 *
 * Site percolation: each site occupied with probability p.
 * Bond percolation: each bond present with probability p.
 *
 * Key quantities:
 *   p_c ≈ 0.592746... for square lattice site percolation
 *   p_c = 0.5 for square lattice bond percolation (exact)
 *
 * Near p_c: scaling behavior
 *   P(p) ~ (p - p_c)^β         (order parameter, β = 5/36 in 2D)
 *   S(p) ~ |p - p_c|^{-γ}      (mean cluster size, γ = 43/18 in 2D)
 *   ξ(p) ~ |p - p_c|^{-ν}      (correlation length, ν = 4/3 in 2D)
 */
typedef struct {
    size_t   L;            /**< linear dimension */
    size_t   N;            /**< total sites L*L */
    uint8_t  *occupied;    /**< occupied[i] = 1 if site i is occupied */
    size_t   *cluster_id;  /**< cluster_id[i] = cluster label from HK algorithm */
    size_t   n_clusters;   /**< number of clusters */
    size_t   *cluster_sizes;/**< size of each cluster */
    double   p;            /**< occupation probability */
    uint8_t  type;         /**< 0=site, 1=bond */
} Percolation2D;

/**
 * @brief Percolation observables
 *
 * Measured from multiple realizations at a given p.
 */
typedef struct {
    double   p;               /**< occupation probability */
    double   P_inf;           /**< percolation probability (strength of giant component) */
    double   S_mean;          /**< mean cluster size (excluding giant) */
    double   xi;              /**< correlation length estimate */
    size_t   n_samples;       /**< number of lattice realizations */
    double   P_inf_std;       /**< standard deviation of P_inf */
    double   S_mean_std;      /**< standard deviation of S_mean */
} PercolationObservables;

/* ================================================================
 * L1/L6: 2D Ising Model
 * ================================================================ */

/**
 * @brief 2D Ising model with periodic boundary conditions
 *
 * Hamiltonian: H = -J Σ_{<ij>} s_i s_j - h Σ_i s_i
 * where s_i ∈ {+1, -1} and <ij> are nearest neighbors.
 *
 * For h=0:
 *   Critical temperature T_c/J = 2/ln(1+√2) ≈ 2.269185...
 *   (Onsager 1944 exact solution)
 *
 * Order parameter: m = <|Σ_i s_i|> / N
 * Specific heat:   C = (<E^2> - <E>^2) / (k_B T^2)
 * Susceptibility:  χ = (<m^2> - <m>^2) / (k_B T)
 */
typedef struct {
    size_t   L;            /**< linear dimension */
    size_t   N;            /**< total spins L*L */
    int8_t   *spins;       /**< spin configuration [-1, +1] */
    double   J;            /**< coupling constant (J > 0 = ferromagnetic) */
    double   h;            /**< external magnetic field */
    double   T;            /**< temperature (in units of J/k_B) */
    double   E;            /**< current total energy */
    double   M;            /**< current total magnetization Σ s_i */
    uint64_t n_steps;      /**< Monte Carlo steps performed */
    uint64_t n_accepted;   /**< accepted spin flips */
} IsingModel2D;

/**
 * @brief Thermodynamic observables from Ising simulation
 */
typedef struct {
    double   T;               /**< temperature */
    double   E_mean;          /**< mean energy per spin */
    double   E2_mean;         /**< mean squared energy per spin */
    double   M_abs_mean;      /**< mean absolute magnetization per spin */
    double   M2_mean;         /**< mean squared magnetization per spin */
    double   C_v;             /**< specific heat per spin */
    double   chi;             /**< magnetic susceptibility per spin */
    double   binder_cumulant; /**< Binder cumulant U4 = 1 - <m^4>/(3<m^2>^2) */
} IsingObservables;

/**
 * @brief Finite-size scaling analysis
 *
 * At criticality: m(T_c, L) ~ L^{-β/ν}
 *                  χ(T_c, L) ~ L^{γ/ν}
 *                  C_v(T_c, L) ~ L^{α/ν} (or const + c ln L for α=0)
 */
typedef struct {
    double   *L_values;       /**< system sizes */
    double   *T_c_estimates;  /**< estimated T_c for each L */
    double   beta;            /**< fitted order parameter exponent */
    double   gamma;           /**< fitted susceptibility exponent */
    double   nu;              /**< fitted correlation length exponent */
    size_t   n_sizes;         /**< number of system sizes analyzed */
} FiniteSizeScaling;

/* ================================================================
 * L5: Sandpile Simulation and Analysis
 * ================================================================ */

/**
 * @brief Allocate and initialize a sandpile
 *
 * All z_i initially 0.
 *
 * Complexity: O(L^2)
 */
Sandpile2D *sandpile_alloc(size_t L);

void sandpile_free(Sandpile2D *sp);

/**
 * @brief Add a grain at random site or specified site
 *
 * Drives the system. After grain addition, toppling cascade occurs.
 * Energy injected at boundaries dissipates.
 *
 * Complexity: O(avalanche_size) average; O(L^2) worst case
 *
 * @param sp  Sandpile (updated in place)
 * @param i   Site index (row-major); if SIZE_MAX, random site
 * @return    Avalanche size (number of topplings)
 */
size_t sandpile_add_grain(Sandpile2D *sp, size_t i);

/**
 * @brief Run N grain additions and record avalanche statistics
 *
 * Complexity: O(N * <avalanche_size>)
 */
void sandpile_run(Sandpile2D *sp, size_t N_grains);

/**
 * @brief Compute avalanche statistics (power-law fit, moments)
 *
 * Complexity: O(n_avalanches * n_bins)
 */
void sandpile_statistics(Sandpile2D *sp, AvalancheStatistics *stats,
                         size_t n_bins);

/**
 * @brief Estimate power-law exponent via MLE
 *
 * For continuous distribution: τ = 1 + N / Σ ln(x_i / x_min)
 * For discrete distribution (avalanche sizes): approximated by above.
 *
 * Complexity: O(N)
 *
 * @return Estimated exponent
 */
double powerlaw_exponent_mle(const size_t *data, size_t n, size_t x_min);

/* ================================================================
 * L5: Percolation Simulation and Analysis
 * ================================================================ */

/**
 * @brief Allocate percolation lattice
 */
Percolation2D *percolation_alloc(size_t L, uint8_t type);

void percolation_free(Percolation2D *pc);

/**
 * @brief Generate random occupation with probability p
 *
 * Complexity: O(L^2)
 */
void percolation_generate(Percolation2D *pc, double p, uint64_t seed);

/**
 * @brief Hoshen-Kopelman cluster labeling algorithm
 *
 * Efficient union-find algorithm for cluster identification.
 * Labels clusters and returns the number of clusters.
 *
 * Algorithm:
 *   1. Scan lattice left-to-right, top-to-bottom
 *   2. For each occupied site, look at left and top neighbors
 *   3. If no occupied neighbors: new cluster label
 *   4. If one occupied neighbor: same label
 *   5. If both occupied: union the two cluster labels
 *   6. Second pass: relabel using canonical labels
 *
 * Complexity: O(N α(N)) where α is inverse Ackermann (nearly O(N))
 *
 * Reference: Hoshen & Kopelman (1976) Phys. Rev. B 14:3438
 */
size_t percolation_hoshen_kopelman(Percolation2D *pc);

/**
 * @brief Check if system percolates (spanning cluster exists)
 *
 * A cluster spans if it contains sites on both opposite boundaries.
 *
 * Complexity: O(L^2)
 *
 * @return 1 if percolating, 0 otherwise
 */
int percolation_spans(const Percolation2D *pc);

/**
 * @brief Run N realizations of percolation at probability p
 *
 * Measures P_inf (percolation probability) and S (mean cluster size).
 *
 * Complexity: O(N * L^2) using Hoshen-Kopelman each time
 */
void percolation_measure(const Percolation2D *template_pc, double p,
                         size_t N_samples, uint64_t seed,
                         PercolationObservables *obs);

/**
 * @brief Estimate percolation threshold via bisection
 *
 * For each p, run multiple samples to estimate P_inf.
 * Bisect until |P_inf - 0.5| < tol.
 *
 * Complexity: O(-log(tol) * N_samples * L^2)
 */
double percolation_threshold_estimate(size_t L, size_t N_samples,
                                      double tol, uint64_t seed);

/* ================================================================
 * L5: Ising Model Monte Carlo
 * ================================================================ */

/**
 * @brief Allocate Ising model with random or aligned initial spins
 */
IsingModel2D *ising_alloc(size_t L, double J, double T, double h,
                          uint8_t random_init, uint64_t seed);

void ising_free(IsingModel2D *im);

/**
 * @brief Single Metropolis Monte Carlo step (one spin flip attempt)
 *
 * Algorithm:
 *   1. Choose random spin i
 *   2. Compute energy change ΔE if flipped
 *   3. If ΔE ≤ 0: accept flip
 *   4. If ΔE > 0: accept with probability exp(-ΔE / k_B T)
 *
 * Ensures detailed balance → Boltzmann distribution at equilibrium.
 *
 * Complexity: O(1)
 */
int ising_metropolis_step(IsingModel2D *im, uint64_t seed);

/**
 * @brief Run N Metropolis steps (= N spin flip attempts)
 *
 * Complexity: O(N)
 */
void ising_run_steps(IsingModel2D *im, size_t N_steps, uint64_t seed);

/**
 * @brief Run one Monte Carlo sweep (L×L flip attempts)
 *
 * Complexity: O(L^2)
 */
void ising_mc_sweep(IsingModel2D *im, uint64_t seed);

/**
 * @brief Compute thermodynamic observables from measurement data
 *
 * Uses stored energy/magnetization time series.
 *
 * Complexity: O(n_measurements)
 */
void ising_compute_observables(const double *E_timeseries,
                               const double *M_timeseries,
                               size_t n_measurements,
                               double T, size_t N,
                               IsingObservables *obs);

/**
 * @brief Compute finite-size scaling analysis
 *
 * Estimates critical exponents β, γ, ν from multiple system sizes.
 *
 * Complexity: O(n_sizes * n_T * n_samples)
 */
void ising_finite_size_scaling(const size_t *L_values, size_t n_sizes,
                               const double *T_values, size_t n_T,
                               size_t n_samples, uint64_t seed,
                               FiniteSizeScaling *fss);

/**
 * @brief Binder cumulant crossing method for T_c estimation
 *
 * Binder cumulant U4(T, L) has a fixed point at T_c independent of L.
 * Plot U4 vs T for different L; crossing point → T_c.
 *
 * Complexity: O(n_L * n_T * n_samples)
 */
double ising_binder_tc_estimate(size_t L_min, size_t L_max,
                                size_t n_sizes, size_t n_T,
                                size_t n_samples, uint64_t seed);

/* ================================================================
 * L5: General Power-Law and Heavy-Tail Statistics
 * ================================================================ */

/**
 * @brief Log-binning for heavy-tailed distributions
 *
 * Creates bins with exponentially increasing width, reducing noise
 * in the tail of power-law distributions.
 *
 * Complexity: O(N)
 */
void log_binning(const double *data, size_t n,
                 double c, size_t n_bins,
                 double *bin_centers, double *bin_counts);

/**
 * @brief Kolmogorov-Smirnov test for power-law goodness-of-fit
 *
 * Complexity: O(N log N) due to sorting
 *
 * @return KS statistic D = max |F_emp(x) - F_pl(x)|
 */
double ks_test_powerlaw(const double *data, size_t n,
                        double x_min, double alpha);

/**
 * @brief Generate power-law distributed random numbers
 *
 * Using inverse transform sampling:
 *   x = x_min * (1 - u)^{-1/(α-1)} where u ~ U(0,1)
 *
 * Complexity: O(1) per sample
 */
double powerlaw_random_sample(double x_min, double alpha, uint64_t *seed);

/**
 * @brief Compute Zipf's law rank-frequency distribution
 *
 * For data ranked by frequency: f(r) ~ r^{-1}
 *
 * Complexity: O(N log N)
 */
void zipf_rank_frequency(const double *data, size_t n,
                         double *ranks, double *frequencies);

#endif /* STATISTICAL_PHYSICS_H */
