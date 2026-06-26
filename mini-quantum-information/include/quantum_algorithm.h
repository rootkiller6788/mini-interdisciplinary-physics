/**
 * @file quantum_algorithm.h
 * @brief Quantum algorithms: Deutsch-Jozsa, Grover, Shor, QFT, phase estimation.
 *
 * Covers L5 (Computational Methods): QFT, Grover iteration, period finding,
 *   quantum phase estimation, VQE primitive.
 * Covers L6 (Canonical Systems): Deutsch-Jozsa oracle problem,
 *   Simon's algorithm structure, Shor's factoring primitive.
 * Covers L2: quantum parallelism, amplitude amplification.
 *
 * Reference: Nielsen & Chuang (2010), Chapters 5-6.
 *            Shor (1994, 1997), Grover (1996).
 *
 * Courses: MIT 8.371/8.372, Caltech Ph 219/CS 219, Berkeley CS 294.
 */

#ifndef QUANTUM_ALGORITHM_H
#define QUANTUM_ALGORITHM_H

#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Quantum Fourier Transform (QFT)                                         */
/* ------------------------------------------------------------------------- */

/** Apply QFT to n qubits in-place: |j⟩ → (1/√N) Σ_k exp(2πi jk/N) |k⟩.
 *  State vector length = 2^n_qubits.
 *  Complexity: O(n 2^n) using the direct matrix.
 *  For the efficient O(n²) gate-based version, use qft_circuit. */
void qft_direct(double complex *sv, int n_qubits);

/** Inverse QFT. */
void qft_inverse_direct(double complex *sv, int n_qubits);

/** Build the QFT circuit for n qubits. Returns number of gates.
 *  Circuit depth is O(n). */
int qft_build_circuit(int n_qubits, void *circuit);

/* ------------------------------------------------------------------------- */
/*  Quantum Phase Estimation (QPE)                                          */
/* ------------------------------------------------------------------------- */

/** Phase estimation: given a unitary U (as a function pointer) and
 *  an eigenstate |ψ⟩ with U|ψ⟩ = exp(2πi φ) |ψ⟩, estimate φ to
 *  m bits of precision.
 *
 *  @param n_precision  number of ancillary qubits (= m)
 *  @param eigenstate   initial eigenstate (size = 2^{total_qubits - n_precision})
 *  @param apply_U      function applying controlled-U^{2^k}
 *  @param phase_out    estimated phase φ ∈ [0, 1)
 *  @param ctx          user context pointer for apply_U
 *  @return 0 on success */
int quantum_phase_estimation(
    int n_precision,
    const double complex *eigenstate,
    void (*apply_U)(double complex *sv, int power, void *ctx),
    double *phase_out,
    void *ctx);

/* ------------------------------------------------------------------------- */
/*  Deutsch-Jozsa algorithm                                                 */
/* ------------------------------------------------------------------------- */

/** Oracle type for DJ: f: {0,1}^n → {0,1}, must be constant or balanced. */
typedef int (*dj_oracle_t)(int x, void *ctx);

/** Run Deutsch-Jozsa algorithm for n-bit input.
 *  Returns 0 if f is constant, 1 if f is balanced.
 *  Uses exactly 1 oracle call (quantum). */
int deutsch_jozsa(int n_bits, dj_oracle_t oracle, void *ctx);

/** Build and apply the DJ quantum circuit for a given oracle type.
 *  This simulates the full quantum circuit deterministically when
 *  oracle_type is 0 (constant-0), 1 (constant-1), or 2 (balanced).
 *  @param n_bits      number of input bits (1..8)
 *  @param oracle_type 0=constant-0, 1=constant-1, 2=balanced (first bit)
 *  @return 0 if constant, 1 if balanced */
int deutsch_jozsa_simulate(int n_bits, int oracle_type);

/* ------------------------------------------------------------------------- */
/*  Grover's search algorithm                                               */
/* ------------------------------------------------------------------------- */

/** Grover iteration count for searching N items with M solutions.
 *  Returns the optimal number of iterations: ⌊π/4 √(N/M)⌋. */
int grover_optimal_iterations(int N, int M);

/** Run Grover's search for an n-qubit database.
 *  @param n_qubits     number of qubits (database size N = 2^n_qubits)
 *  @param oracle       returns 1 if x is a solution
 *  @param ctx          context for oracle
 *  @param result       output: the solution found
 *  @param n_iterations number of Grover iterations to perform
 *  @return 0 on success, -1 on error */
int grover_search(int n_qubits,
                  int (*oracle)(int x, void *ctx),
                  void *ctx,
                  int *result,
                  int n_iterations);

/** Simulate Grover's search with a built-in oracle.
 *  @param n_qubits     qubit count (≤10)
 *  @param solution     the hidden solution index
 *  @param result       output: measured result
 *  @return 0 on success */
int grover_simulate(int n_qubits, int solution, int *result);

/** Grover diffusion operator (inversion about mean).
 *  Applies 2|s⟩⟨s| - I on n qubits. */
void grover_diffusion(double complex *sv, int n_qubits);

/* ------------------------------------------------------------------------- */
/*  Shor's algorithm — period finding                                       */
/* ------------------------------------------------------------------------- */

/** Classical continued fraction expansion of r/s.
 *  Fills convergents array with [a0, a1, ...]. Returns count. */
int continued_fraction(double r, double s, int *convergents, int max_terms);

/** Reconstruct denominator from convergent list (finds the period). */
int reconstruct_period(const int *convergents, int n_terms,
                        int N, double q);

/** Shor's period-finding quantum subroutine (simulated classically).
 *  Finds the period r of f(x) = a^x mod N.
 *  @param N  modulus to factor
 *  @param a  co-prime to N (gcd(a,N) = 1)
 *  @param period  output: found period
 *  @return 0 on success, -1 on failure */
int shor_period_finding(int N, int a, int *period);

/** Full Shor's factoring algorithm. Factors N using quantum period finding.
 *  Returns a non-trivial factor, or 0 on failure. */
int shor_factor(int N);

/* ------------------------------------------------------------------------- */
/*  Variational Quantum Eigensolver (VQE) primitive                         */
/* ------------------------------------------------------------------------- */

/** A parameterized quantum circuit ansatz. Returns energy expectation.
 *  Parameters: θ[0..n_params-1].
 *  The ansatz is a hardware-efficient RY-RZ entangling circuit. */
double vqe_expectation(const double *theta, int n_params,
                        int n_qubits, int n_layers,
                        const double complex *hamiltonian,
                        int hamiltonian_terms);

/** Compute gradient of VQE expectation via parameter-shift rule.
 *  Fills grad[0..n_params-1]. */
void vqe_gradient(const double *theta, int n_params,
                   int n_qubits, int n_layers,
                   const double complex *hamiltonian,
                   int hamiltonian_terms,
                   double *grad);

/** Simple gradient descent for VQE.
 *  @return final energy */
double vqe_optimize(double *theta, int n_params,
                     int n_qubits, int n_layers,
                     const double complex *hamiltonian,
                     int hamiltonian_terms,
                     int max_iter, double lr);

/* ------------------------------------------------------------------------- */
/*  Quantum counting / amplitude estimation                                 */
/* ------------------------------------------------------------------------- */

/** Estimate the number of solutions M in a database of size N = 2^n.
 *  Uses quantum phase estimation on the Grover operator.
 *  @return estimated M */
int quantum_counting(int n_qubits,
                      int (*oracle)(int x, void *ctx),
                      void *ctx,
                      int precision_bits);

/* ------------------------------------------------------------------------- */
/*  Simon's algorithm (period finding over GF(2))                           */
/* ------------------------------------------------------------------------- */

/** Run Simon's algorithm to find the hidden period s (as bitmask).
 *  f(x) = f(x ⊕ s) for all x.
 *  @param n_bits      number of input bits (≤8)
 *  @param oracle_f    function implementing f: {0,1}^n → {0,1}^m
 *  @param ctx         context for oracle
 *  @param period_out  output: hidden bitmask period s
 *  @return 0 on success */
int simons_algorithm(int n_bits,
                      int (*oracle_f)(int x, void *ctx),
                      void *ctx,
                      int *period_out);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_ALGORITHM_H */
