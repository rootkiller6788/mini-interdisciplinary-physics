/**
 * @file quantum_measurement.h
 * @brief Quantum measurement theory: Born rule, POVM, tomography, Bell tests.
 *
 * Covers L1 (Definitions): projective measurement, POVM, Born rule.
 * Covers L2 (Core Concepts): measurement postulate, wavefunction collapse,
 *   quantum non-demolition, unambiguous state discrimination.
 * Covers L4 (Fundamental Laws): Born rule, no-cloning theorem,
 *   Holevo bound, quantum data processing inequality.
 * Covers L6 (Canonical Systems): CHSH Bell inequality, quantum key
 *   distribution (BB84), quantum teleportation.
 *
 * Reference: Nielsen & Chuang (2010), Chapters 2, 8, 12.
 *            Preskill's notes, Chapter 3.
 *
 * Courses: MIT 8.371, Caltech Ph 219, Oxford QIT, ETH 402-0891.
 */

#ifndef QUANTUM_MEASUREMENT_H
#define QUANTUM_MEASUREMENT_H

#include "quantum_state.h"
#include "quantum_gate.h"
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Projective measurement in computational basis                           */
/* ------------------------------------------------------------------------- */

/** Measure a single qubit in computational basis {|0⟩, |1⟩}.
 *  Returns 0 or 1, and collapses the state accordingly.
 *  Uses pseudo-random number from rand() — call srand() first. */
int qubit_measure(qubit_t *q);

/** Measure a single qubit in the X basis {|+⟩, |-⟩}.
 *  Returns 0 for |+⟩, 1 for |-⟩. */
int qubit_measure_x(qubit_t *q);

/** Measure a single qubit in the Y basis {(|0⟩+i|1⟩)/√2, (|0⟩-i|1⟩)/√2}. */
int qubit_measure_y(qubit_t *q);

/** Measure in an arbitrary basis {|ψ₀⟩, |ψ₁⟩}.
 *  Returns 0 for |ψ₀⟩, 1 for |ψ₁⟩. */
int qubit_measure_general(qubit_t *q,
                           double complex basis0_alpha, double complex basis0_beta,
                           double complex basis1_alpha, double complex basis1_beta);

/* ------------------------------------------------------------------------- */
/*  POVM (Positive Operator-Valued Measure)                                 */
/* ------------------------------------------------------------------------- */

/** Maximum number of POVM elements. */
#define POVM_MAX_ELEMENTS 4

typedef struct {
    int n_elements;
    double complex elements[POVM_MAX_ELEMENTS][2][2]; /**< 2×2 POVM elements */
} povm_1q_t;

/** Check if POVM is valid: each element is positive semidef and ΣE_i = I. */
int povm_is_valid(const povm_1q_t *povm, double eps);

/** Probability of outcome i given state dm: p_i = Tr(E_i ρ). */
double povm_probability(const povm_1q_t *povm, int i,
                         const density_matrix_1q_t *dm);

/** Minimal-error state discrimination between two states |ψ₀⟩ and |ψ₁⟩.
 *  Uses the Helstrom measurement (optimal POVM).
 *  @param prior0  prior probability of state 0
 *  @return minimum error probability */
double helstrom_bound(double prior0,
                       const qubit_t *psi0, const qubit_t *psi1);

/** Unambiguous state discrimination: IDP (Intercept-Resend) bound.
 *  Returns maximum probability of unambiguous discrimination. */
double unambiguous_discrimination_prob(const qubit_t *psi0,
                                        const qubit_t *psi1);

/* ------------------------------------------------------------------------- */
/*  Bell inequality — CHSH test                                             */
/* ------------------------------------------------------------------------- */

/** CHSH correlation for measurement angles a, b on a two-qubit state.
 *  Returns E(a,b) = probability of agreement minus disagreement. */
double chsh_correlation(const state_vector_t *state,
                         double angle_a, double angle_b);

/** Full CHSH value: S = |E(a,b) - E(a,b')| + |E(a',b) + E(a',b')|.
 *  Classical bound: S ≤ 2.  Quantum maximum: 2√2 ≈ 2.828.
 *  Default angles: a=0, a'=π/2, b=π/4, b'=3π/4 (optimal for Bell states). */
double chsh_s_value(const state_vector_t *state,
                     double a, double ap, double b, double bp);

/** Return the maximal quantum violation (2√2). */
double chsh_tsirelson_bound(void);

/* ------------------------------------------------------------------------- */
/*  No-cloning theorem                                                      */
/* ------------------------------------------------------------------------- */

/** Verify the no-cloning theorem: attempt to clone an unknown state.
 *  The function constructs a cloning circuit and returns the fidelity
 *  between the purported clone and the original.
 *  The no-cloning theorem guarantees fidelity < 1 for unknown states.
 *  (For known orthogonal states, cloning is possible — this function
 *   demonstrates the bound for a superposition.)
 *  @return fidelity of the "clone" */
double no_cloning_bound(const qubit_t *original);

/** Optimal universal cloning fidelity (1→2 cloning): F = 5/6 ≈ 0.833. */
double optimal_cloning_fidelity_1to2(void);

/* ------------------------------------------------------------------------- */
/*  Quantum teleportation                                                   */
/* ------------------------------------------------------------------------- */

/** Simulate quantum teleportation of a single qubit.
 *  Alice has |ψ⟩, Alice and Bob share a Bell pair |Φ⁺⟩.
 *  Returns the teleported state (Bob's qubit). */
qubit_t quantum_teleportation(const qubit_t *psi);

/** Superdense coding: transmit 2 classical bits using 1 qubit.
 *  Given 2-bit message b (0..3), returns the qubit Alice sends. */
qubit_t superdense_coding_encode(int message, qubit_t *bobs_half);

/** Superdense coding decode: Bob measures his pair to recover message. */
int superdense_coding_decode(const qubit_t *received, qubit_t *bobs_half);

/* ------------------------------------------------------------------------- */
/*  Quantum Key Distribution — BB84                                         */
/* ------------------------------------------------------------------------- */

typedef struct {
    int *alice_bits;       /**< Alice's raw bits */
    int *alice_bases;      /**< Alice's basis choices: 0=Z, 1=X */
    int *bob_bases;        /**< Bob's basis choices */
    int *bob_results;      /**< Bob's measurement results */
    int *sifted_key;       /**< Sifted key (matching bases) */
    int n_raw;             /**< Number of raw qubits sent */
    int n_sifted;          /**< Length of sifted key */
} bb84_session_t;

/** Initialize a BB84 session for n qubits. Allocates internal arrays. */
bb84_session_t *bb84_create(int n_qubits);

/** Free a BB84 session. */
void bb84_free(bb84_session_t *s);

/** Run BB84 protocol: Alice generates random bits/bases, Bob measures,
 *  then sift. Returns 0 on success. */
int bb84_run(bb84_session_t *s);

/** Compute the Quantum Bit Error Rate (QBER) for the session.
 *  In the absence of eavesdropping, QBER ≈ 0. With Eve, QBER > 0. */
double bb84_qber(const bb84_session_t *s);

/** Apply an intercept-resend eavesdropping attack. Eve intercepts with
 *  probability p_eve and measures in a random basis, then resends.
 *  Returns the induced QBER. */
double bb84_eavesdrop(bb84_session_t *s, double p_eve);

/** Privacy amplification: compute the final secure key length.
 *  Uses the Shor-Preskill security proof formula.
 *  @param qber  quantum bit error rate
 *  @return fraction of sifted bits that can be used as secure key */
double bb84_key_rate(double qber);

/* ------------------------------------------------------------------------- */
/*  Quantum state tomography (basic)                                        */
/* ------------------------------------------------------------------------- */

/** Single-qubit state tomography from measurement data.
 *  Requires measurement statistics in X, Y, Z bases.
 *  @param pz_plus   fraction of +1 outcomes in Z basis
 *  @param px_plus   fraction of +1 outcomes in X basis
 *  @param py_plus   fraction of +1 outcomes in Y basis
 *  @param dm_out    reconstructed density matrix */
void quantum_tomography_1q(double pz_plus, double px_plus, double py_plus,
                            density_matrix_1q_t *dm_out);

/** Maximum likelihood estimate for single-qubit tomography.
 *  Refines the linear inversion estimate to ensure physicality. */
void quantum_tomography_mle_1q(const double *counts_zp, const double *counts_zc,
                                const double *counts_xp, const double *counts_xc,
                                const double *counts_yp, const double *counts_yc,
                                density_matrix_1q_t *dm_out);

/** Quantum random number generator: measure |+⟩ in Z basis.
 *  Each call returns 0 or 1 with equal probability.
 *  This is a true (simulated) QRNG based on quantum superposition. */
int quantum_random_bit(void);

/** Generate n quantum random bytes. */
void quantum_random_bytes(unsigned char *buf, int n);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_MEASUREMENT_H */
