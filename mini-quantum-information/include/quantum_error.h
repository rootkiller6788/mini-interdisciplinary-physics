/**
 * @file quantum_error.h
 * @brief Quantum error correction: stabilizer codes, surface code.
 *
 * Covers L2 (Core Concepts): quantum error correction, fault tolerance.
 * Covers L6 (Canonical Systems): 3-qubit bit-flip code, 3-qubit phase-flip
 *   code, Shor 9-qubit code, Steane 7-qubit code.
 * Covers L8 (Advanced Topics): stabilizer formalism, syndrome measurement,
 *   threshold theorem concepts, surface code introduction.
 *
 * Reference: Nielsen & Chuang (2010), Chapter 10.
 *            Gottesman (1997), "Stabilizer Codes and Quantum Error Correction".
 *            Kitaev (2003), "Fault-tolerant quantum computation by anyons".
 *
 * Courses: MIT 8.371, Caltech Ph 219, Oxford QIT.
 */

#ifndef QUANTUM_ERROR_H
#define QUANTUM_ERROR_H

#include <complex.h>
#include "quantum_state.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Pauli error model                                                       */
/* ------------------------------------------------------------------------- */

/** Pauli error channel: with probability p, apply X to the qubit. */
void error_bit_flip(qubit_t *q, double p);

/** Pauli error channel: with probability p, apply Z to the qubit. */
void error_phase_flip(qubit_t *q, double p);

/** Pauli error channel: with probability p/3 each, apply X, Y, or Z.
 *  With probability 1-p, no error (depolarizing channel). */
void error_depolarizing(qubit_t *q, double p);

/** Apply a random Pauli to a state vector qubit. */
void error_pauli_random(double complex *sv, int n_qubits, int target, double p);

/* ------------------------------------------------------------------------- */
/*  3-qubit bit-flip code                                                   */
/* ------------------------------------------------------------------------- */

/** Encode a single logical qubit |ψ⟩_L using 3 physical qubits.
 *  |0⟩_L = |000⟩, |1⟩_L = |111⟩.
 *  @param logical  input logical qubit (alpha, beta)
 *  @param encoded  output: 3-qubit encoded state (length 8) */
void qec_bitflip_encode(const qubit_t *logical, double complex encoded[8]);

/** Syndrome measurement for the 3-qubit bit-flip code.
 *  Measures Z₁Z₂ and Z₂Z₃ to detect which qubit (if any) has flipped.
 *  @param state    3-qubit state (length 8)
 *  @param syndrome  output: 0=no error, 1=bit 1 flipped, 2=bit 2, 3=bit 3 */
void qec_bitflip_syndrome(const double complex state[8], int *syndrome);

/** Correct an error based on the syndrome.
 *  Applies the appropriate X gate to restore the state. */
void qec_bitflip_correct(double complex state[8], int syndrome);

/** Full error correction cycle: encode, introduce error, detect, correct.
 *  @param p_error  probability of a bit flip on each physical qubit
 *  @return fidelity of the corrected state relative to the original */
double qec_bitflip_cycle(const qubit_t *logical, double p_error);

/* ------------------------------------------------------------------------- */
/*  3-qubit phase-flip code                                                 */
/* ------------------------------------------------------------------------- */

/** Encode a logical qubit against phase flips.
 *  |0⟩_L = |+++⟩, |1⟩_L = |---⟩. */
void qec_phaseflip_encode(const qubit_t *logical, double complex encoded[8]);

/** Syndrome measurement (X₁X₂ and X₂X₃ in Hadamard basis). */
void qec_phaseflip_syndrome(const double complex state[8], int *syndrome);

/** Correct phase-flip error from syndrome. */
void qec_phaseflip_correct(double complex state[8], int syndrome);

/** Full phase-flip correction cycle. */
double qec_phaseflip_cycle(const qubit_t *logical, double p_error);

/* ------------------------------------------------------------------------- */
/*  Shor 9-qubit code                                                       */
/* ------------------------------------------------------------------------- */

/** Encode a logical qubit using Shor's 9-qubit code.
 *  Encodes against both bit-flip and phase-flip errors.
 *  Code: |0⟩_L = (|000⟩+|111⟩)(|000⟩+|111⟩)(|000⟩+|111⟩)/√8
 *         |1⟩_L = (|000⟩-|111⟩)(|000⟩-|111⟩)(|000⟩-|111⟩)/√8
 *  @param logical  input logical qubit
 *  @param encoded  output: 9-qubit state vector (length 512) */
void qec_shor9_encode(const qubit_t *logical, double complex *encoded);

/** Measure all 8 stabilizer generators for the Shor 9-qubit code.
 *  Returns the syndrome as an 8-bit integer (bit i = 1 if generator i
 *  anti-commutes with the error). */
int qec_shor9_syndrome(const double complex *state);

/** Correct errors in the Shor 9-qubit code based on syndrome.
 *  Also handles the case where errors occur during syndrome measurement. */
void qec_shor9_correct(double complex *state, int syndrome);

/** Full Shor-9 error correction cycle with depolarizing noise.
 *  @param p_phys  physical error probability per qubit
 *  @return logical error probability after correction */
double qec_shor9_cycle(const qubit_t *logical, double p_phys);

/* ------------------------------------------------------------------------- */
/*  Steane 7-qubit code                                                     */
/* ------------------------------------------------------------------------- */

/** Steane 7-qubit code encoding using classical [7,4,3] Hamming code.
 *  Encodes 1 logical qubit into 7 physical qubits.
 *  Distance 3: corrects any single-qubit error. */
void qec_steane7_encode(const qubit_t *logical, double complex encoded[128]);

/** Steane code syndrome extraction (6 stabilizer generators). */
int qec_steane7_syndrome(const double complex state[128]);

/** Steane code error correction from syndrome. */
void qec_steane7_correct(double complex state[128], int syndrome);

/** Steane code performance under depolarizing noise. */
double qec_steane7_cycle(const qubit_t *logical, double p_phys);

/* ------------------------------------------------------------------------- */
/*  Stabilizer formalism                                                    */
/* ------------------------------------------------------------------------- */

/** Pauli group element on n qubits represented as two n-bit vectors
 *  (X-part and Z-part) plus a phase (±1, ±i). */
typedef struct {
    int n_qubits;
    unsigned long long x_part;   /**< X component bitmask */
    unsigned long long z_part;   /**< Z component bitmask */
    int phase;                   /**< 0→+1, 1→-1, 2→+i, 3→-i */
} pauli_operator_t;

/** Multiply two Pauli operators: P3 = P1 × P2. */
pauli_operator_t pauli_multiply(const pauli_operator_t *p1,
                                 const pauli_operator_t *p2);

/** Check if two Pauli operators commute. */
int pauli_commute(const pauli_operator_t *p1, const pauli_operator_t *p2);

/** Stabilizer group: a set of mutually commuting Pauli operators
 *  that define a quantum error-correcting code. */
typedef struct {
    int n_qubits;
    int n_generators;           /**< number of independent generators */
    pauli_operator_t *generators; /**< stabilizer generators */
} stabilizer_group_t;

/** Initialize a stabilizer group from an array of generator strings
 *  (e.g., "XZI" means X on q1, Z on q2, I on q3). */
stabilizer_group_t *stabilizer_create(int n_qubits,
                                       const char **generator_strings,
                                       int n_generators);

/** Free a stabilizer group. */
void stabilizer_free(stabilizer_group_t *g);

/** Check if stabilizer group is valid (all generators commute). */
int stabilizer_is_valid(const stabilizer_group_t *g);

/** Compute the logical operators X̄, Z̄ for the code.
 *  These commute with all stabilizers but are not themselves stabilizers. */
void stabilizer_logical_operators(const stabilizer_group_t *g,
                                   pauli_operator_t *logical_x,
                                   pauli_operator_t *logical_z);

/** Distance of the stabilizer code: minimum weight of a logical operator. */
int stabilizer_distance(const stabilizer_group_t *g);

/** Number of encoded logical qubits: k = n - rank. */
int stabilizer_num_logical_qubits(const stabilizer_group_t *g);

/* ------------------------------------------------------------------------- */
/*  Surface code (basic)                                                    */
/* ------------------------------------------------------------------------- */

/** Surface code lattice size L×L (distance d = L).
 *  Encodes 1 logical qubit into L² data qubits + (L²-1) measure qubits.
 *  This implements a simplified rotated surface code model. */

/** Create surface code stabilizers for an L×L lattice.
 *  @param L          lattice size (distance d = L)
 *  @param n_gens_out output: number of stabilizer generators
 *  @return array of generator string representations */
char **surface_code_stabilizers(int L, int *n_gens_out);

/** Surface code threshold estimate using minimum-weight perfect matching.
 *  Simplified model: returns logical error rate for physical error rate p.
 *  @param L    code distance
 *  @param p    physical error rate
 *  @return estimated logical error rate */
double surface_code_logical_error_rate(int L, double p);

/** Surface code pseudo-threshold: the physical error rate at which
 *  increasing L reduces the logical error rate. Binary search. */
double surface_code_threshold(void);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_ERROR_H */
