/**
 * @file quantum_state.h
 * @brief Quantum state representations: qubits, density matrices, composite systems.
 *
 * Covers L1 (Definitions): qubit, density matrix, pure/mixed states,
 *   Bloch sphere, Bell states, GHZ states.
 * Covers L2 (Core Concepts): superposition, entanglement measures,
 *   state fidelity, von Neumann entropy.
 * Covers L3 (Mathematical Structures): Hilbert space vectors (C^2^n),
 *   tensor product structure, Hermitian density operators.
 *
 * Reference: Nielsen & Chuang (2010), Chapters 1-2, 8-9.
 *            Preskill's Quantum Computation notes, Chapters 1-2.
 *
 * Courses: MIT 8.371/8.372, Caltech Ph 219, Stanford PHYSICS 470.
 */

#ifndef QUANTUM_STATE_H
#define QUANTUM_STATE_H

#include <stddef.h>
#include <complex.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Complex numbers (C99 native complex double)                              */
/* ------------------------------------------------------------------------- */

/** Create a complex number from real and imaginary parts. */
static inline double complex cpx(double re, double im) {
    return re + im * I;
}

/** Squared modulus |z|^2 = z·z* */
static inline double cmod2(double complex z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

/** Modulus */
static inline double cmod(double complex z) {
    return sqrt(cmod2(z));
}

/** Complex conjugate */
static inline double complex ccj(double complex z) {
    return conj(z);
}

/* ------------------------------------------------------------------------- */
/*  Qubit state: |ψ⟩ = α|0⟩ + β|1⟩,  |α|² + |β|² = 1                     */
/* ------------------------------------------------------------------------- */

typedef struct {
    double complex alpha;   /**< amplitude for computational basis |0⟩ */
    double complex beta;    /**< amplitude for computational basis |1⟩ */
} qubit_t;

/** Initialize a pure qubit state. Auto-normalizes if normalize=1. */
qubit_t qubit_create(double complex alpha, double complex beta);

/** Create computational basis state |0⟩. */
qubit_t qubit_zero(void);

/** Create computational basis state |1⟩. */
qubit_t qubit_one(void);

/** Create superposition |+⟩ = (|0⟩ + |1⟩)/√2. */
qubit_t qubit_plus(void);

/** Create superposition |-⟩ = (|0⟩ - |1⟩)/√2. */
qubit_t qubit_minus(void);

/** Check normalization: returns |α|² + |β|². */
double qubit_norm2(const qubit_t *q);

/** Normalize the qubit in-place. Returns 0 on success, -1 if norm is 0. */
int qubit_normalize(qubit_t *q);

/** Probability of measuring |0⟩: P(0) = |α|². */
double qubit_prob0(const qubit_t *q);

/** Probability of measuring |1⟩: P(1) = |β|². */
double qubit_prob1(const qubit_t *q);

/** Bloch sphere coordinates (x, y, z) for a pure state.
 *  x = 2 Re(α*β), y = 2 Im(α*β), z = |α|² - |β|². */
void qubit_bloch(const qubit_t *q, double *x, double *y, double *z);

/** Apply a 2×2 unitary matrix U to qubit q: q' = U q. */
void qubit_apply_1q(const double complex U[2][2], qubit_t *q);

/* ------------------------------------------------------------------------- */
/*  Single-qubit density matrix ρ (2×2 complex Hermitian, Tr(ρ)=1)          */
/* ------------------------------------------------------------------------- */

typedef struct {
    double complex rho[2][2];   /**< density matrix elements ρ_{ij} */
} density_matrix_1q_t;

/** Create density matrix from a pure state: ρ = |ψ⟩⟨ψ|. */
density_matrix_1q_t dm_from_qubit(const qubit_t *q);

/** Maximally mixed state ρ = I/2. */
density_matrix_1q_t dm_maximally_mixed(void);

/** Trace of density matrix (should be 1). */
double dm_trace(const density_matrix_1q_t *dm);

/** Purity: γ = Tr(ρ²).  γ=1 for pure, γ<1 for mixed. */
double dm_purity(const density_matrix_1q_t *dm);

/** Fidelity between two density matrices: F = Tr(√(√ρ σ √ρ)).
 *  For single-qubit, uses the closed-form expression via eigenvalues. */
double dm_fidelity(const density_matrix_1q_t *rho,
                   const density_matrix_1q_t *sigma);

/** Trace distance: D = (1/2) Tr|ρ - σ| = (1/2) Σ |λ_i| where λ_i are
 *  eigenvalues of ρ-σ. For single qubit, closed form. */
double dm_trace_distance(const density_matrix_1q_t *rho,
                         const density_matrix_1q_t *sigma);

/** Von Neumann entropy: S(ρ) = -Tr(ρ log₂ ρ).  Returns bits. */
double dm_von_neumann_entropy(const density_matrix_1q_t *dm);

/** Concurrence for two-qubit mixed states. Computed for single-qubit
 *  reduced density matrix via Wootters formula using eigenvalues. */
double dm_concurrence(const density_matrix_1q_t *dm);

/** Bloch vector of density matrix: r = (2Re(ρ01), 2Im(ρ01), ρ00-ρ11).
 *  For a valid density matrix, |r| ≤ 1.  |r|=1 iff pure. */
void dm_bloch_vector(const density_matrix_1q_t *dm,
                     double *rx, double *ry, double *rz);

/** Expectation value of Pauli operator: ⟨P⟩ = Tr(P ρ). */
double dm_expectation_pauli(const density_matrix_1q_t *dm,
                            int pauli_index); /* 0=I,1=X,2=Y,3=Z */

/* ------------------------------------------------------------------------- */
/*  Multi-qubit state vector (N qubits, dimension 2^N)                      */
/* ------------------------------------------------------------------------- */

typedef struct {
    int n_qubits;              /**< number of qubits */
    double complex *amplitudes; /**< state vector, size 2^n */
} state_vector_t;

/** Allocate a state vector for n qubits, initialized to |0...0⟩. */
state_vector_t *sv_create(int n_qubits);

/** Free a state vector. */
void sv_free(state_vector_t *sv);

/** Set the state to a computational basis state |k⟩ (0 ≤ k < 2^n). */
void sv_set_basis(state_vector_t *sv, int k);

/** Normalize the state vector. Returns 0 on success. */
int sv_normalize(state_vector_t *sv);

/** Probability of measuring basis state |k⟩: |⟨k|ψ⟩|². */
double sv_probability(const state_vector_t *sv, int k);

/** Tensor product: |ψ⟩_{AB} = |ψ⟩_A ⊗ |ψ⟩_B.
 *  Result has nA + nB qubits. */
state_vector_t *sv_tensor_product(const state_vector_t *a,
                                   const state_vector_t *b);

/** Inner product ⟨φ|ψ⟩. */
double complex sv_inner_product(const state_vector_t *sv1,
                                 const state_vector_t *sv2);

/** Apply single-qubit gate U (2×2) to qubit index target.
 *  Other qubits are unchanged. */
void sv_apply_1q_gate(state_vector_t *sv, int target,
                       const double complex U[2][2]);

/** Apply two-qubit controlled gate: if control = |1⟩, apply U to target.
 *  U is a 2×2 matrix. */
void sv_apply_controlled_gate(state_vector_t *sv,
                               int control, int target,
                               const double complex U[2][2]);

/** Partial trace: trace out the qubit at `target` to get an (n-1)-qubit
 *  density matrix. Returns reduced density matrix as a state vector for
 *  simplicity (the vector of diagonal in some basis? No — we return a
 *  new representation). Actually returns the reduced state vector when
 *  possible. For mixed reduced states, use state_to_dm below. */
double complex sv_partial_trace_element(const state_vector_t *sv,
                                         int target, int i, int j);

/** Compute entanglement entropy for a bipartition (first k qubits vs rest).
 *  S = -Tr(ρ_A log₂ ρ_A) where ρ_A is the reduced density matrix of
 *  the first k qubits.  Returns bits.
 *  Complexity: O(2^{2k}).  Keep k ≤ 6 for practical use. */
double sv_entanglement_entropy(const state_vector_t *sv, int k);

/** Convert state vector to a set of binary probabilities. */
void sv_to_probabilities(const state_vector_t *sv, double *probs);

/** Measure all qubits, collapsing to a computational basis state. */
int sv_measure_all(state_vector_t *sv);

/* ------------------------------------------------------------------------- */
/*  Bell states (maximally entangled two-qubit states)                      */
/* ------------------------------------------------------------------------- */

/** |Φ⁺⟩ = (|00⟩ + |11⟩)/√2 */
state_vector_t *sv_bell_phi_plus(void);

/** |Φ⁻⟩ = (|00⟩ - |11⟩)/√2 */
state_vector_t *sv_bell_phi_minus(void);

/** |Ψ⁺⟩ = (|01⟩ + |10⟩)/√2 */
state_vector_t *sv_bell_psi_plus(void);

/** |Ψ⁻⟩ = (|01⟩ - |10⟩)/√2 */
state_vector_t *sv_bell_psi_minus(void);

/** GHZ state for n qubits: (|0...0⟩ + |1...1⟩)/√2 */
state_vector_t *sv_ghz(int n_qubits);

/** W state for n qubits: (|10...0⟩ + |01...0⟩ + ... + |0...01⟩)/√n */
state_vector_t *sv_w_state(int n_qubits);

/* ------------------------------------------------------------------------- */
/*  Two-qubit density matrix (4×4)                                          */
/* ------------------------------------------------------------------------- */

typedef struct {
    double complex rho[4][4];
} density_matrix_2q_t;

/** Create 2-qubit dm from state vector. */
density_matrix_2q_t dm2_from_sv(const state_vector_t *sv);

/** Partial trace over second qubit → single-qubit dm. */
density_matrix_1q_t dm2_trace_out_b(const density_matrix_2q_t *dm);

/** Partial trace over first qubit → single-qubit dm. */
density_matrix_1q_t dm2_trace_out_a(const density_matrix_2q_t *dm);

/** Concurrence of a two-qubit state (Wootters 1998). */
double dm2_concurrence(const density_matrix_2q_t *dm);

/** Negativity entanglement measure: N = (||ρ^{T_A}||_1 - 1)/2. */
double dm2_negativity(const density_matrix_2q_t *dm);

/** Check if state is entangled (via PPT criterion). */
int dm2_is_entangled_ppt(const density_matrix_2q_t *dm);

/** Bell-CHSH expectation value for settings a, b on qubits 1, 2. */
double dm2_chsh_value(const density_matrix_2q_t *dm,
                       double angle_a, double angle_b,
                       double angle_ap, double angle_bp);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_STATE_H */
