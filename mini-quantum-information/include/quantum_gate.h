/**
 * @file quantum_gate.h
 * @brief Quantum logic gates: single-qubit, two-qubit, multi-controlled.
 *
 * Covers L1 (Definitions): Pauli, Hadamard, CNOT, Toffoli gates.
 * Covers L2 (Core Concepts): universality, gate decomposition,
 *   Clifford group, T-gate magic state injection.
 * Covers L3 (Mathematical Structures): SU(2), unitary representations,
 *   Euler angle decomposition.
 *
 * Reference: Nielsen & Chuang (2010), Chapter 4.
 *            Barenco et al. (1995), "Elementary gates for quantum computation".
 *
 * Courses: MIT 8.371, Stanford CS 269, Oxford QIT.
 */

#ifndef QUANTUM_GATE_H
#define QUANTUM_GATE_H

#include <complex.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Single-qubit gate representation (2×2 unitary)                          */
/* ------------------------------------------------------------------------- */

typedef struct {
    double complex m[2][2];   /**< matrix elements in computational basis */
} gate_1q_t;

/** Check if a 2×2 matrix is unitary: U U† = I (within tolerance eps). */
int gate_1q_is_unitary(const gate_1q_t *g, double eps);

/** Apply gate to a state vector |ψ'⟩ = U|ψ⟩. */
void gate_1q_apply(const gate_1q_t *g,
                    double complex *out_alpha, double complex *out_beta,
                    double complex in_alpha, double complex in_beta);

/** Gate multiplication: W = U V. */
gate_1q_t gate_1q_multiply(const gate_1q_t *a, const gate_1q_t *b);

/** Gate adjoint (conjugate transpose): U†. */
gate_1q_t gate_1q_adjoint(const gate_1q_t *g);

/** Determinant of a 2×2 gate. */
double complex gate_1q_det(const gate_1q_t *g);

/** Matrix trace. */
double complex gate_1q_trace(const gate_1q_t *g);

/* ---- Pauli gates ------------------------------------------------------- */

/** Pauli I = identity [[1,0],[0,1]]. */
gate_1q_t gate_I(void);

/** Pauli X = [[0,1],[1,0]].  Bit-flip / NOT gate. */
gate_1q_t gate_X(void);

/** Pauli Y = [[0,-i],[i,0]]. */
gate_1q_t gate_Y(void);

/** Pauli Z = [[1,0],[0,-1]].  Phase-flip gate. */
gate_1q_t gate_Z(void);

/* ---- Clifford gates ---------------------------------------------------- */

/** Hadamard H = [[1,1],[1,-1]]/√2.  Maps Z↔X eigenbases. */
gate_1q_t gate_H(void);

/** Phase gate S = √Z = [[1,0],[0,i]]. */
gate_1q_t gate_S(void);

/** π/8 gate T = ⁴√Z = [[1,0],[0,exp(iπ/4)]]. */
gate_1q_t gate_T(void);

/** T† (adjoint of T). */
gate_1q_t gate_T_dagger(void);

/* ---- Rotation gates ---------------------------------------------------- */

/** Rotation about x-axis: Rx(θ) = exp(-iθX/2). */
gate_1q_t gate_Rx(double theta);

/** Rotation about y-axis: Ry(θ) = exp(-iθY/2). */
gate_1q_t gate_Ry(double theta);

/** Rotation about z-axis: Rz(θ) = exp(-iθZ/2). */
gate_1q_t gate_Rz(double theta);

/** Arbitrary rotation about axis n=(nx,ny,nz): exp(-iθ n·σ/2). */
gate_1q_t gate_Rn(double theta, double nx, double ny, double nz);

/** General single-qubit unitary: U(θ,φ,λ) = Rz(φ)Ry(θ)Rz(λ).
 *  This is the standard qiskit/openqasm decomposition. */
gate_1q_t gate_U3(double theta, double phi, double lambda);

/** Decompose arbitrary 2×2 unitary into ZYZ Euler angles:
 *  U = exp(iα) Rz(β) Ry(γ) Rz(δ).
 *  Returns global phase α via pointer. */
void gate_1q_decompose_zyz(const double complex U[2][2],
                            double *alpha, double *beta,
                            double *gamma, double *delta);

/* ------------------------------------------------------------------------- */
/*  Two-qubit gate (4×4 unitary)                                            */
/* ------------------------------------------------------------------------- */

typedef struct {
    double complex m[4][4];   /**< matrix elements, basis: |00⟩..|11⟩ */
} gate_2q_t;

/** Check if 4×4 gate is unitary. */
int gate_2q_is_unitary(const gate_2q_t *g, double eps);

/* ---- Two-qubit entangling gates ---------------------------------------- */

/** CNOT: control=qubit1, target=qubit2.
 *  Matrix: [[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]]. */
gate_2q_t gate_CNOT(void);

/** Controlled-Z (CZ): [[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,-1]]. */
gate_2q_t gate_CZ(void);

/** SWAP: [[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]]. */
gate_2q_t gate_SWAP(void);

/** √SWAP: square root of SWAP gate. */
gate_2q_t gate_sqrt_SWAP(void);

/** iSWAP gate. */
gate_2q_t gate_iSWAP(void);

/** Controlled-U: if control=|1⟩, apply 1-qubit gate U to target.
 *  Builds 4×4 from 2×2. */
gate_2q_t gate_controlled_U(const gate_1q_t *u);

/** Create any two-qubit gate from single-qubit gates + CNOT
 *  (Kraus-Cirac decomposition). Placeholder for the actual decomposition
 *  which requires 3 CNOTs and 15 parameters.
 *  This implements the canonical form. */
gate_2q_t gate_2q_canonical(double alpha, double beta, double gamma,
                             double delta, double sx, double sy, double sz,
                             double tx, double ty, double tz);

/* ---- Three-qubit gate (special) ---------------------------------------- */

/** Toffoli (CCNOT) as a 8×8 matrix.
 *  Returns the full 8×8 matrix in row-major order (basis: |000⟩..|111⟩).
 *  m[i*8 + j] is the element. */
void gate_toffoli_matrix(double complex m[8][8]);

/** Fredkin (CSWAP) as an 8×8 matrix. */
void gate_fredkin_matrix(double complex m[8][8]);

/* ------------------------------------------------------------------------- */
/*  Gate application on multi-qubit state vectors                           */
/* ------------------------------------------------------------------------- */

/** Apply single-qubit gate g to qubit `target` in state vector |ψ⟩.
 *  n_qubits: total number of qubits.
 *  sv: state vector of length 2^n_qubits (modified in place). */
void gate_apply_1q(const gate_1q_t *g, double complex *sv,
                   int n_qubits, int target);

/** Apply CNOT with control and target qubit indices. */
void gate_apply_cnot(double complex *sv, int n_qubits,
                     int control, int target);

/** Apply controlled-U: if control is |1⟩, apply u to target. */
void gate_apply_controlled_u(const gate_1q_t *u, double complex *sv,
                              int n_qubits, int control, int target);

/** Apply SWAP between two qubits. */
void gate_apply_swap(double complex *sv, int n_qubits, int q1, int q2);

/* ------------------------------------------------------------------------- */
/*  Quantum circuit representation                                          */
/* ------------------------------------------------------------------------- */

/** Maximum number of gates in a circuit. */
#define QCIRCUIT_MAX_GATES 256
#define QCIRCUIT_MAX_QUBITS 16

/** Gate operation types */
typedef enum {
    QGATE_PAULI_X,       /**< Pauli X on target */
    QGATE_PAULI_Y,       /**< Pauli Y on target */
    QGATE_PAULI_Z,       /**< Pauli Z on target */
    QGATE_H,             /**< Hadamard on target */
    QGATE_S,             /**< S gate on target */
    QGATE_T,             /**< T gate on target */
    QGATE_RX,            /**< Rx(theta) on target */
    QGATE_RY,            /**< Ry(theta) on target */
    QGATE_RZ,            /**< Rz(theta) on target */
    QGATE_CNOT,          /**< CNOT control→target */
    QGATE_CZ,            /**< CZ control↔target */
    QGATE_SWAP,          /**< SWAP q1↔q2 */
    QGATE_TOFFOLI,       /**< Toffoli c1,c2 → target */
    QGATE_MEASURE        /**< Measurement on target */
} qgate_type_t;

/** Single gate in a circuit */
typedef struct {
    qgate_type_t type;
    int target;           /**< target qubit index */
    int control;          /**< control qubit index (for CNOT, CZ) */
    int control2;         /**< second control (for Toffoli) */
    double param;         /**< angle parameter for Rx, Ry, Rz */
} qgate_t;

/** Quantum circuit */
typedef struct {
    int n_qubits;
    int n_gates;
    qgate_t gates[QCIRCUIT_MAX_GATES];
} quantum_circuit_t;

/** Initialize an empty circuit with n qubits. */
void qcircuit_init(quantum_circuit_t *circ, int n_qubits);

/** Add a gate to the circuit. Returns 0 on success, -1 if full. */
int qcircuit_add_gate(quantum_circuit_t *circ, qgate_type_t type,
                      int target, int control, int control2, double param);

/** Execute the circuit on initial state vector |0...0⟩. Writes result. */
void qcircuit_execute(const quantum_circuit_t *circ, double complex *sv);

/** Compile circuit: optimize by merging adjacent single-qubit gates.
 *  Returns the number of gates eliminated. */
int qcircuit_compile(quantum_circuit_t *circ);

/** Depth of the circuit (layers of gates that can run in parallel). */
int qcircuit_depth(const quantum_circuit_t *circ);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_GATE_H */
