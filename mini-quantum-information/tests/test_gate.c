/**
 * @file test_gate.c
 * @brief Tests for quantum gates: Pauli, Clifford, unitary properties.
 *
 * L1-L3: Gate definitions, SU(2) structure, circuit model.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <complex.h>
#include "quantum_gate.h"
#include "quantum_state.h"

#define EPS 1e-10

static int test_pauli_gates(void) {
    gate_1q_t X = gate_X();
    assert(gate_1q_is_unitary(&X, EPS));

    /* X|0⟩ = |1⟩ */
    double complex a, b;
    gate_1q_apply(&X, &a, &b, 1.0, 0.0);
    assert(fabs(cimag(a)) < EPS);
    assert(fabs(creal(b) - 1.0) < EPS);

    /* X|1⟩ = |0⟩ */
    gate_1q_apply(&X, &a, &b, 0.0, 1.0);
    assert(fabs(creal(a) - 1.0) < EPS);
    assert(fabs(cimag(b)) < EPS);

    /* Z|+⟩ = |-⟩ */
    gate_1q_t H = gate_H();
    gate_1q_t Z = gate_Z();
    qubit_t qp = qubit_plus();
    gate_1q_apply(&Z, &a, &b, qp.alpha, qp.beta);
    qubit_t qm = qubit_minus();
    assert(fabs(creal(a) - creal(qm.alpha)) < EPS);
    assert(fabs(creal(b) - creal(qm.beta)) < EPS);

    return 1;
}

static int test_hadamard(void) {
    gate_1q_t H = gate_H();
    assert(gate_1q_is_unitary(&H, EPS));

    /* H|0⟩ = |+⟩ */
    double complex a, b;
    gate_1q_apply(&H, &a, &b, 1.0, 0.0);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(a) - inv_sqrt2) < EPS);
    assert(fabs(creal(b) - inv_sqrt2) < EPS);

    /* H² = I */
    gate_1q_t H2 = gate_1q_multiply(&H, &H);
    assert(fabs(creal(H2.m[0][0]) - 1.0) < EPS);
    assert(fabs(creal(H2.m[1][1]) - 1.0) < EPS);

    return 1;
}

static int test_cnot(void) {
    gate_2q_t cnot = gate_CNOT();
    assert(gate_2q_is_unitary(&cnot, EPS));

    /* CNOT|00⟩ = |00⟩ */
    assert(fabs(creal(cnot.m[0][0]) - 1.0) < EPS);

    /* CNOT|10⟩ = |11⟩ */
    assert(fabs(creal(cnot.m[2][3]) - 1.0) < EPS);

    /* Test on state vector: |10⟩ = q0=1, q1=0 → index 1
     * CNOT(control=0, target=1) → |11⟩ = q0=1, q1=1 → index 3 */
    state_vector_t *sv = sv_create(2);
    sv->amplitudes[1] = 1.0;  /* |10⟩: bit0(q0)=1, bit1(q1)=0 */
    gate_apply_cnot(sv->amplitudes, 2, 0, 1);
    assert(fabs(creal(sv->amplitudes[3]) - 1.0) < EPS); /* → |11⟩ */

    sv_free(sv);
    return 1;
}

static int test_rotation_gates(void) {
    /* Rx(π)|0⟩ = -i|1⟩ (up to global phase) */
    gate_1q_t Rx_pi = gate_Rx(M_PI);
    double complex a, b;
    gate_1q_apply(&Rx_pi, &a, &b, 1.0, 0.0);
    /* Should get -i|1⟩ = (0, -i), but cos(π/2)=0, -i sin(π/2)=-i */
    assert(fabs(creal(a)) < EPS);
    assert(fabs(cimag(b) + 1.0) < EPS); /* -i|1⟩ has beta = -i */

    return 1;
}

static int test_gate_decomposition(void) {
    /* Decompose identity into ZYZ: should give near-zero angles */
    gate_1q_t Id = gate_I();
    double alpha, beta, gamma, delta;
    double complex U[2][2] = {{Id.m[0][0], Id.m[0][1]}, {Id.m[1][0], Id.m[1][1]}};
    gate_1q_decompose_zyz(U, &alpha, &beta, &gamma, &delta);

    /* For identity matrix, gamma should be ~0 (within tolerance) */
    /* cos(γ/2) = |U00| = 1, so γ ≈ 0 */
    assert(fabs(gamma) < 0.01 || fabs(gamma - 2*M_PI) < 0.01);

    /* Reconstruct: exp(iα) Rz(β) Ry(γ) Rz(δ) should be unitary */
    gate_1q_t Rz_b = gate_Rz(beta);
    gate_1q_t Ry_g = gate_Ry(gamma);
    gate_1q_t Rz_d = gate_Rz(delta);
    gate_1q_t temp = gate_1q_multiply(&Rz_b, &Ry_g);
    gate_1q_t rec = gate_1q_multiply(&temp, &Rz_d);

    /* Apply global phase and verify unitarity */
    double complex e_ia = cos(alpha) + sin(alpha) * I;
    rec.m[0][0] *= e_ia; rec.m[0][1] *= e_ia;
    rec.m[1][0] *= e_ia; rec.m[1][1] *= e_ia;

    assert(gate_1q_is_unitary(&rec, 1e-6));

    return 1;
}

static int test_circuit(void) {
    /* Bell state preparation circuit:
     * |0⟩|0⟩ → H(0) → CNOT(0,1) → |Φ⁺⟩ */
    quantum_circuit_t circ;
    qcircuit_init(&circ, 2);
    qcircuit_add_gate(&circ, QGATE_H, 0, -1, -1, 0.0);
    qcircuit_add_gate(&circ, QGATE_CNOT, 1, 0, -1, 0.0);

    double complex sv[4] = {1.0, 0, 0, 0};
    qcircuit_execute(&circ, sv);

    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(sv[0]) - inv_sqrt2) < EPS); /* |00⟩ */
    assert(fabs(creal(sv[3]) - inv_sqrt2) < EPS); /* |11⟩ */

    /* Check depth calculation */
    int depth = qcircuit_depth(&circ);
    assert(depth == 2); /* H then CNOT on different qubits? */
    /* Actually H on q0, then CNOT(q0,q1) - cannot be parallelized with H.
     * So depth = 2. */
    assert(depth == 2);

    return 1;
}

int main(void) {
    printf("=== test_gate ===\n");

    assert(test_pauli_gates());
    printf("  PASS: pauli_gates\n");

    assert(test_hadamard());
    printf("  PASS: hadamard\n");

    assert(test_cnot());
    printf("  PASS: cnot\n");

    assert(test_rotation_gates());
    printf("  PASS: rotation_gates\n");

    assert(test_gate_decomposition());
    printf("  PASS: gate_decomposition\n");

    assert(test_circuit());
    printf("  PASS: circuit\n");

    printf("All gate tests passed.\n");
    return 0;
}
