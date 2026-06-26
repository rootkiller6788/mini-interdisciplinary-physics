/**
 * @file test_state.c
 * @brief Tests for quantum state operations: qubits, density matrices, entanglement.
 *
 * L1-L3 verification: definitions, core concepts, mathematical structures.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <complex.h>
#include "quantum_state.h"

#define EPS 1e-10

static int test_qubit_create(void) {
    qubit_t q0 = qubit_zero();
    assert(fabs(creal(q0.alpha) - 1.0) < EPS);
    assert(fabs(cimag(q0.beta)) < EPS);

    qubit_t q1 = qubit_one();
    assert(fabs(creal(q1.beta) - 1.0) < EPS);

    qubit_t qp = qubit_plus();
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(qp.alpha) - inv_sqrt2) < EPS);
    assert(fabs(creal(qp.beta) - inv_sqrt2) < EPS);

    qubit_t qm = qubit_minus();
    assert(fabs(creal(qm.alpha) - inv_sqrt2) < EPS);
    assert(fabs(creal(qm.beta) + inv_sqrt2) < EPS);

    return 1;
}

static int test_qubit_normalization(void) {
    qubit_t q = qubit_create(3.0, 4.0); /* unnormalized: 3|0⟩+4|1⟩ */
    double n2 = qubit_norm2(&q);
    assert(fabs(n2 - 1.0) < EPS); /* auto-normalized */

    /* Check Bloch vector for |0⟩ */
    qubit_t q0 = qubit_zero();
    double x, y, z;
    qubit_bloch(&q0, &x, &y, &z);
    assert(fabs(x) < EPS);
    assert(fabs(y) < EPS);
    assert(fabs(z - 1.0) < EPS);
    return 1;
}

static int test_density_matrix(void) {
    qubit_t q0 = qubit_zero();
    density_matrix_1q_t dm = dm_from_qubit(&q0);
    double tr = dm_trace(&dm);
    assert(fabs(tr - 1.0) < EPS);

    double purity = dm_purity(&dm);
    assert(fabs(purity - 1.0) < EPS); /* pure state */

    density_matrix_1q_t mm = dm_maximally_mixed();
    purity = dm_purity(&mm);
    assert(fabs(purity - 0.5) < EPS); /* Tr((I/2)^2) = 1/2 */

    return 1;
}

static int test_fidelity(void) {
    qubit_t q0 = qubit_zero();
    qubit_t q1 = qubit_one();
    density_matrix_1q_t dm0 = dm_from_qubit(&q0);
    density_matrix_1q_t dm1 = dm_from_qubit(&q1);

    double f = dm_fidelity(&dm0, &dm1);
    assert(fabs(f) < EPS); /* orthogonal states → fidelity 0 */

    f = dm_fidelity(&dm0, &dm0);
    assert(fabs(f - 1.0) < EPS); /* same state → fidelity 1 */

    return 1;
}

static int test_von_neumann_entropy(void) {
    qubit_t qz = qubit_zero();
    density_matrix_1q_t pure = dm_from_qubit(&qz);
    double S = dm_von_neumann_entropy(&pure);
    assert(fabs(S) < EPS); /* pure state → entropy 0 */

    density_matrix_1q_t mm = dm_maximally_mixed();
    S = dm_von_neumann_entropy(&mm);
    assert(fabs(S - 1.0) < EPS); /* maximally mixed → entropy 1 bit */

    return 1;
}

static int test_bell_states(void) {
    state_vector_t *phi_plus = sv_bell_phi_plus();
    assert(phi_plus != NULL);
    assert(phi_plus->n_qubits == 2);

    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(phi_plus->amplitudes[0]) - inv_sqrt2) < EPS);
    assert(fabs(creal(phi_plus->amplitudes[3]) - inv_sqrt2) < EPS);

    /* Check state is pure (normalized) */
    double norm2 = 0.0;
    for (int i = 0; i < 4; i++)
        norm2 += cmod2(phi_plus->amplitudes[i]);
    assert(fabs(norm2 - 1.0) < EPS);

    sv_free(phi_plus);

    state_vector_t *psi_plus = sv_bell_psi_plus();
    assert(psi_plus != NULL);
    assert(fabs(creal(psi_plus->amplitudes[1]) - inv_sqrt2) < EPS);
    assert(fabs(creal(psi_plus->amplitudes[2]) - inv_sqrt2) < EPS);
    sv_free(psi_plus);

    return 1;
}

static int test_ghz_state(void) {
    state_vector_t *ghz = sv_ghz(3);
    assert(ghz != NULL);
    assert(ghz->n_qubits == 3);

    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(ghz->amplitudes[0]) - inv_sqrt2) < EPS);   /* |000⟩ */
    assert(fabs(creal(ghz->amplitudes[7]) - inv_sqrt2) < EPS);   /* |111⟩ */

    /* Check entanglement entropy for 3-qubit GHZ state.
     * Reduced state of 1 qubit is maximally mixed → S = 1 bit. */
    double S = sv_entanglement_entropy(ghz, 1);
    assert(S > 0.9 && S < 1.1); /* approx 1 bit */

    sv_free(ghz);
    return 1;
}

static int test_w_state(void) {
    state_vector_t *w = sv_w_state(3);
    assert(w != NULL);

    double inv_sqrt3 = 1.0 / sqrt(3.0);
    assert(fabs(creal(w->amplitudes[1]) - inv_sqrt3) < EPS);  /* |001⟩ */
    assert(fabs(creal(w->amplitudes[2]) - inv_sqrt3) < EPS);  /* |010⟩ */
    assert(fabs(creal(w->amplitudes[4]) - inv_sqrt3) < EPS);  /* |100⟩ */

    sv_free(w);
    return 1;
}

static int test_tensor_product(void) {
    /* |+⟩⊗|0⟩ should give equal superposition of |00⟩ and |10⟩ */
    state_vector_t *a = sv_create(1);
    a->amplitudes[0] = 1.0 / sqrt(2.0);
    a->amplitudes[1] = 1.0 / sqrt(2.0);

    state_vector_t *b = sv_create(1);
    b->amplitudes[0] = 1.0;  /* |0⟩ */

    state_vector_t *prod = sv_tensor_product(a, b);
    assert(prod != NULL);
    assert(prod->n_qubits == 2);

    double inv_sqrt2 = 1.0 / sqrt(2.0);
    assert(fabs(creal(prod->amplitudes[0]) - inv_sqrt2) < EPS); /* |00⟩ */
    assert(fabs(creal(prod->amplitudes[2]) - inv_sqrt2) < EPS); /* |10⟩ */
    assert(fabs(creal(prod->amplitudes[1])) < EPS);             /* |01⟩ */
    assert(fabs(creal(prod->amplitudes[3])) < EPS);             /* |11⟩ */

    sv_free(a); sv_free(b); sv_free(prod);
    return 1;
}

static int test_dm_concurrence(void) {
    /* For a pure state, concurrence = 0 (within machine precision) */
    qubit_t qz2 = qubit_zero();
    density_matrix_1q_t dm = dm_from_qubit(&qz2);
    double C = dm_concurrence(&dm);
    assert(C < EPS);

    /* For maximally mixed state, C = sqrt(2*(1-0.5)) = 1 */
    dm = dm_maximally_mixed();
    C = dm_concurrence(&dm);
    assert(fabs(C - 1.0) < EPS); /* sqrt(2*(1-0.5)) = 1 */

    return 1;
}

static int test_bloch_vector(void) {
    /* |+⟩ state: Bloch vector (1, 0, 0) */
    qubit_t qp = qubit_plus();
    double rx, ry, rz;
    density_matrix_1q_t dm = dm_from_qubit(&qp);
    dm_bloch_vector(&dm, &rx, &ry, &rz);
    assert(fabs(rx - 1.0) < EPS);
    assert(fabs(ry) < EPS);
    assert(fabs(rz) < EPS);

    /* |-⟩ state: Bloch vector (-1, 0, 0) */
    qubit_t qm = qubit_minus();
    dm = dm_from_qubit(&qm);
    dm_bloch_vector(&dm, &rx, &ry, &rz);
    assert(fabs(rx + 1.0) < EPS);
    assert(fabs(rz) < EPS);

    return 1;
}

int main(void) {
    printf("=== test_state ===\n");

    assert(test_qubit_create());
    printf("  PASS: qubit_create\n");

    assert(test_qubit_normalization());
    printf("  PASS: qubit_normalization\n");

    assert(test_density_matrix());
    printf("  PASS: density_matrix\n");

    assert(test_fidelity());
    printf("  PASS: fidelity\n");

    assert(test_von_neumann_entropy());
    printf("  PASS: von_neumann_entropy\n");

    assert(test_bell_states());
    printf("  PASS: bell_states\n");

    assert(test_ghz_state());
    printf("  PASS: ghz_state\n");

    assert(test_w_state());
    printf("  PASS: w_state\n");

    assert(test_tensor_product());
    printf("  PASS: tensor_product\n");

    assert(test_dm_concurrence());
    printf("  PASS: dm_concurrence\n");

    assert(test_bloch_vector());
    printf("  PASS: bloch_vector\n");

    printf("All state tests passed.\n");
    return 0;
}
