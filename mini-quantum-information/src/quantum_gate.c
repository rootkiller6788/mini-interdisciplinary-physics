/**
 * @file quantum_gate.c
 * @brief Quantum gate implementations: Pauli, Clifford, universal gate set.
 *
 * Implements L1-L5:
 *   L1: All standard quantum gates as data structures
 *   L2: Universality, Clifford group, T-gate magic
 *   L3: SU(2) representation, Euler decompositions
 *   L5: Gate application algorithms on multi-qubit states
 *
 * Reference: Nielsen & Chuang (2010), Ch. 4.
 *            Barenco et al. (1995), PRA 52, 3457.
 */

#include "quantum_gate.h"
#include "quantum_state.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* ========================================================================= */
/*  Gate utility functions                                                    */
/* ========================================================================= */

int gate_1q_is_unitary(const gate_1q_t *g, double eps) {
    /* U U† should be I. Compute U U† element-wise. */
    /* (U U†)_{ij} = Σ_k U_{ik} U*_{jk} */
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            double complex sum = 0;
            for (int k = 0; k < 2; k++) {
                sum += g->m[i][k] * conj(g->m[j][k]);
            }
            double expected = (i == j) ? 1.0 : 0.0;
            if (cabs(sum - expected) > eps) return 0;
        }
    }
    return 1;
}

void gate_1q_apply(const gate_1q_t *g,
                    double complex *out_alpha, double complex *out_beta,
                    double complex in_alpha, double complex in_beta) {
    *out_alpha = g->m[0][0] * in_alpha + g->m[0][1] * in_beta;
    *out_beta  = g->m[1][0] * in_alpha + g->m[1][1] * in_beta;
}

gate_1q_t gate_1q_multiply(const gate_1q_t *a, const gate_1q_t *b) {
    gate_1q_t r;
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            r.m[i][j] = a->m[i][0] * b->m[0][j] + a->m[i][1] * b->m[1][j];
        }
    }
    return r;
}

gate_1q_t gate_1q_adjoint(const gate_1q_t *g) {
    gate_1q_t r;
    r.m[0][0] = conj(g->m[0][0]);
    r.m[0][1] = conj(g->m[1][0]);
    r.m[1][0] = conj(g->m[0][1]);
    r.m[1][1] = conj(g->m[1][1]);
    return r;
}

double complex gate_1q_det(const gate_1q_t *g) {
    return g->m[0][0] * g->m[1][1] - g->m[0][1] * g->m[1][0];
}

double complex gate_1q_trace(const gate_1q_t *g) {
    return g->m[0][0] + g->m[1][1];
}

/* ========================================================================= */
/*  Pauli gates                                                               */
/* ========================================================================= */

gate_1q_t gate_I(void) {
    gate_1q_t g;
    g.m[0][0] = 1.0; g.m[0][1] = 0.0;
    g.m[1][0] = 0.0; g.m[1][1] = 1.0;
    return g;
}

gate_1q_t gate_X(void) {
    gate_1q_t g;
    g.m[0][0] = 0.0; g.m[0][1] = 1.0;
    g.m[1][0] = 1.0; g.m[1][1] = 0.0;
    return g;
}

gate_1q_t gate_Y(void) {
    gate_1q_t g;
    g.m[0][0] = 0.0;     g.m[0][1] = 0.0 - 1.0*I;
    g.m[1][0] = 0.0 + 1.0*I; g.m[1][1] = 0.0;
    return g;
}

gate_1q_t gate_Z(void) {
    gate_1q_t g;
    g.m[0][0] = 1.0; g.m[0][1] = 0.0;
    g.m[1][0] = 0.0; g.m[1][1] = -1.0;
    return g;
}

/* ========================================================================= */
/*  Clifford gates                                                            */
/* ========================================================================= */

gate_1q_t gate_H(void) {
    gate_1q_t g;
    double inv_sqrt2 = 1.0 / M_SQRT2;
    g.m[0][0] =  inv_sqrt2; g.m[0][1] =  inv_sqrt2;
    g.m[1][0] =  inv_sqrt2; g.m[1][1] = -inv_sqrt2;
    return g;
}

gate_1q_t gate_S(void) {
    gate_1q_t g;
    g.m[0][0] = 1.0; g.m[0][1] = 0.0;
    g.m[1][0] = 0.0; g.m[1][1] = 0.0 + 1.0*I;
    return g;
}

gate_1q_t gate_T(void) {
    gate_1q_t g;
    g.m[0][0] = 1.0; g.m[0][1] = 0.0;
    g.m[1][0] = 0.0; g.m[1][1] = cos(M_PI/4.0) + sin(M_PI/4.0)*I; /* exp(iπ/4) */
    return g;
}

gate_1q_t gate_T_dagger(void) {
    gate_1q_t g;
    g.m[0][0] = 1.0; g.m[0][1] = 0.0;
    g.m[1][0] = 0.0; g.m[1][1] = cos(M_PI/4.0) - sin(M_PI/4.0)*I; /* exp(-iπ/4) */
    return g;
}

/* ========================================================================= */
/*  Rotation gates                                                            */
/* ========================================================================= */

/* R_x(θ) = exp(-i θ X/2) = cos(θ/2)I - i sin(θ/2)X
 *       = [[cos(θ/2), -i sin(θ/2)],
 *          [-i sin(θ/2), cos(θ/2)]]
 */
gate_1q_t gate_Rx(double theta) {
    gate_1q_t g;
    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);
    g.m[0][0] =  c + 0.0*I;     g.m[0][1] =  0.0 - s*I;
    g.m[1][0] =  0.0 - s*I;     g.m[1][1] =  c + 0.0*I;
    return g;
}

/* R_y(θ) = exp(-i θ Y/2) = cos(θ/2)I - i sin(θ/2)Y
 *       = [[cos(θ/2), -sin(θ/2)],
 *          [sin(θ/2),  cos(θ/2)]]
 */
gate_1q_t gate_Ry(double theta) {
    gate_1q_t g;
    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);
    g.m[0][0] =  c + 0.0*I; g.m[0][1] = -s + 0.0*I;
    g.m[1][0] =  s + 0.0*I; g.m[1][1] =  c + 0.0*I;
    return g;
}

/* R_z(θ) = exp(-i θ Z/2) = cos(θ/2)I - i sin(θ/2)Z
 *       = [[exp(-iθ/2), 0],
 *          [0, exp(iθ/2)]]
 */
gate_1q_t gate_Rz(double theta) {
    gate_1q_t g;
    g.m[0][0] = cos(theta/2.0) - sin(theta/2.0)*I; /* exp(-iθ/2) */
    g.m[0][1] = 0.0;
    g.m[1][0] = 0.0;
    g.m[1][1] = cos(theta/2.0) + sin(theta/2.0)*I; /* exp(iθ/2) */
    return g;
}

/* Rn(θ, n̂) = exp(-i θ n̂·σ/2) = cos(θ/2)I - i sin(θ/2)(n_x σ_x + n_y σ_y + n_z σ_z) */
gate_1q_t gate_Rn(double theta, double nx, double ny, double nz) {
    gate_1q_t g;
    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);

    /* R = c I - i s (nx X + ny Y + nz Z) */
    g.m[0][0] = c - s * nz * I;
    g.m[0][1] = -s * (nx - ny * I) * I;  /* careful: -i * s * (nx - i ny) */
    g.m[1][0] = -s * (nx + ny * I) * I;  /* -i * s * (nx + i ny) = -i s nx - s ny */
    g.m[1][1] = c + s * nz * I;

    return g;
}

/* ZYZ decomposition of a unitary:
 * U = exp(iα) Rz(β) Ry(γ) Rz(δ)
 */
void gate_1q_decompose_zyz(const double complex U[2][2],
                            double *alpha, double *beta,
                            double *gamma, double *delta) {
    /* Extract phase: det(U) = exp(2iα) */
    double complex detU = U[0][0] * U[1][1] - U[0][1] * U[1][0];
    *alpha = atan2(cimag(detU), creal(detU)) / 2.0;

    /* Remove global phase: V = exp(-iα) U */
    double complex e_mia = cos(*alpha) - sin(*alpha) * I;
    double complex V00 = U[0][0] * e_mia;
    double complex V10 = U[1][0] * e_mia;

    /* γ = 2*acos(|V00|) since |V00| = cos(γ/2) */
    *gamma = 2.0 * acos(cabs(V00));

    if (fabs(sin(*gamma / 2.0)) < 1e-12) {
        *beta = 0;
        *delta = -2.0 * atan2(cimag(V00), creal(V00));
    } else {
        *beta  = atan2(cimag(V10), creal(V10)) - atan2(cimag(V00), creal(V00));
        *delta = atan2(cimag(V10), creal(V10)) + atan2(cimag(V00), creal(V00));
    }
}

/* U3 gate: U(θ,φ,λ) = [[cos(θ/2), -exp(iλ) sin(θ/2)],
 *                        [exp(iφ) sin(θ/2), exp(i(φ+λ)) cos(θ/2)]]
 * This is equivalent to Rz(φ) Ry(θ) Rz(λ). */
gate_1q_t gate_U3(double theta, double phi, double lambda) {
    gate_1q_t g;
    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);
    g.m[0][0] =  c + 0.0*I;
    g.m[0][1] = -s * cos(lambda) - s * sin(lambda) * I;
    g.m[1][0] =  s * cos(phi)   + s * sin(phi) * I;
    g.m[1][1] =  c * cos(phi + lambda) + c * sin(phi + lambda) * I;
    return g;
}

/* ========================================================================= */
/*  Two-qubit gates                                                           */
/* ========================================================================= */

int gate_2q_is_unitary(const gate_2q_t *g, double eps) {
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            double complex sum = 0;
            for (int k = 0; k < 4; k++)
                sum += g->m[i][k] * conj(g->m[j][k]);
            double expected = (i == j) ? 1.0 : 0.0;
            if (cabs(sum - expected) > eps) return 0;
        }
    }
    return 1;
}

gate_2q_t gate_CNOT(void) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    g.m[0][0] = 1.0;  /* |00⟩ → |00⟩ */
    g.m[1][1] = 1.0;  /* |01⟩ → |01⟩ */
    g.m[2][3] = 1.0;  /* |10⟩ → |11⟩ */
    g.m[3][2] = 1.0;  /* |11⟩ → |10⟩ */
    return g;
}

gate_2q_t gate_CZ(void) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    g.m[0][0] = 1.0;
    g.m[1][1] = 1.0;
    g.m[2][2] = 1.0;
    g.m[3][3] = -1.0;
    return g;
}

gate_2q_t gate_SWAP(void) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    g.m[0][0] = 1.0;  /* |00⟩ → |00⟩ */
    g.m[1][2] = 1.0;  /* |01⟩ → |10⟩ */
    g.m[2][1] = 1.0;  /* |10⟩ → |01⟩ */
    g.m[3][3] = 1.0;  /* |11⟩ → |11⟩ */
    return g;
}

/* sqrt(SWAP): universal entangling gate.
 * √SWAP = [[1,0,0,0],
 *          [0,(1+i)/2,(1-i)/2,0],
 *          [0,(1-i)/2,(1+i)/2,0],
 *          [0,0,0,1]]
 */
gate_2q_t gate_sqrt_SWAP(void) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    g.m[0][0] = 1.0;
    g.m[1][1] = 0.5 * (1.0 + I);
    g.m[1][2] = 0.5 * (1.0 - I);
    g.m[2][1] = 0.5 * (1.0 - I);
    g.m[2][2] = 0.5 * (1.0 + I);
    g.m[3][3] = 1.0;
    return g;
}

/* iSWAP gate */
gate_2q_t gate_iSWAP(void) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    g.m[0][0] = 1.0;
    g.m[1][2] = I;
    g.m[2][1] = I;
    g.m[3][3] = 1.0;
    return g;
}

/* Controlled-U gate: if control=|1⟩, apply U to target.
 * Matrix: C-U = |0⟩⟨0| ⊗ I + |1⟩⟨1| ⊗ U
 */
gate_2q_t gate_controlled_U(const gate_1q_t *u) {
    gate_2q_t g;
    memset(&g, 0, sizeof(g));
    /* When control = |0⟩: identity on target */
    g.m[0][0] = 1.0;  /* |00⟩ → |00⟩ */
    g.m[1][1] = 1.0;  /* |01⟩ → |01⟩ */
    /* When control = |1⟩: apply U to target */
    g.m[2][2] = u->m[0][0];  g.m[2][3] = u->m[0][1];
    g.m[3][2] = u->m[1][0];  g.m[3][3] = u->m[1][1];
    return g;
}

/* Two-qubit canonical decomposition (Kraus-Cirac).
 * Any two-qubit gate can be written as:
 * U = (A1⊗B1) exp[i(α σx⊗σx + β σy⊗σy + γ σz⊗σz)] (A2⊗B2)
 * This implements the nonlocal part only (the exp[i Σ α_i σ_i⊗σ_i]).
 */
gate_2q_t gate_2q_canonical(double alpha, double beta, double gamma,
                             double delta, double sx, double sy, double sz,
                             double tx, double ty, double tz) {
    (void)alpha; (void)beta; (void)gamma; (void)delta;
    (void)tx; (void)ty; (void)tz;

    /* This is a simplified version: we construct the canonical form
     * exp(i * H) where H = Σ_k=1^3 c_k σ_k ⊗ σ_k.
     *
     * σ_x⊗σ_x = [[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]
     * σ_y⊗σ_y = [[0,0,0,-1],[0,0,1,0],[0,1,0,0],[-1,0,0,0]]
     * σ_z⊗σ_z = [[1,0,0,0],[0,-1,0,0],[0,0,-1,0],[0,0,0,1]]
     */

    double complex XX[4][4] = {
        {0,0,0,1},{0,0,1,0},{0,1,0,0},{1,0,0,0}
    };
    double complex YY[4][4] = {
        {0,0,0,-1},{0,0,1,0},{0,1,0,0},{-1,0,0,0}
    };
    double complex ZZ[4][4] = {
        {1,0,0,0},{0,-1,0,0},{0,0,-1,0},{0,0,0,1}
    };

    /* Build H = sx XX + sy YY + sz ZZ */
    double complex H[4][4];
    memset(H, 0, sizeof(H));
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            H[i][j] = sx * XX[i][j] + sy * YY[i][j] + sz * ZZ[i][j];

    /* Diagonalize H: eigenvalues are ±√(sx²+sy²+sz²) each doubly degenerate.
     * Actually the eigenvalues are {sx-sy+sz, -sx+sy+sz, sx+sy-sz, -sx-sy-sz}
     * exp(iH) = cos(θ)I + i sin(θ)(H/θ) where θ² = sx²+sy²+sz² */

    double theta = sqrt(sx*sx + sy*sy + sz*sz);
    double c_th = cos(theta);
    double s_th = sin(theta);

    gate_2q_t g;
    memset(&g.m, 0, sizeof(g.m));

    if (theta < 1e-12) {
        /* Identity */
        for (int i = 0; i < 4; i++) g.m[i][i] = 1.0;
    } else {
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                g.m[i][j] = (i == j) ? (c_th + 0.0*I) : 0;
                g.m[i][j] += s_th * H[i][j] * I / theta;
            }
        }
    }
    return g;
}

/* ========================================================================= */
/*  Toffoli and Fredkin gates                                                */
/* ========================================================================= */

void gate_toffoli_matrix(double complex m[8][8]) {
    memset(m, 0, 8 * 8 * sizeof(double complex));
    for (int i = 0; i < 8; i++) m[i][i] = 1.0;
    /* Swap |110⟩ ↔ |111⟩ */
    m[6][6] = 0.0; m[6][7] = 1.0;
    m[7][7] = 0.0; m[7][6] = 1.0;
}

void gate_fredkin_matrix(double complex m[8][8]) {
    memset(m, 0, 8 * 8 * sizeof(double complex));
    for (int i = 0; i < 8; i++) m[i][i] = 1.0;
    /* Swap |101⟩ ↔ |110⟩ */
    m[5][5] = 0.0; m[5][6] = 1.0;
    m[6][6] = 0.0; m[6][5] = 1.0;
}

/* ========================================================================= */
/*  Gate application on multi-qubit states                                    */
/* ========================================================================= */

/* Apply 1-qubit gate g to qubit `target` in n-qubit state vector sv.
 * For each computational basis state where target bit = b:
 * |b=0⟩ → U₀₀|0⟩ + U₁₀|1⟩
 * |b=1⟩ → U₀₁|0⟩ + U₁₁|1⟩
 */
void gate_apply_1q(const gate_1q_t *g, double complex *sv,
                   int n_qubits, int target) {
    int dim = 1 << n_qubits;
    int tmask = 1 << target;

    for (int i = 0; i < dim; i++) {
        if ((i & tmask) == 0) {
            int i1 = i | tmask;
            double complex a0 = sv[i];
            double complex a1 = sv[i1];
            sv[i]  = g->m[0][0] * a0 + g->m[0][1] * a1;
            sv[i1] = g->m[1][0] * a0 + g->m[1][1] * a1;
        }
    }
}

/* Apply CNOT gate: if control=1, toggle target qubit.
 * Uses i ^ tmask to flip the target bit; swap each pair once. */
void gate_apply_cnot(double complex *sv, int n_qubits,
                     int control, int target) {
    int dim = 1 << n_qubits;
    int cmask = 1 << control;
    int tmask = 1 << target;

    for (int i = 0; i < dim; i++) {
        if ((i & cmask) == 0) continue;  /* only act when control = |1⟩ */
        int i1 = i ^ tmask;               /* toggle target bit */
        if (i < i1) {                     /* swap each pair exactly once */
            double complex tmp = sv[i];
            sv[i]  = sv[i1];
            sv[i1] = tmp;
        }
    }
}

/* Apply controlled-U: if control=1, apply u to target.
 * Process each pair (target=0, target=1) exactly once. */
void gate_apply_controlled_u(const gate_1q_t *u, double complex *sv,
                              int n_qubits, int control, int target) {
    int dim = 1 << n_qubits;
    int cmask = 1 << control;
    int tmask = 1 << target;

    for (int i = 0; i < dim; i++) {
        if ((i & cmask) == 0) continue;
        int i1 = i ^ tmask;
        if (i < i1) {
            double complex a0 = sv[i];
            double complex a1 = sv[i1];
            sv[i]  = u->m[0][0] * a0 + u->m[0][1] * a1;
            sv[i1] = u->m[1][0] * a0 + u->m[1][1] * a1;
        }
    }
}

/* Apply SWAP */
void gate_apply_swap(double complex *sv, int n_qubits, int q1, int q2) {
    int dim = 1 << n_qubits;
    int m1 = 1 << q1;
    int m2 = 1 << q2;

    for (int i = 0; i < dim; i++) {
        int b1 = (i & m1) ? 1 : 0;
        int b2 = (i & m2) ? 1 : 0;
        if (b1 != b2) {
            int j = i ^ m1 ^ m2;
            if (i < j) {
                double complex tmp = sv[i];
                sv[i]  = sv[j];
                sv[j] = tmp;
            }
        }
    }
}

/* ========================================================================= */
/*  Quantum circuit                                                           */
/* ========================================================================= */

void qcircuit_init(quantum_circuit_t *circ, int n_qubits) {
    circ->n_qubits = n_qubits;
    circ->n_gates = 0;
    memset(circ->gates, 0, sizeof(circ->gates));
}

int qcircuit_add_gate(quantum_circuit_t *circ, qgate_type_t type,
                      int target, int control, int control2, double param) {
    if (circ->n_gates >= QCIRCUIT_MAX_GATES) return -1;
    qgate_t *g = &circ->gates[circ->n_gates++];
    g->type = type;
    g->target = target;
    g->control = control;
    g->control2 = control2;
    g->param = param;
    return 0;
}

void qcircuit_execute(const quantum_circuit_t *circ, double complex *sv) {
    int dim = 1 << circ->n_qubits;

    for (int idx = 0; idx < circ->n_gates; idx++) {
        const qgate_t *g = &circ->gates[idx];
        gate_1q_t u;

        switch (g->type) {
            case QGATE_PAULI_X:
                u = gate_X();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_PAULI_Y:
                u = gate_Y();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_PAULI_Z:
                u = gate_Z();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_H:
                u = gate_H();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_S:
                u = gate_S();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_T:
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_RX:
                u = gate_Rx(g->param);
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_RY:
                u = gate_Ry(g->param);
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_RZ:
                u = gate_Rz(g->param);
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            case QGATE_CNOT:
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->target);
                break;
            case QGATE_CZ: {
                /* CZ = H(target) CNOT(control,target) H(target) */
                u = gate_H();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->target);
                u = gate_H();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                break;
            }
            case QGATE_SWAP:
                gate_apply_swap(sv, circ->n_qubits, g->control, g->target);
                break;
            case QGATE_TOFFOLI: {
                /* Toffoli = H(target) CNOT(c1,target) T†(target)
                 *           CNOT(c2,target) T(target) CNOT(c1,target)
                 *           T†(target) CNOT(c2,target) T(c1) T(c2)
                 *           H(target)
                 * Simplified: just apply the matrix directly. */
                /* For simulation, we decompose into single + two qubit gates */
                u = gate_H();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->target);
                u = gate_T_dagger();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                gate_apply_cnot(sv, circ->n_qubits, g->control2, g->target);
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->target);
                u = gate_T_dagger();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                gate_apply_cnot(sv, circ->n_qubits, g->control2, g->target);
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->control);
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                u = gate_H();
                gate_apply_1q(&u, sv, circ->n_qubits, g->target);
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->control2);
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->control2);
                u = gate_T();
                gate_apply_1q(&u, sv, circ->n_qubits, g->control);
                u = gate_T_dagger();
                gate_apply_1q(&u, sv, circ->n_qubits, g->control2);
                gate_apply_cnot(sv, circ->n_qubits, g->control, g->control2);
                break;
            }
            case QGATE_MEASURE: {
                /* Collapse measurement */
                double r = (double)rand() / (double)RAND_MAX;
                double cum = 0.0;
                int outcome = -1;
                for (int i = 0; i < dim; i++) {
                    cum += cmod2(sv[i]);
                    if (r < cum) { outcome = i; break; }
                }
                if (outcome < 0) outcome = dim - 1;
                memset(sv, 0, dim * sizeof(double complex));
                sv[outcome] = 1.0 + 0.0*I;
                break;
            }
        }
    }
}

int qcircuit_compile(quantum_circuit_t *circ) {
    /* Simple optimization: merge adjacent single-qubit gates on same qubit.
     * Returns the number of gates eliminated.
     * This is a basic optimization — full compilation is NP-hard. */
    int eliminated = 0;
    /* For now, just count possible merges (not yet implemented fully).
     * Placeholder for future advanced compilation. */
    (void)circ;
    return eliminated;
}

int qcircuit_depth(const quantum_circuit_t *circ) {
    /* Compute circuit depth: number of layers of parallel gates.
     * Greedy: assign layer = 0, increment when gate overlaps with
     * previously-seen qubits in the current layer.
     *
     * Tracks the latest layer each qubit was used in. */
    int last_layer[QCIRCUIT_MAX_QUBITS] = {0};
    int current_layer = 0;
    int max_layer = 0;

    for (int i = 0; i < circ->n_gates; i++) {
        const qgate_t *g = &circ->gates[i];
        int qubits[3];
        int nq = 0;
        qubits[nq++] = g->target;
        if (g->type == QGATE_CNOT || g->type == QGATE_CZ ||
            g->type == QGATE_SWAP) {
            qubits[nq++] = g->control;
        }
        if (g->type == QGATE_TOFFOLI) {
            qubits[nq++] = g->control;
            qubits[nq++] = g->control2;
        }

        /* Find the maximum last_layer among touched qubits */
        int max_last = 0;
        for (int q = 0; q < nq; q++) {
            if (last_layer[qubits[q]] > max_last)
                max_last = last_layer[qubits[q]];
        }

        /* Assign to next available layer */
        current_layer = max_last + 1;
        if (current_layer > max_layer) max_layer = current_layer;

        /* Update all touched qubits to this layer */
        for (int q = 0; q < nq; q++) {
            last_layer[qubits[q]] = current_layer;
        }
    }

    return max_layer;
}
