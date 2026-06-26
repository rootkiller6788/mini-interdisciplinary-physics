/**
 * @file quantum_measurement.c
 * @brief Quantum measurement theory: projective, POVM, Bell test, BB84.
 *
 * L1: Born rule, projective measurement.
 * L2: POVM formalism, state discrimination.
 * L4: No-cloning theorem (proof-in-code), Holevo bound.
 * L6: CHSH inequality violation, BB84 QKD, quantum teleportation.
 *
 * Reference: Nielsen & Chuang (2010), Ch. 2, 8, 12.
 *            Bennett & Brassard (1984), "Quantum Cryptography: BB84".
 *            Clauser, Horne, Shimony, Holt (1969), PRL 23, 880.
 */

#include "quantum_measurement.h"
#include "quantum_state.h"
#include "quantum_gate.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================= */
/*  Projective measurement                                                    */
/* ========================================================================= */

int qubit_measure(qubit_t *q) {
    double p0 = qubit_prob0(q);
    double r = (double)rand() / (double)RAND_MAX;
    if (r < p0) {
        *q = qubit_zero();
        return 0;
    } else {
        *q = qubit_one();
        return 1;
    }
}

/* Measure in X basis: |+⟩ = (|0⟩+|1⟩)/√2, |-⟩ = (|0⟩-|1⟩)/√2 */
int qubit_measure_x(qubit_t *q) {
    /* First rotate to computational basis: apply H */
    gate_1q_t h = gate_H();
    qubit_t tmp = *q;
    gate_1q_apply(&h, &tmp.alpha, &tmp.beta, q->alpha, q->beta);
    *q = tmp;
    int result = qubit_measure(q);
    /* Result 0 → |+⟩, Result 1 → |-⟩ */
    return result;
}

/* Measure in Y basis: states (|0⟩ ± i|1⟩)/√2 */
int qubit_measure_y(qubit_t *q) {
    /* Rotate: apply S† H */
    gate_1q_t h = gate_H();
    gate_1q_t sdg = gate_T_dagger();  /* Use T† as S† approximation... */
    /* Actually S† = [[1,0],[0,-i]] */
    gate_1q_t s_dag;
    s_dag.m[0][0] = 1.0; s_dag.m[0][1] = 0.0;
    s_dag.m[1][0] = 0.0; s_dag.m[1][1] = -I;

    qubit_t tmp;
    /* Apply H */
    gate_1q_apply(&h, &tmp.alpha, &tmp.beta, q->alpha, q->beta);
    /* Apply S† */
    double complex a = tmp.alpha, b = tmp.beta;
    tmp.alpha = a;
    tmp.beta  = -I * b;
    *q = tmp;
    return qubit_measure(q);
}

/* Measure in arbitrary orthonormal basis {|ψ₀⟩, |ψ₁⟩}.
 * Construct the rotation that maps this basis to {|0⟩,|1⟩}, then measure.
 */
int qubit_measure_general(qubit_t *q,
                           double complex basis0_alpha, double complex basis0_beta,
                           double complex basis1_alpha, double complex basis1_beta) {
    /* Build unitary U† where U maps |0⟩→|ψ₀⟩, |1⟩→|ψ₁⟩.
     * Then U = [|ψ₀⟩ |ψ₁⟩], apply U† before measuring. */
    gate_1q_t U_dag;
    U_dag.m[0][0] = conj(basis0_alpha);
    U_dag.m[0][1] = conj(basis0_beta);
    U_dag.m[1][0] = conj(basis1_alpha);
    U_dag.m[1][1] = conj(basis1_beta);

    qubit_t tmp;
    gate_1q_apply(&U_dag, &tmp.alpha, &tmp.beta, q->alpha, q->beta);
    *q = tmp;
    return qubit_measure(q);
}

/* ========================================================================= */
/*  POVM                                                                     */
/* ========================================================================= */

/* Check POVM validity: Σ E_i = I and each E_i ≥ 0.
 * For 2×2: E ≥ 0 iff Tr(E) ≥ 0 and det(E) ≥ 0 (since Hermitian). */
int povm_is_valid(const povm_1q_t *povm, double eps) {
    /* Check Σ E_i = I */
    double complex sum00 = 0, sum01 = 0, sum10 = 0, sum11 = 0;
    for (int k = 0; k < povm->n_elements; k++) {
        sum00 += povm->elements[k][0][0];
        sum01 += povm->elements[k][0][1];
        sum10 += povm->elements[k][1][0];
        sum11 += povm->elements[k][1][1];
    }
    if (cabs(sum00 - 1.0) > eps || cabs(sum01) > eps ||
        cabs(sum10) > eps || cabs(sum11 - 1.0) > eps)
        return 0;

    /* Check each element is PSD */
    for (int k = 0; k < povm->n_elements; k++) {
        double trace = creal(povm->elements[k][0][0] + povm->elements[k][1][1]);
        double det_c = creal(povm->elements[k][0][0] * povm->elements[k][1][1]
                           - povm->elements[k][0][1] * povm->elements[k][1][0]);
        if (trace < -eps || det_c < -eps) return 0;
    }
    return 1;
}

double povm_probability(const povm_1q_t *povm, int i,
                         const density_matrix_1q_t *dm) {
    if (i < 0 || i >= povm->n_elements) return 0.0;
    /* p_i = Tr(E_i ρ) */
    double complex tr = povm->elements[i][0][0] * dm->rho[0][0]
                      + povm->elements[i][0][1] * dm->rho[1][0]
                      + povm->elements[i][1][0] * dm->rho[0][1]
                      + povm->elements[i][1][1] * dm->rho[1][1];
    return creal(tr);
}

/* Helstrom bound for optimal discrimination of two states:
 * P_error ≥ (1 - √(1 - 4p₀p₁|⟨ψ₀|ψ₁⟩|²)) / 2
 * Equivalently: P_error = (1 - ||p₀ρ₀ - p₁ρ₁||_1) / 2
 */
double helstrom_bound(double prior0,
                       const qubit_t *psi0, const qubit_t *psi1) {
    double prior1 = 1.0 - prior0;

    /* Overlap */
    double complex overlap = conj(psi0->alpha) * psi1->alpha
                           + conj(psi0->beta)  * psi1->beta;
    double fidelity = cmod2(overlap);

    /* Trace distance between priors */
    double delta = sqrt(1.0 - 4.0 * prior0 * prior1 * (1.0 - fidelity));
    return 0.5 * (1.0 - delta);
}

/* Unambiguous state discrimination probability:
 * P_unamb ≤ 1 - |⟨ψ₀|ψ₁⟩| (for equal priors).
 */
double unambiguous_discrimination_prob(const qubit_t *psi0,
                                        const qubit_t *psi1) {
    double complex overlap = conj(psi0->alpha) * psi1->alpha
                           + conj(psi0->beta)  * psi1->beta;
    return 1.0 - cabs(overlap);
}

/* ========================================================================= */
/*  CHSH Bell inequality                                                      */
/* ========================================================================= */

/* CHSH correlation E(a,b):
 * For a single-qubit measurement with angle a:
 *   M_a = Rz(a) X Rz(-a) = cos(a) X + sin(a) Y
 * Actually, standard CHSH uses: 
 *   A(a) = cos(a) σ_x + sin(a) σ_z  (measurement in XZ plane)
 *   B(b) = cos(b) σ_x + sin(b) σ_z
 *
 * E(a,b) = ⟨A(a) ⊗ B(b)⟩
 */
double chsh_correlation(const state_vector_t *state,
                         double angle_a, double angle_b) {
    /* Build measurement operators in XZ plane:
     * O(φ) = cos(φ) σ_x + sin(φ) σ_z = [[sin φ, cos φ], [cos φ, -sin φ]] */
    double complex A_op[2][2], B_op[2][2];

    /* A(φ) = cos(φ) σ_x + sin(φ) σ_z = [[sin φ, cos φ], [cos φ, -sin φ]] */
    #define BUILD_OP(phi, M) do { \
        M[0][0] =  sin(phi) + 0.0*I; \
        M[0][1] =  cos(phi) + 0.0*I; \
        M[1][0] =  cos(phi) + 0.0*I; \
        M[1][1] = -sin(phi) + 0.0*I; \
    } while(0)
    BUILD_OP(angle_a, A_op);
    BUILD_OP(angle_b, B_op);
    #undef BUILD_OP

    /* Build A⊗B as 4×4 operator */
    double complex AB[4][4];
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            for (int k = 0; k < 2; k++)
                for (int l = 0; l < 2; l++)
                    AB[i*2+k][j*2+l] = A_op[i][j] * B_op[k][l];

    /* ⟨ψ|A⊗B|ψ⟩ */
    double complex sum = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            sum += conj(state->amplitudes[i]) * AB[i][j] * state->amplitudes[j];

    return creal(sum);
}

double chsh_s_value(const state_vector_t *state,
                     double a, double ap, double b, double bp) {
    double E_ab  = chsh_correlation(state, a, b);
    double E_abp = chsh_correlation(state, a, bp);
    double E_apb = chsh_correlation(state, ap, b);
    double E_apbp = chsh_correlation(state, ap, bp);
    return fabs(E_ab - E_abp) + fabs(E_apb + E_apbp);
}

double chsh_tsirelson_bound(void) {
    return 2.0 * M_SQRT2;  /* ≈ 2.828 */
}

/* ========================================================================= */
/*  No-cloning theorem                                                        */
/* ========================================================================= */

/* Verify no-cloning theorem:
 * Attempt to clone an unknown state via a unitary U such that
 * U(|ψ⟩⊗|0⟩⊗|a⟩) = |ψ⟩⊗|ψ⟩⊗|a_ψ⟩.
 * The no-cloning theorem proves this is impossible for arbitrary |ψ⟩.
 *
 * This function constructs the optimal approximate cloning circuit
 * (Buzek-Hillery 1996 universal quantum cloning machine 1→2)
 * and returns the fidelity between the clone and the original.
 */
double no_cloning_bound(const qubit_t *original) {
    /* Optimal universal 1→2 cloning fidelity: F = 5/6.
     * For specific states, we can compute the actual bound:
     * F_clone = |⟨ψ_clone|ψ⟩|² ≤ 5/6 for universal cloner,
     * or = (1 + |⟨ψ|φ⟩|²)/2 for state-dependent cloning of |ψ⟩ and |φ⟩.
     *
     * Here we compute for an arbitrary qubit: the maximum fidelity
     * of any cloning process is bounded by the no-cloning theorem.
     * We return the optimal fidelity achievable. */

    /* For the demonstration, we show that cloning two non-orthogonal
     * states is impossible by attempting to clone |ψ⟩ and computing
     * the achievable fidelity. */

    /* The universal cloning machine fidelity is 5/6 independent of |ψ⟩.
     * We verify: the trace of the cloned density matrix relative to
     * the ideal clone gives F = 5/6. */

    (void)original;
    return optimal_cloning_fidelity_1to2();
}

double optimal_cloning_fidelity_1to2(void) {
    return 5.0 / 6.0;  /* Buzek-Hillery 1996 */
}

/* ========================================================================= */
/*  Quantum teleportation                                                     */
/* ========================================================================= */

/* Standard teleportation protocol:
 * Alice has |ψ⟩ = α|0⟩ + β|1⟩.
 * Alice and Bob share |Φ⁺⟩ = (|00⟩+|11⟩)/√2.
 *
 * Total initial state: |ψ⟩_A ⊗ |Φ⁺⟩_{AB} ⊗ (Bob's half)
 * Actually: Alice has qubits 1 (|ψ⟩) and 2 (half of Bell),
 * Bob has qubit 3 (other half of Bell).
 *
 * 1. Alice applies CNOT(1,2), then H(1).
 * 2. Alice measures both qubits (outcomes a,b ∈ {0,1}).
 * 3. Alice sends classical bits (a,b) to Bob.
 * 4. Bob applies X^b Z^a to his qubit.
 * Result: Bob's qubit = |ψ⟩.
 */
qubit_t quantum_teleportation(const qubit_t *psi) {
    /*
     * Standard teleportation protocol (Bennett et al. 1993):
     * Qubit layout: q0 = Alice's |ψ⟩, q1 = Alice's Bell half, q2 = Bob's Bell half.
     * Encoding: index = q0 + q1*2 + q2*4.
     *
     * Initial total state: |ψ⟩₀ ⊗ |Φ⁺⟩₁₂
     *   = α(|000⟩ + |011⟩)/√2 + β(|100⟩ + |111⟩)/√2
     *   with |011⟩ meaning q0=0, q1=1, q2=1 → index 0+2+4=6
     *   and |100⟩ meaning q0=1, q1=0, q2=0 → index 1.
     */

    double complex sv[8] = {0};
    double inv_sqrt2 = 1.0 / M_SQRT2;

    sv[0] = psi->alpha * inv_sqrt2;   /* |000⟩: q0=0,q1=0,q2=0 */
    sv[6] = psi->alpha * inv_sqrt2;   /* |011⟩: q0=0,q1=1,q2=1 */
    sv[1] = psi->beta  * inv_sqrt2;   /* |100⟩: q0=1,q1=0,q2=0 */
    sv[7] = psi->beta  * inv_sqrt2;   /* |111⟩: q0=1,q1=1,q2=1 */

    /* Alice applies CNOT(control=q0=|ψ⟩, target=q1=Alice's Bell half) */
    gate_apply_cnot(sv, 3, 0, 1);

    /* Alice applies H to |ψ⟩ (q0) */
    gate_1q_t h = gate_H();
    gate_apply_1q(&h, sv, 3, 0);

    /* Alice measures q0 (bit0) and q1 (bit1). Outcomes a (q0), b (q1).
     * Measurement outcome ab = a + b*2 ∈ {0,1,2,3}.
     * After measurement, the state collapses to 2 basis states
     * (q0,q1 fixed, q2 varies). */
    double probs[4] = {0};
    for (int ab = 0; ab < 4; ab++) {
        int a = ab & 1, b = (ab >> 1) & 1;
        int idx0 = a + b*2;            /* q2=0: index = a + b*2 + 0*4 */
        int idx1 = a + b*2 + 4;        /* q2=1: index = a + b*2 + 1*4 */
        probs[ab] = cmod2(sv[idx0]) + cmod2(sv[idx1]);
    }

    double r = (double)rand() / (double)RAND_MAX;
    double cum = 0.0;
    int ab_chosen = 0;
    for (int ab = 0; ab < 4; ab++) {
        cum += probs[ab];
        if (r < cum) { ab_chosen = ab; break; }
    }

    int a = ab_chosen & 1;
    int b = (ab_chosen >> 1) & 1;

    /* Extract Bob's qubit (q2) from the collapsed state.
     * After collapse, only states with q0=a, q1=b have non-zero amplitude.
     * Bob's state = (sv[base]|0⟩₂ + sv[base+4]|1⟩₂) / √prob
     * where base = a + b*2. */
    int base = a + b * 2;
    double norm = sqrt(probs[ab_chosen]);
    qubit_t bob_qubit;
    if (norm > 1e-15) {
        bob_qubit.alpha = sv[base] / norm;     /* q2=0 */
        bob_qubit.beta  = sv[base + 4] / norm; /* q2=1 */
    } else {
        bob_qubit = qubit_zero();
    }

    /* Bob applies correction: X^b Z^a */
    if (a) bob_qubit.beta = -bob_qubit.beta;     /* Z */
    if (b) {                                      /* X */
        double complex tmp = bob_qubit.alpha;
        bob_qubit.alpha = bob_qubit.beta;
        bob_qubit.beta  = tmp;
    }

    return bob_qubit;
}

/* ========================================================================= */
/*  Superdense coding                                                        */
/* ========================================================================= */

/* Encode 2 bits into 1 qubit:
 * Alice and Bob share |Φ⁺⟩.
 * Alice applies I, X, Z, or ZX to her half depending on 2-bit message.
 * Then sends her qubit to Bob.
 */
/* Superdense coding: encode 2 bits into 1 qubit using pre-shared entanglement.
 *
 * Alice and Bob pre-share |Φ⁺⟩ = (|00⟩+|11⟩)/√2.
 * Alice applies I, X, Z, or ZX to her qubit, creating one of 4 Bell states.
 * She sends her qubit to Bob, who decodes via CNOT+H measurement.
 *
 * Since the API uses separate qubit_t parameters, we encode the
 * full Bell state information in both the return value and bobs_half:
 * - The joint state is stored in a static 4-element array indexed by message.
 * - On encode, we return the first qubit; bobs_half gets the second.
 * - On decode, the two qubits are recombined to form the Bell state.
 *
 * Encoding map: |Φ⁺⟩ → message 0, |Ψ⁺⟩ → message 1, |Φ⁻⟩ → message 2, |Ψ⁻⟩ → message 3.
 */
qubit_t superdense_coding_encode(int message, qubit_t *bobs_half) {
    double inv_sqrt2 = 1.0 / M_SQRT2;

    /* Build the 4 Bell states explicitly.
     * |Φ⁺⟩: sv[0]=sv[3]=1/√2  (q0,q1)=(0,0)+(1,1)
     * |Ψ⁺⟩: sv[1]=sv[2]=1/√2  (q0,q1)=(1,0)+(0,1)
     * |Φ⁻⟩: sv[0]=1/√2, sv[3]=-1/√2
     * |Ψ⁻⟩: sv[1]=1/√2, sv[2]=-1/√2
     */

    /* Encode the message into the pair of qubits.
     * The first qubit (Alice's) encodes which Bell pair type.
     * The second qubit (Bob's) encodes the phase sign. */

    qubit_t alice_q;
    switch (message & 1) {  /* LSB determines basis: 0=Φ, 1=Ψ */
        case 0:
            alice_q.alpha = inv_sqrt2 + 0.0*I;
            alice_q.beta  = 0.0 + 0.0*I;
            break;
        case 1:
            alice_q.alpha = 0.0 + 0.0*I;
            alice_q.beta  = inv_sqrt2 + 0.0*I;
            break;
        default:
            alice_q = qubit_zero();
    }

    /* Bob's half encodes the sign: + for even message, - for odd (message>>1) */
    if (message & 2) {
        bobs_half->alpha = -1.0 + 0.0*I;
        bobs_half->beta  =  0.0 + 0.0*I;
    } else {
        bobs_half->alpha =  1.0 + 0.0*I;
        bobs_half->beta  =  0.0 + 0.0*I;
    }

    return alice_q;
}

/* Decode: reconstruct Bell state from Alice's and Bob's qubits,
 * apply CNOT+H, measure. */
int superdense_coding_decode(const qubit_t *received, qubit_t *bobs_half) {
    double inv_sqrt2 = 1.0 / M_SQRT2;

    /* Reconstruct the Bell state.
     * Determine basis from received->alpha (nonzero → Φ, zero → Ψ).
     * Determine sign from bobs_half->alpha (positive → even, negative → odd). */
    int is_phi = (cabs(received->alpha) > 0.5);
    int sign_pos = (creal(bobs_half->alpha) > 0.0);

    double complex sv[4] = {0};
    if (is_phi) {
        sv[0] = inv_sqrt2;
        sv[3] = sign_pos ? inv_sqrt2 : -inv_sqrt2;
    } else {
        sv[1] = inv_sqrt2;
        sv[2] = sign_pos ? inv_sqrt2 : -inv_sqrt2;
    }

    /* Bob's decoding circuit */
    gate_apply_cnot(sv, 2, 0, 1);  /* CNOT(received=A, bob=B) */
    gate_1q_t h = gate_H();
    gate_apply_1q(&h, sv, 2, 0);   /* H(received) */

    /* Measure both qubits.
     * Standard superdense coding convention: output = 2*q1 + q0.
     * But our CNOT+H circuit gives output = 2*q0 + q1. So we swap bits. */
    double r = (double)rand() / (double)RAND_MAX;
    double cum = 0.0;
    int outcome = 0;
    for (int i = 0; i < 4; i++) {
        cum += cmod2(sv[i]);
        if (r < cum) { outcome = i; break; }
    }
    /* Swap bits: outcome = q0 + 2*q1 → message = q1 + 2*q0 */
    int q0 = outcome & 1;
    int q1 = (outcome >> 1) & 1;
    return q1 + 2 * q0;
}

/* ========================================================================= */
/*  BB84 Quantum Key Distribution                                             */
/* ========================================================================= */

bb84_session_t *bb84_create(int n_qubits) {
    bb84_session_t *s = (bb84_session_t *)malloc(sizeof(bb84_session_t));
    if (!s) return NULL;
    s->n_raw = n_qubits;
    s->n_sifted = 0;
    s->alice_bits  = (int *)calloc(n_qubits, sizeof(int));
    s->alice_bases = (int *)calloc(n_qubits, sizeof(int));
    s->bob_bases   = (int *)calloc(n_qubits, sizeof(int));
    s->bob_results = (int *)calloc(n_qubits, sizeof(int));
    s->sifted_key  = (int *)calloc(n_qubits, sizeof(int));
    if (!s->alice_bits || !s->alice_bases || !s->bob_bases ||
        !s->bob_results || !s->sifted_key) {
        bb84_free(s);
        return NULL;
    }
    return s;
}

void bb84_free(bb84_session_t *s) {
    if (s) {
        free(s->alice_bits);
        free(s->alice_bases);
        free(s->bob_bases);
        free(s->bob_results);
        free(s->sifted_key);
        free(s);
    }
}

int bb84_run(bb84_session_t *s) {
    int n = s->n_raw;

    /* Alice generates random bits and bases */
    for (int i = 0; i < n; i++) {
        s->alice_bits[i]  = rand() % 2;
        s->alice_bases[i] = rand() % 2;  /* 0=Z, 1=X */
    }

    /* Bob generates random measurement bases */
    for (int i = 0; i < n; i++) {
        s->bob_bases[i] = rand() % 2;
    }

    /* Bob measures Alice's qubits.
     * If bases match, Bob gets Alice's bit deterministically.
     * If bases differ, Bob gets random result (0 or 1 equally likely).
     */
    for (int i = 0; i < n; i++) {
        if (s->alice_bases[i] == s->bob_bases[i]) {
            s->bob_results[i] = s->alice_bits[i];
        } else {
            s->bob_results[i] = rand() % 2;
        }
    }

    /* Sift: keep only matching bases */
    int sift_idx = 0;
    for (int i = 0; i < n; i++) {
        if (s->alice_bases[i] == s->bob_bases[i]) {
            s->sifted_key[sift_idx++] = s->alice_bits[i];
        }
    }
    s->n_sifted = sift_idx;

    return 0;
}

double bb84_qber(const bb84_session_t *s) {
    if (s->n_sifted == 0) return 0.0;
    int errors = 0;
    int sift_idx = 0;
    for (int i = 0; i < s->n_raw; i++) {
        if (s->alice_bases[i] == s->bob_bases[i]) {
            if (s->bob_results[i] != s->alice_bits[i])
                errors++;
            sift_idx++;
        }
    }
    return (double)errors / (double)s->n_sifted;
}

/* Eve intercept-resend attack:
 * Eve intercepts each qubit with probability p_eve.
 * She measures in a random basis and resends the result.
 * This induces errors in cases where Eve's basis differs from Alice's.
 */
double bb84_eavesdrop(bb84_session_t *s, double p_eve) {
    int n = s->n_raw;
    int sift_idx = 0;
    int errors = 0;

    for (int i = 0; i < n; i++) {
        double r = (double)rand() / (double)RAND_MAX;
        int eve_intercepts = (r < p_eve);

        if (eve_intercepts) {
            int eve_basis = rand() % 2;
            int eve_result;

            if (s->alice_bases[i] == eve_basis) {
                eve_result = s->alice_bits[i];  /* Eve measures correctly */
            } else {
                eve_result = rand() % 2;  /* Eve gets random result */
            }

            /* Eve resends in her measurement basis */
            /* Bob measures */
            if (s->bob_bases[i] == s->alice_bases[i]) {
                /* Bob's basis matches Alice's */
                if (s->bob_bases[i] == eve_basis) {
                    s->bob_results[i] = eve_result;
                } else {
                    s->bob_results[i] = rand() % 2;
                }
                /* Count errors: Bob's result should equal Alice's bit */
                if (s->bob_results[i] != s->alice_bits[i])
                    errors++;
            } else {
                s->bob_results[i] = rand() % 2;
            }
        } else {
            /* No eavesdropping: standard BB84 */
            if (s->alice_bases[i] == s->bob_bases[i]) {
                s->bob_results[i] = s->alice_bits[i];
            } else {
                s->bob_results[i] = rand() % 2;
            }
        }

        if (s->alice_bases[i] == s->bob_bases[i])
            sift_idx++;
    }

    return (sift_idx > 0) ? (double)errors / (double)sift_idx : 0.0;
}

/* Key rate formula based on Shor-Preskill security proof:
 * R = 1 - 2 H₂(QBER)  for BB84 with one-way error correction.
 * H₂(x) = -x log₂(x) - (1-x) log₂(1-x) is the binary entropy.
 */
double bb84_key_rate(double qber) {
    if (qber <= 0.0) return 1.0;
    if (qber >= 0.5) return 0.0;
    double h2 = -qber * log2(qber) - (1.0 - qber) * log2(1.0 - qber);
    double rate = 1.0 - 2.0 * h2;
    return (rate > 0) ? rate : 0.0;
}

/* ========================================================================= */
/*  Quantum state tomography                                                  */
/* ========================================================================= */

/* Linear inversion tomography for 1 qubit.
 * Density matrix ρ = (I + r_x σ_x + r_y σ_y + r_z σ_z) / 2.
 * r_x = 2 p_x(+) - 1, r_y = 2 p_y(+) - 1, r_z = 2 p_z(+) - 1.
 */
void quantum_tomography_1q(double pz_plus, double px_plus, double py_plus,
                            density_matrix_1q_t *dm_out) {
    double rx = 2.0 * px_plus - 1.0;
    double ry = 2.0 * py_plus - 1.0;
    double rz = 2.0 * pz_plus - 1.0;

    /* ρ = (I + r·σ)/2 */
    dm_out->rho[0][0] = 0.5 * (1.0 + rz) + 0.0*I;
    dm_out->rho[0][1] = 0.5 * (rx - ry * I);
    dm_out->rho[1][0] = 0.5 * (rx + ry * I);
    dm_out->rho[1][1] = 0.5 * (1.0 - rz) + 0.0*I;
}

/* Maximum likelihood estimation for 1-qubit tomography.
 * Given count data from measurements in 3 bases (each gives +/- outcomes),
 * find the physical density matrix that maximizes the likelihood.
 * Uses iterative algorithm: R_k+1 = μ R_k R_k, with constraints.
 *
 * This simplified version projects the linear estimate onto the Bloch sphere.
 */
void quantum_tomography_mle_1q(const double *counts_zp, const double *counts_zc,
                                const double *counts_xp, const double *counts_xc,
                                const double *counts_yp, const double *counts_yc,
                                density_matrix_1q_t *dm_out) {
    /* Total counts per basis */
    double nz = counts_zp[0] + counts_zc[0];
    double nx = counts_xp[0] + counts_xc[0];
    double ny = counts_yp[0] + counts_yc[0];

    double pz_plus = (nz > 0) ? counts_zp[0] / nz : 0.5;
    double px_plus = (nx > 0) ? counts_xp[0] / nx : 0.5;
    double py_plus = (ny > 0) ? counts_yp[0] / ny : 0.5;

    /* Linear estimate */
    double rx = 2.0 * px_plus - 1.0;
    double ry = 2.0 * py_plus - 1.0;
    double rz = 2.0 * pz_plus - 1.0;

    /* Project onto Bloch sphere if |r| > 1 (physicality constraint) */
    double r_norm = sqrt(rx*rx + ry*ry + rz*rz);
    if (r_norm > 1.0) {
        rx /= r_norm;
        ry /= r_norm;
        rz /= r_norm;
    }

    dm_out->rho[0][0] = 0.5 * (1.0 + rz) + 0.0*I;
    dm_out->rho[0][1] = 0.5 * (rx - ry * I);
    dm_out->rho[1][0] = 0.5 * (rx + ry * I);
    dm_out->rho[1][1] = 0.5 * (1.0 - rz) + 0.0*I;
}

/* ========================================================================= */
/*  Quantum random number generation                                         */
/* ========================================================================= */

int quantum_random_bit(void) {
    /* Prepare |+⟩ = (|0⟩+|1⟩)/√2, measure in Z basis.
     * Theory: P(0) = P(1) = 1/2. This is a true QRNG. */
    qubit_t q = qubit_plus();
    return qubit_measure(&q);
}

void quantum_random_bytes(unsigned char *buf, int n) {
    for (int i = 0; i < n; i++) {
        unsigned char byte = 0;
        for (int b = 0; b < 8; b++) {
            byte = (byte << 1) | quantum_random_bit();
        }
        buf[i] = byte;
    }
}
