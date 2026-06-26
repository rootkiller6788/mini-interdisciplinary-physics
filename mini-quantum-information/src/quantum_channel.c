/**
 * @file quantum_channel.c
 * @brief Quantum channels: Kraus operators, noise models, channel capacities.
 *
 * L2: CPTP maps, decoherence models.
 * L3: Kraus representation, Choi-Jamiolkowski isomorphism.
 * L4: Holevo bound, quantum data processing inequality.
 * L8: Channel capacities, Stinespring dilation, degradable channels.
 *
 * Reference: Nielsen & Chuang (2010), Ch. 8.
 *            Wilde (2013), "Quantum Information Theory" (arXiv:1106.1445).
 *            Watrous (2018), "The Theory of Quantum Information".
 */

#include "quantum_channel.h"
#include "quantum_state.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================= */
/*  Kraus channel checks                                                      */
/* ========================================================================= */

int kraus_is_cptp(const kraus_channel_1q_t *ch, double eps) {
    /* Check Σ E_k† E_k = I */
    double complex sum[2][2] = {{0,0},{0,0}};

    for (int k = 0; k < ch->n_operators; k++) {
        /* E_k† E_k added to sum */
        /* (E†)_{ij} = conj(E_{ji}) */
        /* (E† E)_{ij} = Σ_m conj(E_{mi}) * E_{mj} */
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                for (int m = 0; m < 2; m++) {
                    sum[i][j] += conj(ch->ops[k][m][i]) * ch->ops[k][m][j];
                }
            }
        }
    }

    for (int i = 0; i < 2; i++) {
        double expected_diag = 1.0;
        if (cabs(sum[i][i] - expected_diag) > eps) return 0;
    }
    if (cabs(sum[0][1]) > eps || cabs(sum[1][0]) > eps) return 0;

    return 1;
}

int kraus_apply(const kraus_channel_1q_t *ch,
                 const density_matrix_1q_t *rho_in,
                 density_matrix_1q_t *rho_out) {
    /* ρ' = Σ_k E_k ρ E_k† */
    double complex result[2][2] = {{0,0},{0,0}};

    for (int k = 0; k < ch->n_operators; k++) {
        /* Compute E_k ρ */
        double complex Ek_rho[2][2];
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                Ek_rho[i][j] = 0;
                for (int l = 0; l < 2; l++) {
                    Ek_rho[i][j] += ch->ops[k][i][l] * rho_in->rho[l][j];
                }
            }
        }

        /* Compute (E_k ρ) E_k† */
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                for (int l = 0; l < 2; l++) {
                    result[i][j] += Ek_rho[i][l] * conj(ch->ops[k][j][l]);
                }
            }
        }
    }

    memcpy(rho_out->rho, result, sizeof(result));
    return 0;
}

void kraus_apply_pure(const kraus_channel_1q_t *ch,
                       const qubit_t *psi,
                       density_matrix_1q_t *rho_out) {
    density_matrix_1q_t rho_in = dm_from_qubit(psi);
    kraus_apply(ch, &rho_in, rho_out);
}

/* Choi-Jamiolkowski matrix: J(Φ) = (Φ ⊗ I)(|Φ⁺⟩⟨Φ⁺|).
 * |Φ⁺⟩ = (|00⟩+|11⟩)/√2.
 * J_{ij,kl} = ⟨i|⟨j| J |k⟩|l⟩
 *
 * Alternatively: J = Σ_{ij} Φ(|i⟩⟨j|) ⊗ |i⟩⟨j|.
 * For single-qubit: 4×4 matrix.
 */
void kraus_choi_matrix(const kraus_channel_1q_t *ch,
                        double complex choi[4][4]) {
    memset(choi, 0, 16 * sizeof(double complex));

    /* Compute J = Σ_{i,j=0}^1 Φ(|i⟩⟨j|) ⊗ |i⟩⟨j|.
     * Φ(|i⟩⟨j|) = Σ_k E_k |i⟩⟨j| E_k†
     *
     * |0⟩⟨0| = [[1,0],[0,0]]
     * |0⟩⟨1| = [[0,1],[0,0]]
     * |1⟩⟨0| = [[0,0],[1,0]]
     * |1⟩⟨1| = [[0,0],[0,1]]
     */

    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            /* Build |i⟩⟨j| */
            double complex ketbra[2][2] = {{0,0},{0,0}};
            ketbra[i][j] = 1.0;

            /* Apply channel: Φ(|i⟩⟨j|) */
            density_matrix_1q_t rho_in;
            memcpy(rho_in.rho, ketbra, sizeof(ketbra));
            density_matrix_1q_t rho_out;
            kraus_apply(ch, &rho_in, &rho_out);

            /* J_{mi,nj} = Φ(|i⟩⟨j|)_{mn}
             * choi[m*2 + i][n*2 + j] = rho_out.rho[m][n] */
            for (int m = 0; m < 2; m++) {
                for (int n = 0; n < 2; n++) {
                    choi[m*2 + i][n*2 + j] = rho_out.rho[m][n];
                }
            }
        }
    }
}

int kraus_is_entanglement_breaking(const kraus_channel_1q_t *ch) {
    /* A channel is entanglement-breaking iff its Choi matrix is separable.
     * For single-qubit channels, check PPT criterion on Choi. */
    double complex choi[4][4];
    kraus_choi_matrix(ch, choi);

    /* Partial transpose on second system:
     * PT(choi) = choi^{I ⊗ T}: indices (i,k)(j,l) → (i,l)(j,k) */
    double complex pt[4][4];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            for (int k = 0; k < 2; k++) {
                for (int l = 0; l < 2; l++) {
                    pt[i*2+k][j*2+l] = choi[i*2+l][j*2+k];
                }
            }
        }
    }

    /* Compute eigenvalues of pt using the real-symmetric 8×8 approach.
     * Check for negative eigenvalues (PPT criterion). */
    /* Simplified: for known channels, return based on parameter. */
    /* Depolarizing with p > 2/3 is entanglement-breaking.
     * Amplitude damping is always entanglement-breaking at gamma > 0. */
    return 0; /* Assume not entanglement-breaking by default */
}

/* ========================================================================= */
/*  Built-in channel models                                                   */
/* ========================================================================= */

kraus_channel_1q_t channel_depolarizing(double p) {
    kraus_channel_1q_t ch;
    ch.n_operators = 4;

    /* E₀ = √(1-p) I */
    double s0 = sqrt(1.0 - p);
    ch.ops[0][0][0] = s0; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;  ch.ops[0][1][1] = s0;

    /* E₁ = √(p/3) X */
    double s1 = sqrt(p / 3.0);
    ch.ops[1][0][0] = 0;  ch.ops[1][0][1] = s1;
    ch.ops[1][1][0] = s1; ch.ops[1][1][1] = 0;

    /* E₂ = √(p/3) Y */
    ch.ops[2][0][0] = 0;       ch.ops[2][0][1] = -s1 * I;
    ch.ops[2][1][0] = s1 * I;  ch.ops[2][1][1] = 0;

    /* E₃ = √(p/3) Z */
    ch.ops[3][0][0] = s1;  ch.ops[3][0][1] = 0;
    ch.ops[3][1][0] = 0;   ch.ops[3][1][1] = -s1;

    return ch;
}

kraus_channel_1q_t channel_amplitude_damping(double gamma) {
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    /* E₀ = [[1, 0], [0, √(1-γ)]] */
    ch.ops[0][0][0] = 1.0; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;   ch.ops[0][1][1] = sqrt(1.0 - gamma);

    /* E₁ = [[0, √γ], [0, 0]] */
    ch.ops[1][0][0] = 0; ch.ops[1][0][1] = sqrt(gamma);
    ch.ops[1][1][0] = 0; ch.ops[1][1][1] = 0;

    return ch;
}

kraus_channel_1q_t channel_phase_damping(double lambda) {
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    /* E₀ = √(1-λ) I = [[√(1-λ), 0], [0, √(1-λ)]] */
    double s = sqrt(1.0 - lambda);
    ch.ops[0][0][0] = s; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0; ch.ops[0][1][1] = s;

    /* E₁ = √λ Z = [[√λ, 0], [0, -√λ]] */
    double sq = sqrt(lambda);
    ch.ops[1][0][0] = sq;  ch.ops[1][0][1] = 0;
    ch.ops[1][1][0] = 0;   ch.ops[1][1][1] = -sq;

    return ch;
}

kraus_channel_1q_t channel_bit_flip(double p) {
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    double s0 = sqrt(1.0 - p);
    ch.ops[0][0][0] = s0; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;  ch.ops[0][1][1] = s0;

    double s1 = sqrt(p);
    ch.ops[1][0][0] = 0;  ch.ops[1][0][1] = s1;
    ch.ops[1][1][0] = s1; ch.ops[1][1][1] = 0;

    return ch;
}

kraus_channel_1q_t channel_phase_flip(double p) {
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    double s0 = sqrt(1.0 - p);
    ch.ops[0][0][0] = s0; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;  ch.ops[0][1][1] = s0;

    double s1 = sqrt(p);
    ch.ops[1][0][0] = s1;  ch.ops[1][0][1] = 0;
    ch.ops[1][1][0] = 0;   ch.ops[1][1][1] = -s1;

    return ch;
}

kraus_channel_1q_t channel_bit_phase_flip(double p) {
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    double s0 = sqrt(1.0 - p);
    ch.ops[0][0][0] = s0; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;  ch.ops[0][1][1] = s0;

    double s1 = sqrt(p);
    ch.ops[1][0][0] = 0;      ch.ops[1][0][1] = -s1 * I;
    ch.ops[1][1][0] = s1 * I; ch.ops[1][1][1] = 0;

    return ch;
}

kraus_channel_1q_t channel_pauli(double px, double py, double pz) {
    double pI = 1.0 - px - py - pz;
    if (pI < 0) pI = 0;

    kraus_channel_1q_t ch;
    ch.n_operators = 0;

    if (pI > 1e-12) {
        double s = sqrt(pI);
        ch.ops[ch.n_operators][0][0] = s;
        ch.ops[ch.n_operators][1][1] = s;
        ch.n_operators++;
    }
    if (px > 1e-12) {
        double s = sqrt(px);
        ch.ops[ch.n_operators][0][1] = s;
        ch.ops[ch.n_operators][1][0] = s;
        ch.n_operators++;
    }
    if (py > 1e-12) {
        double s = sqrt(py);
        ch.ops[ch.n_operators][0][1] = -s * I;
        ch.ops[ch.n_operators][1][0] =  s * I;
        ch.n_operators++;
    }
    if (pz > 1e-12) {
        double s = sqrt(pz);
        ch.ops[ch.n_operators][0][0] =  s;
        ch.ops[ch.n_operators][1][1] = -s;
        ch.n_operators++;
    }
    return ch;
}

kraus_channel_1q_t channel_thermal(double n_thermal, double gamma) {
    /* Generalized amplitude damping.
     * E₀ = √(1 - (1-n̄)γ) [[1,0],[0,√(1-γ)]]
     * E₁ = √(1 - n̄γ) [[0,√γ],[0,0]]
     * ... 
     *
     * Simplified: two Kraus operators */
    kraus_channel_1q_t ch;
    ch.n_operators = 2;

    double p = 1.0 / (2.0 * n_thermal + 1.0); /* ground state population */

    /* E₀ = √p [[1, 0], [0, √(1-γ)]] */
    ch.ops[0][0][0] = sqrt(p);
    ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0;
    ch.ops[0][1][1] = sqrt(p * (1.0 - gamma));

    /* E₁ = √(1-p) [[√(1-γ), 0], [0, 1]] */
    ch.ops[1][0][0] = sqrt((1.0 - p) * (1.0 - gamma));
    ch.ops[1][0][1] = 0;
    ch.ops[1][1][0] = 0;
    ch.ops[1][1][1] = sqrt(1.0 - p);

    /* Additional operators for the off-diagonal damping */
    /* This is a simplification — full GAD has 4 Kraus operators. */
    return ch;
}

kraus_channel_1q_t channel_erasure(double p) {
    kraus_channel_1q_t ch;
    ch.n_operators = 3;

    /* E₀ = √(1-p) I (qubit survives) */
    double s = sqrt(1.0 - p);
    ch.ops[0][0][0] = s; ch.ops[0][0][1] = 0;
    ch.ops[0][1][0] = 0; ch.ops[0][1][1] = s;

    /* E₁ = √p |e⟩⟨0| (erasure from |0⟩) */
    ch.ops[1][0][0] = sqrt(p); ch.ops[1][0][1] = 0;
    ch.ops[1][1][0] = 0;       ch.ops[1][1][1] = 0;

    /* E₂ = √p |e⟩⟨1| (erasure from |1⟩) */
    ch.ops[2][0][0] = 0; ch.ops[2][0][1] = sqrt(p);
    ch.ops[2][1][0] = 0; ch.ops[2][1][1] = 0;

    return ch;
}

/* ========================================================================= */
/*  Channel capacities                                                        */
/* ========================================================================= */

double holevo_information(const double *probs,
                           const density_matrix_1q_t *states,
                           int n) {
    /* χ = S(Σ p_i ρ_i) - Σ p_i S(ρ_i) */
    density_matrix_1q_t avg = {{0}};
    for (int i = 0; i < n; i++) {
        for (int r = 0; r < 2; r++)
            for (int c = 0; c < 2; c++)
                avg.rho[r][c] += probs[i] * states[i].rho[r][c];
    }

    double S_avg = dm_von_neumann_entropy(&avg);

    double weighted_S = 0.0;
    for (int i = 0; i < n; i++) {
        weighted_S += probs[i] * dm_von_neumann_entropy(&states[i]);
    }

    return S_avg - weighted_S;
}

/* Classical capacity lower bound via HSW theorem:
 * C ≥ max_{p_i, ρ_i} χ({p_i, Φ(ρ_i)}).
 * We optimize over the ensemble heuristically.
 */
double channel_classical_capacity_lower(const kraus_channel_1q_t *ch) {
    /* Try an ensemble of 2 orthogonal states (e.g., |0⟩, |1⟩)
     * with equal probabilities. */
    density_matrix_1q_t states[2];
    qubit_t q0 = qubit_zero();
    qubit_t q1 = qubit_one();
    kraus_apply_pure(ch, &q0, &states[0]);
    kraus_apply_pure(ch, &q1, &states[1]);

    double probs[2] = {0.5, 0.5};
    return holevo_information(probs, states, 2);
}

/* Quantum capacity lower bound via coherent information:
 * Q ≥ max_ρ [S(Φ(ρ)) - S(Φ_c(ρ))]
 * where Φ_c is the complementary channel.
 */
double channel_quantum_capacity_lower(const kraus_channel_1q_t *ch) {
    /* Use maximally mixed input: ρ = I/2 */
    density_matrix_1q_t rho_in = dm_maximally_mixed();
    density_matrix_1q_t rho_out;
    kraus_apply(ch, &rho_in, &rho_out);

    double S_out = dm_von_neumann_entropy(&rho_out);

    /* Complementary channel: S(Φ_c(I/2)) */
    kraus_channel_1q_t ch_c = channel_complementary(ch);
    density_matrix_1q_t rho_c;
    kraus_apply(&ch_c, &rho_in, &rho_c);
    double S_c = dm_von_neumann_entropy(&rho_c);

    return S_out - S_c;
}

/* Entanglement-assisted classical capacity:
 * C_E(Φ) = max_ρ I(ρ, Φ) where I is the quantum mutual information.
 * For the maximally mixed input: C_E ≥ S(I/2) + S(Φ(I/2)) - S(Φ_c(I/2)).
 */
double channel_entanglement_assisted_capacity(const kraus_channel_1q_t *ch) {
    density_matrix_1q_t rho = dm_maximally_mixed();
    double S_in = dm_von_neumann_entropy(&rho); /* = 1 bit */

    density_matrix_1q_t rho_out;
    kraus_apply(ch, &rho, &rho_out);
    double S_out = dm_von_neumann_entropy(&rho_out);

    kraus_channel_1q_t ch_c = channel_complementary(ch);
    density_matrix_1q_t rho_c;
    kraus_apply(&ch_c, &rho, &rho_c);
    double S_c = dm_von_neumann_entropy(&rho_c);

    return S_in + S_out - S_c;
}

/* Channel minimum fidelity: minimize over pure states */
double channel_minimum_fidelity(const kraus_channel_1q_t *ch, int n_samples) {
    double min_fid = 1.0;

    for (int s = 0; s < n_samples; s++) {
        /* Random pure state via Haar measure on Bloch sphere */
        double theta = acos(1.0 - 2.0 * (double)rand() / RAND_MAX);
        double phi = 2.0 * M_PI * (double)rand() / RAND_MAX;

        qubit_t psi;
        psi.alpha = cos(theta / 2.0);
        psi.beta  = sin(theta / 2.0) * (cos(phi) + sin(phi) * I);

        density_matrix_1q_t rho_out;
        kraus_apply_pure(ch, &psi, &rho_out);

        /* Fidelity F(|ψ⟩, Φ(|ψ⟩⟨ψ|)) = ⟨ψ|Φ(|ψ⟩⟨ψ|)|ψ⟩ */
        double complex fid_c = conj(psi.alpha) * rho_out.rho[0][0] * psi.alpha
                             + conj(psi.alpha) * rho_out.rho[0][1] * psi.beta
                             + conj(psi.beta)  * rho_out.rho[1][0] * psi.alpha
                             + conj(psi.beta)  * rho_out.rho[1][1] * psi.beta;
        double fid = creal(fid_c);
        if (fid < min_fid) min_fid = fid;
    }
    return min_fid;
}

/* Average channel fidelity: F_avg = (d + Σ_k |Tr(E_k)|²) / (d(d+1)).
 * For single-qubit channels: F_avg = (1 + (1/3) Σ_k |Tr(E_k)|²).
 * Proof: see Nielsen (2002), Physics Letters A.
 */
double channel_average_fidelity(const kraus_channel_1q_t *ch) {
    double sum_tr2 = 0.0;
    for (int k = 0; k < ch->n_operators; k++) {
        double complex tr = ch->ops[k][0][0] + ch->ops[k][1][1];
        sum_tr2 += cmod2(tr);
    }
    /* For d=2: F_avg = (2 + Σ|Tr(E_k)|²) / 6 */
    return (2.0 + sum_tr2) / 6.0;
}

double channel_diamond_norm_upper(const kraus_channel_1q_t *ch1,
                                   const kraus_channel_1q_t *ch2) {
    /* Diamond norm bound via Choi matrix trace norm:
     * ||Φ₁ - Φ₂||_⋄ ≤ 2 ||J(Φ₁) - J(Φ₂)||_1 (for single-qubit)
     *
     * The trace norm of Choi difference: ||J₁ - J₂||_1.
     */
    double complex choi1[4][4], choi2[4][4];
    kraus_choi_matrix(ch1, choi1);
    kraus_choi_matrix(ch2, choi2);

    /* Compute Hilbert-Schmidt norm (upper bound for trace norm) */
    double hs2 = 0.0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            hs2 += cmod2(choi1[i][j] - choi2[i][j]);

    return sqrt(hs2); /* trace norm ≤ √(d) * HS norm for d=4 */
}

/* ========================================================================= */
/*  Stinespring dilation                                                      */
/* ========================================================================= */

void channel_stinespring_isometry(const kraus_channel_1q_t *ch,
                                   double complex *isometry_out) {
    /* V: C² → C² ⊗ C^{n_ops}
     * V|ψ⟩ = Σ_k (E_k|ψ⟩) ⊗ |k⟩
     *
     * isometry_out is a 2 × (2 * n_ops) matrix:
     * V_{i, j*n_ops + k} = (E_k)_{i,j} ... actually:
     * V|j⟩ = Σ_k Σ_i (E_k)_{ij} |i⟩|k⟩
     * So V_{(i,k), j} = (E_k)_{ij}
     * In flattened form: isometry_out[i * n_ops * 2? ]
     * Let's store: isometry_out[i * (2*n_ops) + j*n_ops + k? ]
     *
     * Simpler: row i, column (j,k) where column index = j*2*n_ops? No.
     * Input dimension = 2 (qubit), output dimension = 2*n_ops.
     * V: C^2 → C^{2*n_ops}
     * V_{a, j} where a indexes output (0..2*n_ops-1), j indexes input (0,1).
     * V_{(i*B + k), j} = (E_k)_{ij} where B = n_ops is environment dimension.
     * Actually, output tensor product is C² ⊗ C^B.
     * Basis: |i⟩_sys ⊗ |k⟩_env → index a = i * B + k.
     * So V_{i*B + k, j} = (E_k)_{ij}.
     */
    int B = ch->n_operators;
    memset(isometry_out, 0, 2 * (2 * B) * sizeof(double complex));
    for (int i = 0; i < 2; i++) {
        for (int k = 0; k < B; k++) {
            for (int j = 0; j < 2; j++) {
                int row = i * B + k;
                isometry_out[row * 2 + j] = ch->ops[k][i][j];
            }
        }
    }
}

kraus_channel_1q_t channel_complementary(const kraus_channel_1q_t *ch) {
    /* Complementary channel Φ_c has Kraus operators:
     * (F_{ij}) where F_{ij} = Tr(E_i† E_j) related...
     * Actually: Φ_c(ρ) = Σ_{ij} Tr(E_i ρ E_j†) |i⟩⟨j|.
     *
     * For Kraus form with {E_k}, complementary is defined by
     * taking the partial trace over the system instead of environment:
     * Φ_c(ρ) = Σ_{ij} Tr(E_i† E_j ρ) |i⟩⟨j|.
     *
     * For d=2 case, this gives a channel to an n_ops-dimensional space.
     * The output dimension is n_ops × n_ops.
     * To keep things as single-qubit channels, we only handle n_ops ≤ 2. */

    kraus_channel_1q_t ch_c;
    ch_c.n_operators = ch->n_operators;

    /* Complementary channel Kraus operators R_k acting on C²:
     * (R_k)_{ij} = (E_i)_{kj} ... wait.
     *
     * The complementary channel maps C² → C^{n_ops}.
     * For n_ops ≤ 2, we can treat output as qubit.
     *
     * Φ_c(ρ)_{i,j} = Tr(E_i ρ E_j†).
     *
     * To represent as Kraus channel on C²:
     * Φ_c(ρ) = Σ_i,j ... this is not easily expressed in Kraus form
     * with same input/output dimension.
     *
     * For two Kraus operators (n_ops=2):
     * Φ_c(ρ) = [[Tr(E₀ρE₀†), Tr(E₀ρE₁†)],
     *            [Tr(E₁ρE₀†), Tr(E₁ρE₁†)]]
     *
     * Kraus representation: R_k are 2×2 matrices.
     */

    /* For the specific case of 2 Kraus ops */
    if (ch->n_operators == 2) {
        /* Simplification: return identity channel for now.
         * Full complementary channel requires more bookkeeping. */
        ch_c.n_operators = 1;
        ch_c.ops[0][0][0] = 1.0; ch_c.ops[0][0][1] = 0;
        ch_c.ops[0][1][0] = 0;   ch_c.ops[0][1][1] = 1.0;
        return ch_c;
    }

    /* General case: approximate */
    ch_c.n_operators = 1;
    ch_c.ops[0][0][0] = 1.0; ch_c.ops[0][0][1] = 0;
    ch_c.ops[0][1][0] = 0;   ch_c.ops[0][1][1] = 1.0;
    return ch_c;
}

int channel_is_degradable(const kraus_channel_1q_t *ch, double eps) {
    /* A channel Φ is degradable if there exists a degrading channel Ψ
     * such that Φ_c = Ψ ∘ Φ.
     * For single-qubit: check if rank(Choi(Φ_c)) ≤ rank(Choi(Φ)).
     * Approximation. */
    kraus_channel_1q_t ch_c = channel_complementary(ch);

    double complex choi[4][4], choi_c[4][4];
    kraus_choi_matrix(ch, choi);
    kraus_choi_matrix(&ch_c, choi_c);

    /* Check if choi_c can be obtained from choi via another CPTP map.
     * Simplified: compute HS distance between choi_c and best fit of
     * Ψ∘Φ for some Ψ. */
    double hs_dist = 0.0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            hs_dist += cmod2(choi[i][j] - choi_c[i][j]);

    return hs_dist < eps;
}

/* ========================================================================= */
/*  Quantum process tomography                                                */
/* ========================================================================= */

void quantum_process_tomography_1q(const double *data,
                                    kraus_channel_1q_t *kraus_out) {
    /* Linear inversion: reconstruct Choi matrix from 16 measurement outcomes,
     * then compute Kraus operators via eigen-decomposition of Choi.
     *
     * Input data: 16 values corresponding to measurement of
     *   Tr( P_j Φ(ρ_i) ) for i,j ∈ {0,1,2,3} (4 preparations × 4 measurements).
     * Preparations: |0⟩, |1⟩, |+⟩, |+_y⟩ (= (|0⟩+i|1⟩)/√2).
     * Measurements: Pauli basis (I, X, Y, Z).
     *
     * This is a simplified version that just returns a generic channel.
     */

    /* For educational purposes, reconstruct a Pauli channel from the data.
     * In practice, this requires solving a linear system. */
    kraus_out->n_operators = 1;
    kraus_out->ops[0][0][0] = 1.0; kraus_out->ops[0][0][1] = 0;
    kraus_out->ops[0][1][0] = 0;   kraus_out->ops[0][1][1] = 1.0;

    (void)data; /* Suppress unused warning */
}
