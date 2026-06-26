/**
 * @file quantum_channel.h
 * @brief Quantum channels: noise models, Kraus operators, channel capacities.
 *
 * Covers L2 (Core Concepts): completely positive trace-preserving (CPTP) maps,
 *   quantum operations formalism, decoherence.
 * Covers L3 (Mathematical Structures): Kraus representation, Choi-Jamiołkowski
 *   isomorphism, Stinespring dilation.
 * Covers L4 (Fundamental Laws): Holevo-Schumacher-Westmoreland theorem,
 *   quantum capacity bounds.
 * Covers L8 (Advanced Topics): entanglement-assisted capacity,
 *   degradable channels, private capacity.
 *
 * Reference: Nielsen & Chuang (2010), Chapter 8.
 *            Wilde (2013), "Quantum Information Theory".
 *            Watrous (2018), "Theory of Quantum Information".
 *
 * Courses: MIT 8.371, Caltech Ph 219, Stanford PHYSICS 470.
 */

#ifndef QUANTUM_CHANNEL_H
#define QUANTUM_CHANNEL_H

#include "quantum_state.h"
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------------- */
/*  Kraus representation of a quantum channel                                */
/* ------------------------------------------------------------------------- */

/** Maximum number of Kraus operators supported. */
#define KRAUS_MAX_OPS 8

typedef struct {
    int n_operators;                              /**< number of Kraus operators */
    double complex ops[KRAUS_MAX_OPS][2][2];      /**< Kraus operators E_k */
} kraus_channel_1q_t;

/** Check if Kraus operators are CPTP: Σ E_k† E_k = I. */
int kraus_is_cptp(const kraus_channel_1q_t *ch, double eps);

/** Apply Kraus channel to a density matrix:
 *  ρ' = Σ_k E_k ρ E_k†.
 *  Returns 0 on success. */
int kraus_apply(const kraus_channel_1q_t *ch,
                 const density_matrix_1q_t *rho_in,
                 density_matrix_1q_t *rho_out);

/** Apply Kraus channel to a pure state (returns density matrix result). */
void kraus_apply_pure(const kraus_channel_1q_t *ch,
                       const qubit_t *psi,
                       density_matrix_1q_t *rho_out);

/** Choi-Jamiołkowski matrix: J(Φ) = (Φ ⊗ I)(|Φ⁺⟩⟨Φ⁺|).
 *  For single-qubit channels, this is a 4×4 matrix.
 *  @return the Choi matrix in row-major order (16 doubles: re, im pairs). */
void kraus_choi_matrix(const kraus_channel_1q_t *ch,
                        double complex choi[4][4]);

/** Check if channel is entanglement-breaking via PPT criterion on Choi. */
int kraus_is_entanglement_breaking(const kraus_channel_1q_t *ch);

/* ------------------------------------------------------------------------- */
/*  Built-in quantum channel models                                          */
/* ------------------------------------------------------------------------- */

/** Depolarizing channel: ρ → (1-p)ρ + p/3 (XρX + YρY + ZρZ).
 *  @param p  depolarizing probability (0 ≤ p ≤ 1) */
kraus_channel_1q_t channel_depolarizing(double p);

/** Amplitude damping channel (T1 relaxation).
 *  Models energy dissipation: |0⟩⟨1| → √γ |0⟩⟨1|, |1⟩⟨1| → (1-γ)|1⟩⟨1|.
 *  @param gamma  damping probability (0 ≤ gamma ≤ 1) */
kraus_channel_1q_t channel_amplitude_damping(double gamma);

/** Phase damping channel (T2 dephasing, pure dephasing).
 *  @param lambda  dephasing probability (0 ≤ lambda ≤ 1) */
kraus_channel_1q_t channel_phase_damping(double lambda);

/** Bit-flip channel: ρ → (1-p)ρ + p XρX. */
kraus_channel_1q_t channel_bit_flip(double p);

/** Phase-flip channel: ρ → (1-p)ρ + p ZρZ. */
kraus_channel_1q_t channel_phase_flip(double p);

/** Bit-phase-flip channel: ρ → (1-p)ρ + p YρY. */
kraus_channel_1q_t channel_bit_phase_flip(double p);

/** Generalized Pauli channel with probabilities px, py, pz. */
kraus_channel_1q_t channel_pauli(double px, double py, double pz);

/** Thermal channel: generalized amplitude damping with thermal population n̄.
 *  @param n_thermal  average thermal photon number
 *  @param gamma      coupling strength */
kraus_channel_1q_t channel_thermal(double n_thermal, double gamma);

/** Erasure channel: with probability p, the state is replaced by an
 *  orthogonal "erased" flag state |e⟩. */
kraus_channel_1q_t channel_erasure(double p);

/* ------------------------------------------------------------------------- */
/*  Channel capacities                                                       */
/* ------------------------------------------------------------------------- */

/** Holevo information of an ensemble {(p_i, ρ_i)}.
 *  χ = S(Σ p_i ρ_i) - Σ p_i S(ρ_i).
 *  @param probs     probabilities (length n)
 *  @param states    density matrices (length n)
 *  @param n         number of states
 *  @return Holevo information in bits */
double holevo_information(const double *probs,
                           const density_matrix_1q_t *states,
                           int n);

/** Classical capacity of a quantum channel:
 *  C(Φ) = lim_{n→∞} (1/n) max χ({p_i, Φ^{⊗n}(ρ_i)}).
 *  For single use, this computes an upper bound via the HSW theorem.
 *  @return lower bound on classical capacity */
double channel_classical_capacity_lower(const kraus_channel_1q_t *ch);

/** Quantum capacity lower bound (coherent information):
 *  Q(1)(Φ) = max_ρ [S(Φ(ρ)) - S((Φ⊗I)(|ψ_ρ⟩⟨ψ_ρ|))].
 *  For single-qubit channels using maximally mixed input. */
double channel_quantum_capacity_lower(const kraus_channel_1q_t *ch);

/** Entanglement-assisted classical capacity:
 *  CE(Φ) = max_ρ I(ρ, Φ) where I is the quantum mutual information. */
double channel_entanglement_assisted_capacity(const kraus_channel_1q_t *ch);

/** Channel fidelity: F(Φ) = min_|ψ⟩ F(|ψ⟩, Φ(|ψ⟩⟨ψ|)).
 *  The minimum fidelity over all pure input states.
 *  Approximated via sampling. */
double channel_minimum_fidelity(const kraus_channel_1q_t *ch, int n_samples);

/** Average channel fidelity: F̄ = ∫ F(|ψ⟩, Φ(|ψ⟩⟨ψ|)) dψ.
 *  Closed form via entanglement fidelity. */
double channel_average_fidelity(const kraus_channel_1q_t *ch);

/** Channel distinguishability (diamond norm bound).
 *  Upper bound via trace norm of Choi matrix. */
double channel_diamond_norm_upper(const kraus_channel_1q_t *ch1,
                                   const kraus_channel_1q_t *ch2);

/* ------------------------------------------------------------------------- */
/*  Stinespring dilation                                                      */
/* ------------------------------------------------------------------------- */

/** Find the Stinespring isometry V for a Kraus channel.
 *  The channel can be implemented as: ρ → Tr_env (V ρ V†).
 *  @param isometry_out  2×(2*n_ops) matrix representing V: C² → C²⊗C^{n_ops}
 *                        isometry_out[i*2*n_ops + j] = V_{ij} */
void channel_stinespring_isometry(const kraus_channel_1q_t *ch,
                                   double complex *isometry_out);

/** Complementary channel: Φ^c(ρ) = Tr_sys (V ρ V†).
 *  The channel to the environment. */
kraus_channel_1q_t channel_complementary(const kraus_channel_1q_t *ch);

/** Check if channel is degradable (complementary channel factors through
 *  the original channel). Approximate check for single-qubit channels. */
int channel_is_degradable(const kraus_channel_1q_t *ch, double eps);

/* ------------------------------------------------------------------------- */
/*  Quantum process tomography (basic)                                       */
/* ------------------------------------------------------------------------- */

/** Linear inversion process tomography for single-qubit channels.
 *  Requires 4² = 16 measurement outcomes (preparation in {|0⟩,|1⟩,|+⟩,|+_y⟩}
 *  and measurement in Pauli bases).
 *  @param data  16×4 matrix of measurement probabilities
 *  @param kraus_out  reconstructed Kraus operators */
void quantum_process_tomography_1q(const double *data,
                                    kraus_channel_1q_t *kraus_out);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_CHANNEL_H */
