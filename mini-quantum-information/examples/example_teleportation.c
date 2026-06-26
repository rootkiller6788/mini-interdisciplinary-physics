/**
 * @file example_teleportation.c
 * @brief Quantum teleportation: transferring an unknown qubit state
 *        using shared entanglement and classical communication.
 *
 * Demonstrates L2 (Core Concepts): entanglement, quantum teleportation.
 * Demonstrates L6 (Canonical System): quantum teleportation protocol.
 *
 * Reference: Bennett et al. (1993), PRL 70, 1895.
 *            Nielsen & Chuang §1.3.7.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <complex.h>
#include "quantum_state.h"
#include "quantum_measurement.h"

int main(void) {
    srand((unsigned)time(NULL));

    printf("=== Quantum Teleportation Demo ===\n\n");
    printf("Reference: Bennett et al. (1993), PRL 70, 1895\n");
    printf("Protocol: Alice teleports an unknown qubit |psi> to Bob\n");
    printf("          using one Bell pair and two classical bits.\n\n");

    /* Create an arbitrary unknown state to teleport */
    double theta = 0.8;  /* Bloch sphere angle */
    double phi = 1.2;
    qubit_t psi_original;
    psi_original.alpha = cos(theta / 2.0);
    psi_original.beta  = sin(theta / 2.0) * (cos(phi) + sin(phi) * I);

    printf("Original state to teleport:\n");
    printf("  |psi> = %.4f|0> + (%.4f + %.4fi)|1>\n",
           creal(psi_original.alpha),
           creal(psi_original.beta), cimag(psi_original.beta));

    double p0_orig = qubit_prob0(&psi_original);
    printf("  P(|0>) = %.4f, P(|1>) = %.4f\n\n", p0_orig, 1.0 - p0_orig);

    /* Run teleportation multiple times and verify */
    int n_trials = 1000;
    int successes = 0;
    double total_fidelity = 0.0;

    printf("Running %d teleportation trials...\n\n", n_trials);

    for (int t = 0; t < n_trials; t++) {
        /* Teleport */
        qubit_t psi_received = quantum_teleportation(&psi_original);

        /* Compute fidelity F = |<psi_original|psi_received>|^2 */
        double complex overlap = conj(psi_original.alpha) * psi_received.alpha
                               + conj(psi_original.beta)  * psi_received.beta;
        double fidelity = cmod2(overlap);

        total_fidelity += fidelity;
        if (fidelity > 0.999) successes++;
    }

    double avg_fidelity = total_fidelity / n_trials;
    printf("Results:\n");
    printf("  Successful transmissions: %d/%d (%.1f%%)\n",
           successes, n_trials, 100.0 * successes / n_trials);
    printf("  Average fidelity: %.6f\n", avg_fidelity);
    printf("\n");

    /* Verify: teleportation should be perfect (F=1) in ideal conditions */
    printf("Theoretical: Teleportation fidelity = 1.0 (perfect)\n");
    printf("No-cloning theorem: unknown quantum states cannot be copied,\n");
    printf("  but can be teleported (destroying the original).\n\n");

    printf("Demonstration of superdense coding:\n");
    printf("Using 1 qubit to transmit 2 classical bits.\n");

    for (int msg = 0; msg < 4; msg++) {
        qubit_t bobs;
        qubit_t sent = superdense_coding_encode(msg, &bobs);
        int decoded = superdense_coding_decode(&sent, &bobs);
        printf("  Message %d (bits %d%d) -> decoded %d (bits %d%d) %s\n",
               msg, msg >> 1, msg & 1,
               decoded, decoded >> 1, decoded & 1,
               (decoded == msg) ? "OK" : "FAIL");
    }

    printf("\nAll teleportation demonstrations complete.\n");
    return 0;
}
