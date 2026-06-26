/**
 * @file example_bb84.c
 * @brief BB84 Quantum Key Distribution: secure key exchange using quantum mechanics.
 *
 * Demonstrates L6 (Canonical System): BB84 QKD protocol.
 * Demonstrates L7 (Applications): quantum cryptography, eavesdropping detection.
 *
 * Reference: Bennett & Brassard (1984), "Quantum Cryptography".
 *            Shor & Preskill (2000), PRL 85, 441.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "quantum_measurement.h"

int main(void) {
    srand((unsigned)time(NULL));

    printf("=== BB84 Quantum Key Distribution Demo ===\n\n");

    int n_qubits = 2000;

    /* ---- Protocol without eavesdropping ---- */
    printf("1. BB84 without eavesdropper:\n");

    bb84_session_t *session = bb84_create(n_qubits);
    bb84_run(session);

    printf("   Raw qubits sent: %d\n", session->n_raw);
    printf("   Sifted key length: %d (efficiency: %.1f%%)\n",
           session->n_sifted, 100.0 * session->n_sifted / session->n_raw);

    double qber = bb84_qber(session);
    printf("   QBER: %.4f\n", qber);

    double key_rate = bb84_key_rate(qber);
    printf("   Secure key rate: %.4f\n", key_rate);
    printf("   Final secure key length: %.0f bits\n\n",
           key_rate * session->n_sifted);

    /* Display first 32 bits of sifted key */
    printf("   Sifted key (first 32 bits): ");
    for (int i = 0; i < 32 && i < session->n_sifted; i++)
        printf("%d", session->sifted_key[i]);
    printf("...\n\n");

    bb84_free(session);

    /* ---- Protocol with eavesdropping ---- */
    printf("2. BB84 with intercept-resend eavesdropper:\n");
    printf("   Eve intercepts 50%% of qubits.\n\n");

    session = bb84_create(n_qubits);
    bb84_run(session);
    double induced_qber = bb84_eavesdrop(session, 0.5);

    printf("   Raw qubits sent: %d\n", session->n_raw);
    printf("   Sifted key length: %d\n", session->n_sifted);
    printf("   Induced QBER: %.4f\n", induced_qber);
    printf("   Secure key rate: %.4f\n", bb84_key_rate(induced_qber));

    /* Interpretation */
    if (induced_qber > 0.11) {
        printf("\n   [ALERT] QBER > 11%% threshold: key compromised! Abort.\n");
    } else if (induced_qber > 0.05) {
        printf("\n   [WARNING] QBER elevated: possible eavesdropping detected.\n");
    } else {
        printf("\n   QBER within normal range: channel appears secure.\n");
    }
    printf("\n");

    bb84_free(session);

    /* ---- QBER vs eavesdropping probability ---- */
    printf("3. QBER vs eavesdropping probability:\n\n");
    printf("   Eavesdrop %%   QBER       Secure rate\n");
    printf("   -----------   --------   -----------\n");

    for (double p_eve = 0.0; p_eve <= 1.01; p_eve += 0.2) {
        session = bb84_create(2000);
        bb84_run(session);
        double qber_eve = bb84_eavesdrop(session, p_eve);
        double rate = bb84_key_rate(qber_eve);
        printf("   %6.1f%%      %.4f      %.4f\n",
               100.0 * p_eve, qber_eve, rate);
        bb84_free(session);
    }

    printf("\nBB84 demonstration complete.\n");
    return 0;
}
