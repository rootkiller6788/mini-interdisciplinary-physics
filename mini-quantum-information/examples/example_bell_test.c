/**
 * @file example_bell_test.c
 * @brief Bell-CHSH inequality test: demonstrating quantum non-locality.
 *
 * Demonstrates L2 (Core Concepts): entanglement, Bell non-locality.
 * Demonstrates L6 (Canonical System): CHSH inequality violation.
 *
 * Reference: Clauser, Horne, Shimony, Holt (1969), PRL 23, 880.
 *            Aspect, Grangier, Roger (1982), PRL 49, 91.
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

    printf("=== CHSH Bell Inequality Test ===\n\n");

    double a = 0.0;
    double ap = M_PI / 2.0;
    double b = M_PI / 4.0;
    double bp = 3.0 * M_PI / 4.0;

    printf("Measurement settings (optimal for Bell states):\n");
    printf("  Alice: a = %.2f, a' = %.2f\n", a, ap);
    printf("  Bob:   b = %.2f, b' = %.2f\n\n", b, bp);

    /* ---- Test with Bell state |Φ+> ---- */
    state_vector_t *phi_plus = sv_bell_phi_plus();
    double S_phi = chsh_s_value(phi_plus, a, ap, b, bp);
    printf("1. Bell state |Phi+>:\n");
    printf("   CHSH S-value = %.6f\n", S_phi);
    printf("   Classical bound: S <= 2.0\n");
    printf("   Tsirelson bound: S <= 2*sqrt(2) = %.6f\n",
           chsh_tsirelson_bound());
    printf("   Violation: %s\n\n",
           (S_phi > 2.0) ? "YES (quantum!)" : "NO (classical)");
    sv_free(phi_plus);

    /* ---- Test with Bell state |Psi-> ---- */
    state_vector_t *psi_minus = sv_bell_psi_minus();
    double S_psi = chsh_s_value(psi_minus, a, ap, b, bp);
    printf("2. Bell state |Psi->:\n");
    printf("   CHSH S-value = %.6f\n", S_psi);
    printf("   Violation: %s\n\n",
           (S_psi > 2.0) ? "YES (quantum!)" : "NO (classical)");
    sv_free(psi_minus);

    /* ---- Test with separable state |00> ---- */
    state_vector_t *sep = sv_create(2);
    sep->amplitudes[0] = 1.0;  /* |00> */
    double S_sep = chsh_s_value(sep, a, ap, b, bp);
    printf("3. Separable state |00>:\n");
    printf("   CHSH S-value = %.6f\n", S_sep);
    printf("   Violation: %s\n\n",
           (S_sep > 2.0) ? "YES (quantum!)" : "NO (classical)");
    sv_free(sep);

    /* ---- Scan over measurement angles ---- */
    printf("4. CHSH landscape for |Phi+> (varying Bob's b'):\n\n");
    printf("   b' (deg)   E(a,b)    E(a,b')   E(a',b)   E(a',b')   S\n");
    printf("   --------   ------    ------    ------    ------    ------\n");

    phi_plus = sv_bell_phi_plus();
    for (int deg = 0; deg <= 180; deg += 15) {
        double bp_scan = deg * M_PI / 180.0;
        double E_ab  = chsh_correlation(phi_plus, a, b);
        double E_abp = chsh_correlation(phi_plus, a, bp_scan);
        double E_apb = chsh_correlation(phi_plus, ap, b);
        double E_apbp = chsh_correlation(phi_plus, ap, bp_scan);
        double S_scan = fabs(E_ab - E_abp) + fabs(E_apb + E_apbp);

        printf("   %6.0f      %+.3f    %+.3f    %+.3f    %+.3f    %.3f\n",
               (double)deg, E_ab, E_abp, E_apb, E_apbp, S_scan);
    }
    sv_free(phi_plus);

    printf("\n=== Summary ===\n");
    printf("Local realism (Einstein-Podolsky-Rosen):  S <= 2\n");
    printf("Quantum mechanics:                        S <= 2*sqrt(2) = %.6f\n",
           chsh_tsirelson_bound());
    printf("Quantum mechanics predicts and experiments confirm S > 2,\n");
    printf("ruling out local hidden variable theories.\n\n");

    return 0;
}
