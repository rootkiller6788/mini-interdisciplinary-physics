/*
 * example_cloak.c — Cylindrical Cloak Design Example
 *
 * Demonstrates transformation optics for a cylindrical invisibility cloak
 * (Pendry, Schurig, Smith 2006). Computes and prints the anisotropic
 * material parameters required at each radius within the cloak shell.
 *
 * Knowledge: L6 (Canonical System) — Cylindrical Cloak
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/metamaterial_core.h"
#include "../include/transformation_optics.h"
#include "../include/effective_medium.h"

int main(void) {
    /* Cloak design parameters */
    double R1 = 0.1;   /* Inner radius: 10 cm (hidden region) */
    double R2 = 1.0;   /* Outer radius: 1 m */
    double height = 2.0; /* Cloak height: 2 m */

    cloak_cylindrical_t cloak = make_cloak_cylindrical(R1, R2, height);

    printf("╔══════════════════════════════════════════════╗\n");
    printf("║   Cylindrical Cloak — Material Parameters    ║\n");
    printf("║   Pendry, Schurig, Smith (2006) Science 312  ║\n");
    printf("╠══════════════════════════════════════════════╣\n");
    printf("║ R1 = %.2f m (inner/hidden region)             ║\n", R1);
    printf("║ R2 = %.2f m (outer boundary)                  ║\n", R2);
    printf("║ Height = %.2f m                               ║\n", height);
    printf("╠══════════════════════════════════════════════╣\n");
    printf("║  r'(m)   │  ε_r    │  ε_φ    │  ε_z    │ n_eff ║\n");
    printf("╠══════════════════════════════════════════════╣\n");

    int n_steps = 20;
    for (int i = 0; i <= n_steps; i++) {
        double r = R1 + (R2 - R1) * i / n_steps;
        double eps_r, eps_phi, eps_z;
        cylindrical_cloak_params(r, R1, R2, &eps_r, &eps_phi, &eps_z);

        /* Effective index for TE polarization: n_eff = sqrt(μ_r·ε_z) */
        double n_eff = sqrt(eps_r * eps_z); /* ε=μ in ideal cloak */

        printf("║ %.4f   │ %.4f   │ %.4f   │ %.4f   │ %.4f  ║\n",
               r, eps_r, eps_phi, eps_z, n_eff);
    }

    printf("╠══════════════════════════════════════════════╣\n");

    /* Physical implications */
    printf("║ Physical Implications:                        ║\n");
    printf("║ • ε_r → 0 at r'=R1 → rays are guided around   ║\n");
    printf("║ • ε_φ → ∞ at r'=R1 → extreme anisotropy       ║\n");
    printf("║ • ε_φ > 1 everywhere → superluminal phase     ║\n");
    printf("║ • Requires ε=μ (Pendry condition) everywhere  ║\n");
    printf("║ • Inner region (r<R1) is perfectly hidden      ║\n");
    printf("╚══════════════════════════════════════════════╝\n");

    /* Jacobian analysis */
    printf("\n--- Jacobian Analysis ---\n");
    printf("  r=%.3f: J_rr = %.4f, J_φφ/r = %.4f\n",
           R1 + 0.1,
           cylindrical_cloak_dr(R1, R2),
           (R1 + 0.1) / (R1 + 0.1 * (R2 - R1) / R2));

    /* Coordinate transformation visualization */
    printf("\n--- Coordinate Mapping (r → r') ---\n");
    printf("  Physical r │ Virtual r'\n");
    printf("  ───────────┼───────────\n");
    for (int i = 0; i <= 10; i++) {
        double r = i * R2 / 10.0;
        double r_prime = cylindrical_cloak_radius(r, R1, R2);
        printf("  %.4f     │ %.4f\n", r, r_prime);
    }

    /* Classify the required metamaterial */
    printf("\n--- Metamaterial Classification at Mid-Shell ---\n");
    double r_mid = (R1 + R2) / 2.0;
    double er, ephi, ez;
    cylindrical_cloak_params(r_mid, R1, R2, &er, &ephi, &ez);

    complex_scalar_t eps_mid = COMPLEX_MAKE(sqrt(er * ephi), 0.0); /* geometric mean */
    complex_scalar_t mu_mid  = COMPLEX_MAKE(1.0, 0.0);
    metamaterial_class_t cls = classify_metamaterial(eps_mid, mu_mid);
    printf("  n_eff = %.4f\n", sqrt(er * ez));
    printf("  Classification: %s\n", metamaterial_class_name(cls));

    printf("\n✓ Cloak parameter calculation complete.\n");

    return 0;
}
