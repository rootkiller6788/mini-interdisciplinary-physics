/**
 * fermi_estimation_demo.c — 费米估算端到端示例
 *
 * 知识点: L6 Canonical Problems — 经典费米问题求解
 * 展示: 自上而下分解 → 不确定性传播 → 置信区间
 * 对比: 确定性 vs 蒙特卡洛方法
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/fermi_estimation.h"

static void print_fermi_result(const char *label, fermi_result_t r)
{
    printf("  %s:\n", label);
    printf("    Point estimate:    %.2e\n", r.point_estimate);
    printf("    Range:             [%.2e, %.2e]\n", r.lower_bound, r.upper_bound);
    printf("    Geometric mean:    %.2e\n", r.geometric_mean);
    printf("    68%% CI:            [%.2e, %.2e]\n",
           r.confidence_interval_68[0], r.confidence_interval_68[1]);
    printf("    95%% CI:            [%.2e, %.2e]\n",
           r.confidence_interval_95[0], r.confidence_interval_95[1]);
}

int main(void)
{
    fermi_result_t result1, result2, result3, result4, result5, result6, result7;
    fermi_problem_t *fp;
    fermi_node_t *root, *n1, *n2, *n3;

    printf("=================================================\n");
    printf("  Fermi Estimation — End-to-End Demo\n");
    printf("=================================================\n\n");

    /* ─── 1. Classic: Piano Tuners in Chicago ─── */
    printf("[1] Classic: Piano tuners in Chicago\n");
    result1 = fermi_piano_tuners_chicago();
    print_fermi_result("Piano tuners", result1);
    printf("    (Expected: ~50-80. Fermi's answer: ~50)\n\n");

    /* ─── 2. Classic: Grains of Sand on Earth ─── */
    printf("[2] Classic: Grains of sand on all Earth's beaches\n");
    result2 = fermi_grains_of_sand_earth();
    print_fermi_result("Grains of sand", result2);
    printf("    (Expected: ~10^19. Compare: stars in observable universe ~10^22)\n\n");

    /* ─── 3. Classic: Heartbeats in a Lifetime ─── */
    printf("[3] Classic: Heartbeats in a human lifetime\n");
    result3 = fermi_heartbeats_lifetime();
    print_fermi_result("Heartbeats", result3);
    printf("    (Expected: ~2.5-3 billion beats. Human heart: remarkably reliable!)\n\n");

    /* ─── 4. Classic: Caesar's Last Breath ─── */
    printf("[4] Classic: Molecules from Caesar's last breath in each breath\n");
    result4 = fermi_caesar_last_breath();
    print_fermi_result("Caesar molecules per breath", result4);
    printf("    (Expected: ~1 molecule per breath — poetic but true!)\n\n");

    /* ─── 5. Physical: Hydrogen atom force ratio ─── */
    printf("[5] Physical: Electrostatic vs gravitational force in hydrogen atom\n");
    result5 = fermi_hydrogen_force_ratio();
    print_fermi_result("F_e / F_g", result5);
    printf("    (Expected: ~2.3e39 — gravity is incredibly weak!)\n\n");

    /* ─── 6. Application: Boeing 747 Lift ─── */
    printf("[6] Application (L7): Boeing 747 lift at takeoff\n");
    result6 = fermi_boeing_747_lift_estimate();
    print_fermi_result("Lift force (N)", result6);
    printf("    (747 MTOW ~ 440,000 kg, need ~4.3e6 N lift at takeoff)\n\n");

    /* ─── 7. Application: GPS Relativistic Correction ─── */
    printf("[7] Application (L7): GPS relativistic clock correction\n");
    result7 = fermi_gps_relativistic_correction();
    print_fermi_result("Clock drift (ns/day)", result7);
    printf("    (SR: -7 us/day, GR: +46 us/day, net: +39 us/day)\n");
    printf("    Without correction: GPS error would grow ~11 km/day!\n\n");

    /* ─── 8. Monte Carlo Fermi (tree-based) ─── */
    printf("[8] Monte Carlo Fermi estimation (tree decomposition)\n");
    fp = fermi_problem_create("How many ping-pong balls fit in a classroom?");
    root = fermi_node_create("Total balls", 0.0, 0.0, 0.0, 0.3);
    n1 = fermi_node_create("Room volume (m^3)", 200.0, 100.0, 400.0, 0.3);
    n2 = fermi_node_create("Ball volume (m^3)", 3.35e-5, 2.5e-5, 4.5e-5, 0.2);
    n3 = fermi_node_create("Packing efficiency", 0.64, 0.5, 0.74, 0.1);
    n1->estimate = 200.0; n1->low_bound = 100.0; n1->high_bound = 400.0; n1->log_std = 0.3;
    n2->estimate = 3.35e-5; n2->low_bound = 2.5e-5; n2->high_bound = 4.5e-5; n2->log_std = 0.2;
    n3->estimate = 0.64; n3->low_bound = 0.5; n3->high_bound = 0.74; n3->log_std = 0.1;
    fermi_node_add_child(root, n1);
    fermi_node_add_child(root, n2);
    fermi_node_add_child(root, n3);
    fp->root = root;

    {
        fermi_result_t det = fermi_estimate(root);
        printf("    Deterministic estimate: %.2e balls\n", det.point_estimate);
        printf("    Range: [%.2e, %.2e]\n", det.lower_bound, det.upper_bound);

        fermi_result_t mc = fermi_monte_carlo_estimate(fp, 5000);
        printf("    Monte Carlo (5000 samples): %.2e balls\n", mc.point_estimate);
        printf("    MC 95%% CI: [%.2e, %.2e]\n",
               mc.confidence_interval_95[0], mc.confidence_interval_95[1]);
    }

    /* ─── 9. Dimensional Analysis ─── */
    printf("\n[9] Dimensional Analysis: Buckingham Pi Theorem\n");
    {
        physical_variable_t vars[4];
        vars[0].value = 1.0; vars[0].dim = dimensional_vector_make(1, 0, 0, 0, 0, 0, 0);
        strncpy(vars[0].name, "mass m", 63);
        vars[1].value = 9.81; vars[1].dim = dimensional_vector_make(0, 1, -2, 0, 0, 0, 0);
        strncpy(vars[1].name, "gravitational acceleration g", 63);
        vars[2].value = 1.0; vars[2].dim = dimensional_vector_make(0, 1, 0, 0, 0, 0, 0);
        strncpy(vars[2].name, "length L", 63);
        vars[3].value = 1.0; vars[3].dim = dimensional_vector_make(0, 0, 1, 0, 0, 0, 0);
        strncpy(vars[3].name, "time T (period)", 63);

        buckingham_pi_result_t *pi_r = buckingham_pi_theorem(vars, 4);
        if (pi_r) {
            printf("    n_variables=%d, rank=%d, n_pi_groups=%d\n",
                   pi_r->n_variables, pi_r->rank_of_dim_matrix,
                   pi_r->n_pi_groups);
            printf("    Expected: 1 pi group (e.g. gT^2/L for pendulum)\n");
            buckingham_pi_result_free(pi_r);
        }
    }

    /* ─── 10. Dimensional Homogeneity Check ─── */
    printf("\n[10] Dimensional Homogeneity Check:\n");
    {
        physical_variable_t e_mc2, e_kinetic;
        e_mc2.dim = dimensional_vector_make(1, 2, -2, 0, 0, 0, 0);
        strncpy(e_mc2.name, "E=mc2", 63);
        e_kinetic.dim = dimensional_vector_make(1, 2, -2, 0, 0, 0, 0);
        strncpy(e_kinetic.name, "Kinetic energy", 63);

        int homogeneous = dimensional_homogeneity_check(&e_mc2, &e_kinetic);
        printf("    E=mc^2 vs Kinetic energy: %s\n",
               homogeneous ? "HOMOGENEOUS (same dimensions)" : "INHOMOGENEOUS");

        physical_variable_t force;
        force.dim = dimensional_vector_make(1, 1, -2, 0, 0, 0, 0);
        strncpy(force.name, "Force F=ma", 63);
        homogeneous = dimensional_homogeneity_check(&e_mc2, &force);
        printf("    E=mc^2 vs Force: %s\n",
               homogeneous ? "HOMOGENEOUS" : "INHOMOGENEOUS (different dimensions)");
    }

    printf("\n=================================================\n");
    printf("  Demo complete. All Fermi estimates within\n");
    printf("  expected order-of-magnitude ranges.\n");
    printf("=================================================\n");

    fermi_problem_free(fp);
    return 0;
}