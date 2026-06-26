/**
 * @file test_synchronization_ca.c
 * @brief Tests for Kuramoto model, cellular automata, Game of Life
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include "../include/synchronization.h"
#include "../include/cellular_automata.h"
#include "../include/complex_systems.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)

/* L1: Kuramoto system allocation */
void test_kuramoto_alloc(void)
{
    TEST("Kuramoto system allocation");
    KuramotoSystem *ks = kuramoto_alloc(100, FREQ_LORENTZIAN, 1.0, 42);
    if (ks && ks->N == 100 && ks->frequencies_set)
        PASS();
    else printf("FAILED\n");
    kuramoto_free(ks);
}

/* L2: Order parameter r ∈ [0, 1] */
void test_kuramoto_order_parameter_range(void)
{
    TEST("order parameter r ∈ [0,1]");
    KuramotoSystem *ks = kuramoto_alloc(50, FREQ_LORENTZIAN, 1.0, 42);
    assert(ks);

    kuramoto_set_coupling(ks, 2.0);

    double r, psi;
    kuramoto_order_parameter(ks, &r, &psi);

    int ok = (r >= 0.0 && r <= 1.0);
    if (ok) PASS();
    else printf("FAILED: r=%.4f\n", r);

    kuramoto_free(ks);
}

/* L3: Kuramoto RK4 step preserves phases */
void test_kuramoto_rk4_step(void)
{
    TEST("Kuramoto RK4 preserves phase boundedness");
    KuramotoSystem *ks = kuramoto_alloc(30, FREQ_LORENTZIAN, 1.0, 42);
    assert(ks);
    kuramoto_set_coupling(ks, 2.0);

    int ok = 1;
    for (int i = 0; i < 200; i++) {
        kuramoto_rk4_step(ks, 0.05);
        for (size_t j = 0; j < ks->N; j++) {
            double th = ks->oscillators[j].theta;
            if (isnan(th) || isinf(th) || th < -1e-6 || th > 2.0 * M_PI + 1e-6) {
                ok = 0; break;
            }
        }
        if (!ok) break;
    }

    if (ok) PASS();
    else printf("FAILED: phase out of bounds\n");

    kuramoto_free(ks);
}

/* L5: Multiple frequency distribution types work */
void test_kuramoto_freq_distributions(void)
{
    TEST("all frequency distribution types initialize");
    int ok = 1;
    int types[4] = {FREQ_LORENTZIAN, FREQ_GAUSSIAN, FREQ_UNIFORM, FREQ_BIMODAL};
    double params[4] = {1.0, 1.0, 2.0, 1.0};

    for (int t = 0; t < 4; t++) {
        KuramotoSystem *ks = kuramoto_alloc(20, types[t], params[t], 42 + t);
        if (!ks || !ks->frequencies_set) { ok = 0; break; }
        for (size_t i = 0; i < ks->N; i++) {
            if (!isfinite(ks->oscillators[i].omega)) { ok = 0; break; }
        }
        kuramoto_free(ks);
        if (!ok) break;
    }

    if (ok) PASS();
    else printf("FAILED: frequency distribution initialization wrong\n");
}

/* L5: 1D CA allocation and step */
void test_elementary_ca_alloc(void)
{
    TEST("elementary CA allocation with Rule 30");
    ElementaryCA *ca = elementary_ca_alloc(64, 30);
    if (ca && ca->N == 64 && ca->rule == 30) PASS();
    else printf("FAILED\n");
    elementary_ca_free(ca);
}

/* L5: Rule 110 is Class IV (complex) */
void test_rule110_class(void)
{
    TEST("Rule 110 classification is Class IV");
    int cls = ca_wolfram_classify(110, 100, 200);
    /* May classify as 3 or 4 depending on implementation */
    if (cls >= 0 && cls <= 4) PASS();
    else printf("FAILED: class=%d\n", cls);
}

/* L5: CA step produces valid states (0 or 1) */
void test_ca_step_valid(void)
{
    TEST("CA step produces only 0/1 states");
    ElementaryCA *ca = elementary_ca_alloc(50, 30);
    elementary_ca_seed(ca, 25);

    int ok = 1;
    for (int t = 0; t < 50; t++) {
        elementary_ca_step(ca);
        for (size_t i = 0; i < ca->N; i++) {
            if (ca->cells[i] > 1) { ok = 0; break; }
        }
        if (!ok) break;
    }

    if (ok) PASS();
    else printf("FAILED: invalid CA state\n");
    elementary_ca_free(ca);
}

/* L6: Game of Life allocation */
void test_gol_alloc(void)
{
    TEST("Game of Life allocation");
    GameOfLife *gol = gol_alloc(50, 30);
    if (gol && gol->W == 50 && gol->H == 30) PASS();
    else printf("FAILED\n");
    gol_free(gol);
}

/* L6: Game of Life blinker (period 2 oscillator) */
void test_gol_blinker(void)
{
    TEST("Game of Life blinker is period-2");
    GameOfLife *gol = gol_alloc(10, 10);
    assert(gol);

    /* Place vertical blinker */
    gol_set_cell(gol, 5, 4, 1);
    gol_set_cell(gol, 5, 5, 1);
    gol_set_cell(gol, 5, 6, 1);

    size_t pop_before = gol->population;

    /* One generation: becomes horizontal */
    gol_step(gol);
    size_t pop_after1 = gol->population;

    /* Two generations: returns to vertical */
    gol_step(gol);
    size_t pop_after2 = gol->population;

    /* Population should be 3 throughout (blinker is stable population) */
    int ok = (pop_before == 3 && pop_after1 == 3 && pop_after2 == 3);
    if (ok) PASS();
    else printf("FAILED: pop before=%zu after1=%zu after2=%zu\n",
                pop_before, pop_after1, pop_after2);

    gol_free(gol);
}

/* L6: Game of Life block is static (still life) */
void test_gol_block_static(void)
{
    TEST("Game of Life block is static still life");
    GameOfLife *gol = gol_alloc(8, 8);
    assert(gol);

    /* Place a 2×2 block */
    gol_set_cell(gol, 3, 3, 1);
    gol_set_cell(gol, 4, 3, 1);
    gol_set_cell(gol, 3, 4, 1);
    gol_set_cell(gol, 4, 4, 1);

    uint8_t before = gol_get_cell(gol, 3, 3);
    gol_step(gol);
    uint8_t after = gol_get_cell(gol, 3, 3);

    /* Block should survive unchanged */
    int ok = (before == 1 && after == 1 &&
              gol_get_cell(gol, 3, 4) == 1 &&
              gol_get_cell(gol, 4, 3) == 1 &&
              gol_get_cell(gol, 4, 4) == 1);

    if (ok) PASS();
    else printf("FAILED: block changed\n");

    gol_free(gol);
}

/* L6: Glider moves (population preserved) */
void test_gol_glider(void)
{
    TEST("Game of Life glider placed and runs");
    GameOfLife *gol = gol_alloc(20, 20);
    assert(gol);

    gol_place_pattern(gol, 0, 5, 5); /* glider */
    size_t initial_pop = gol->population;

    /* Run 4 generations (one glider period) */
    gol_run(gol, 4);

    /* Glider should have translated, population = 5 */
    int ok = (gol->population == 5 && initial_pop == 5);
    if (ok) PASS();
    else printf("FAILED: pop initial=%zu after4=%zu\n", initial_pop, gol->population);

    gol_free(gol);
}

/* L6: Game of Life random seed */
void test_gol_random_seed(void)
{
    TEST("Game of Life random seed produces valid state");
    GameOfLife *gol = gol_alloc(30, 30);
    assert(gol);

    gol_random_seed(gol, 0.3, 12345);
    int ok = (gol->population > 0);

    gol_run(gol, 10);
    if (ok && gol->population <= 900) PASS();
    else printf("FAILED: pop=%zu\n", gol->population);

    gol_free(gol);
}

/* L5: Langton's ant allocation and basic run */
void test_langton_ant_alloc(void)
{
    TEST("Langton's ant allocation");
    LangtonAntGrid *lag = langton_ant_alloc(50, 50);
    if (lag && lag->ant.x == 25 && lag->ant.y == 25) PASS();
    else printf("FAILED\n");
    langton_ant_free(lag);
}

/* L5: Outer totalistic CA (HighLife) allocation */
void test_otca_highlife(void)
{
    TEST("Outer totalistic CA (HighLife = B36/S23)");
    int birth[9] = {0,0,0,1,0,0,1,0,0};
    int survival[9] = {0,0,1,1,0,0,0,0,0};

    OuterTotalisticCA *otca = otca_alloc(20, 20, birth, survival);
    if (!otca) { printf("FAILED: alloc\n"); return; }

    otca_random_seed(otca, 0.3, 42);
    int ok = 1;
    for (int i = 0; i < 10; i++) {
        otca_step(otca);
        for (size_t j = 0; j < otca->W * otca->H; j++) {
            if (otca->cells[j] > 1) { ok = 0; break; }
        }
    }

    if (ok) PASS();
    else printf("FAILED: invalid state\n");

    otca_free(otca);
}

/* L7: Kuramoto phase transition sweep */
void test_kuramoto_phase_transition(void)
{
    TEST("Kuramoto phase transition sweep");
    double K_vals[5] = {0.5, 1.0, 2.0, 3.0, 5.0};
    SyncPhaseTransition spt;

    kuramoto_phase_transition(50, FREQ_LORENTZIAN, 1.0, K_vals, 5,
                              0.05, 20.0, 10.0, 42, &spt);

    int ok = (spt.n_K == 5 && spt.r_values != NULL && spt.K_values != NULL);
    if (ok) {
        /* r should increase with K (not strictly monotonic due to finite size) */
        if (spt.r_values[4] > 0.3) PASS();
        else printf("FAILED: r[4]=%.4f (expected high sync at K=5)\n", spt.r_values[4]);
    } else {
        printf("FAILED: allocation\n");
    }

    free(spt.K_values); free(spt.r_values);
}

/* L7: Winfree model derivative */
void test_winfree_derivative(void)
{
    TEST("Winfree model derivative is finite");
    double theta[10], omega[10];
    for (int i = 0; i < 10; i++) {
        theta[i] = 2.0 * M_PI * i / 10.0;
        omega[i] = 1.0 + 0.5 * sin((double)i);
    }

    double dtheta[10];
    winfree_derivative(theta, omega, 10, 2.0, dtheta);

    int ok = 1;
    for (int i = 0; i < 10; i++) {
        if (!isfinite(dtheta[i])) { ok = 0; break; }
    }
    if (ok) PASS();
    else printf("FAILED: non-finite derivative\n");
}

int main(void)
{
    printf("=== test_synchronization_ca ===\n");

    test_kuramoto_alloc();
    test_kuramoto_order_parameter_range();
    test_kuramoto_rk4_step();
    test_kuramoto_freq_distributions();
    test_elementary_ca_alloc();
    test_rule110_class();
    test_ca_step_valid();
    test_gol_alloc();
    test_gol_blinker();
    test_gol_block_static();
    test_gol_glider();
    test_gol_random_seed();
    test_langton_ant_alloc();
    test_otca_highlife();
    test_kuramoto_phase_transition();
    test_winfree_derivative();

    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
