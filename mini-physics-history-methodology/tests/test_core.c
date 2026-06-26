/**
 * test_core.c — Core unit tests for physics history & methodology
 * Covers: physics_history, paradigm_model, scientific_methodology
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "../include/physics_history.h"
#include "../include/paradigm_model.h"
#include "../include/scientific_methodology.h"

static int passed = 0;
static int failed = 0;

#define TEST(n) printf("  TEST: %s ... ", n)
#define PASS() do { printf("PASS\n"); passed++; } while(0)
#define CHECK(cond, msg) do { \
    if (!(cond)) { printf("FAIL: %s\n", msg); failed++; } \
    else { printf("PASS\n"); passed++; } \
} while(0)
#define CHECK_EQ(a,b,msg) do { \
    if ((a)!=(b)){printf("FAIL: %s (%d!=%d)\n",msg,(int)(a),(int)(b));failed++;} \
    else{printf("PASS\n");passed++;}}while(0)
#define CHECK_NEAR(a,b,tol,msg) do { \
    if(fabs((a)-(b))>(tol)){printf("FAIL: %s (%g!=%g)\n",msg,(a),(b));failed++;} \
    else{printf("PASS\n");passed++;}}while(0)

static void test_timeline(void)
{
    physics_timeline_t t;
    TEST("timeline_init"); timeline_init(&t);
    CHECK_EQ(t.num_physicists, 0, "zero physicists");
    CHECK_EQ(t.num_discoveries, 0, "zero discoveries");

    TEST("timeline_build_default");
    timeline_build_default(&t);
    CHECK(t.num_physicists >= 30, ">=30 physicists");
    CHECK(t.num_discoveries >= 25, ">=25 discoveries");
    CHECK(t.num_paradigms >= 8, ">=8 paradigms");

    TEST("timeline_count_epoch classical");
    CHECK(timeline_count_epoch(&t, PHYS_EPOCH_CLASSICAL) >= 7, ">=7 classical");

    TEST("timeline_find_paradigm_for_year 1750");
    int idx = timeline_find_paradigm_for_year(&t, 1750);
    CHECK(idx >= 0, "paradigm found");
    CHECK(strstr(t.paradigms[idx].name, "Newtonian") != NULL, "Newtonian era");

    timeline_free(&t);
}

static void test_kuhn(void)
{
    paradigm_t p1, p2;
    int ids1[] = {0,1,2,-1}, ids2[] = {2,3,4,-1};
    TEST("paradigm_init");
    paradigm_init(&p1, "Alpha", 1900, 2000, ids1, 3, "determinism");
    CHECK_EQ(p1.num_anomalies, 0, "zero anomalies");
    CHECK_NEAR(p1.crisis_level, 0.0, 1e-9, "zero crisis");

    TEST("paradigm_add_anomaly");
    paradigm_add_anomaly(&p1); paradigm_add_anomaly(&p1);
    CHECK_EQ(p1.num_anomalies, 2, "two anomalies");

    TEST("paradigm_update_crisis");
    paradigm_update_crisis(&p1, 1950);
    CHECK(p1.crisis_level > 0.0, "crisis > 0");

    TEST("compute_kuhnian_exemplar_similarity");
    paradigm_init(&p2, "Beta", 2000, 0, ids2, 3, "probability");
    double sim = compute_kuhnian_exemplar_similarity(&p1, &p2);
    CHECK(sim >= 0.0 && sim <= 1.0, "sim in [0,1]");
    CHECK(sim > 0.0, "some similarity");

    TEST("compute_incommensurability_index");
    double incomm = compute_incommensurability_index(sim);
    CHECK_NEAR(incomm, 1.0-sim, 1e-9, "incomm = 1-sim");
}

static void test_shift(void)
{
    TEST("paradigm_shift_likelihood low");
    double lik = compute_paradigm_shift_likelihood(0.2, 0.3, 10.0, 0.5);
    CHECK(lik < 0.2, "low crisis = low likelihood");

    TEST("paradigm_shift_likelihood high");
    lik = compute_paradigm_shift_likelihood(0.9, 0.9, 10.0, 0.5);
    CHECK(lik > 0.8, "high crisis = high likelihood");
}

static void test_methodology(void)
{
    hypothesis_t h; experiment_t e;

    TEST("inductive_inference");
    double data[] = {1.0,2.0,2.0,4.0,3.0,6.0};
    h = inductive_inference(data, 6, 3);
    CHECK(h.is_falsifiable, "falsifiable");

    TEST("popper_falsifiability_test");
    memset(&h,0,sizeof(h)); h.is_falsifiable=1; h.num_predictions=3;
    memset(&e,0,sizeof(e)); e.p_value=0.01;
    CHECK_EQ(popper_falsifiability_test(&h,&e,0.05), 1, "passes");

    TEST("popper_demarcation");
    hypothesis_t s; memset(&s,0,sizeof(s)); s.is_falsifiable=1; s.num_predictions=5;
    CHECK_EQ(popper_demarcation_criterion(&s), 1, "science");
    hypothesis_t ns; memset(&ns,0,sizeof(ns)); ns.is_falsifiable=0;
    CHECK_EQ(popper_demarcation_criterion(&ns), 0, "non-science");

    TEST("occam_razor_score_raw");
    double sc = occam_razor_score_raw(2, log(0.9), 100);
    CHECK(sc < 0.0, "penalizes complexity");

    TEST("cohens_d");
    CHECK_NEAR(cohens_d(5.0, 3.0, 2.0), 1.0, 1e-9, "d=1.0");

    TEST("popper_verisimilitude all true");
    CHECK(popper_verisimilitude(10,0,10) > 0.7, "high vs");

    TEST("popper_verisimilitude equal");
    CHECK_NEAR(popper_verisimilitude(5,5,10), 0.5, 0.1, "equal");

    TEST("reproducibility_crisis_index");
    experiment_t exps[3]; memset(exps,0,sizeof(exps));
    exps[0].p_value=0.01; exps[0].is_reproduced=1;
    exps[1].p_value=0.04; exps[1].is_reproduced=1;
    exps[2].p_value=0.03; exps[2].is_reproduced=1;
    CHECK(reproducibility_crisis_index(exps,3) > 0.5, "high repro");

    TEST("compute_p_value z=0");
    CHECK_NEAR(compute_p_value(0.0,0.0,1.0,100,1), 1.0, 0.05, "p~1");

    TEST("compute_p_value z=2");
    double p = compute_p_value(0.2,0.0,1.0,100,1);
    CHECK(p < 0.1, "small p");
}

static void test_duhem(void)
{
    theory_t t; hypothesis_t aux[2]; experiment_t e;
    memset(&t,0,sizeof(t)); t.empirical_support=0.85; t.num_explained_phenomena=50;
    memset(aux,0,sizeof(aux)); aux[0].prior_probability=0.3; aux[1].prior_probability=0.2;
    memset(&e,0,sizeof(e)); e.p_value=0.01;

    TEST("duhem_quine strong theory");
    CHECK_EQ(duhem_quine_holistic_test(&t,aux,2,&e), 0, "aux at fault");

    t.empirical_support=0.2;
    TEST("duhem_quine weak theory");
    CHECK_EQ(duhem_quine_holistic_test(&t,aux,2,&e), 1, "theory at fault");

    e.p_value=0.10;
    CHECK_EQ(duhem_quine_holistic_test(&t,aux,2,&e), -1, "non-sig");
}

static void test_lakatos(void)
{
    research_program_t rp;
    research_program_init(&rp,"Test","HC","PB",1900);
    rp.progress_rate=0.9; rp.degeneration_rate=0.1;
    TEST("lakatos progressive");
    CHECK_EQ(research_program_assess(&rp), 1, "progressive");
    rp.progress_rate=0.1; rp.degeneration_rate=0.9;
    TEST("lakatos degenerating");
    CHECK_EQ(research_program_assess(&rp), -1, "degenerating");
}

static void test_revolutions(void)
{
    paradigm_competition_t comp;
    TEST("copernican revolution"); simulate_copernican_revolution(&comp);
    CHECK(comp.revolution_year>0, "rev year set");
    CHECK(comp.acceptance_rate>0.5, "accepted");

    TEST("relativity revolution"); simulate_relativity_revolution(&comp);
    CHECK(comp.old_paradigm.crisis_level>0.5, "Newton in crisis");

    TEST("QM revolution"); simulate_quantum_revolution(&comp);
    CHECK(comp.revolution_year>0, "QM rev year");
    CHECK_EQ(kuhn_revolution_criteria(&comp), 1, "meets criteria");
}

static void test_planck(void)
{
    TEST("planck principle");
    double young=planck_principle_effect(28,1925,0.5);
    double old=planck_principle_effect(60,1925,0.5);
    CHECK(young>old, "young > old");
}

static void test_ranking(void)
{
    physics_timeline_t t; int ranked[50];
    timeline_init(&t); timeline_build_default(&t);
    TEST("rank_physicists_by_influence");
    int n = rank_physicists_by_influence(&t, ranked, 10);
    CHECK(n > 0, "has rankings");
    timeline_free(&t);
}

static void test_misc(void)
{
    physics_timeline_t t; double traj[500]; int np=0;
    paradigm_competition_t comp; double alleg[20]; int i;
    paradigm_t pars[3]; int ids[]={0,1,-1};

    TEST("century_discovery_density");
    timeline_init(&t); timeline_build_default(&t);
    CHECK(compute_century_discovery_density(&t,1600,1699)>0.0,"has density");
    timeline_free(&t);

    TEST("pi precision");
    CHECK(physics_history_pi_precision_for_year(1950)>100.0,"modern >100 digits");

    TEST("anomaly_accumulation_dynamics");
    anomaly_accumulation_dynamics(0.5,0.1,0.0,20.0,0.5,traj,&np);
    CHECK(np>10,"has points");

    TEST("multibody");
    memset(&comp,0,sizeof(comp));
    for(i=0;i<20;i++) alleg[i]=0.0;
    int na=paradigm_competition_multibody(&comp,alleg,20,50,0.1);
    CHECK(na>=0,"completes");

    TEST("feyerabend index");
    paradigm_init(&pars[0],"P1",1900,1950,ids,2,"CC1");
    paradigm_init(&pars[1],"P2",1950,2000,ids,2,"CC2");
    paradigm_init(&pars[2],"P3",2000,0,ids,2,"CC3");
    double fi=feyerabend_anarchism_index(pars,3);
    CHECK(fi>=0.0&&fi<=1.0,"in [0,1]");
}

int main(void)
{
    printf("=== mini-physics-history-methodology Core Tests ===\n\n");
    test_timeline();
    test_kuhn();
    test_shift();
    test_methodology();
    test_duhem();
    test_lakatos();
    test_revolutions();
    test_planck();
    test_ranking();
    test_misc();
    printf("\n=== Results: %d passed, %d failed ===\n", passed, failed);
    if (failed > 0) { printf("=== SOME TESTS FAILED ===\n"); return 1; }
    printf("=== ALL TESTS PASSED ===\n");
    return 0;
}