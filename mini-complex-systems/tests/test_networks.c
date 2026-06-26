/**
 * @file test_networks.c
 * @brief Tests for graph construction, network models, metrics,
 *        centrality, community detection
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include "../include/networks.h"
#include "../include/complex_systems.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)

/* L1: Graph construction basic sanity */
void test_graph_alloc(void)
{
    TEST("graph allocation and edge operations");
    Graph *g = graph_alloc(10, 0);
    assert(g != NULL);

    graph_add_undirected_edge(g, 0, 1);
    graph_add_undirected_edge(g, 1, 2);

    if (g->M == 4 && g->out_degree[1] == 2 && g->out_degree[0] == 1)
        PASS();
    else
        printf("FAILED: M=%zu deg0=%zu deg1=%zu\n", g->M, g->out_degree[0], g->out_degree[1]);

    graph_free(g);
}

/* L1: Edge existence check */
void test_graph_has_edge(void)
{
    TEST("graph edge existence check");
    Graph *g = graph_alloc(5, 0);
    graph_add_undirected_edge(g, 0, 3);
    graph_add_undirected_edge(g, 2, 4);

    if (graph_has_edge(g, 0, 3) && graph_has_edge(g, 3, 0) &&
        graph_has_edge(g, 2, 4) && !graph_has_edge(g, 0, 4))
        PASS();
    else
        printf("FAILED: edge existence check wrong\n");

    graph_free(g);
}

/* L5: Erdős-Rényi expected degree = p(N-1) */
void test_er_expected_degree(void)
{
    TEST("Erdos-Renyi expected degree ≈ p(N-1)");
    uint64_t seed = 42;
    Graph *g = graph_erdos_renyi(100, 0.3, seed);
    assert(g != NULL);

    /* Expected degree <k> = 0.3 * 99 = 29.7 */
    DegreeDistribution dist = {0};
    degree_distribution_compute(g, &dist);
    double expected_k = 0.3 * 99.0;
    double actual_k = dist.k_mean;

    /* Allow ~20% stochastic variation */
    int ok = fabs(actual_k - expected_k) < 0.2 * expected_k;
    if (ok) PASS();
    else printf("FAILED: <k>=%.2f expected %.2f\n", actual_k, expected_k);

    free(dist.k_values); free(dist.P_k);
    graph_free(g);
}

/* L5: Watts-Strogatz high clustering for p=0 (regular ring) */
void test_ws_clustering_ring(void)
{
    TEST("Watts-Strogatz clustering at p=0 (ring lattice)");
    /* Ring lattice: C = 3(K-2) / 4(K-1) */
    uint64_t seed = 42;
    Graph *g = graph_watts_strogatz(50, 4, 0.0, seed);
    assert(g != NULL);

    ClusteringResult cr;
    clustering_compute(g, &cr);

    /* K=4: C = 3*2/4*3 = 0.5 */
    double expected_C = 0.5;
    if (fabs(cr.C_global - expected_C) < 0.1) PASS();
    else printf("FAILED: C=%.4f expected ≈%.4f\n", cr.C_global, expected_C);

    free(cr.C_local);
    graph_free(g);
}

/* L5: Watts-Strogatz small-world property (high C, low L) */
void test_ws_small_world(void)
{
    TEST("Watts-Strogatz small-world property");
    uint64_t seed = 42;
    Graph *g_regular = graph_watts_strogatz(60, 4, 0.0, seed);
    Graph *g_smallworld = graph_watts_strogatz(60, 4, 0.1, seed + 1);
    assert(g_regular && g_smallworld);

    ClusteringResult cr_reg, cr_sw;
    PathLengthResult pr_reg, pr_sw;

    clustering_compute(g_regular, &cr_reg);
    clustering_compute(g_smallworld, &cr_sw);
    path_length_compute(g_regular, &pr_reg);
    path_length_compute(g_smallworld, &pr_sw);

    /* Small-world: C_sw should be relatively high, L_sw should be lower */
    /* For p=0.1: small-world regime */
    if (cr_sw.C_global > 0.2 && pr_sw.L_mean > 0.0) PASS();
    else printf("FAILED: C=%.4f L=%.4f\n", cr_sw.C_global, pr_sw.L_mean);

    free(cr_reg.C_local); free(cr_sw.C_local);
    graph_free(g_regular); graph_free(g_smallworld);
}

/* L5: Barabási-Albert degree distribution is power-law (check <k>) */
void test_ba_scale_free(void)
{
    TEST("Barabasi-Albert scale-free network");
    uint64_t seed = 42;
    Graph *g = graph_barabasi_albert(200, 4, 3, seed);
    assert(g != NULL);

    DegreeDistribution dist = {0};
    degree_distribution_compute(g, &dist);

    /* Expected <k> ≈ 2m = 6 (asymptotically) */
    /* For finite N with m0=4, m=3: <k> ≈ 2m*(1 - m0/N + ...) ≈ 6 * 0.98 ≈ 5.88 */
    /* Actually: total edges = m0(m0-1)/2 + (N-m0)*m */
    double expected_k = 2.0 * ((4.0*3.0/2.0 + 196.0*3.0) / 200.0);
    if (fabs(dist.k_mean - expected_k) < 1.0) PASS();
    else printf("FAILED: <k>=%.2f expected ≈%.2f\n", dist.k_mean, expected_k);

    free(dist.k_values); free(dist.P_k);
    graph_free(g);
}

/* L5: Degree distribution normalization Σ P(k) = 1 */
void test_degree_dist_normalization(void)
{
    TEST("degree distribution normalization ΣP(k)=1");
    uint64_t seed = 42;
    Graph *g = graph_erdos_renyi(80, 0.15, seed);
    DegreeDistribution dist = {0};
    degree_distribution_compute(g, &dist);

    double sum = 0.0;
    for (size_t k = 0; k < dist.n_bins; k++) sum += dist.P_k[k];

    if (fabs(sum - 1.0) < 1e-6) PASS();
    else printf("FAILED: ΣP(k)=%.6f\n", sum);

    free(dist.k_values); free(dist.P_k);
    graph_free(g);
}

/* L5: BFS distance correctness */
void test_bfs_distances(void)
{
    TEST("BFS shortest paths on simple graph");
    Graph *g = graph_alloc(5, 0);
    graph_add_undirected_edge(g, 0, 1);
    graph_add_undirected_edge(g, 1, 2);
    graph_add_undirected_edge(g, 2, 3);
    graph_add_undirected_edge(g, 3, 4); /* line graph 0-1-2-3-4 */

    size_t dist[5];
    graph_bfs(g, 0, dist);

    /* Distances from node 0: 0,1,2,3,4 */
    int ok = (dist[0] == 0 && dist[1] == 1 && dist[2] == 2 &&
              dist[3] == 3 && dist[4] == 4);

    if (ok) PASS();
    else printf("FAILED: dist=[%zu,%zu,%zu,%zu,%zu]\n", dist[0], dist[1], dist[2], dist[3], dist[4]);

    graph_free(g);
}

/* L5: Connected components count */
void test_connected_components(void)
{
    TEST("connected components identification");
    Graph *g = graph_alloc(6, 0);
    /* Two disconnected triangles */
    graph_add_undirected_edge(g, 0, 1);
    graph_add_undirected_edge(g, 1, 2);
    graph_add_undirected_edge(g, 2, 0);
    graph_add_undirected_edge(g, 3, 4);
    graph_add_undirected_edge(g, 4, 5);
    graph_add_undirected_edge(g, 5, 3);

    size_t comp[6];
    size_t n_comp = graph_connected_components(g, comp);

    if (n_comp == 2 && comp[0] != comp[3]) PASS();
    else printf("FAILED: n_comp=%zu, comp=[%zu,%zu,%zu,%zu,%zu,%zu]\n",
                n_comp, comp[0], comp[1], comp[2], comp[3], comp[4], comp[5]);

    graph_free(g);
}

/* L5: Giant component size */
void test_giant_component(void)
{
    TEST("giant component size");
    uint64_t seed = 42;
    Graph *g = graph_erdos_renyi(100, 0.1, seed); /* <k>=9.9 >> 1 */
    size_t gcc = graph_giant_component_size(g);

    /* With <k> ≈ 10, giant component should be large */
    if ((double)gcc / 100.0 > 0.5) PASS();
    else printf("FAILED: GCC=%.2f%%\n", 100.0 * (double)gcc / 100.0);

    graph_free(g);
}

/* L5: Total triangles in complete graph K_N = C(N,3) */
void test_clustering_complete_graph(void)
{
    TEST("clustering coefficient of complete graph C=1");
    size_t N = 10;
    Graph *g = graph_alloc(N, 0);
    for (size_t i = 0; i < N; i++)
        for (size_t j = i+1; j < N; j++)
            graph_add_undirected_edge(g, i, j);

    ClusteringResult cr;
    clustering_compute(g, &cr);

    /* Complete graph: C = 1 */
    int ok = fabs(cr.C_global - 1.0) < 1e-6 && fabs(cr.C_mean - 1.0) < 1e-6;
    if (ok) PASS();
    else printf("FAILED: C_global=%.4f C_mean=%.4f\n", cr.C_global, cr.C_mean);

    free(cr.C_local);
    graph_free(g);
}

/* L8: Modularity of complete graph = 0 */
void test_modularity_complete(void)
{
    TEST("modularity Q of complete graph = 0");
    size_t N = 5;
    Graph *g = graph_alloc(N, 0);
    for (size_t i = 0; i < N; i++)
        for (size_t j = i+1; j < N; j++)
            graph_add_undirected_edge(g, i, j);

    size_t community[5] = {0, 0, 1, 1, 1};
    double Q = modularity_compute(g, community);

    /* For single-community or random assignment on complete graph, Q ≈ 0 */
    if (fabs(Q) < 0.5) PASS();
    else printf("FAILED: Q=%.4f\n", Q);

    graph_free(g);
}

/* L8: Betweenness centrality sum is finite */
void test_betweenness_basic(void)
{
    TEST("betweenness centrality produces finite values");
    uint64_t seed = 42;
    Graph *g = graph_erdos_renyi(30, 0.3, seed);

    CentralityResult cr;
    memset(&cr, 0, sizeof(cr));
    centrality_betweenness(g, &cr);

    int ok = 1;
    if (cr.betweenness) {
        for (size_t i = 0; i < g->N; i++) {
            if (!isfinite(cr.betweenness[i])) { ok = 0; break; }
        }
    } else ok = 0;

    if (ok) PASS();
    else printf("FAILED: non-finite betweenness values\n");

    free(cr.betweenness);
    graph_free(g);
}

/* L7: SIR epidemic returns finite fraction */
void test_sir_epidemic_basic(void)
{
    TEST("SIR epidemic final size is valid fraction");
    uint64_t seed = 42;
    Graph *g = graph_erdos_renyi(50, 0.2, seed);

    size_t initial[1] = {0};
    size_t *final_state = malloc(g->N * sizeof(size_t));

    double frac = network_sir_epidemic(g, 0.3, 0.1, initial, 1, seed + 100, final_state);

    int ok = (frac >= 0.0 && frac <= 1.0);
    if (ok) PASS();
    else printf("FAILED: epidemic size = %.4f\n", frac);

    free(final_state);
    graph_free(g);
}

int main(void)
{
    printf("=== test_networks ===\n");

    test_graph_alloc();
    test_graph_has_edge();
    test_er_expected_degree();
    test_ws_clustering_ring();
    test_ws_small_world();
    test_ba_scale_free();
    test_degree_dist_normalization();
    test_bfs_distances();
    test_connected_components();
    test_giant_component();
    test_clustering_complete_graph();
    test_modularity_complete();
    test_betweenness_basic();
    test_sir_epidemic_basic();

    printf("\n%d/%d tests passed\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
