/**
 * @file networks.h
 * @brief Complex network models, topology, and algorithms
 *
 * Covers: L1 (Graph, degree distribution, clustering, path length),
 *         L2 (small-world, scale-free, community structure),
 *         L3 (graph theory, random graph ensembles, adjacency/Laplacian matrices),
 *         L4 (power-law degree distributions, preferential attachment),
 *         L5 (Erdős-Rényi, Watts-Strogatz, Barabási-Albert generation,
 *             breadth-first search, community detection),
 *         L6 (small-world networks, scale-free networks, percolation on networks)
 *
 * Reference: Barabási "Network Science" (2016)
 *            Newman "Networks: An Introduction" (2010)
 *            Watts & Strogatz (1998) Nature 393:440
 *            Barabási & Albert (1999) Science 286:509
 *            Girvan & Newman (2002) PNAS 99:7821
 */

#ifndef NETWORKS_H
#define NETWORKS_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Type Definitions — Graph and Network
 * ================================================================ */

/**
 * @brief Sparse graph representation using adjacency lists
 *
 * N vertices, M directed edges. Undirected graphs store each edge twice.
 * Suitable for N up to ~10^5 on standard hardware.
 */
typedef struct {
    size_t   N;           /**< number of vertices */
    size_t   M;           /**< number of edges (directed count) */
    size_t   *out_degree; /**< out_degree[i] = number of outgoing edges from i */
    size_t   *in_degree;  /**< in_degree[i] = number of incoming edges to i */
    size_t   **adj;       /**< adj[i][k] = k-th neighbor of i (outgoing) */
    size_t   *capacities; /**< capacities[i] = allocated size for adj[i] */
    uint8_t  directed;    /**< 1 if directed graph, 0 if undirected */
} Graph;

/**
 * @brief Dense graph using adjacency matrix
 *
 * For small graphs (N ≤ 1000) where matrix operations are needed.
 */
typedef struct {
    size_t   N;
    double   **A;    /**< adjacency matrix A[i][j] = weight (0 = no edge) */
    double   **L;    /**< Laplacian matrix L = D - A (computed on demand) */
    uint8_t  laplacian_computed;
} DenseGraph;

/**
 * @brief Degree distribution P(k) = N_k / N
 *
 * For scale-free networks: P(k) ~ k^{-γ} with 2 < γ < 3 typically.
 */
typedef struct {
    double   *P_k;        /**< P(k) for each degree bin */
    size_t   *k_values;   /**< degree values corresponding to bins */
    size_t   n_bins;      /**< number of bins */
    size_t   N;           /**< total number of vertices */
    double   gamma;       /**< fitted power-law exponent (if scale-free) */
    double   k_min;       /**< minimum degree for power-law fit */
    double   k_max;       /**< maximum degree */
    double   k_mean;      /**< average degree <k> */
    double   k2_mean;     /**< second moment <k^2> */
} DegreeDistribution;

/**
 * @brief Clustering coefficient result
 *
 * Global: C = (3 × number of triangles) / (number of connected triples)
 * Local C_i = (number of triangles containing i) / (k_i choose 2)
 *
 * For Erdős-Rényi: C ~ <k>/N
 * For Watts-Strogatz: C >> C_random
 * For Barabási-Albert: C ~ N^{-0.75}
 */
typedef struct {
    double   C_global;    /**< global clustering coefficient */
    double   *C_local;    /**< local clustering coefficient per vertex */
    double   C_mean;      /**< average local clustering */
    size_t   n_triangles; /**< total number of triangles */
    size_t   n_triples;   /**< total number of connected triples */
} ClusteringResult;

/**
 * @brief Path length analysis result
 *
 * Average shortest path length L = (1/N(N-1)) Σ_{i≠j} d(i,j)
 * Diameter D = max_{i,j} d(i,j)
 *
 * For small-world: L ≈ L_random ≪ N
 * For random graph: L ~ ln N / ln<k>
 */
typedef struct {
    double   L_mean;      /**< average shortest path length */
    size_t   diameter;    /**< network diameter */
    size_t   n_reachable; /**< number of reachable pairs */
    double   efficiency;  /**< global efficiency = mean(1/d) */
} PathLengthResult;

/**
 * @brief Centrality measures
 *
 * Multiple centrality definitions for vertex importance ranking.
 */
typedef struct {
    double   *degree_centrality;    /**< k_i / (N-1) */
    double   *betweenness;          /**< σ_st(i) / σ_st */
    double   *closeness;            /**< (N-1) / Σ d(i,j) */
    double   *eigenvector;          /**< principal eigenvector of adjacency matrix */
    double   *pagerank;             /**< PageRank scores */
    size_t   N;                     /**< number of vertices */
} CentralityResult;

/**
 * @brief Modularity and community detection
 *
 * Modularity Q = (1/2m) Σ_{ij} [A_{ij} - k_i k_j / 2m] δ(c_i, c_j)
 * Q ∈ [-0.5, 1], Q > 0.3 typically indicates significant community structure.
 */
typedef struct {
    double   Q;              /**< modularity score */
    size_t   *community;     /**< community[i] = community ID of vertex i */
    size_t   n_communities;  /**< number of communities detected */
    size_t   *comm_sizes;    /**< size of each community */
} CommunityResult;

/* ================================================================
 * L5: Graph Construction and Management
 * ================================================================ */

/**
 * @brief Allocate and initialize an empty graph
 *
 * Complexity: O(1)
 */
Graph *graph_alloc(size_t N, uint8_t directed);

/**
 * @brief Free graph memory
 *
 * Complexity: O(N)
 */
void graph_free(Graph *g);

/**
 * @brief Add a directed edge i→j to the graph
 *
 * Automatically resizes adjacency list if needed.
 *
 * Complexity: O(1) amortized
 */
void graph_add_edge(Graph *g, size_t i, size_t j);

/**
 * @brief Add an undirected edge i↔j (adds both directions)
 *
 * Complexity: O(1) amortized
 */
void graph_add_undirected_edge(Graph *g, size_t i, size_t j);

/**
 * @brief Remove a directed edge i→j if it exists
 *
 * Complexity: O(out_degree[i])
 */
int graph_remove_edge(Graph *g, size_t i, size_t j);

/**
 * @brief Check if edge i→j exists
 *
 * Complexity: O(out_degree[i])
 */
int graph_has_edge(const Graph *g, size_t i, size_t j);

/* ================================================================
 * L5: Network Generation Models
 * ================================================================ */

/**
 * @brief Generate Erdős-Rényi random graph G(N, p)
 *
 * Each possible edge exists independently with probability p.
 * Expected edges: p * N(N-1)/2 (undirected)
 *
 * Phase transition at <k> = 1 (giant component emergence).
 * Degree distribution: Poisson for large N.
 *
 * Complexity: O(N^2) — check each possible edge
 */
Graph *graph_erdos_renyi(size_t N, double p, uint64_t seed);

/**
 * @brief Generate Watts-Strogatz small-world network
 *
 * Algorithm:
 *   1. Start with ring lattice of N nodes, each connected to K/2
 *      neighbors on each side (K must be even).
 *   2. Rewire each edge with probability p_rewire (avoiding duplicates).
 *
 * Properties:
 *   p=0: regular lattice (high C, high L)
 *   p=1: random graph (low C, low L)
 *   Intermediate p: high C, low L → small-world
 *
 * Complexity: O(N * K)
 *
 * Reference: Watts & Strogatz (1998) Nature 393:440-442
 */
Graph *graph_watts_strogatz(size_t N, size_t K, double p_rewire, uint64_t seed);

/**
 * @brief Generate Barabási-Albert scale-free network
 *
 * Algorithm (preferential attachment):
 *   1. Start with m0 fully connected nodes.
 *   2. Add nodes one by one, each connecting to m existing nodes
 *      with probability proportional to degree: Π(k_i) = k_i / Σ k_j.
 *
 * Resulting degree distribution: P(k) ~ k^{-3}
 * (γ = 3 for standard BA model, independent of m)
 *
 * Complexity: O(N * m)
 *
 * Reference: Barabási & Albert (1999) Science 286:509-512
 */
Graph *graph_barabasi_albert(size_t N, size_t m0, size_t m, uint64_t seed);

/**
 * @brief Generate configuration model random graph with given degree sequence
 *
 * Complexity: O(Σ k_i)
 */
Graph *graph_configuration_model(const size_t *degree_seq, size_t N, uint64_t seed);

/* ================================================================
 * L5: Network Metrics / Topology Analysis
 * ================================================================ */

/**
 * @brief Compute degree distribution
 *
 * Complexity: O(N)
 */
void degree_distribution_compute(const Graph *g, DegreeDistribution *dist);

/**
 * @brief Fit power law to degree distribution
 *
 * Maximum likelihood estimate of γ:
 * γ = 1 + N / [Σ ln(k_i / k_min)] for k_i ≥ k_min
 *
 * Complexity: O(N)
 *
 * @param dist  DegreeDistribution with filled P_k (gamma is filled in)
 */
void degree_distribution_fit_powerlaw(DegreeDistribution *dist);

/**
 * @brief Compute clustering coefficient (global and local)
 *
 * Uses triangle counting on adjacency list representation.
 *
 * Complexity: O(N * <k>^2) naive, O(M^{3/2}) with clever algorithm
 */
void clustering_compute(const Graph *g, ClusteringResult *cr);

/**
 * @brief Compute average shortest path length via BFS from all nodes
 *
 * For disconnected graphs, only reachable pairs are counted.
 * n_reachable < N*(N-1) indicates disconnected components.
 *
 * Complexity: O(N * (N + M)) — BFS from each vertex
 */
void path_length_compute(const Graph *g, PathLengthResult *pr);

/**
 * @brief Single-source shortest paths via BFS (unweighted)
 *
 * Complexity: O(N + M)
 *
 * @param dist  Output: dist[i] = distance from source (SIZE_MAX if unreachable)
 */
void graph_bfs(const Graph *g, size_t source, size_t *dist);

/**
 * @brief Connected components via BFS/DFS
 *
 * Complexity: O(N + M)
 *
 * @return Number of components
 */
size_t graph_connected_components(const Graph *g, size_t *component_id);

/**
 * @brief Size of the giant component
 *
 * Complexity: O(N + M)
 */
size_t graph_giant_component_size(const Graph *g);

/* ================================================================
 * L5/L8: Centrality Measures
 * ================================================================ */

/**
 * @brief Compute degree centrality for all vertices
 *
 * C_deg(i) = k_i / (N-1)
 *
 * Complexity: O(N)
 */
void centrality_degree(const Graph *g, double *centrality);

/**
 * @brief Compute betweenness centrality via Brandes algorithm
 *
 * C_B(i) = Σ_{s≠t≠i} σ_st(i) / σ_st
 *
 * Complexity: O(N * M) (Brandes algorithm for unweighted)
 *
 * Reference: Brandes (2001) J. Math. Sociol. 25:163
 */
void centrality_betweenness(const Graph *g, CentralityResult *cr);

/**
 * @brief Compute closeness centrality
 *
 * C_C(i) = (N-1) / Σ_j d(i,j)
 *
 * Complexity: O(N * (N+M)) — BFS from each node
 */
void centrality_closeness(const Graph *g, CentralityResult *cr);

/**
 * @brief Compute eigenvector centrality via power iteration
 *
 * Ax = λx, x_i ∝ Σ_j A_{ij} x_j
 *
 * Complexity: O(k * M) where k = number of iterations
 */
void centrality_eigenvector(const Graph *g, CentralityResult *cr,
                            double tol, size_t max_iter);

/**
 * @brief Compute PageRank
 *
 * PR(i) = (1-d)/N + d Σ_{j→i} PR(j) / out_degree(j)
 * where d is the damping factor (typically 0.85).
 *
 * Complexity: O(k * M)
 */
void centrality_pagerank(const Graph *g, double damping,
                         double tol, size_t max_iter, double *pagerank);

/* ================================================================
 * L8: Community Detection — Girvan-Newman
 * ================================================================ */

/**
 * @brief Detect communities using Girvan-Newman edge betweenness algorithm
 *
 * Algorithm:
 *   1. Compute edge betweenness for all edges
 *   2. Remove edge with highest betweenness
 *   3. Recompute betweenness
 *   4. Repeat until modularity is maximized
 *
 * Complexity: O(N * M^2) naive
 *
 * Reference: Girvan & Newman (2002) PNAS 99:7821
 */
void girvan_newman_communities(const Graph *g, CommunityResult *cr,
                               size_t max_communities);

/**
 * @brief Compute modularity Q for a given community partition
 *
 * Q = (1/2M) Σ_{ij} [A_{ij} - k_i k_j / 2M] δ(c_i, c_j)
 *
 * Complexity: O(N^2) for dense, O(M) for sparse
 */
double modularity_compute(const Graph *g, const size_t *community);

/* ================================================================
 * L8: Network Robustness and Cascading Failures
 * ================================================================ */

/**
 * @brief Simulate random failure / targeted attack on network
 *
 * Removes fraction f of nodes (random or highest-degree)
 * and measures giant component size.
 *
 * Complexity: O(f*N * (N+M))
 */
void network_robustness_random_failure(const Graph *g, const double *fractions,
                                       size_t n_f, double *gcc_frac,
                                       uint64_t seed);

/**
 * @brief Targeted attack: remove highest-degree nodes
 *
 * Complexity: O(N log N + f*N*(N+M))
 */
void network_robustness_targeted_attack(const Graph *g, const double *fractions,
                                         size_t n_f, double *gcc_frac);

/**
 * @brief SIR epidemic spreading on network
 *
 * Susceptible-Infected-Recovered model.
 *   β: infection rate per contact
 *   γ: recovery rate
 *   R0 = β<k>/γ (basic reproduction number)
 *
 * Complexity: O(N * T) where T = epidemic duration
 *
 * @return Final epidemic size (fraction of recovered)
 */
double network_sir_epidemic(const Graph *g, double beta, double gamma,
                            size_t *initial_infected, size_t n_initial,
                            uint64_t seed, size_t *final_state);

/* ================================================================
 * L5: Dense Graph Utilities
 * ================================================================ */

DenseGraph *densegraph_alloc(size_t N);

void densegraph_free(DenseGraph *dg);

void densegraph_set_edge(DenseGraph *dg, size_t i, size_t j, double weight);

void densegraph_compute_laplacian(DenseGraph *dg);

#endif /* NETWORKS_H */
