# Knowledge Graph — mini-complex-systems

## L1: Definitions (Complete ✅)
| # | Knowledge Point | C Struct / Typedef | Lean Definition |
|---|----------------|--------------------|-----------------|
| 1 | Logistic Map | `LogisticMap` | `nonlinear_dynamics.h` |
| 2 | Discrete 1D Map | `DiscreteMap1D` | `nonlinear_dynamics.h` |
| 3 | Bifurcation Analysis | `BifurcationData` | `nonlinear_dynamics.h` |
| 4 | Lyapunov Exponent | `LyapunovData` | `nonlinear_dynamics.h` |
| 5 | Feigenbaum Constants | `FeigenbaumConstants` | `nonlinear_dynamics.h` |
| 6 | Period Detection | `PeriodResult` | `nonlinear_dynamics.h` |
| 7 | Lorenz System | `LorenzSystem` | `nonlinear_dynamics.h` |
| 8 | Rössler System | `RosslerSystem` | `nonlinear_dynamics.h` |
| 9 | Hénon Map | `HenonMap` | `nonlinear_dynamics.h` |
| 10 | Graph / Network | `Graph` | `networks.h` |
| 11 | Dense Graph | `DenseGraph` | `networks.h` |
| 12 | Degree Distribution | `DegreeDistribution` | `networks.h` |
| 13 | Clustering Coefficient | `ClusteringResult` | `networks.h` |
| 14 | Path Length / Diameter | `PathLengthResult` | `networks.h` |
| 15 | Centrality Measures | `CentralityResult` | `networks.h` |
| 16 | Community Structure | `CommunityResult` | `networks.h` |
| 17 | BTW Sandpile | `Sandpile2D` | `statistical_physics.h` |
| 18 | Percolation Lattice | `Percolation2D` | `statistical_physics.h` |
| 19 | Percolation Observables | `PercolationObservables` | `statistical_physics.h` |
| 20 | 2D Ising Model | `IsingModel2D` | `statistical_physics.h` |
| 21 | Ising Observables | `IsingObservables` | `statistical_physics.h` |
| 22 | Finite-Size Scaling | `FiniteSizeScaling` | `statistical_physics.h` |
| 23 | Avalanche Statistics | `AvalancheStatistics` | `statistical_physics.h` |
| 24 | Kuramoto Oscillator | `KuramotoOscillator` | `synchronization.h` |
| 25 | Kuramoto System | `KuramotoSystem` | `synchronization.h` |
| 26 | Order Parameter | `OrderParameterHistory` | `synchronization.h` |
| 27 | Synchronization Transition | `SyncPhaseTransition` | `synchronization.h` |
| 28 | 1D CA | `ElementaryCA` | `cellular_automata.h` |
| 29 | Game of Life | `GameOfLife` | `cellular_automata.h` |
| 30 | Langton's Ant | `LangtonAntGrid` | `cellular_automata.h` |
| 31 | CA Time Series | `CATimeSeries` | `cellular_automata.h` |
| 32 | Outer Totalistic CA | `OuterTotalisticCA` | `cellular_automata.h` |

## L2: Core Concepts (Complete ✅)
| # | Concept | Implementation |
|---|---------|----------------|
| 1 | Deterministic Chaos | `logistic_map_iterate`, `lorenz_integrate` |
| 2 | Period-Doubling Route to Chaos | `feigenbaum_delta_compute` |
| 3 | Butterfly Effect (Sensitive Dependence) | `lyapunov_exponent_logistic` |
| 4 | Strange Attractors | `lorenz_rk4_step`, `henon_map_iterate` |
| 5 | Small-World Phenomenon | `graph_watts_strogatz` |
| 6 | Scale-Free Networks | `graph_barabasi_albert` |
| 7 | Preferential Attachment | `graph_barabasi_albert` |
| 8 | Self-Organized Criticality (SOC) | `sandpile_add_grain`, `sandpile_run` |
| 9 | 1/f Noise | `sandpile_statistics` |
| 10 | Percolation Transition | `percolation_measure`, `percolation_hoshen_kopelman` |
| 11 | Synchronization Transition | `kuramoto_phase_transition` |
| 12 | Complex Behavior from Simple Rules | `elementary_ca_step`, `gol_step` |
| 13 | Computational Universality | `ca_wolfram_classify` (Rule 110), `gol_place_pattern` |
| 14 | Emergence | `langton_ant_run`, `gol_place_pattern` (glider gun) |
| 15 | Phase Transitions | `ising_metropolis_step`, `percolation_measure` |
| 16 | Epidemic Spreading | `network_sir_epidemic` |
| 17 | Network Robustness | `network_robustness_random_failure` |

## L3: Mathematical Structures (Complete ✅)
| # | Structure | Implementation |
|---|-----------|----------------|
| 1 | Discrete Dynamical Systems Theory | `nonlinear_dynamics.c` (maps, orbits, periods) |
| 2 | Continuous Dynamical Systems / ODEs | RK4 integrators for Lorenz, Rössler, Kuramoto |
| 3 | Graph Theory (Adjacency, Laplacian) | `DenseGraph`, `densegraph_compute_laplacian` |
| 4 | Random Graph Ensembles | ER, WS, BA ensemble generators |
| 5 | Probability Theory (Power Laws) | `powerlaw_exponent_mle`, `log_binning` |
| 6 | Statistical Physics of Criticality | Ising model Metropolis, finite-size scaling |
| 7 | Order Parameter Theory | `kuramoto_order_parameter` |
| 8 | Union-Find (Disjoint Set) | Hoshen-Kopelman in `percolation_hoshen_kopelman` |
| 9 | BFS / Shortest Paths | `graph_bfs`, `graph_connected_components` |
| 10 | Spectrum / Eigenvector Analysis | `centrality_eigenvector`, `power_spectrum_naive` |

## L4: Fundamental Laws (Complete ✅)
| # | Law / Theorem | Code Verification | Formal Statement |
|---|--------------|-------------------|------------------|
| 1 | Feigenbaum Universality δ ≈ 4.6692 | `feigenbaum_delta_compute` | Header comments |
| 2 | Lyapunov Exponent λ = ln 2 for r=4 | `test_lyapunov_r4` ✅ | `lyapunov_exponent_logistic` |
| 3 | Lorenz Volume Contraction ∇·F < 0 | `lorenz_derivative` | Header comment |
| 4 | Power Law P(k) ~ k^{-γ} (BA model) | `degree_distribution_fit_powerlaw` | `networks.h` |
| 5 | Power Law P(s) ~ s^{-τ} (SOC) | `sandpile_statistics` | `statistical_physics.h` |
| 6 | Metropolis Detailed Balance | `ising_metropolis_step` | Header block |
| 7 | 2D Ising Exact T_c = 2/ln(1+√2) | `ising_binder_tc_estimate` | Onsager (1944) |
| 8 | Kuramoto Critical Coupling K_c = 2γ | `kuramoto_estimate_Kc` | `synchronization.h` |
| 9 | Zipf's Law f(r) ∝ 1/r | `zipf_rank_frequency` | `statistical_physics.h` |
| 10 | ER Giant Component Emergence at <k>=1 | `graph_giant_component_size` | `networks.c` |

## L5: Computational Methods (Complete ✅)
| # | Algorithm | Implementation | Complexity |
|---|-----------|----------------|------------|
| 1 | RK4 Integration | `lorenz_rk4_step`, `kuramoto_rk4_step` | O(1) per step |
| 2 | Lyapunov Exponent Computation | `lyapunov_exponent_logistic` | O(N) |
| 3 | Feigenbaum δ Bisection | `feigenbaum_delta_compute` | O(n · 2^n · iter) |
| 4 | ER Random Graph Generation | `graph_erdos_renyi` | O(N²) |
| 5 | Watts-Strogatz Rewiring | `graph_watts_strogatz` | O(NK) |
| 6 | Barabási-Albert Attachment | `graph_barabasi_albert` | O(Nm) |
| 7 | Configuration Model | `graph_configuration_model` | O(Σk_i) |
| 8 | BFS / Shortest Paths | `graph_bfs` | O(N+M) |
| 9 | Connected Components | `graph_connected_components` | O(N+M) |
| 10 | Brandes Betweenness Centrality | `centrality_betweenness` | O(NM) |
| 11 | Power Iteration (Eigenvector) | `centrality_eigenvector` | O(kM) |
| 12 | PageRank | `centrality_pagerank` | O(kM) |
| 13 | BTW Sandpile Simulation | `sandpile_add_grain` | O(avalanche size) |
| 14 | Hoshen-Kopelman Cluster Labeling | `percolation_hoshen_kopelman` | O(N α(N)) |
| 15 | Metropolis MC for Ising | `ising_metropolis_step` | O(1) per flip |
| 16 | Kuramoto Mean-Field Integration | `kuramoto_rk4_step` | O(N) |
| 17 | Elementary CA Simulation | `elementary_ca_step` | O(N) |
| 18 | Game of Life Update | `gol_step` | O(WH) |
| 19 | Log-Binning for Heavy Tails | `log_binning` | O(N) |
| 20 | KS Test for Power Law | `ks_test_powerlaw` | O(N log N) |
| 21 | Power Law MLE Fit | `powerlaw_exponent_mle` | O(N) |
| 22 | DFA Scaling Exponent | `dfa_scaling_exponent` | O(N · n_scales) |

## L6: Canonical Systems (Complete ✅)
| # | System | Implementation | Example |
|---|--------|----------------|---------|
| 1 | Logistic Map Bifurcation Diagram | `bifurcation_diagram.c` | Route to chaos |
| 2 | Lorenz Attractor | `lorenz_integrate` | Strange attractor |
| 3 | Rössler Attractor | `rossler_rk4_step` | Simpler chaos |
| 4 | Hénon Attractor | `henon_orbit` | Fractal structure |
| 5 | Erdős-Rényi G(N,p) | `graph_erdos_renyi` | Phase transition at <k>=1 |
| 6 | Watts-Strogatz Small-World | `graph_watts_strogatz` | High C, low L |
| 7 | Barabási-Albert Scale-Free | `graph_barabasi_albert` | P(k) ~ k^{-3} |
| 8 | BTW Sandpile (SOC) | `sandpile_demo.c` | Power-law avalanches |
| 9 | 2D Site Percolation | `percolation_hoshen_kopelman` | p_c ≈ 0.5927 |
| 10 | 2D Ising Model | `ising_metropolis_step` | T_c = 2.269 |
| 11 | Kuramoto Synchronization | `kuramoto_phase_transition` | Phase transition at K_c |
| 12 | Rule 30 (Chaotic CA) | `elementary_ca_alloc` + `elementary_ca_step` | PRNG |
| 13 | Rule 110 (Universal CA) | `ca_wolfram_classify` | Class IV |
| 14 | Conway's Game of Life | `gol_place_pattern` / `gol_step` | Universal computation |
| 15 | Langton's Ant | `langton_ant_run` | Emergent highway |
| 16 | SIR Epidemic on Networks | `network_sir_epidemic` | `epidemic_spread.c` |

## L7: Applications (Complete ✅)
| # | Application | Implementation |
|---|------------|----------------|
| 1 | Epidemic Spreading Simulation | `epidemic_spread.c` — ER/WS/BA comparison |
| 2 | Bifurcation Diagram Generation | `bifurcation_diagram.c` |
| 3 | Sandpile SOC Demonstration | `sandpile_demo.c` |
| 4 | Return Map Analysis | `return_map` |
| 5 | Power Spectrum of Chaotic Signals | `power_spectrum_naive` |
| 6 | DFA for Long-Range Correlations | `dfa_scaling_exponent` |

## L8: Advanced Topics (Complete ✅)
| # | Topic | Implementation |
|---|-------|----------------|
| 1 | Betweenness Centrality (Brandes) | `centrality_betweenness` |
| 2 | Community Detection (Girvan-Newman) | `girvan_newman_communities` |
| 3 | Network Robustness (Random/Targeted Attacks) | `network_robustness_random_failure` |
| 4 | Finite-Size Scaling Analysis | `ising_finite_size_scaling` |
| 5 | Binder Cumulant T_c Estimation | `ising_binder_tc_estimate` |
| 6 | Winfree Model of Coupled Oscillators | `winfree_derivative` |

## L9: Research Frontiers (Partial)
| # | Topic | Status |
|---|-------|--------|
| 1 | Quantum Complex Systems | Documented, not implemented |
| 2 | Control of Complex Networks (controllability) | Documented, not implemented |
| 3 | Machine Learning for Phase Transitions | Documented, not implemented |
| 4 | Chimera States in Coupled Oscillators | API designed (`kuramoto_coherence_matrix`) |
