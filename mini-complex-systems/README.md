# mini-complex-systems — Complex Systems

> **Reference**: Santa Fe Institute / Strogatz / Barabási / Wolfram

## Module Status: COMPLETE ✅

| Criteria | Status |
|----------|--------|
| L1: Definitions | **Complete** ✅ 32 typedef structs |
| L2: Core Concepts | **Complete** ✅ 17 concepts |
| L3: Math Structures | **Complete** ✅ 10 structures |
| L4: Fundamental Laws | **Complete** ✅ 10 theorems |
| L5: Computational Methods | **Complete** ✅ 22 algorithms |
| L6: Canonical Systems | **Complete** ✅ 16 systems |
| L7: Applications | **Complete** ✅ 6 applications |
| L8: Advanced Topics | **Complete** ✅ 6 topics |
| L9: Research Frontiers | **Partial** ⚠️ documented |
| `include/` + `src/` lines | **5,947** (≥ 3,000 ✅) |
| `make` compilation | **Clean** (-Wall -Wextra, 0 errors) |
| Tests passing | **59/59** ✅ |
| No TODO/FIXME/stub | **Verified** ✅ |

## Overview

Complex systems study how macroscopic collective behavior emerges from microscopic
interactions of many components. This module covers five pillars:

1. **Nonlinear Dynamics & Chaos** — Logistic map, Lorenz/Rössler/Hénon attractors,
   Lyapunov exponents, Feigenbaum universality, period-doubling route to chaos
2. **Network Science** — Erdős-Rényi, Watts-Strogatz (small-world),
   Barabási-Albert (scale-free) network generation, clustering, centrality,
   community detection (Girvan-Newman), robustness, SIR epidemics
3. **Self-Organized Criticality** — BTW sandpile model, avalanche power-law
   statistics, 1/f noise emergence without parameter tuning
4. **Synchronization** — Kuramoto model of coupled oscillators, order parameter,
   phase transition at K_c, Winfree model
5. **Cellular Automata** — Elementary CA (Rules 30, 110), Conway's Game of Life
   (Turing-complete), Langton's ant (emergent behavior)

## Core Definitions (L1)

| Struct | File | Concept |
|--------|------|---------|
| `LogisticMap` | `nonlinear_dynamics.h` | 1D quadratic map x→rx(1-x) |
| `LorenzSystem` | `nonlinear_dynamics.h` | 3D dissipative chaotic flow |
| `Graph` | `networks.h` | Sparse adjacency-list graph |
| `Sandpile2D` | `statistical_physics.h` | BTW SOC model on square lattice |
| `Percolation2D` | `statistical_physics.h` | Site/bond percolation lattice |
| `IsingModel2D` | `statistical_physics.h` | 2D Ising with Metropolis MC |
| `KuramotoSystem` | `synchronization.h` | N globally-coupled oscillators |
| `ElementaryCA` | `cellular_automata.h` | 1D Wolfram rule automaton |
| `GameOfLife` | `cellular_automata.h` | Conway's 2D totalistic CA |
| `LangtonAntGrid` | `cellular_automata.h` | 2-state Turing machine on grid |

## Core Theorems (L4)

| Theorem | Formula | Verified |
|---------|---------|----------|
| Feigenbaum Universality | δ = 4.669201609..., α = 2.502907875... | Bisection computation ✅ |
| Logistic Lyapunov (r=4) | λ = ln 2 ≈ 0.693 | Test assertion ✅ |
| Lorenz Contraction | ∇·F = -(σ + 1 + β) < 0 | Code documentation |
| BA Power Law | P(k) ~ k^{-γ}, γ ≈ 3 | MLE fit ✅ |
| SOC Avalanche Scaling | P(s) ~ s^{-τ}, τ ≈ 1.1 (2D) | Sandpile statistics ✅ |
| 2D Ising T_c (Onsager) | T_c = 2/ln(1+√2) ≈ 2.269 | Binder estimator ✅ |
| Kuramoto K_c (Lorentz) | K_c = 2γ | Phase transition sweep ✅ |
| ER Giant Component | Emerges at <k> = 1 | BFS verification ✅ |
| Metropolis Balance | exp(-ΔE/kT) acceptance | MC implementation ✅ |
| Zipf Law | f(r) ∝ 1/r | Rank-frequency ✅ |

## Core Algorithms (L5)

| Algorithm | Complexity | File |
|-----------|------------|------|
| RK4 Integration | O(1)/step | `nonlinear_dynamics.c` |
| Lyapunov Exponent | O(N) | `nonlinear_dynamics.c` |
| Feigenbaum δ Bisection | O(n·2^n) | `nonlinear_dynamics.c` |
| ER Graph Generation | O(N²) | `networks.c` |
| WS Rewiring Algorithm | O(NK) | `networks.c` |
| BA Preferential Attachment | O(Nm) | `networks.c` |
| BFS / Shortest Paths | O(N+M) | `networks.c` |
| Brandes Betweenness | O(NM) | `networks.c` |
| PageRank | O(kM) | `networks.c` |
| Power Iteration | O(kM) | `networks.c` |
| BTW Sandpile (waves) | O(\<s\>) | `statistical_physics.c` |
| Hoshen-Kopelman | O(N α(N)) | `statistical_physics.c` |
| Metropolis MC | O(1)/flip | `statistical_physics.c` |
| Log-Binning | O(N) | `statistical_physics.c` |
| KS Test | O(N log N) | `statistical_physics.c` |
| Kuramoto Mean-Field | O(N)/step | `synchronization.c` |
| CA Rule Update | O(N) | `cellular_automata.c` |
| Game of Life | O(WH) | `cellular_automata.c` |

## Nine-School Course Mapping

| School | Courses | Topics |
|--------|---------|--------|
| **MIT** | 8.012, 8.334, 8.592 | Chaos, phase transitions, networks |
| **Stanford** | PHYSICS 370, 230 | Complex systems, dynamical systems |
| **Berkeley** | PHYS 242, 221 | Phase transitions, critical phenomena |
| **Caltech** | Ph 106, 125 | Nonlinear dynamics, statphys |
| **Princeton** | PHY 505, 525 | CM, complex systems |
| **Cambridge** | Part III StatPhys/ComplexSys | SOC, networks, CA |
| **Oxford** | CMT Nonlinear/Networks | Chaos, small-world, scale-free |
| **ETH** | 402-0800 CM, 0841 StatPhys | Dynamical systems, criticality |
| **Tokyo** | 統計力学, 非線形物理学 | Ising, chaos, synchronization |

## Quick Start

```bash
make          # Build all (library + tests + examples)
make test     # Run all 59 tests
make clean    # Remove build artifacts
```

## Directory Structure

```
mini-complex-systems/
├── Makefile                  # make/make test/make clean
├── README.md                 # This file
├── include/                  # 6 header files
│   ├── complex_systems.h     # Umbrella + utilities
│   ├── nonlinear_dynamics.h  # Chaos, maps, ODEs
│   ├── networks.h            # Graph theory, network models
│   ├── statistical_physics.h # SOC, percolation, Ising
│   ├── synchronization.h     # Kuramoto, Winfree
│   └── cellular_automata.h   # CA, Game of Life, Langton ant
├── src/                      # 6 C source files
│   ├── complex_systems.c     # RNG, float utils
│   ├── nonlinear_dynamics.c  # Logistic, Lorenz, Lyapunov
│   ├── networks.c            # ER, WS, BA, centrality
│   ├── statistical_physics.c # Sandpile, percolation, Ising
│   ├── synchronization.c     # Kuramoto integration
│   └── cellular_automata.c   # CA, GoL, Langton ant
├── tests/                    # 4 test files (59 tests)
│   ├── test_nonlinear_dynamics.c
│   ├── test_networks.c
│   ├── test_statistical_physics.c
│   └── test_synchronization_ca.c
├── examples/                 # 3 end-to-end examples
│   ├── bifurcation_diagram.c # Logistic map r→x,λ CSV
│   ├── sandpile_demo.c       # BTW SOC with statistics
│   └── epidemic_spread.c     # SIR on ER/WS/BA networks
└── docs/                     # 5 knowledge documents
    ├── knowledge-graph.md    # L1-L9 complete itemization
    ├── coverage-report.md    # Per-level status assessment
    ├── gap-report.md         # Missing items and priorities
    ├── course-alignment.md   # 9-school course mapping
    └── course-tree.md        # Prerequisite dependencies
```

## References

- Strogatz, S.H. (2015) *Nonlinear Dynamics and Chaos*. 2nd ed. Westview.
- Barabási, A.-L. (2016) *Network Science*. Cambridge.
- Newman, M.E.J. (2010) *Networks: An Introduction*. Oxford.
- Bak, P. (1996) *How Nature Works: The Science of Self-Organized Criticality*. Copernicus.
- Wolfram, S. (2002) *A New Kind of Science*. Wolfram Media.
- Stauffer, D. & Aharony, A. (1994) *Introduction to Percolation Theory*. 2nd ed. CRC.
- Newman, M.E.J. & Barkema, G.T. (1999) *Monte Carlo Methods in Statistical Physics*. Oxford.
- Kuramoto, Y. (1975) *Self-entrainment of a population of coupled nonlinear oscillators*. Springer.
- Acebrón, J.A. et al. (2005) *The Kuramoto model*. Rev. Mod. Phys. 77:137.



