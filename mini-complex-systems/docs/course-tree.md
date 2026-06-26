# Course Tree — mini-complex-systems

## Prerequisite Dependency Graph

```
mini-complex-systems
├── mini-classical-mechanics (Hamiltonian mechanics, ODEs)
│   └── nonlinear_dynamics.c (dynamical systems, chaos)
├── mini-thermodynamics-statphys (statistical ensembles, phase transitions)
│   └── statistical_physics.c (Ising, percolation, SOC)
├── mini-computational-physics (numerical methods, RK4, MC)
│   ├── nonlinear_dynamics.c (RK4 for Lorenz/Rössler)
│   ├── networks.c (graph algorithms, BFS)
│   └── synchronization.c (RK4 for Kuramoto)
├── mini-quantum-mechanics (Hilbert spaces, operators)
│   └── (L9: quantum complex systems — future)
└── mini-solid-state-physics (lattice models, critical phenomena)
    └── statistical_physics.c (Ising on lattice, finite-size scaling)
```

## Internal Dependency Tree

```
nonlinear_dynamics.h
├── Concepts: 1D maps, ODE systems, chaos theory
├── Requires: calculus (derivatives), linear algebra (eigenvalues)
└── Feeds into: complex_systems.h

networks.h
├── Concepts: graph theory, random graphs, community structure
├── Requires: probability (ER, WS, BA), algorithm design (BFS)
├── Uses: xorshift64 RNG from complex_systems.h
└── Feeds into: complex_systems.h

statistical_physics.h
├── Concepts: critical phenomena, SOC, percolation, Ising
├── Requires: statistical mechanics, Monte Carlo
├── Uses: xorshift64 RNG from complex_systems.h
└── Feeds into: complex_systems.h

synchronization.h
├── Concepts: coupled oscillators, phase transitions
├── Requires: ODE theory, mean-field theory
├── Uses: RK4, order parameter computation
└── Feeds into: complex_systems.h

cellular_automata.h
├── Concepts: discrete computation, emergence, universality
├── Requires: computer science (Turing completeness)
├── Uses: xorshift64 RNG from complex_systems.h
└── Feeds into: complex_systems.h

complex_systems.h
├── Umbrella header: includes all above
├── Provides: RNG (xorshift64), floating-point utilities
└── Entry point for applications
```

## Topic Hierarchy
```
Complex Systems
│
├── Nonlinear Dynamics & Chaos
│   ├── 1D Maps (Logistic, Tent, Sine, Cubic)
│   │   ├── Fixed Points & Stability
│   │   ├── Periodic Orbits & Period Detection
│   │   ├── Bifurcations & Feigenbaum Universality
│   │   └── Lyapunov Exponents
│   ├── 2D Maps (Hénon)
│   └── Continuous Systems (Lorenz, Rössler)
│       ├── Strange Attractors
│       ├── Poincaré Maps
│       └── Time Series Analysis (DFA, Power Spectrum)
│
├── Network Science
│   ├── Graph Theory Fundamentals
│   │   ├── Adjacency / Laplacian
│   │   ├── BFS & Shortest Paths
│   │   └── Connected Components
│   ├── Random Graph Models
│   │   ├── Erdős-Rényi G(N,p)
│   │   ├── Watts-Strogatz (Small-World)
│   │   ├── Barabási-Albert (Scale-Free)
│   │   └── Configuration Model
│   ├── Network Metrics
│   │   ├── Degree Distribution & Power-Law Fit
│   │   ├── Clustering Coefficient
│   │   ├── Path Length & Diameter
│   │   └── Centrality (Degree, Betweenness, Closeness,
│   │         Eigenvector, PageRank)
│   ├── Community Detection
│   │   ├── Modularity
│   │   └── Girvan-Newman Algorithm
│   └── Dynamics on Networks
│       ├── SIR Epidemic Spreading
│       └── Network Robustness (Failure/Attack)
│
├── Statistical Physics of Complex Systems
│   ├── Self-Organized Criticality
│   │   ├── BTW Sandpile Model
│   │   ├── Avalanche Statistics
│   │   └── 1/f Noise
│   ├── Percolation Theory
│   │   ├── Site / Bond Percolation
│   │   ├── Hoshen-Kopelman Clustering
│   │   ├── Spanning Clusters
│   │   └── Finite-Size Scaling
│   ├── Ising Model
│   │   ├── Metropolis Monte Carlo
│   │   ├── Thermodynamic Observables
│   │   ├── Binder Cumulant
│   │   └── Onsager Exact Solution
│   └── Power-Law Statistics
│       ├── MLE Exponent Estimation
│       ├── Log-Binning
│       ├── KS Goodness-of-Fit Test
│       └── Zipf's Law
│
├── Synchronization
│   ├── Kuramoto Model
│   │   ├── Coupled Phase Oscillators
│   │   ├── Order Parameter (r, ψ)
│   │   ├── Frequency Distributions
│   │   ├── Phase Transition at K_c
│   │   └── Mean-Field Theory
│   └── Advanced
│       ├── Winfree Model
│       ├── Coherence Matrix
│       └── Entrained Cluster Detection
│
└── Cellular Automata
    ├── 1D Elementary CA
    │   ├── Wolfram Rules (0-255)
    │   ├── Wolfram Classes I-IV
    │   ├── Rule 30 (Chaotic / PRNG)
    │   └── Rule 110 (Turing-Complete)
    ├── Conway's Game of Life
    │   ├── Still Lifes, Oscillators, Spaceships
    │   ├── Glider, Glider Gun
    │   └── Computational Universality
    ├── Langton's Ant
    │   ├── Emergent Highway
    │   └── Universal Computation
    ├── Outer Totalistic 2D CA
    │   ├── Life-Like Rules (B/S notation)
    │   └── HighLife
    └── CA Complexity Analysis
        ├── Shannon Entropy
        ├── Mutual Information
        └── Kolmogorov Complexity (LZ)
```
