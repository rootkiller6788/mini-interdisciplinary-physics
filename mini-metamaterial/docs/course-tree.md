# Course Dependency Tree — mini-metamaterial

## Prerequisites (Knowledge assumed from other mini-pure-physics modules)

```
mini-classical-mechanics
├── Lagrangian/Hamiltonian formalism
├── Variational principles
└── Coordinate transformations
    │
mini-electromagnetism
├── Maxwell's equations (time/frequency domain)
├── Plane waves, Poynting vector
├── Boundary conditions at interfaces
├── Snell's law, Fresnel equations
└── Wave impedance, reflection/transmission
    │
mini-solid-state-physics
├── Drude model for free electrons
├── Lorentz oscillator for bound electrons
├── Effective mass concept
└── Band structure from periodic potentials
    │
mini-computational-physics
├── Numerical integration (KK integrals)
├── Transfer matrix method
├── Fixed-point iteration (bistability)
└── Hilbert transforms
    │
┌───┴───────────────────────────────────────┐
│           mini-metamaterial               │
│                                           │
│ L1: 20 core type definitions              │
│ L2: 16 physics concepts                   │
│ L3: 8 mathematical structures             │
│ L4: 10 fundamental laws                   │
│ L5: 9 computational methods               │
│ L6: 15 canonical systems                  │
│ L7: 8 application areas                   │
│ L8: 8 advanced topics                     │
│ L9: Research frontiers (documented)       │
└───────────────────────────────────────────┘
    │
    ├── mini-quantum-mechanics (PT-symmetry, quantum metamaterials)
    ├── mini-general-relativity (transformation optics ↔ metric engineering)
    ├── mini-optics-photonics (metalens, beam steering, OAM)
    ├── mini-quantum-field-theory (vacuum engineering, Casimir metamaterials)
    └── mini-condensed-matter (topological metamaterials, band engineering)
```

## Internal Dependency Graph

```
metamaterial_core.h ─────────────────────────────────────────────────────┐
  │ (fundamental types, complex math, classification)                     │
  ├── effective_medium.h ── (MG, Bruggeman, HS, Drude, Lorentz, SRR)      │
  │     └── effective_medium.c                                            │
  ├── dispersion.h ── (n(ε,μ), Snell's law, negative refraction, ENZ)     │
  │     └── dispersion.c                                                  │
  ├── s_parameters.h ── (T-matrix, NRW, Smith, impedance matching)         │
  │     └── s_parameters.c                                                │
  ├── transformation_optics.h ── (cloaks, Jacobian, concentrator, rotator) │
  │     └── transformation_optics.c                                       │
  ├── metasurface.h ── (metalens, beam steering, OAM, PB-phase, hologram) │
  │     ├── dispersion.h (generalized Snell)                              │
  │     └── metasurface.c                                                 │
  ├── kramers_kronig.h ── (KK integrals, f-sum rule, Hilbert transform)   │
  │     └── kramers_kronig.c                                              │
  └── nonlinear_meta.h ── (Kerr, bistability, PT, temporal, tunable)      │
        └── nonlinear_meta.c                                              │
```

## L9 Research Frontiers Map

```
Current metamaterial research frontiers touching this module:

1. Space-time modulated metamaterials
   → temporal interface: time_refraction_frequency()
   → parametric gain: parametric_gain_coefficient()

2. Active & programmable metamaterials
   → varactor tuning: varactor_tuned_resonance()
   → phase-change (VO₂): vo2_permittivity_transition()
   → graphene gating: graphene_conductivity()

3. Non-Hermitian & topological photonics
   → PT-symmetry: pt_eigenfrequencies()
   → exceptional points: pt_exceptional_point_threshold()

4. Quantum metamaterials
   → Enhanced nonlinearity: enhanced_chi3()
   → Bistability (mesoscopic quantum effects): optical_bistability_transmission()

5. Machine learning for metamaterial design
   → Phase profile optimization
   → Inverse design of meta-atoms
   → (Future work: neural network surrogate models)
```
