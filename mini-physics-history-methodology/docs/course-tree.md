# Course Tree — mini-physics-history-methodology

## Prerequisite Dependency Graph

```
mini-physics-history-methodology
├── Prerequisites (from other modules):
│   ├── mini-classical-mechanics (Newton's laws, Kepler's laws)
│   ├── mini-electromagnetism (Maxwell's equations)
│   ├── mini-thermodynamics-statphys (Boltzmann, entropy)
│   ├── mini-quantum-mechanics (Schrodinger, uncertainty principle)
│   ├── mini-general-relativity (Einstein field equations)
│   └── mini-particle-physics (Standard Model, Higgs)
│
├── Internal Dependencies:
│   physics_history.h        ← (base structures used by all)
│   paradigm_model.h         ← physics_history.h
│   scientific_methodology.h ← (independent)
│   bayesian_confirmation.h  ← (independent)
│   scientometrics.h         ← (independent)
│   fermi_estimation.h       ← (independent)
│
└── Consumed by (other modules):
    └── All modules benefit from the history/methodology framework
```

## Learning Pathway

1. **Start**: physics_history.h → understand key physicists, discoveries, paradigms
2. **Core**: scientific_methodology.h → Popper, induction, falsification
3. **Depth**: paradigm_model.h → Kuhn's full theory, revolutions
4. **Quantitative**: bayesian_confirmation.h → Bayesian reasoning in science
5. **Meta**: scientometrics.h → measuring and analyzing science itself
6. **Practical**: fermi_estimation.h → order-of-magnitude estimation skills

## Research Frontiers (L9)
- AI-driven scientific discovery (AlphaFold, symbolic regression)
- Metascience and replication crisis methodologies
- Quantum foundations (measurement problem, interpretations)
