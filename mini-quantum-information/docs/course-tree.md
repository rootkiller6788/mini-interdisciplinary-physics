# Course Tree — mini-quantum-information

## Prerequisites

```
Linear Algebra (C^n, inner products, eigenvalues)
  └── L3: Hilbert Space → quantum_state.h (state_vector_t)
Complex Analysis (complex numbers, exp(iθ))
  └── L3: Unitary Matrices → quantum_gate.h (gate_1q_t)
Probability Theory (Bayes rule, entropy)
  └── L7: Quantum Tomography → quantum_measurement.h
Classical Information Theory (Shannon entropy)
  └── L4: Holevo Bound → quantum_channel.h
```

## Internal Dependencies

```
quantum_state.h (L1 defs)
  ├── quantum_gate.h (L1 gates, depends on state vector)
  │     └── quantum_algorithm.h (L5 algorithms, depends on gates + state)
  ├── quantum_measurement.h (L2-L6, depends on state + gates)
  │     └── quantum_channel.h (L3-L4-L8, depends on state + measurement)
  └── quantum_error.h (L6-L8, depends on state + gates)
```

## Learning Path

1. **L1 → L2**: Qubits → Superposition → Bloch sphere → Entanglement
2. **L1 → L3**: Quantum gates → Unitarity → Gate decomposition → Tensor products
3. **L2 → L4**: Born rule → CHSH → No-cloning → Holevo bound
4. **L1+L3 → L5**: State vectors + Gates → QFT → Grover → Shor
5. **L2+L3 → L6**: Entanglement + Measurement → Bell test, BB84, Teleportation
6. **L2+L5 → L7**: BB84 → QRNG → Quantum tomography
7. **L3+L4 → L8**: Kraus channels → Stabilizers → Surface codes → Capacities

## Interdisciplinary Links

- **quantum-information → condensed-matter**: Topological codes (surface code = toric code)
- **quantum-information → particle-physics**: Entanglement entropy = holographic EE
- **quantum-information → cosmology**: Quantum fluctuations, decoherence
- **quantum-information → computer-science**: NP-complete problems, factoring (Shor → RSA)
