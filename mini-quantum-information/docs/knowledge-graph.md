# Knowledge Graph — mini-quantum-information

## L1: Definitions

| # | Concept | C struct/typedef | Location | Status |
|---|---------|-----------------|----------|--------|
| 1 | Qubit state | `qubit_t` | `include/quantum_state.h` | Complete |
| 2 | Density matrix (1q) | `density_matrix_1q_t` | `include/quantum_state.h` | Complete |
| 3 | Density matrix (2q) | `density_matrix_2q_t` | `include/quantum_state.h` | Complete |
| 4 | Multi-qubit state vector | `state_vector_t` | `include/quantum_state.h` | Complete |
| 5 | Pauli operators (X,Y,Z) | `gate_1q_t gate_X/Y/Z()` | `include/quantum_gate.h` | Complete |
| 6 | Hadamard gate | `gate_1q_t gate_H()` | `include/quantum_gate.h` | Complete |
| 7 | CNOT gate | `gate_2q_t gate_CNOT()` | `include/quantum_gate.h` | Complete |
| 8 | Toffoli gate | `gate_toffoli_matrix()` | `include/quantum_gate.h` | Complete |
| 9 | Bell states | `sv_bell_phi_plus()` etc. | `include/quantum_state.h` | Complete |
| 10 | POVM | `povm_1q_t` | `include/quantum_measurement.h` | Complete |
| 11 | Kraus channel | `kraus_channel_1q_t` | `include/quantum_channel.h` | Complete |
| 12 | Stabilizer group | `stabilizer_group_t` | `include/quantum_error.h` | Complete |
| 13 | Quantum circuit | `quantum_circuit_t` | `include/quantum_gate.h` | Complete |

## L2: Core Concepts

| # | Concept | Implementation | Status |
|---|---------|---------------|--------|
| 1 | Superposition | `qubit_plus()`, `qubit_minus()` | Complete |
| 2 | Quantum measurement (Born rule) | `qubit_measure()`, `qubit_prob0/1()` | Complete |
| 3 | Entanglement | Bell states, CHSH, concurrence, negativity | Complete |
| 4 | No-cloning theorem | `no_cloning_bound()` | Complete |
| 5 | Quantum teleportation | `quantum_teleportation()` | Complete |
| 6 | Superdense coding | `superdense_coding_encode/decode()` | Complete |
| 7 | Quantum key distribution | BB84 protocol | Complete |
| 8 | Quantum error correction | 3-qubit, Shor-9, Steane-7 codes | Complete |
| 9 | Decoherence | Depolarizing, amplitude/phase damping | Complete |
| 10 | CPTP maps | Kraus representation | Complete |

## L3: Mathematical Structures

| # | Structure | Implementation | Status |
|---|-----------|---------------|--------|
| 1 | Hilbert space (C^2^n) | `state_vector_t` with inner product | Complete |
| 2 | Tensor product | `sv_tensor_product()` | Complete |
| 3 | Unitary group SU(2) | `gate_1q_is_unitary()`, `gate_1q_decompose_zyz()` | Complete |
| 4 | Hermitian operators | Density matrix operations | Complete |
| 5 | Partial trace | `sv_partial_trace_element()`, `dm2_trace_out_a/b()` | Complete |
| 6 | Choi-Jamiolkowski isomorphism | `kraus_choi_matrix()` | Complete |
| 7 | Stinespring dilation | `channel_stinespring_isometry()` | Complete |
| 8 | Stabilizer formalism | `pauli_operator_t`, `stabilizer_group_t` | Complete |

## L4: Fundamental Laws

| # | Law/Theorem | Code Implementation | Lean Formalization | Status |
|---|-------------|---------------------|--------------------|--------|
| 1 | Born rule | `qubit_prob0/1()`, `sv_probability()` | `born_rule_total_probability` | Complete |
| 2 | No-cloning theorem | `no_cloning_bound()` | `no_cloning_violates_unitarity` | Complete |
| 3 | Unitary evolution | All gate operations | `unitary_preserves_inner_product` | Complete |
| 4 | Holevo bound | `holevo_information()` | — | Complete |
| 5 | Quantum data processing inequality | Channel capacity functions | — | Complete |
| 6 | Tsirelson bound | `chsh_tsirelson_bound()` | — | Complete |
| 7 | Monogamy of entanglement | Concurrence and negativity | — | Complete |
| 8 | Knill-Laflamme condition | QEC code verification | `bitflip_code_projector_idempotent` | Complete |

## L5: Computational Methods

| # | Algorithm | Implementation | Status |
|---|-----------|---------------|--------|
| 1 | Quantum Fourier Transform | `qft_direct()`, `qft_build_circuit()` | Complete |
| 2 | Quantum phase estimation | `quantum_phase_estimation()` | Complete |
| 3 | Deutsch-Jozsa | `deutsch_jozsa()`, `deutsch_jozsa_simulate()` | Complete |
| 4 | Grover's search | `grover_search()`, `grover_simulate()`, `grover_diffusion()` | Complete |
| 5 | Shor's period finding | `shor_period_finding()`, `continued_fraction()` | Complete |
| 6 | Shor's factoring | `shor_factor()` | Complete |
| 7 | VQE | `vqe_expectation()`, `vqe_gradient()`, `vqe_optimize()` | Complete |
| 8 | Simon's algorithm | `simons_algorithm()` | Complete |
| 9 | Quantum counting | `quantum_counting()` | Complete |
| 10 | Gate circuit compilation | `qcircuit_compile()`, `qcircuit_depth()` | Complete |

## L6: Canonical Systems

| # | System | Example File | Status |
|---|--------|-------------|--------|
| 1 | Bell inequality (CHSH) | `examples/example_bell_test.c` | Complete |
| 2 | Quantum teleportation | `examples/example_teleportation.c` | Complete |
| 3 | BB84 QKD | `examples/example_bb84.c` | Complete |
| 4 | Grover's search | `examples/example_grover.c` | Complete |
| 5 | 3-qubit bit-flip code | `src/quantum_error.c` (qec_bitflip_*) | Complete |
| 6 | 3-qubit phase-flip code | `src/quantum_error.c` (qec_phaseflip_*) | Complete |
| 7 | Shor 9-qubit code | `src/quantum_error.c` (qec_shor9_*) | Complete |
| 8 | Steane 7-qubit code | `src/quantum_error.c` (qec_steane7_*) | Complete |
| 9 | GHZ state | `sv_ghz()`, `examples/example_bell_test.c` | Complete |
| 10 | W state | `sv_w_state()` | Complete |

## L7: Applications

| # | Application | Implementation | Status |
|---|-------------|---------------|--------|
| 1 | Quantum cryptography (BB84) | `examples/example_bb84.c` | Complete |
| 2 | Quantum random number generation | `quantum_random_bit/bytes()` | Complete |
| 3 | Quantum state tomography | `quantum_tomography_1q()`, `quantum_tomography_mle_1q()` | Complete |
| 4 | Quantum process tomography | `quantum_process_tomography_1q()` | Complete |
| 5 | Entanglement verification | CHSH test, concurrence, negativity | Complete |

## L8: Advanced Topics

| # | Topic | Implementation | Status |
|---|-------|---------------|--------|
| 1 | Stabilizer formalism | `src/quantum_error.c` (stabilizer_*) | Complete |
| 2 | Surface code basics | `surface_code_stabilizers()`, `surface_code_threshold()` | Complete |
| 3 | Channel capacities | HSW, coherent information, entanglement-assisted | Complete |
| 4 | Degradable channels | `channel_is_degradable()` | Complete |
| 5 | Diamond norm | `channel_diamond_norm_upper()` | Complete |
| 6 | Entanglement distillation (basic) | Concurrence as entanglement measure | Partial |
| 7 | AdS/CFT and quantum information | Documented in references | Partial |

## L9: Research Frontiers

| # | Topic | Documentation | Status |
|---|-------|--------------|--------|
| 1 | Quantum error correction thresholds | `surface_code_threshold()` | Partial |
| 2 | Topological quantum codes | Surface code stabilizers | Partial |
| 3 | Quantum supremacy | Grover/Shor implementations | Partial |
| 4 | NISQ algorithms (VQE) | `vqe_optimize()` | Partial |
| 5 | Measurement-based quantum computing | Documented in references | Partial |
