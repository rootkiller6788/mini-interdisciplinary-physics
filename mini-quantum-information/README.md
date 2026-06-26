# mini-quantum-information — Quantum Information Theory

> Reference: Nielsen & Chuang (2010), Preskill's Caltech Ph219/CS219,
>            MIT 8.370/8.371, Wilde (2013), Watrous (2018).

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (13 struct/pdef types)
- **L2 Core Concepts**: Complete (10/10 concepts)
- **L3 Mathematical Structures**: Complete (8/8 structures)
- **L4 Fundamental Laws**: Complete (8 laws, C + Lean)
- **L5 Algorithms/Methods**: Complete (10 algorithms)
- **L6 Canonical Systems**: Complete (10 systems, 4 examples)
- **L7 Applications**: Complete (5 applications)
- **L8 Advanced Topics**: Complete (7 topics)
- **L9 Research Frontiers**: Partial (5 documented)

**Score: 17/18** · **Line count: 5943 (include/ + src/)** · **All tests pass**

---

## Quick Start

```bash
cd mini-quantum-information
make test          # run all tests
make examples      # build examples
./build/example_teleportation   # quantum teleportation demo
./build/example_bb84            # BB84 QKD demo
./build/example_bell_test       # CHSH Bell test
./build/example_grover          # Grover's search demo
```

## Directory Structure

```
mini-quantum-information/
├── Makefile                    # make test 一键通过
├── README.md                   # 本文
├── include/                    # 头文件 (6个)
│   ├── quantum_state.h         # Qubit, density matrix, multi-qubit states
│   ├── quantum_gate.h          # Pauli, Clifford, universal gates, circuits
│   ├── quantum_algorithm.h     # QFT, Grover, Shor, VQE, DJ, Simon
│   ├── quantum_measurement.h   # Born rule, POVM, BB84, tomography
│   ├── quantum_error.h         # QEC codes, stabilizer formalism, surface code
│   └── quantum_channel.h       # Kraus channels, capacities, Stinespring
├── src/                        # C 实现 (6个 + 1 Lean)
│   ├── quantum_state.c         # 1027 lines
│   ├── quantum_gate.c          # 702 lines
│   ├── quantum_algorithm.c     # 790 lines
│   ├── quantum_measurement.c   # 686 lines
│   ├── quantum_error.c         # 800 lines
│   ├── quantum_channel.c       # 633 lines
│   └── quantum_knowledge.lean  # Lean 4 formalization
├── tests/                      # assert-based 测试 (2个)
│   ├── test_state.c            # State operations tests
│   └── test_gate.c             # Gate operations tests
├── examples/                   # 端到端示例 (4个)
│   ├── example_teleportation.c
│   ├── example_bb84.c
│   ├── example_bell_test.c
│   └── example_grover.c
└── docs/                       # 知识文档
    ├── knowledge-graph.md      # 九层知识覆盖表
    ├── coverage-report.md      # 覆盖评估
    ├── gap-report.md           # 缺失知识点
    ├── course-alignment.md     # 九校课程映射
    └── course-tree.md          # 前置依赖树
```

## Core Definitions (L1)

| Type | Definition | File |
|------|-----------|------|
| `qubit_t` | Qubit state α|0⟩ + β|1⟩ | `quantum_state.h` |
| `density_matrix_1q_t` | Single-qubit density operator (2×2) | `quantum_state.h` |
| `density_matrix_2q_t` | Two-qubit density operator (4×4) | `quantum_state.h` |
| `state_vector_t` | N-qubit state vector (dim 2^N) | `quantum_state.h` |
| `gate_1q_t` | Single-qubit unitary gate (2×2) | `quantum_gate.h` |
| `gate_2q_t` | Two-qubit unitary gate (4×4) | `quantum_gate.h` |
| `povm_1q_t` | Positive Operator-Valued Measure | `quantum_measurement.h` |
| `kraus_channel_1q_t` | CPTP quantum channel | `quantum_channel.h` |
| `stabilizer_group_t` | Stabilizer group for QEC | `quantum_error.h` |
| `pauli_operator_t` | Pauli group element | `quantum_error.h` |
| `quantum_circuit_t` | Quantum circuit representation | `quantum_gate.h` |
| `bb84_session_t` | BB84 QKD session state | `quantum_measurement.h` |

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Born rule | P(i) = Tr(Π_i ρ) | `qubit_prob0/1()`, `sv_probability()` |
| No-cloning | ∄U: U|ψ⟩|0⟩ = |ψ⟩|ψ⟩ ∀|ψ⟩ | `no_cloning_bound()` |
| Tsirelson bound | S ≤ 2√2 | `chsh_tsirelson_bound()` |
| Holevo bound | χ = S(Σp_i ρ_i) - Σp_i S(ρ_i) | `holevo_information()` |
| von Neumann entropy | S(ρ) = -Tr(ρ log₂ ρ) | `dm_von_neumann_entropy()` |
| Helstrom bound | P_err ≥ (1 - ||p₀ρ₀ - p₁ρ₁||₁)/2 | `helstrom_bound()` |
| HSW theorem | C(Φ) ≥ max χ | `channel_classical_capacity_lower()` |
| Knill-Laflamme condition | P E_i† E_j P = c_ij P | `qec_*_cycle()` |

## Core Algorithms (L5)

| Algorithm | Complexity | Implementation |
|-----------|-----------|---------------|
| Quantum Fourier Transform | O(n²) gates | `qft_direct()`, `qft_inverse_direct()` |
| Grover's search | O(√N) | `grover_search()`, `grover_simulate()` |
| Shor's factoring | O((log N)³) | `shor_period_finding()`, `shor_factor()` |
| Quantum phase estimation | O(1/ε) | `quantum_phase_estimation()` |
| Deutsch-Jozsa | O(1) | `deutsch_jozsa()`, `deutsch_jozsa_simulate()` |
| Simon's algorithm | O(n) | `simons_algorithm()` |
| VQE | Heuristic | `vqe_expectation()`, `vqe_optimize()` |
| Quantum counting | O(√N) | `quantum_counting()` |

## Canonical Problems (L6)

| Problem | Example | Reference |
|---------|---------|-----------|
| Bell inequality violation | `examples/example_bell_test.c` | CHSH (1969), Aspect (1982) |
| Quantum teleportation | `examples/example_teleportation.c` | Bennett et al. (1993) |
| BB84 key distribution | `examples/example_bb84.c` | Bennett-Brassard (1984) |
| Grover's search | `examples/example_grover.c` | Grover (1996) |
| Quantum error correction | `src/quantum_error.c` | Shor (1995), Steane (1996) |

## 九校课程映射 (L0)

| School | Course | Key Topics Covered |
|--------|--------|-------------------|
| **MIT** | 8.370/8.371 Quantum Computation | Qubits, gates, algorithms, QEC |
| **Stanford** | PHYSICS 470 / CS 269 | QIT foundations, CHSH, QKD |
| **Berkeley** | CS 294 Quantum Computing | Algorithms, NISQ, VQE |
| **Caltech** | Ph 219 / CS 219 (Preskill) | Stabilizers, fault tolerance, capacities |
| **Princeton** | PHY 567 Quantum Information | Entanglement measures, Shannon theory |
| **Cambridge** | Part III QIT | Channel capacities, Holevo, tomography |
| **Oxford** | QIT | Mathematical rigor, Choi-Jamiolkowski |
| **ETH** | 402-0891 | Noise channels, coding theorems |
| **Tokyo** | 量子信息科学 | Fundamental algorithms, QKD |

## Reference Textbooks

| Text | Authors | Topics |
|------|---------|--------|
| Quantum Computation & Quantum Information | Nielsen & Chuang (2010) | Comprehensive |
| Quantum Information Theory | Wilde (2013, arXiv:1106.1445) | Channel capacities |
| Theory of Quantum Information | Watrous (2018) | Mathematical foundations |
| Lecture Notes for Ph219/CS219 | Preskill (Caltech) | QEC, fault tolerance |
| Quantum Information Meets Quantum Matter | Zeng, Chen, Zhou, Wen (2019) | Topological codes |

---

*Code count: 1305 (include/) + 4638 (src/) = 5943 lines. No fillers — each function implements an independent knowledge point.*



