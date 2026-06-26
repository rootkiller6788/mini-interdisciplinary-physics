# Course Alignment — mini-quantum-information

## 九校课程映射 (Nine-School Course Mapping)

### MIT
- **8.370/8.371 Quantum Computation** (Chuang/Shor)
  - Ch.1-2: Qubits, gates → `quantum_state.h`, `quantum_gate.h`
  - Ch.3-4: Algorithms (QFT, Grover, Shor) → `quantum_algorithm.h`
  - Ch.5-6: Quantum error correction → `quantum_error.h`
  - Ch.7-8: Quantum information theory → `quantum_channel.h`

### Stanford
- **PHYSICS 470 / CS 269 Quantum Information**
  - Quantum foundations, CHSH, EPR → `quantum_measurement.h`
  - QKD, teleportation → `examples/example_bb84.c`, `example_teleportation.c`
  - Channel capacities → `quantum_channel.h`

### Berkeley
- **CS 294 / PHYS 229 Quantum Computing**
  - Algorithms emphasis: Grover, Shor, VQE → `quantum_algorithm.h`
  - NISQ era algorithms → VQE implementation

### Caltech
- **Ph 219 / CS 219 Quantum Computation** (Preskill)
  - Comprehensive quantum information theory
  - Stabilizer formalism → `quantum_error.h`
  - Fault tolerance, threshold theorem → `surface_code_threshold()`

### Princeton
- **PHY 567 / COS 567 Quantum Information**
  - Entanglement theory → `dm2_concurrence()`, `dm2_negativity()`
  - Quantum Shannon theory → `quantum_channel.h`

### Cambridge
- **Part III Quantum Information Theory**
  - Holevo bound, channel capacities → `quantum_channel.h`
  - Process tomography → `quantum_process_tomography_1q()`

### Oxford
- **QIT Quantum Information Theory**
  - Mathematical rigor: Choi-Jamiolkowski → `kraus_choi_matrix()`
  - Entanglement measures → `dm2_concurrence()`, `dm2_negativity()`

### ETH
- **402-0891 Quantum Information Theory**
  - Noise channels → `quantum_channel.h` (all built-in channels)
  - Coding theorems → `quantum_error.h`

### 东京大学
- **量子信息科学**
  - Fundamental algorithms → `quantum_algorithm.h`
  - Quantum cryptography → BB84 implementation
