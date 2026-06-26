# Mini Interdisciplinary Physics

A collection of **from-scratch, zero-dependency C implementations** of university-level interdisciplinary physics. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code across climate science, complex systems, econophysics, geophysics, medical physics, metamaterials, multiphysics engineering, history & methodology of physics, and quantum information.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-climate-physics](mini-climate-physics/) | Radiative forcing, energy balance, greenhouse effect, radiative-convective equilibrium, Stefan-Boltzmann, Clausius-Clapeyron, Beer-Lambert | MIT 12.003, MIT 12.340 |
| [mini-complex-systems](mini-complex-systems/) | Nonlinear dynamics, chaos, network science, self-organized criticality, cellular automata, agent-based modeling, percolation, synchronization | MIT 8.334, Stanford PHYSICS 370 |
| [mini-econophysics](mini-econophysics/) | GBM, Black-Scholes PDE, Pareto distributions, RMT, volatility clustering, GARCH, VaR, market microstructure, systemic risk | MIT 14.44, Stanford MS&E 245G |
| [mini-geophysics](mini-geophysics/) | PREM Earth model, seismology, geomagnetism, gravity anomalies, geothermal heat flow, plate kinematics, mantle convection | MIT 12.002, Caltech Ge 110 |
| [mini-medical-physics](mini-medical-physics/) | Radiological physics, radiation dosimetry, MRI physics, nuclear medicine, ultrasound imaging, AAPM TG protocols | Harvard-MIT HST.584, Duke MP |
| [mini-metamaterial](mini-metamaterial/) | Negative refractive index, effective medium theory, metasurfaces, Kramers-Kronig relations, dispersion engineering, cloaking | Stanford EE 236C, Caltech EE 152 |
| [mini-multiphysics-engineering](mini-multiphysics-engineering/) | Electro-thermal coupling, FSI, thermoelectric Seebeck-Peltier, piezoelectricity, Picard/Newton coupling framework | MIT 2.092, ETH 151-0360 |
| [mini-physics-history-methodology](mini-physics-history-methodology/) | Kuhn paradigms, Lakatos research programmes, Fermi estimation, Bayesian confirmation, scientific methodology, physics epochs | Stanford PHYSICS 240, Cambridge HPS |
| [mini-quantum-information](mini-quantum-information/) | Deutsch-Jozsa, Grover, Shor, QFT, phase estimation, quantum error correction, quantum channels, quantum measurement | MIT 8.371/8.372, Caltech Ph 219/CS 219 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and textbook references
- **Practical demos** — climate simulations, network visualizations, option pricing, seismic wave propagation, MRI reconstruction, metamaterial dispersion, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-climate-physics
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-interdisciplinary-physics/
├── mini-climate-physics/              # Climate & Planetary Physics
├── mini-complex-systems/              # Nonlinear Dynamics & Networks
├── mini-econophysics/                 # Financial Physics & Risk
├── mini-geophysics/                   # Solid Earth Geophysics
├── mini-medical-physics/              # Medical Imaging & Dosimetry
├── mini-metamaterial/                 # Metamaterials & Metasurfaces
├── mini-multiphysics-engineering/     # Coupled Multiphysics Solvers
├── mini-physics-history-methodology/  # History & Philosophy of Physics
└── mini-quantum-information/          # Quantum Computation & Information

```

## License

MIT
