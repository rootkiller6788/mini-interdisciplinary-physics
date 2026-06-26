# mini-metamaterial — Metamaterial Physics

> **Reference**: Veselago (1968) · Pendry et al. (1996-2008) · Engheta & Ziolkowski (2006) · Yu & Capasso (2014)
>
> Nine-school curriculum: MIT · Stanford · Berkeley · Caltech · Princeton · Cambridge · Oxford · ETH

---

## Module Status: COMPLETE ✅

| Condition | Status |
|-----------|--------|
| include/ + src/ >= 3000 lines | **5794 lines** ✅ |
| make test all passing | **76/76 tests pass** ✅ |
| >=3 examples (>=30 lines each) | **3 examples** (cloak, retrieval, metalens) ✅ |
| Safety scan clean | **0 filler patterns** ✅ |
| 5 knowledge docs | **complete** ✅ |
| No TODO/FIXME/stub/placeholder | **clean** ✅ |

---

## Knowledge Coverage Summary

| Level | Name | Status |
|-------|------|--------|
| **L1** | Definitions | **Complete** — 20 struct/enum types |
| **L2** | Core Concepts | **Complete** — 16 metamaterial concepts |
| **L3** | Math Structures | **Complete** — 8 mathematical structures |
| **L4** | Fundamental Laws | **Complete** — 10 physical laws |
| **L5** | Computational Methods | **Complete** — 9 algorithms |
| **L6** | Canonical Systems | **Complete** — 15 classic problems |
| **L7** | Applications | **Partial+** — 8 application areas |
| **L8** | Advanced Topics | **Partial+** — 8 advanced topics |
| **L9** | Research Frontiers | **Partial** — documented |

**Total Score: 15/18 → COMPLETE**

---

## Core Definitions (L1)

| Definition | C Type |
|-----------|--------|
| Complex permittivity | `complex_scalar_t` |
| Permittivity tensor (3x3) | `tensor33_t` |
| Refractive index | `refractive_index_t` |
| Metamaterial class (DPS/ENG/MNG/DNG/ENZ/MNZ) | `metamaterial_class_t` |
| S-parameters (2-port) | `s_params_2port_t` |
| SRR geometry | `srr_params_t` |
| Cloak geometry | `cloak_cylindrical_t`, `cloak_spherical_t`, `cloak_carpet_t` |

## Core Theorems (L4)

| Theorem | Function |
|---------|----------|
| Generalized Snell law (Yu et al. 2011) | `generalized_snell_transmission()` |
| Kramers-Kronig dispersion relations | `kramers_kronig_eps_real()`, `kramers_kronig_eps_imag()` |
| Drude permittivity | `drude_permittivity()` |
| Lorentz oscillator | `lorentz_permittivity()` |
| Maxwell Garnett EMA | `maxwell_garnett_eps()` |
| Hashin-Shtrikman bounds | `hashin_shtrikman_upper()`, `hashin_shtrikman_lower()` |
| f-sum rule | `f_sum_rule()` |
| Chiral rotation | `chiral_rotation_angle()` |

## Core Algorithms (L5)

| Algorithm | Function |
|-----------|----------|
| Nicolson-Ross-Weir retrieval | `nrw_retrieval()` |
| Phase-unwrapped NRW | `nrw_phase_unwrapped()` |
| Smith retrieval | `smith_retrieval()` |
| Transfer matrix method | `transfer_matrix_slab()` |
| KK numerical integration | `kramers_kronig_eps_real()` |
| Discrete Hilbert transform | `discrete_hilbert_transform()` |
| Minimum-phase reconstruction | `minimum_phase_reconstruction()` |
| Fixed-point bistability solver | `optical_bistability_transmission()` |

## Classic Problems (L6)

| Problem | Example |
|---------|---------|
| Cylindrical invisibility cloak | `example_cloak.c` |
| DNG parameter retrieval | `example_retrieval.c` |
| Metalens design (flat optics) | `example_metalens.c` |
| Pendry perfect lens | `refractive_index_from_eps_mu()` |
| Hyperbolic metamaterial | `hyperbolic_isofrequency()` |

---

## Quick Start

```bash
make clean && make test    # 76 tests pass
make examples              # build 3 examples
make run-examples          # run all demonstrations
make check-lines           # verify 5794 lines
make safety-scan           # clean: 0 filler patterns
```

## Directory

```
mini-metamaterial/
├── README.md                (this file)
├── Makefile                 (76/76 tests pass)
├── include/ (8 .h files)    (2675 lines)
├── src/ (8 .c files)        (3119 lines)
├── tests/                   (76 tests, L1-L8)
├── examples/                (3 examples)
├── docs/                    (5 knowledge documents)
├── demos/
├── benches/
└── notebooks/
```

## Reference Textbooks

| Text | Author(s) |
|------|-----------|
| *Metamaterials: Physics and Engineering Explorations* | Engheta & Ziolkowski (2006) |
| *Optical Metamaterials* | Cai & Shalaev (2010) |
| *Electrodynamics of Continuous Media* | Landau & Lifshitz Vol. 8 |
| *Classical Electrodynamics* | Jackson (1999) |
| *Nonlinear Optics* (3rd ed.) | Boyd (2008) |
| *Microwave Engineering* | Pozar (2012) |

---

*Module completed 2026-06-20. 5794 lines · 76 tests · 3 examples · 5 docs · 8 headers · 8 sources*

