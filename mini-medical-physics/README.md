# mini-medical-physics — 医学物理

> C implementation of medical physics: diagnostic radiology, radiation dosimetry, MRI physics, nuclear medicine, ultrasound, and Monte Carlo transport.

## Module Status: **COMPLETE** ✅

| Level | Name | Status |
|-------|------|--------|
| L1 | Definitions | **Complete** — 20 struct/enum types |
| L2 | Core Concepts | **Complete** — 8 core concepts |
| L3 | Math Structures | **Complete** — ODE, integration, statistics |
| L4 | Fundamental Laws | **Complete** — 11 laws verified by tests |
| L5 | Algorithms | **Complete** — 13 methods (RK4, MC, TMR, etc.) |
| L6 | Canonical Systems | **Complete** — 6 systems (CTDI, SE/GE, PDD, etc.) |
| L7 | Applications | **Complete** — CT/MRI/Proton/NM (4 apps) |
| L8 | Advanced Topics | **Partial+** — MC variance reduction, dual-energy |
| L9 | Research Frontiers | **Partial** — Documented |

**Score: 16/18** · **Lines (include/ + src/): 5,871** · **Tests: 138/138 PASS**

## Core Definitions

| Definition | Type | Description |
|-----------|------|-------------|
| `AttenuationCoeff` | struct | Linear & mass attenuation coefficients |
| `HalfValueLayer` | struct | HVL, TVL, beam quality index |
| `HounsfieldUnit` | struct | CT number HU = 1000×(μ−μ_w)/μ_w |
| `AbsorbedDose` | struct | Dose in Gy = J/kg |
| `LinearEnergyTransfer` | struct | LET in keV/μm, restricted LET |
| `BraggPeak` | struct | Proton/ion depth-dose peak |
| `LarmorFrequency` | struct | ν₀ = γ̄·B₀ |
| `MRISignal` | struct | T1, T2, T2*, M0, TR, TE |
| `BlochState` | struct | Mx, My, Mz evolution |
| `Radionuclide` | struct | T½, λ, activity, N |
| `EffectiveDecay` | struct | Physical + biological decay |
| `UltrasoundWave` | struct | c, Z, α, λ, pulse |
| `DopplerShift` | struct | fd = 2f₀·v·cosθ/c |

## Core Theorems

| Theorem | Formula | Verification |
|---------|---------|-------------|
| Beer-Lambert Law | I = I₀·e⁻ᵅˣ | `xray_attenuation()` → PASS |
| Larmor Equation | ω₀ = γB₀ | `larmor_frequency_calc()` → PASS |
| Bloch Equations | dM/dt = γM×B − (Mxî+Myĵ)/T₂ − (Mz−M₀)k̂/T₁ | RK4 → PASS |
| Bethe-Bloch Formula | S/ρ = K·(z²/β²)·(Z/A)·[ln(2mₑc²β²γ²/I)−β²] | `bethe_bloch_simplified()` → PASS |
| Bragg-Kleeman Rule | R = α·Eᵖ/ρ | `bragg_peak_calc()` → PASS |
| Radioactive Decay | A(t) = A₀·e⁻ˡᵗ | `radioactive_decay_activity()` → PASS |
| Compton Scattering | E' = E/[1+(E/mₑc²)(1−cosθ)] | `compton_scattered_energy_keV()` → PASS |
| Doppler Shift | Δf = 2f₀·v·cosθ/c | `doppler_shift_calc()` → PASS |
| Inverse Square Law | D₂ = D₁·(d₁/d₂)² | `dose_at_distance()` → PASS |
| ICRP Effective Dose | E = Σw_T·H_T | `effective_dose_calc()` → PASS |
| Rose Model | SNR = C·√(A·q) | `rose_detectability_snr()` → PASS |

## Core Algorithms

| Algorithm | Location |
|-----------|----------|
| RK4 Bloch integration | `bloch_rk4_step()` in `mri_physics.c` |
| Kahn Compton sampling | `compton_sample_angle_kahn()` in `radiology_physics.c` |
| PDD depth-dose curve | `pdd_photon()` in `radiation_dosimetry.c` |
| TMR/TPR computation | `tmr_calc()`, `tpr_calc()` in `radiation_dosimetry.c` |
| Monitor unit calculation | `monitor_units_photon()` in `radiation_dosimetry.c` |
| MIRD organ dosimetry | `mird_organ_dose_Gy()` in `nuclear_medicine.c` |
| SUV quantification | `suv_calc()` in `nuclear_medicine.c` |
| Photon free-path MC | `photon_free_path_cm()` in `monte_carlo.c` |
| Dual-energy decomposition | `dual_energy_decomposition()` in `radiology_physics.c` |

## Classic Problems

| Problem | Solution |
|---------|---------|
| CT dose index (CTDI) | `ctdi_vol_mGy()` |
| Spin echo contrast (T1w/T2w/PD) | `spin_echo_signal()` |
| Proton Bragg peak depth | `bragg_peak_calc()` |
| Gradient echo Ernst angle | `ernst_angle_deg()` |
| PET NECR optimization | `pet_NECR()` |
| Shielding barrier thickness | `required_thickness_hvl()` |

## Directory Structure

```
mini-medical-physics/
├── Makefile                    # make test (138 tests pass)
├── README.md                   # This file
├── include/
│   ├── medical_physics.h       # Core types, constants, utilities
│   ├── radiology_physics.h     # X-ray, CT, attenuation
│   ├── radiation_dosimetry.h   # Dose, Bethe-Bloch, PDD, TMR
│   ├── mri_physics.h           # Larmor, Bloch, signal equations
│   └── nuclear_medicine.h      # Decay, MIRD, SUV, PET
├── src/
│   ├── radiology_physics.c     # 574 lines
│   ├── radiation_dosimetry.c   # 638 lines
│   ├── mri_physics.c           # 560 lines
│   ├── nuclear_medicine.c      # 423 lines
│   ├── ultrasound_physics.c    # 358 lines
│   ├── radiation_protection.c  # 401 lines
│   ├── image_quality.c         # 390 lines
│   ├── monte_carlo.c           # 449 lines
│   └── medical_physics_util.c  # 150 lines
├── tests/
│   └── test_medical_physics.c  # 138 tests, all pass
├── examples/
│   ├── example_ct_dose.c       # CT dose calculation
│   ├── example_mri_sim.c       # MRI signal simulation
│   └── example_radiation_therapy.c  # RT planning physics
└── docs/
    ├── knowledge-graph.md      # L1-L9 knowledge map
    ├── coverage-report.md      # Coverage assessment
    ├── gap-report.md           # Missing topics
    ├── course-alignment.md     # Nine-school curriculum mapping
    └── course-tree.md          # Prerequisite dependency tree
```

## Nine-School Curriculum Mapping

| School | Key Courses | Topics Mapped |
|--------|------------|---------------|
| MIT | 22.01, HST.583 | Nuclear medicine, fMRI |
| Stanford | RAD 101, RAD 206 | Imaging physics, RT |
| Berkeley | NE 101, BIOE 165 | Attenuation, image science |
| Cambridge | Part II Medical | Full medical physics |
| Oxford | Medical Physics MSc | AAPM-aligned |
| ETH | 227-0391-00L | Medical imaging systems |
| Princeton | PHY 562 | Biological physics |
| Caltech | APh/BE 162 | Physical biology |
| 東京大学 | 医学物理工学 | Radiation oncology |

## References

- Bushberg, Seibert, Leidholdt & Boone, *The Essential Physics of Medical Imaging* (3rd Ed., 2012)
- Cherry, Sorenson & Phelps, *Physics in Nuclear Medicine* (4th Ed., 2012)
- Attix, *Introduction to Radiological Physics and Radiation Dosimetry* (1986)
- Haacke, Brown, Thompson & Venkatesan, *MRI: Physical Principles and Sequence Design* (2nd Ed., 2014)
- Khan, *The Physics of Radiation Therapy* (5th Ed., 2014)
- ICRP Publication 103 (2007)
- AAPM TG-43, TG-51, TG-71 Reports
- NCRP Reports 147, 151
- Szabo, *Diagnostic Ultrasound Imaging* (2nd Ed., 2014)
- Barrett & Myers, *Foundations of Image Science* (2004)

