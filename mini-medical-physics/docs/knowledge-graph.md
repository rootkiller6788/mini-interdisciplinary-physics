# Knowledge Graph — mini-medical-physics

## L1: Definitions (Complete)

| Entry | C Struct/Typedef | Location |
|-------|-----------------|----------|
| Attenuation Coefficient | `AttenuationCoeff` | `medical_physics.h` |
| Half-Value Layer | `HalfValueLayer` | `medical_physics.h` |
| Hounsfield Unit | `HounsfieldUnit` | `medical_physics.h` |
| Absorbed Dose | `AbsorbedDose` | `medical_physics.h` |
| Linear Energy Transfer | `LinearEnergyTransfer` | `medical_physics.h` |
| Bragg Peak | `BraggPeak` | `medical_physics.h` |
| MRI Signal | `MRISignal` | `medical_physics.h` |
| Larmor Frequency | `LarmorFrequency` | `medical_physics.h` |
| Bloch State | `BlochState` | `medical_physics.h` |
| Ultrasound Wave | `UltrasoundWave` | `medical_physics.h` |
| Doppler Shift | `DopplerShift` | `medical_physics.h` |
| Radionuclide | `Radionuclide` | `medical_physics.h` |
| Effective Decay | `EffectiveDecay` | `medical_physics.h` |
| Image Quality | `ImageQuality` | `medical_physics.h` |
| Tissue Phantom | `TissuePhantom` | `medical_physics.h` |
| Dose Grid 3D | `DoseGrid3D` | `medical_physics.h` |
| KERMA | `KERMA` | `radiation_dosimetry.h` |
| Photon Interaction Type | `PhotonInteraction` enum | `medical_physics.h` |
| Radiation Type | `RadiationType` enum | `medical_physics.h` |
| Tissue Type | `TissueType` enum | `medical_physics.h` |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Exponential attenuation | `xray_attenuation()` in `radiology_physics.c` |
| NMR spin precession | `bloch_rhs_rotating_frame()` in `mri_physics.c` |
| Photon-matter interaction types | `interaction_probabilities()` in `radiology_physics.c` |
| Dose-response relationship | `equivalent_dose_calc()` in `radiation_dosimetry.c` |
| ALARA principle | `alara_annual_dose_constraint_mSv()` in `radiation_protection.c` |
| Image contrast mechanisms (T1/T2/PD) | `spin_echo_signal()` in `mri_physics.c` |
| Acoustic impedance mismatch | `intensity_reflection_coefficient()` in `ultrasound_physics.c` |
| Radioactive decay chain | `daughter_activity_generator()` in `nuclear_medicine.c` |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| Exponential decay | `radioactive_decay_activity()` in `nuclear_medicine.c` |
| Coupled ODE system (Bloch) | `bloch_rk4_step()` RK4 integrator in `mri_physics.c` |
| Linear algebra (dual-energy) | `dual_energy_decomposition()` in `radiology_physics.c` |
| Numerical integration | `trapz_integral()` in `medical_physics_util.c` |
| Root finding | `newton_raphson()` in `medical_physics_util.c` |
| Bilinear interpolation | `bilinear_interp()` in `medical_physics_util.c` |
| Fourier transform (k-space) | `k_space_step()` in `mri_physics.c` |
| Poisson/Gaussian statistics | `poisson_prob()`, `gaussian_pdf()` in `medical_physics_util.c` |

## L4: Fundamental Laws (Complete)

| Law | Implementation | Verification |
|-----|---------------|-------------|
| Beer-Lambert: I = I₀ e^{-μx} | `xray_attenuation()` | `test_radiology()` → PASS |
| Larmor: ω₀ = γ B₀ | `larmor_frequency_calc()` | `test_mri()` → PASS |
| Bloch equations | `bloch_rhs_rotating_frame()` | RK4 integration tested |
| T1/T2 relaxation | `t1_recovery_Mz()`, `t2_decay_Mxy()` | `test_mri()` → PASS |
| Bethe-Bloch stopping power | `bethe_bloch_stopping_power()` | `test_dosimetry()` → PASS |
| Bragg-Kleeman range | `bragg_peak_calc()` | `test_dosimetry()` → PASS |
| Radioactive decay law | `radioactive_decay_activity()` | `test_nuclear_medicine()` → PASS |
| Doppler frequency shift | `doppler_shift_calc()` | `test_ultrasound()` → PASS |
| Inverse square law | `dose_at_distance()` | `test_protection()` → PASS |
| Klein-Nishina Compton | `compton_scattered_energy_keV()` | `test_radiology()` → PASS |
| ICRP weighting (w_R, w_T) | `radiation_weighting_factor()`, `tissue_weighting_factor()` | `test_dosimetry()` → PASS |

## L5: Computational Methods (Complete)

| Method | Implementation |
|--------|---------------|
| RK4 integration (Bloch) | `bloch_rk4_step()` in `mri_physics.c` |
| Photon transport MC | `photon_free_path_cm()`, `photon_transport_step()` in `monte_carlo.c` |
| Compton angle sampling (Kahn) | `compton_sample_angle_kahn()` in `radiology_physics.c` |
| TMR/TPR computation | `tmr_calc()`, `tpr_calc()` in `radiation_dosimetry.c` |
| PDD calculation | `pdd_photon()` in `radiation_dosimetry.c` |
| Monitor unit calculation | `monitor_units_photon()` in `radiation_dosimetry.c` |
| MIRD dosimetry | `mird_organ_dose_Gy()`, `mird_S_value_beta()` in `nuclear_medicine.c` |
| SUV quantification | `suv_calc()`, `sul_calc()` in `nuclear_medicine.c` |
| MTF cascade | `mtf_gaussian()`, `mtf_cascade()` in `image_quality.c` |
| Rose detectability | `rose_detectability_snr()` in `image_quality.c` |
| Variance reduction (MC) | `russian_roulette_survive()`, `interaction_forcing_weight()` in `monte_carlo.c` |
| Spectral log-difference | `spectral_log_difference_alpha()` in `ultrasound_physics.c` |
| TGC curve | `tgc_gain_dB()` in `ultrasound_physics.c` |

## L6: Canonical Systems (Complete)

| System | Implementation |
|--------|---------------|
| CTDI for CT | `ctdi_100_mGy()`, `ctdi_vol_mGy()` in `radiology_physics.c` |
| Spin echo sequence | `spin_echo_signal()` in `mri_physics.c` |
| Gradient echo sequence | `gradient_echo_signal()` in `mri_physics.c` |
| Ernst angle optimization | `ernst_angle_rad()` in `mri_physics.c` |
| Photon beam PDD curves | `pdd_photon()` in `radiation_dosimetry.c` |
| Radionuclide generator (Mo/Tc) | `daughter_activity_generator()` in `nuclear_medicine.c` |

## L7: Applications (Complete — 4 applications)

| Application | Implementation |
|-------------|---------------|
| CT dose optimization | `ct_noise_hu()`, `ct_contrast_detail_CNR()` in `radiology_physics.c` |
| MRI sequence contrast | 3 contrast weightings demonstrated in `example_mri_sim.c` |
| Proton therapy planning | Bragg peak + range in `radiation_dosimetry.c` |
| Nuclear medicine dosimetry | MIRD schema + SUV in `nuclear_medicine.c` |

## L8: Advanced Topics (Partial — 1/3)

| Topic | Implementation |
|-------|---------------|
| Track-length estimator (MC) | `track_length_estimator()` in `monte_carlo.c` |
| Dual-energy decomposition | `dual_energy_decomposition()` in `radiology_physics.c` |
| PET NECR analysis | `pet_NECR()` in `nuclear_medicine.c` |

## L9: Research Frontiers (Partial — documented only)

| Topic | Status |
|-------|--------|
| FLASH radiotherapy | Documented reference |
| MR-linac integration | Documented reference |
| AI in medical imaging | Documented reference |
| 4D-CT motion management | Documented reference |
