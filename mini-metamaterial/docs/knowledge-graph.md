# Knowledge Graph — mini-metamaterial

## L1: Definitions (Complete ✅)

| # | Definition | C Type/Enum | Location |
|---|-----------|-------------|----------|
| 1 | Complex permittivity ε = ε' + iε" | `complex_scalar_t` | `metamaterial_core.h` |
| 2 | Complex permeability μ = μ' + iμ" | `complex_scalar_t` | `metamaterial_core.h` |
| 3 | Anisotropic permittivity tensor | `tensor33_t` | `metamaterial_core.h` |
| 4 | Refractive index n = n' + in" | `refractive_index_t` | `metamaterial_core.h` |
| 5 | Wave impedance Z = √(μ/ε) | `wave_impedance_t` | `metamaterial_core.h` |
| 6 | Metamaterial classification (DPS/ENG/MNG/DNG/ENZ/MNZ) | `metamaterial_class_t` | `metamaterial_core.h` |
| 7 | Hyperbolic dispersion type (I/II) | `hyperbolic_type_t` | `metamaterial_core.h` |
| 8 | Split-ring resonator (SRR) geometry | `srr_params_t` | `metamaterial_core.h` |
| 9 | Wire medium geometry | `wire_medium_params_t` | `metamaterial_core.h` |
| 10 | Fishnet structure geometry | `fishnet_params_t` | `metamaterial_core.h` |
| 11 | 2-port S-parameters | `s_params_2port_t` | `metamaterial_core.h` |
| 12 | Retrieved effective parameters | `retrieved_params_t` | `metamaterial_core.h` |
| 13 | Cylindrical/Spherical/Carpet cloak geometry | `cloak_*_t` | `metamaterial_core.h` |
| 14 | Chiral medium parameters | `chiral_params_t` | `metamaterial_core.h` |
| 15 | Bianisotropic parameters | `bianisotropic_params_t` | `metamaterial_core.h` |
| 16 | Kerr nonlinearity parameters | `kerr_nonlinearity_t` | `metamaterial_core.h` |
| 17 | Absorber design parameters | `absorber_design_t` | `metamaterial_core.h` |
| 18 | Drude-Lorentz dispersion parameters | `drude_lorentz_params_t` | `metamaterial_core.h` |
| 19 | Metasurface unit cell | `metasurface_cell_t` | `metamaterial_core.h` |
| 20 | Metamaterial topology enum | `metamaterial_topology_t` | `metamaterial_core.h` |

## L2: Core Concepts (Complete ✅)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Veselago left-handed materials (ε<0, μ<0) | `classify_metamaterial()`, `is_backward_wave()` |
| 2 | Pendry perfect lens (ε=-1, μ=-1) | `refractive_index_from_eps_mu()` |
| 3 | Negative refraction at DPS-DNG interface | `negative_refraction_angle()` |
| 4 | Subwavelength imaging | `metamaterial_fom()` |
| 5 | Electromagnetic cloaking | `transformation_optics.h` all functions |
| 6 | Impedance matching in metamaterials | `reflection_coefficient()`, `input_impedance_general()` |
| 7 | Dispersion engineering | `drude_permittivity()`, `lorentz_permittivity()` |
| 8 | Backward wave propagation | `is_backward_wave()`, `poynting_k_dot_sign()` |
| 9 | Maxwell Garnett effective medium | `maxwell_garnett_eps()`, `maxwell_garnett_mu()` |
| 10 | Wire medium plasma (Pendry 1996) | `wire_medium_plasma_frequency()` |
| 11 | SRR magnetic resonance | `srr_effective_permeability()`, `srr_resonance_frequency()` |
| 12 | ENZ tunneling / supercoupling | `is_enz_medium()`, `enz_phase_accumulation()` |
| 13 | Chirality and optical activity | `chiral_rotation_angle()`, `circular_dichroism()` |
| 14 | Metasurface phase engineering | `metalens_phase_profile()`, `beam_steering_phase()` |
| 15 | Perfect absorption | `absorptance_from_s_params()` |
| 16 | Gradient index (GRIN) lensing | `grin_lens_t` typedef, `metalens_*` functions |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex 3×3 anisotropic tensor | `tensor33_t`, `tensor33_is_diagonal()`, `tensor33_is_isotropic()` |
| 2 | Bruggeman self-consistent EMA | `bruggeman_eps()` |
| 3 | Hashin-Shtrikman variational bounds | `hashin_shtrikman_upper()`, `hashin_shtrikman_lower()` |
| 4 | Generalized Maxwell Garnett (ellipsoidal inclusions) | `anisotropic_mg_eps()` |
| 5 | Transfer matrix formalism | `transfer_matrix_slab()`, `cascade_transfer_matrices()` |
| 6 | Transformation optics Jacobian | `transformation_tensor_2d()`, `cylindrical_cloak_jacobian()` |
| 7 | Hilbert space for S-matrix | `s_params_2port_t` → retrieval operators |
| 8 | Bianisotropic constitutive relations | `bianisotropic_params_t` |

## L4: Fundamental Laws (Complete ✅)

| # | Law/Theorem | Implementation |
|---|------------|---------------|
| 1 | Maxwell's equations in frequency domain | implicit in transfer matrix, S-parameters |
| 2 | Poynting theorem for metamaterials | `poynting_k_dot_sign()` |
| 3 | Generalized Snell's law (Yu et al. 2011) | `generalized_snell_transmission()`, `generalized_snell_reflection()` |
| 4 | Kramers-Kronig causality relations | `kramers_kronig_eps_real()`, `kramers_kronig_eps_imag()` |
| 5 | f-sum rule (Thomas-Reiche-Kuhn) | `f_sum_rule()` |
| 6 | Drude model for free electrons | `drude_permittivity()` |
| 7 | Lorentz oscillator model | `lorentz_permittivity()`, `lorentz_permeability()` |
| 8 | Causality bounds on negative-index BW | `dng_bandwidth_bound()` |
| 9 | Kerker condition for Huygens source | `huygens_kerker_condition()` |
| 10 | Passivity constraint ε">0, μ">0 | `passivity_check()` |

## L5: Computational Methods (Complete ✅)

| # | Method | Implementation |
|---|--------|---------------|
| 1 | Nicolson-Ross-Weir (NRW) retrieval | `nrw_retrieval()`, `nrw_retrieval_branch()` |
| 2 | Phase-unwrapped NRW (Chen 2004) | `nrw_phase_unwrapped()` |
| 3 | Smith retrieval (2005) | `smith_retrieval()` |
| 4 | Transfer matrix method for multilayers | `transfer_matrix_slab()`, `cascade_transfer_matrices()` |
| 5 | Kramers-Kronig numerical integration | `kramers_kronig_eps_real()`, `discrete_hilbert_transform()` |
| 6 | Minimum-phase reconstruction | `minimum_phase_reconstruction()` |
| 7 | Fixed-point iteration for bistability | `optical_bistability_transmission()` |
| 8 | Self-consistent Bruggeman solver | `bruggeman_eps()` |
| 9 | KK consistency verification | `kk_consistency_verify()`, `kk_violation_penalty()` |

## L6: Canonical Systems (Complete ✅)

| # | System | Implementation |
|---|--------|---------------|
| 1 | Pendry's perfect lens (ε=-1, μ=-1) | `example_retrieval.c` |
| 2 | Cylindrical invisibility cloak | `cylindrical_cloak_params()`, `example_cloak.c` |
| 3 | Spherical cloak | `spherical_cloak_params()` |
| 4 | Carpet cloak (Li & Pendry 2008) | `carpet_cloak_z_prime()`, `carpet_cloak_refractive_index()` |
| 5 | Split-ring resonator | `srr_resonance_frequency()`, `srr_effective_permeability()` |
| 6 | Fishnet metamaterial | `fishnet_params_t` |
| 7 | Hyperbolic metamaterial (Type I/II) | `classify_hyperbolic()`, `hyperbolic_isofrequency()` |
| 8 | Metalens (flat focusing) | `metalens_phase_profile()`, `example_metalens.c` |
| 9 | Beam-steering metasurface | `beam_steering_angle()` |
| 10 | Perfect absorber | `absorptance_from_s_params()` |
| 11 | Chiral metamaterial | `chiral_rotation_angle()`, `circular_dichroism()` |
| 12 | ENZ tunneling channel | `enz_effective_wavelength()` |
| 13 | OAM vortex beam generator | `oam_phase_profile()` |
| 14 | Field concentrator | `concentrator_radius()` |
| 15 | Field rotator | `field_rotator_phi()` |

## L7: Applications (Partial+ ✅)

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Sub-diffraction imaging | `metamaterial_fom()`, `example_metalens.c` |
| 2 | Cloaking device design | `example_cloak.c` |
| 3 | Achromatic metalens | `achromatic_metalens_phase()`, `achromatic_metalens_group_delay()` |
| 4 | Metasurface hologram | `metasurface_hologram_phase()` |
| 5 | PB-phase flat optics | `pb_phase()`, `pb_metalens_rotation()` |
| 6 | Tunable metamaterials (varactor/VO₂) | `varactor_tuned_resonance()`, `vo2_permittivity_transition()` |
| 7 | Illusion optics | `illusion_device_eps()`, `anti_object_eps()` |
| 8 | Broadband parameter retrieval | `nrw_phase_unwrapped()` |

## L8: Advanced Topics (Partial+ ✅)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Nonlinear Kerr metamaterials | `kerr_refractive_index()`, `chi3_to_kerr_n2()` |
| 2 | Optical bistability | `optical_bistability_transmission()`, `bistability_threshold()` |
| 3 | PT-symmetric metamaterials | `pt_symmetry_check()`, `pt_eigenfrequencies()` |
| 4 | Time-varying metamaterials | `time_refraction_frequency()`, `parametric_gain_coefficient()` |
| 5 | Graphene-based tunability | `graphene_conductivity()` |
| 6 | Giant nonlinearity enhancement | `enhanced_chi3()` |
| 7 | Two-photon absorption | `two_photon_absorption_coeff()` |
| 8 | Exceptional points | `pt_exceptional_point_threshold()` |

## L9: Research Frontiers (Partial ✅)

Documented in course-tree.md. Current implementations touch on:
- Space-time modulated metamaterials (temporal)
- Programmable metasurfaces (PB-phase + tunable)
- Active metamaterials (graphene, VO₂)
- Quantum metamaterials (theoretical framework)
