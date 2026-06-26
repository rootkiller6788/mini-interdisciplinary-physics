# Knowledge Graph ? mini-geophysics

## L1: Definitions ? Complete ?
| Entry | C Implementation | Lean Definition |
|-------|-----------------|-----------------|
| Earth parameters (Re, Me, G, flattening) | `geophysics_core.h` macros | `earth_radius_mean`, `earth_mass`, `G_grav` |
| Material densities (crust, mantle, core) | `RHO_*` constants in `geophysics_core.h` | `rho_crust_mean`, `rho_mantle_mean` |
| Seismic velocities (Vp, Vs) | `p_wave_velocity()`, `s_wave_velocity()` | ? |
| Heat flow (q, k, dT/dz) | `heat_flow_fourier()` | `heat_flux` |
| Gravity anomalies (FAA, BA, CBA) | `free_air_anomaly()`, `complete_bouguer_anomaly()` | ? |
| Magnetic elements (D, I, F, H) | `magnetic_elements()` | ? |
| Stress/strain definitions | `normal_stress()`, `linear_strain()` | ? |
| Plate kinematics (spreading rate) | `half_spreading_rate()` | ? |
| Earthquake magnitude scales | `moment_magnitude()`, `gutenberg_richter_rate()` | `moment_magnitude` |
| Dipole field components (Br, B?) | `dipole_field_components()` | ? |
| Thermal diffusivity | `thermal_diffusivity()` | ? |
| PREM density profile | `prem_density()` | ? |

## L2: Core Concepts ? Complete ?
| Concept | Implementation |
|---------|---------------|
| Isostasy (Airy, Pratt) | `airy_root_thickness()`, `pratt_crustal_density()` |
| Plate tectonics theory | `plate_velocity_at_point()`, Euler pole kinematics |
| Mantle convection | `rayleigh_number()` |
| Seismic wave propagation (P, S, surface) | `rayleigh_wave_velocity()`, `love_wave_velocity_approx()` |
| Geodynamo & secular variation | `dipole_field_intensity()`, VGP computation |
| Rock rheology (brittle, ductile) | `mohr_coulomb_shear_strength()`, `byerlee_law()` |
| Earthquake mechanisms | `seismic_moment()`, `stress_drop_circular()` |
| Geothermal heat transport | `heat_flow_fourier()`, `multilayer_geotherm()` |
| Velocity-density relations | `gardner_rho()`, `birch_vp()`, `nafe_drake_rho()` |
| Radiogenic heating | `radiogenic_heat_production()` |
| Wilson cycle / rifting | `mckenzie_subsidence()` |
| Paleomagnetism (GAD hypothesis) | `paleolatitude_from_inclination()` |
| Magnetotelluric sounding | `mt_apparent_resistivity()`, `mt_skin_depth()` |

## L3: Mathematical Structures ? Complete ?
| Structure | Implementation |
|-----------|---------------|
| Spherical harmonics (Legendre) | `legendre_schmidt()`, `schmidt_legendre()` |
| Stress/strain tensors (2D) | `strain_rate_tensor_2d()`, `principal_strain_rates()` |
| Mohr circle geometry | `mohr_circle_params()`, `stresses_on_plane()` |
| Heat equation (diffusion) | `halfspace_cooling_temp()`, `plate_model_temperature()` |
| Poisson's equation (gravity) | `prism_gravity_nagy()` ? analytical Green's function |
| Elastic wave equation | `p_wave_velocity()`, `s_wave_velocity()` |
| Spherical geometry | `great_circle_distance()`, haversine formulation |
| Adiabatic gradient | `adiabatic_gradient()` |
| Flexural equation (plate bending) | `flexural_deflection_line_load()` |

## L4: Fundamental Laws ? Complete ?
| Law | C Implementation | Lean Theorem |
|-----|-----------------|-------------|
| Fourier's law | `heat_flow_fourier()` | `heat_flux_sign` |
| Newton's law (gravity) | `sphere_gravity_anomaly()`, `surface_gravity` | `earth_surface_gravity_approximation` |
| Snell's law (refraction) | `snell_refraction()`, `critical_angle()` | ? |
| Hooke's law | `hookes_law_stress()` | ? |
| Conservation of mass | `mass_flux` | `incompressible_continuity` |
| Gutenberg-Richter law | `gutenberg_richter_logN()`, `gutenberg_richter_rate()` | `gr_magnitude_step` |
| Maxwell's equations (magnetostatics) | `dipole_field_components()` | ? |
| Terzaghi's effective stress | `effective_normal_stress()` | ? |
| Airy isostasy (Archimedes) | `airy_root_thickness()` | `airy_root_positive` |
| Mohr-Coulomb failure | `mohr_coulomb_failure()` | ? |
| Bouguer slab formula | `bouguer_slab_correction()` | `bouguer_linear_in_density` |

## L5: Computational Methods ? Complete ?
| Method | Implementation |
|--------|---------------|
| Terrain correction (Hammer chart) | `hammer_terrain_correction()`, `hammer_zone_correction()` |
| Prism gravity integration (Nagy 1966) | `prism_gravity_nagy()` |
| Travel-time computation (1D) | `head_wave_travel_time()`, `nmo_travel_time()` |
| Earthquake location (Geiger partials) | `geiger_partial_derivatives()` |
| 1D steady-state geotherm (multi-layer) | `multilayer_geotherm()` |
| Oceanic cooling models | `halfspace_cooling_*()`, `plate_model_*()` |
| Legendre polynomial recurrence | `legendre_schmidt()`, `schmidt_legendre()` |
| 2D strain rate from GPS | `strain_rate_tensor_2d()` |
| Aki-Richards AVO approximation | `aki_richards_pp()` |
| Attenuation (t*) | `seismic_attenuation()`, `t_star()` |
| Magnetic anomaly forward models | `sphere_magnetic_anomaly()`, `dike_magnetic_anomaly()` |
| Geoid computation (Bruns formula) | `geoid_point_mass()`, `geoid_sphere()` |

## L6: Canonical Systems ? Complete ?
| System | Implementation |
|--------|---------------|
| PREM (density, pressure, gravity) | `prem_density()`, `prem_pressure()`, `prem_gravity()` |
| Complete Bouguer reduction | `complete_bouguer_anomaly()`, `free_air_anomaly()` |
| Gutenberg-Richter statistics | `gutenberg_richter_rate()`, `gutenberg_richter_logN()` |
| Moment magnitude scale | `moment_magnitude()` |
| Half-space cooling model | `halfspace_cooling_temp()`, `halfspace_cooling_heatflow()` |
| GDH1 Plate model | `plate_model_temperature()`, `plate_model_heatflow()` |
| McKenzie stretching model | `mckenzie_subsidence()`, `mckenzie_heatflow()` |
| IGRF dipole field | `igrf_dipole_potential()`, `dipole_field_*()` |
| VGP computation | `virtual_geomagnetic_pole()` |
| Mohr-Coulomb failure envelope | `mohr_coulomb_shear_strength()`, `byerlee_law()` |
| Airy & Pratt isostasy | `airy_root_thickness()`, `airy_crustal_thickness()` |
| Normal gravity (WGS 84 Somigliana) | `normal_gravity_wgs84()` |
| Oceanic subsidence | `oceanic_subsidence_halfspace()` |

## L7: Applications ? Complete ?
| Application | Implementation | Real-world keywords |
|------------|---------------|-------------------|
| Seismic hazard (PGA) | `peak_ground_acceleration()` | USGS, NSHM, building codes |
| Arias intensity (landslides) | `arias_intensity_approx()` | Keefer, landslide hazard |
| Geothermal reservoir temp | `silica_geothermometer_quartz()` | Geothermal, Fournier, exploration |
| Coulomb stress triggering | `coulomb_stress_change()` | Earthquake, aftershock, forecasting |
| Post-glacial rebound | `glacial_rebound_timescale()`, `mantle_viscosity_from_relaxation()` | Fennoscandia, Laurentide, GPS |
| Curie depth (magnetic) | `curie_depth()` | Magnetic, thermal structure |
| Paleolatitude reconstruction | `paleolatitude_from_inclination()` | Paleogeography, GAD |
| MT apparent resistivity | `mt_apparent_resistivity()`, `mt_skin_depth()` | Cagniard, conductivity |

## L8: Advanced Topics ? Complete ?
| Topic | Implementation |
|-------|---------------|
| Plate flexure & isostasy | `flexural_rigidity()`, `flexural_parameter()`, `flexural_deflection_line_load()` |
| Spherical harmonic geomagnetism | `schmidt_legendre()` ? Schmidt normalization |
| AVO analysis (Aki-Richards) | `aki_richards_pp()` |
| Time-varying thermal models | `halfspace_cooling_*()`, `plate_model_*()` |
| Mantle adiabat & melting | `adiabatic_gradient()`, `potential_temperature()`, `melt_fraction()` |
| Oceanic subsidence history | `oceanic_subsidence_halfspace()` |
| E?tv?s correction (moving gravimetry) | `eotvos_correction()` |

## L9: Research Frontiers ? Partial ?
| Topic | Status | Notes |
|-------|--------|-------|
| Deep Earth structure | Documented | PREM model, phase transitions |
| Earthquake prediction | Documented | Coulomb stress, b-value analysis |
| Mantle viscosity structure | Implemented | Glacial rebound timescale model |
| Machine learning in geophysics | Documented only | Reference in gap-report.md |
| Geoneutrino tomography | Documented only | Future direction |
