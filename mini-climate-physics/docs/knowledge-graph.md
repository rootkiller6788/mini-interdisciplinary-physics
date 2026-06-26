# Knowledge Graph ¡ª mini-climate-physics

## L1: Definitions (Complete)

| Concept | C Definition | Location |
|---------|-------------|----------|
| Radiative Forcing | `double radiative_forcing_co2()` | energy_balance.c |
| Climate Sensitivity | `double climate_sensitivity_equilibrium()` | energy_balance.c |
| Effective Temperature | `double effective_temperature()` | energy_balance.c |
| Greenhouse Effect | `double greenhouse_effect()` | energy_balance.c |
| Optical Depth | `typedef struct VerticalProfile`, `optical_depth_uniform()` | climate_physics.h, radiation.c |
| Planck Function | `double planck_function_lambda()` | radiation.c |
| Stefan-Boltzmann Law | `double stefan_boltzmann_flux()` | radiation.c |
| Potential Temperature | `double potential_temperature()` | thermodynamics.c |
| Virtual Temperature | `double virtual_temperature()` | thermodynamics.c |
| Coriolis Parameter | `double coriolis_parameter()` | fluid_dynamics.c |
| Carbon Cycle State | `typedef struct CarbonCycleBox` | climate_physics.h |
| Climate State Vector | `typedef struct ClimateState` | climate_physics.h |
| Climate Feedbacks | `typedef struct ClimateFeedback` | climate_physics.h |
| Spectral Band | `typedef struct SpectralBand` | climate_physics.h |
| Orbital Parameters | `typedef struct OrbitalParams` | climate_physics.h |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Zero-Dimensional Energy Balance | `effective_temperature()`, time-stepping in energy_balance.c |
| Radiative-Convective Equilibrium | `schwarzschild_grey_solution()`, grey/semi-grey atmosphere in radiation.c |
| Greenhouse Effect Mechanism | Semi-grey model: SW transparent, LW opaque |
| Geostrophic Balance | `geostrophic_wind_u()`, `geostrophic_wind_v()` |
| Hydrostatic Equilibrium | `barometric_pressure()`, `height_from_pressure()` |
| Atmospheric Stability | `brunt_vaisala_frequency_sq()`, `stability_classification()` |
| Carbon Cycle Feedbacks | `carbon_climate_feedback_gamma()` |
| Ice-Albedo Feedback | `planetary_albedo_parameterization()` |
| Clausius-Clapeyron Scaling | `saturation_vapor_pressure()` |
| Hadley Cell Theory | `hadley_cell_width()` (Held-Hou 1980) |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| Radiative Transfer Equation | `schwarzschild_grey_solution()` |
| Two-Stream Approximation | `two_stream_longwave()`, `two_stream_shortwave()` |
| Delta-Eddington Scaling | In `two_stream_shortwave()` |
| Thermal Wind Equation | `thermal_wind_shear()`, `thermal_wind_integrate()` |
| Potential Vorticity | `potential_vorticity_shallow_water()`, `ertel_potential_vorticity()` |
| Rossby Wave Dispersion | `rossby_wave_dispersion()` |
| Ekman Spiral | `ekman_spiral()`, `ekman_depth()` |
| Carbonate Equilibria | `ocean_ph_from_carbonate()` |
| Bern Impulse Response | `bern_carbon_impulse_response()` |
| Orbital Mechanics | Milankovitch functions in paleoclimate.c |

## L4: Fundamental Laws (Complete)

| Law | Implementation | Verification |
|-----|---------------|-------------|
| Stefan-Boltzmann | `stefan_boltzmann_flux()` | test_core.c |
| Planck's Law | `planck_function_lambda()`, `planck_function_nu()` | test_core.c |
| Wien's Displacement | `wien_peak_wavelength()` | test_core.c |
| Beer-Lambert | `beer_lambert_transmission()` | test_core.c |
| Kirchhoff's Law | `schwarzschild_grey_solution()` (emissivity=absorptivity) | test_core.c |
| Clausius-Clapeyron | `saturation_vapor_pressure()` | test_core.c |
| First Law Thermo | `dry_adiabatic_lapse_rate()`, `moist_static_energy()` | test_core.c |
| Ideal Gas Law | `virtual_temperature()`, `moist_air_density()` | test_core.c |
| Hydrostatic Balance | `barometric_pressure()`, `layer_thickness()` | test_core.c |
| Geostrophic Balance | `geostrophic_wind_u()`, `geostrophic_wind_v()` | test_core.c |
| Henry's Law | `henry_co2_solubility()` | test_core.c |
| Conservation of PV | `potential_vorticity_shallow_water()` | test_core.c |

## L5: Computational Methods (Complete)

| Method | Implementation |
|--------|---------------|
| Forward Euler Integration | `energy_balance_rate()`, `climate_model_integrate()` |
| Equilibrium Solver (2-box) | `energy_balance_solve_equilibrium()` |
| Two-Stream Radiative Solver | `two_stream_longwave()`, `two_stream_shortwave()` |
| Simpson's Rule (Planck Band) | `integrated_planck_band()` |
| Newton-Raphson (Wet Bulb) | `wet_bulb_temperature()` |
| Trapezoidal Integration (CAPE) | `cape()`, `cin()` |
| Exponential Integrators | `schwarzschild_grey_solution()` |
| Emissions Convolution | `bern_co2_from_emissions()` |

## L6: Canonical Systems (Complete)

| System | Implementation |
|--------|---------------|
| Zero-Dimensional EBM | `effective_temperature()` |
| Budyko-Sellers 1D EBM | `annual_mean_insolation()`, albedo parameterization |
| Grey Atmosphere | `grey_atmosphere_temperature()` |
| Semi-Grey Atmosphere | `semi_grey_surface_temperature()` |
| Hadley Cell (Held-Hou) | `hadley_cell_width()` |
| Eady Baroclinic Instability | `baroclinic_phase_speed_eady()`, `eady_growth_rate()` |
| Rossby Waves | `rossby_wave_dispersion()` |
| Ekman Boundary Layer | `ekman_spiral()` |
| Bern Carbon Cycle | `bern_carbon_impulse_response()` |
| Ocean Carbonate System | `ocean_ph_from_carbonate()`, `revelle_factor()` |

## L7: Applications (Complete)

| Application | Implementation |
|-------------|---------------|
| Carbon Budget Estimation | `remaining_carbon_budget()`, `tcre()` |
| Climate Projections (2-box) | `climate_model_integrate()` |
| Sea Level Rise (Thermal) | `sea_level_rise_thermal()` |
| Extreme Precipitation Scaling | `extreme_precipitation_scaling()` |
| Paleoclimate Reconstruction | `delta18O_to_temperature()`, `vostok_co2_approximation()` |
| Milankovitch Insolation | `insolation_65N_summer()` |
| Ocean Acidification | `ocean_ph_from_carbonate()` |
| Climate Feedback Analysis | `compute_net_feedback()`, `ipcc_ar6_best_estimate_feedbacks()` |

## L8: Advanced Topics (Partial)

| Topic | Status | Implementation |
|-------|--------|---------------|
| Carbon-Climate Feedback | Complete | `carbon_climate_feedback_gamma()` |
| Ice-Albedo Hysteresis | Complete | `planetary_albedo_parameterization()` |
| Ocean Heat Uptake (2-box) | Complete | `energy_balance_two_box_step()` |
| Baroclinic Instability (Eady) | Complete | `eady_growth_rate()` |
| Permafrost Carbon Thaw | Partial | `soil_carbon_turnover_rate()` |
| OH Feedback on CH4 | Complete | `methane_lifetime()` |

## L9: Research Frontiers (Partial)

| Topic | Status | Notes |
|-------|--------|-------|
| Tipping Points | Documented | Carbon budget framework includes threshold concepts |
| Cloud Feedbacks | Parameterized | `ClimateFeedback.cloud`, `cloud_optical_depth()` |
| Climate Sensitivity Uncertainty | Documented | Monte Carlo not implemented; framework supports it |
| Paleoclimate CO2-T Coupling | Parameterized | `vostok_co2_approximation()` is approximate |
