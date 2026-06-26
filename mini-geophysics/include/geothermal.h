/**
 * @file geothermal.h
 * @brief Heat flow, thermal structure of the Earth, and geothermal processes.
 *
 * Knowledge coverage:
 *   L1 - Fourier's law, heat flux, thermal conductivity, diffusivity
 *   L2 - Mantle convection, radiogenic heating, adiabatic gradient
 *   L3 - Heat equation (diffusion + advection)
 *   L4 - Fourier's law, conservation of energy
 *   L5 - Finite-difference thermal modeling, cooling models
 *   L6 - Oceanic lithosphere cooling (half-space, plate model)
 *   L7 - Geothermal gradient estimation, reservoir temperature
 *
 * Reference: Turcotte & Schubert (2014), Geodynamics, Ch. 4.
 *            Beardsmore & Cull (2001), Crustal Heat Flow.
 *            Stein & Stein (1992), Nature 359, 123-129.
 * MIT: 12.570 Thermal Physics of the Earth
 */

#ifndef GEOTHERMAL_H
#define GEOTHERMAL_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1+L4: Fourier's Law �?conductive heat transport
 * ================================================================ */

/**
 * @brief Fourier's law of heat conduction (1D).
 * q = -k · dT/dz
 *
 * The foundational equation for all terrestrial heat flow studies.
 * Negative sign: heat flows from hot to cold (down the gradient).
 *
 * @param k       thermal conductivity (W/(m·K))
 * @param dT_dz   vertical temperature gradient (K/m, positive = increasing T with depth)
 * @return heat flux q (W/m²), positive upward (out of Earth)
 * Complexity: O(1)
 */
double heat_flow_fourier(double k, double dT_dz);

/**
 * @brief Geothermal gradient from heat flow and conductivity.
 * dT/dz = q / k
 *
 * @param q  surface heat flow (W/m²)
 * @param k  thermal conductivity (W/(m·K))
 * @return temperature gradient (K/m)
 * Complexity: O(1)
 */
double geothermal_gradient(double q, double k);

/**
 * @brief Thermal diffusivity.
 * κ = k / (ρ·Cp)
 *
 * Controls how fast thermal perturbations decay. For rocks,
 * κ �?1×10⁻⁶ m²/s (�?31.5 m²/yr).
 *
 * @param k    thermal conductivity (W/(m·K))
 * @param rho  density (kg/m^3)
 * @param Cp   specific heat capacity (J/(kg·K))
 * @return thermal diffusivity (m²/s)
 * Complexity: O(1)
 */
double thermal_diffusivity(double k, double rho, double Cp);

/* ================================================================
 * L2+L6: Oceanic lithosphere thermal models �?canonical systems
 * ================================================================ */

/**
 * @brief Half-space cooling model (Turcotte & Schubert, 1982).
 * Temperature at depth z and lithosphere age t:
 *
 * T(z,t) = T₀ + (T_m - T₀) · erf(z / (2·�?κ·t)))
 *
 * This model works well for lithosphere < 70 Myr old.
 * For older lithosphere (>70 Myr), the plate model is preferred
 * because heat flow asymptotes to a non-zero value (~48 mW/m²).
 *
 * @param z      depth below seafloor (m)
 * @param t      lithosphere age (s)
 * @param T0     surface temperature (K)
 * @param Tm     mantle temperature (K, ~1600 K)
 * @param kappa  thermal diffusivity (m²/s)
 * @return temperature T(z,t) (K)
 * Complexity: O(1)
 */
double halfspace_cooling_temp(double z, double t, double T0, double Tm, double kappa);

/**
 * @brief Half-space surface heat flow vs. age.
 * q(t) = k·(Tm - T0) / sqrt(π·κ·t)
 *
 * @param t       lithosphere age (s)
 * @param Tm      mantle temperature (K)
 * @param T0      surface temperature (K)
 * @param k       thermal conductivity (W/(m·K))
 * @param kappa   thermal diffusivity (m²/s)
 * @return surface heat flow (W/m²)
 * Complexity: O(1)
 */
double halfspace_cooling_heatflow(double t, double Tm, double T0,
                                   double k, double kappa);

/**
 * @brief GDH1 Plate model (Stein & Stein 1992).
 * T(z,t) = Tm · [z/a + Σ (2/(nπ))·sin(nπz/a)·exp(-κ·n²·π²·t/a²)]
 *
 * This simplified version returns the temperature using the
 * first-mode approximation for t > a²/(π²κ):
 * T �?Tm·z/a + (2Tm/π)·sin(πz/a)·exp(-κ·π²·t/a²)
 *
 * @param z           depth (m)
 * @param t           age (s)
 * @param Tm          mantle temperature (K)
 * @param plate_thick  plate thickness a (m, ~95000)
 * @param kappa       thermal diffusivity (m²/s)
 * @return temperature (K)
 * Complexity: O(1)
 */
double plate_model_temperature(double z, double t, double Tm,
                                double plate_thick, double kappa);

/**
 * @brief GDH1 plate model surface heat flow.
 * q(t) = (k·Tm/a)·[1 + 2·Σ exp(-κ·n²·π²·t/a²)]
 *
 * Simplified: q(t) �?(k·Tm/a)·[1 + 2·exp(-κ·π²·t/a²)] (first mode)
 *
 * @param t           age (s)
 * @param Tm          mantle temperature (K)
 * @param plate_thick  plate thickness (m)
 * @param k           thermal conductivity (W/(m·K))
 * @param kappa       thermal diffusivity (m²/s)
 * @return surface heat flow (W/m²)
 * Complexity: O(1)
 */
double plate_model_heatflow(double t, double Tm, double plate_thick,
                             double k, double kappa);

/**
 * @brief Oceanic lithosphere subsidence (half-space model).
 * Depth below ridge crest: d(t) = (2α·ρ_m·ΔT/(ρ_m-ρ_w))·�?κ·t/π)
 *
 * Or parametrically: d(t) = d₀ + C·√t  where C �?350 m/√Myr
 *
 * @param t        age (s)
 * @param alpha    thermal expansion coefficient (1/K)
 * @param Tm       mantle temperature (K)
 * @param T0       seabed temperature (K)
 * @param rho_m    mantle density (kg/m^3)
 * @param rho_w    water density (kg/m^3)
 * @param kappa    thermal diffusivity (m²/s)
 * @return subsidence (m)
 * Complexity: O(1)
 */
double oceanic_subsidence_halfspace(double t, double alpha, double Tm, double T0,
                                     double rho_m, double rho_w, double kappa);

/* ================================================================
 * L2: Radiogenic heat production
 * ================================================================ */

/**
 * @brief Radiogenic heat production from U, Th, K concentrations.
 * A = ρ·(C_U·H_U + C_Th·H_Th + C_K·H_K)
 *
 * Simplified empirical: A �?0.1·ρ  [μW/m³] for average granite
 * where ρ is in g/cm³. More precisely:
 *
 * A [μW/m³] = ρ·(9.52·C_U + 2.56·C_Th + 3.48·C_K)·10⁻⁵
 * with C_U,C_Th in ppm, C_K in wt%, ρ in kg/m³
 *
 * @param rho      density (kg/m^3)
 * @param C_U      uranium concentration (ppm)
 * @param C_Th     thorium concentration (ppm)
 * @param C_K      potassium concentration (weight %)
 * @return heat production (W/m^3)
 * Complexity: O(1)
 */
double radiogenic_heat_production(double rho, double C_U, double C_Th, double C_K);

/**
 * @brief Exponential decay model of crustal heat production.
 * A(z) = A₀ · exp(-z/D)  where D �?10 km (characteristic depth)
 *
 * Lachenbruch (1970): differentiated crust model.
 *
 * @param z   depth (m)
 * @param A0  surface heat production (W/m^3)
 * @param D   characteristic depth (m, ~10000)
 * @return heat production A(z) (W/m^3)
 * Complexity: O(1)
 */
double exponential_heat_production(double z, double A0, double D);

/* ================================================================
 * L5: 1D steady-state geotherm �?computational methods
 * ================================================================ */

/**
 * @brief 1D steady-state conductive geotherm with heat production.
 * For a layer with constant A and k:
 *   T(z) = T₀ + (q₀·z)/k - (A·z²)/(2k)
 *
 * For multi-layer: solves analytically within layers.
 *
 * @param z           depth (m)
 * @param T0          surface temperature (K)
 * @param q0          surface heat flow (W/m²)
 * @param k           thermal conductivity (W/(m·K))
 * @param A           volumetric heat production (W/m^3)
 * @return temperature (K)
 * Complexity: O(1)
 */
double steady_state_geotherm(double z, double T0, double q0, double k, double A);

/**
 * @brief Multi-layer 1D steady-state geotherm.
 * T_i(z) = T_{i-1}(z_{i-1}) + (q_{i-1}·(z-z_{i-1}))/k_i - (A_i·(z-z_{i-1})²)/(2k_i)
 * q_i(z) = q_{i-1} - A_i·(z-z_{i-1})
 *
 * @param z          array of evaluation depths (m), length nz
 * @param layer_top  layer top depths (m), length n_layers+1
 * @param k          layer conductivities (W/(m·K)), length n_layers
 * @param A          layer heat production (W/m^3), length n_layers
 * @param T0         surface temperature (K)
 * @param q0         surface heat flow (W/m²)
 * @param n_layers   number of layers
 * @param nz         number of evaluation points
 * @param T_out      output temperatures (K), length nz
 * Complexity: O(n_layers * nz)
 */
void multilayer_geotherm(const double *z, int nz,
                          const double *layer_top, const double *k,
                          const double *A, double T0, double q0,
                          int n_layers, double *T_out);

/* ================================================================
 * L3+L7: Mantle adiabat and melting �?applications
 * ================================================================ */

/**
 * @brief Adiabatic temperature gradient in the mantle.
 * (dT/dz)_S = (α·g·T)/Cp
 *
 * For upper mantle: α�?×10⁻⁵/K, g�?0, T�?600K, Cp�?200 �?dT/dz�?.4 K/km
 *
 * @param alpha  thermal expansivity (1/K)
 * @param g      gravity (m/s²)
 * @param T      temperature (K)
 * @param Cp     specific heat (J/(kg·K))
 * @return adiabatic gradient (K/m)
 * Complexity: O(1)
 */
double adiabatic_gradient(double alpha, double g, double T, double Cp);

/**
 * @brief Mantle potential temperature.
 * T_p = T·exp( -(α·g·z)/Cp ) �?T - (α·g·z/Cp)·T   (linearized)
 *
 * Potential temperature is the temperature a parcel of mantle
 * would have if brought to the surface adiabatically.
 *
 * @param T      actual temperature at depth (K)
 * @param z      depth (m)
 * @param alpha  thermal expansivity (1/K)
 * @param g      gravity (m/s²)
 * @param Cp     specific heat (J/(kg·K))
 * @return potential temperature (K)
 * Complexity: O(1)
 */
double potential_temperature(double T, double z, double alpha, double g, double Cp);

/**
 * @brief Simple solidus temperature (peridotite, Hirschmann 2000).
 * T_solidus(z) = T0_sol + dT_dz·z
 *
 * @param z       depth (m)
 * @param T0_sol  solidus at surface (K, ~1373 K at 0 GPa)
 * @param dT_dz   solidus gradient (K/m, ~130 K/GPa �?0.004 K/m)
 * @return solidus temperature (K)
 * Complexity: O(1)
 */
double peridotite_solidus(double z, double T0_sol, double dT_dz);

/**
 * @brief Melt fraction from temperature excess above solidus.
 * F = (T - T_solidus) / (T_liquidus - T_solidus)  (linear)
 *
 * @param T           temperature (K)
 * @param T_solidus   solidus temperature (K)
 * @param T_liquidus  liquidus temperature (K)
 * @return melt fraction (0 to 1)
 * Complexity: O(1)
 */
double melt_fraction(double T, double T_solidus, double T_liquidus);

/**
 * @brief Thermal conductivity geometric mean for porous media.
 * k_eff = k_s^(1-φ) · k_f^φ
 *
 * @param k_s   solid conductivity (W/(m·K))
 * @param k_f   fluid conductivity (W/(m·K))
 * @param phi   porosity (0 to 1)
 * @return effective conductivity (W/(m·K))
 * Complexity: O(1)
 */
double effective_thermal_conductivity(double k_s, double k_f, double phi);

/**
 * @brief Rayleigh number for thermal convection.
 * Ra = (ρ·g·α·ΔT·L³) / (η·κ)
 *
 * Critical Ra �?1708 for onset of convection (Rayleigh-Bénard).
 * Mantle Ra �?10⁶�?0�?�?vigorous convection.
 *
 * @param rho     density (kg/m^3)
 * @param g       gravity (m/s²)
 * @param alpha   thermal expansivity (1/K)
 * @param dT      temperature difference (K)
 * @param L       layer thickness (m)
 * @param eta     dynamic viscosity (Pa·s)
 * @param kappa   thermal diffusivity (m²/s)
 * @return Rayleigh number (dimensionless)
 * Complexity: O(1)
 */
double rayleigh_number(double rho, double g, double alpha, double dT,
                        double L, double eta, double kappa);

/**
 * @brief Geothermal reservoir temperature from silica geothermometer.
 * T(°C) = 1309/(5.19 - log₁₀(SiO�?) - 273.15  (quartz, no steam loss)
 *
 * Fournier (1977): chemical geothermometers.
 *
 * @param SiO2_mgL  silica concentration (mg/L)
 * @return reservoir temperature (°C)
 * Complexity: O(1)
 */
double silica_geothermometer_quartz(double SiO2_mgL);

#endif /* GEOTHERMAL_H */