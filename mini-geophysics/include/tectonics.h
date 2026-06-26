/**
 * @file tectonics.h
 * @brief Plate tectonics, crustal deformation, and geodynamics.
 *
 * Knowledge coverage:
 *   L1 - Plate boundaries, spreading rates, subduction angles
 *   L2 - Plate tectonic theory, mantle convection, Wilson cycle
 *   L3 - Stress/strain tensors, Mohr circle, failure criteria
 *   L4 - Conservation of mass, momentum; Navier-Stokes
 *   L5 - Strain rate from GPS, fault slip rate, flexure calculations
 *   L6 - Plate kinematics on a sphere, Euler poles
 *   L7 - Coulomb stress change, earthquake triggering
 *
 * Reference: Turcotte & Schubert (2014), Geodynamics.
 *            Fowler (2004), The Solid Earth.
 *            Cox & Hart (1986), Plate Tectonics: How It Works.
 * MIT: 12.520 Geodynamics
 */

#ifndef TECTONICS_H
#define TECTONICS_H

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1+L6: Plate kinematics on a sphere
 * ================================================================ */

/**
 * @brief Angular distance (great-circle) between two points on a sphere.
 * 螖 = acos( sin(蠁鈧?路sin(蠁鈧? + cos(蠁鈧?路cos(蠁鈧?路cos(螖位) )
 *
 * @param lat1,lat2  latitudes (radians)
 * @param lon1,lon2  longitudes (radians)
 * @return angular distance (radians)
 * Complexity: O(1)
 */
double great_circle_distance(double lat1, double lon1,
                              double lat2, double lon2);

/**
 * @brief Linear velocity at a point on a plate rotating about an Euler pole.
 * v = 蠅 路 R_E 路 sin(螖)
 *
 * where 蠅 = angular velocity (rad/s), 螖 = angular distance from Euler pole.
 *
 * @param omega           angular velocity magnitude (rad/s)
 * @param angular_dist    angular distance from Euler pole (rad)
 * @param Re              Earth radius (m)
 * @return linear velocity (m/s)
 * Complexity: O(1)
 */
double plate_velocity_at_point(double omega, double angular_dist, double Re);

/**
 * @brief Symmetric seafloor spreading rate.
 * v_half = (distance from ridge axis) / (age)
 * v_full = 2 路 v_half  = distance_between_isochrons / age
 *
 * @param distance_from_axis  half-spreading distance (m)
 * @param age                 age of that seafloor (s)
 * @return half-spreading rate (m/s)
 * Complexity: O(1)
 */
double half_spreading_rate(double distance_from_axis, double age);

/**
 * @brief Age of seafloor from distance to ridge (assuming constant rate).
 * t = x / v_half
 *
 * @param distance_from_axis  distance from ridge axis (m)
 * @param spreading_rate      half-spreading rate (m/s)
 * @return age (s)
 * Complexity: O(1)
 */
double seafloor_age_from_distance(double distance_from_axis, double spreading_rate);

/* ================================================================
 * L1+L3: Stress and strain 鈥?definitions and fundamental relations
 * ================================================================ */

/**
 * @brief Normal stress (1D): 蟽 = F/A.
 *
 * @param force          force (N)
 * @param area           area (m^2)
 * @return stress (Pa)
 * Complexity: O(1)
 */
double normal_stress(double force, double area);

/**
 * @brief Shear stress (1D): 蟿 = F_shear/A.
 *
 * @param shear_force    shear force (N)
 * @param area           area (m^2)
 * @return shear stress (Pa)
 * Complexity: O(1)
 */
double shear_stress(double shear_force, double area);

/**
 * @brief Linear strain: 蔚 = 螖L/L鈧�.
 *
 * @param delta_L  change in length (m)
 * @param L0       original length (m)
 * @return strain (dimensionless)
 * Complexity: O(1)
 */
double linear_strain(double delta_L, double L0);

/**
 * @brief Hooke's law (1D): 蟽 = E路蔚.
 *
 * @param E      Young's modulus (Pa)
 * @param eps    strain (dimensionless)
 * @return stress (Pa)
 * Complexity: O(1)
 */
double hookes_law_stress(double E, double eps);

/**
 * @brief Lithostatic pressure at depth z.
 * P_lith = 蟻路g路z  (simplified, no compression)
 *
 * @param rho   density (kg/m^3)
 * @param g     gravity (m/s虏)
 * @param z     depth (m)
 * @return lithostatic pressure (Pa)
 * Complexity: O(1)
 */
double lithostatic_pressure(double rho, double g, double z);

/**
 * @brief Effective stress (Terzaghi's principle).
 * 蟽'_ij = 蟽_ij - 伪路P_pore路未_ij
 *
 * Simplified 1D: 蟽' = 蟽_n - P_pore
 *
 * @param sigma_n   total normal stress (Pa)
 * @param Pp        pore pressure (Pa)
 * @return effective normal stress (Pa)
 * Complexity: O(1)
 */
double effective_normal_stress(double sigma_n, double Pp);

/* ================================================================
 * L3+L6: Mohr-Coulomb failure criterion
 * ================================================================ */

/**
 * @brief Mohr-Coulomb shear strength.
 * 蟿 = c + 蟽_n' 路 tan(蠁)
 *
 * where c = cohesion, 蠁 = internal friction angle, 蟽_n' = effective normal stress.
 *
 * This is the most widely used failure criterion in crustal
 * faulting, landslides, and rock mechanics.
 *
 * @param c            cohesion (Pa)
 * @param phi_rad      internal friction angle (rad)
 * @param sigma_n_eff  effective normal stress (Pa)
 * @return shear strength 蟿 (Pa)
 * Complexity: O(1)
 */
double mohr_coulomb_shear_strength(double c, double phi_rad, double sigma_n_eff);

/**
 * @brief Mohr-Coulomb failure: is the stress state critical?
 * Returns 蟿 - (c + 蟽_n'路tan(蠁)) > 0 鈫?failure.
 *
 * @param tau          applied shear stress (Pa)
 * @param sigma_n_eff  effective normal stress (Pa)
 * @param c            cohesion (Pa)
 * @param phi_rad      friction angle (rad)
 * @return 1 if failure, 0 otherwise
 * Complexity: O(1)
 */
int mohr_coulomb_failure(double tau, double sigma_n_eff, double c, double phi_rad);

/**
 * @brief Byerlee's law of rock friction.
 * 蟿 = 0.85路蟽_n  for 蟽_n < 200 MPa
 * 蟿 = 0.6路蟽_n + 50 MPa  for 蟽_n > 200 MPa
 *
 * Byerlee (1978): Pure & Applied Geophysics 116, 615-626.
 * This empirical law is remarkably universal for most rock types.
 *
 * @param sigma_n  normal stress (Pa)
 * @return shear stress at sliding (Pa)
 * Complexity: O(1)
 */
double byerlee_law(double sigma_n);

/* ================================================================
 * L3: Mohr circle construction
 * ================================================================ */

/**
 * @brief Mohr circle center and radius from principal stresses.
 * center = (蟽鈧?+ 蟽鈧?/2   (on 蟽 axis)
 * radius = (蟽鈧?- 蟽鈧?/2
 *
 * @param sigma1    maximum principal stress (Pa)
 * @param sigma3    minimum principal stress (Pa)
 * @param center    output: Mohr circle center (Pa)
 * @param radius    output: Mohr circle radius (Pa)
 * Complexity: O(1)
 */
void mohr_circle_params(double sigma1, double sigma3, double *center, double *radius);

/**
 * @brief Normal and shear stress on a plane at angle 胃 from 蟽鈧?
 * 蟽_n = center + radius路cos(2胃)
 * 蟿   = radius路sin(2胃)
 *
 * @param theta_rad   angle from 蟽鈧?direction to fault plane normal (rad)
 * @param sigma1      maximum principal stress (Pa)
 * @param sigma3      minimum principal stress (Pa)
 * @param sigma_n     output: normal stress on plane (Pa)
 * @param tau         output: shear stress on plane (Pa)
 * Complexity: O(1)
 */
void stresses_on_plane(double theta_rad, double sigma1, double sigma3,
                        double *sigma_n, double *tau);

/**
 * @brief Optimal fault orientation for Coulomb failure.
 * 胃_opt = 蟺/4 + 蠁/2  (angle from 蟽鈧?to fault plane normal)
 *
 * @param phi_rad  internal friction angle (rad)
 * @return optimal angle from 蟽鈧?to fault plane normal (rad)
 * Complexity: O(1)
 */
double optimal_fault_angle(double phi_rad);

/* ================================================================
 * L5: Strain rate from geodetic measurements
 * ================================================================ */

/**
 * @brief Strain rate from 3 GPS stations (2D).
 * Uses the method of Savage et al. (2001), simplified for
 * three stations defining a triangle.
 *
 * 鈭倁/鈭倄, 鈭倁/鈭倅, 鈭倂/鈭倄, 鈭倂/鈭倅 are solved from:
 *   u_i - u_0 = (鈭倁/鈭倄)路螖x_i + (鈭倁/鈭倅)路螖y_i
 *   v_i - v_0 = (鈭倂/鈭倄)路螖x_i + (鈭倂/鈭倅)路螖y_i
 *
 * Simplified: for a right triangle, calculate directly.
 *
 * @param dx, dy     coordinate differences of 3 stations (m), each length 3
 * @param du, dv     velocity differences (m/yr), each length 3
 * @param exx, exy   output: strain rate tensor components (1/yr)
 * @param eyx, eyy   output: strain rate tensor components (1/yr)
 * Complexity: O(1)
 */
void strain_rate_tensor_2d(const double dx[3], const double dy[3],
                            const double du[3], const double dv[3],
                            double *exx, double *exy, double *eyx, double *eyy);

/**
 * @brief Principal strain rates from 2D tensor.
 * 蔚_1,2 = (蔚_xx+蔚_yy)/2 卤 sqrt( ((蔚_xx-蔚_yy)/2)虏 + 蔚_xy虏 )
 *
 * @param exx, exy, eyy  strain rate tensor components
 * @param e1             output: maximum principal strain rate
 * @param e2             output: minimum principal strain rate
 * Complexity: O(1)
 */
void principal_strain_rates(double exx, double exy, double eyy,
                             double *e1, double *e2);

/**
 * @brief Rotation rate (vorticity) in 2D.
 * 蠅 = (鈭倂/鈭倄 - 鈭倁/鈭倅) / 2
 *
 * @param du_dy, dv_dx  velocity gradient components
 * @return rotation rate (rad/s or rad/yr)
 * Complexity: O(1)
 */
double rotation_rate_2d(double du_dy, double dv_dx);

/**
 * @brief Dilatation rate (2D area change rate).
 * 螖 = 蔚_xx + 蔚_yy
 *
 * @param exx, eyy  strain rate components
 * @return dilatation rate
 * Complexity: O(1)
 */
double dilatation_rate_2d(double exx, double eyy);

/* ================================================================
 * L6: Subduction zone parameters
 * ================================================================ */

/**
 * @brief Subduction slab dip from vertical.
 * 胃_dip = atan(螖z/螖x)  where 螖z = depth difference, 螖x = horizontal distance
 *
 * @param depth_km      slab depth at point (km)
 * @param trench_dist_km horizontal distance from trench (km)
 * @return dip angle (radians)
 * Complexity: O(1)
 */
double slab_dip_angle(double depth_km, double trench_dist_km);

/**
 * @brief Thermal parameter of subducting slab.
 * 蠁 = A 路 v_n 路 t
 * where A depends on slab age, v_n convergence rate, t = age
 *
 * Simplified: 蠁 鈮?slab_age 路 v_perp 路 sin(dip)
 * Controls whether slab reaches melting conditions.
 *
 * @param slab_age_Myr   age of subducting plate at trench (Myr)
 * @param v_convergence  convergence rate (mm/yr)
 * @param dip_rad        slab dip (rad)
 * @return thermal parameter 蠁 (km)
 * Complexity: O(1)
 */
double thermal_parameter_slab(double slab_age_Myr, double v_convergence,
                               double dip_rad);

/* ================================================================
 * L5+L7: Coulomb stress change for earthquake triggering
 * ================================================================ */

/**
 * @brief Coulomb failure stress change.
 * 螖CFS = 螖蟿 + 渭'路螖蟽_n
 *
 * where 渭' = effective friction coefficient (typically 0.4).
 * 螖蟿 = shear stress change on receiver fault (positive in slip direction).
 * 螖蟽_n = normal stress change (positive = unclamping/extension).
 *
 * Harris (1998): JGR 103, 24369; Stein (1999): Nature 402, 605.
 *
 * @param delta_tau    shear stress change on fault plane (Pa)
 * @param delta_sigma  normal stress change (Pa, positive = unclamping)
 * @param mu_prime     effective friction coefficient (鈭?.4)
 * @return 螖CFS (Pa), positive 鈫?promoted failure
 * Complexity: O(1)
 */
double coulomb_stress_change(double delta_tau, double delta_sigma, double mu_prime);

/* ================================================================
 * L2+L6: Wilson cycle 鈥?basin analysis
 * ================================================================ */

/**
 * @brief Subsidence due to lithospheric stretching (McKenzie 1978).
 * Instantaneous uniform stretching model:
 *
 * Initial subsidence: S_i = a路[(Tm路蟻_m路伪路(1-1/尾))/(蟻_m-蟻_w)路(...)]
 *
 * Simplified: total tectonic subsidence S_t 鈮?3.5 km (typical passive margin)
 * depends on stretching factor 尾.
 *
 * @param beta       stretching factor (initial/final thickness, 鈮?)
 * @param crust_thick initial crustal thickness (km)
 * @param a          lithosphere thickness (km)
 * @param Tm         asthenosphere temperature (掳C)
 * @return tectonic subsidence (km)
 * Complexity: O(1)
 */
double mckenzie_subsidence(double beta, double crust_thick, double a, double Tm);

/**
 * @brief Surface heat flow after rifting (McKenzie model).
 * q(t) = (k路Tm/a)路[1 + 尾路sin(蟺/尾)路exp(-t/蟿)]
 * 蟿 = a虏/(蟺虏路魏)  = thermal time constant
 *
 * @param t     time since rifting (s)
 * @param beta  stretching factor
 * @param a     lithosphere thickness (m)
 * @param Tm    asthenosphere temperature (K)
 * @param k     thermal conductivity (W/(m路K))
 * @param kappa thermal diffusivity (m虏/s)
 * @return surface heat flow (W/m虏)
 * Complexity: O(1)
 */
double mckenzie_heatflow(double t, double beta, double a, double Tm,
                          double k, double kappa);

/* ================================================================
 * L7: Mantle viscosity from post-glacial rebound
 * ================================================================ */

/**
 * @brief Mantle viscosity from relaxation time (simplified).
 * 畏 = 蟿 路 渭
 *
 * where 蟿 = relaxation time, 渭 = shear modulus.
 * Post-glacial rebound gives 畏 鈮?10虏鹿 Pa路s for upper mantle.
 *
 * @param relaxation_time  relaxation time (s)
 * @param shear_modulus    shear modulus (Pa)
 * @return viscosity (Pa路s)
 * Complexity: O(1)
 */
double mantle_viscosity_from_relaxation(double relaxation_time, double shear_modulus);

/**
 * @brief Characteristic relaxation time for post-glacial rebound.
 * 蟿 = 畏/(蟻路g路位)  where 位 = wavelength of load
 *
 * @param eta           viscosity (Pa路s)
 * @param rho           density (kg/m^3)
 * @param g             gravity (m/s虏)
 * @param wavelength    load wavelength (m)
 * @return relaxation time (s)
 * Complexity: O(1)
 */
double glacial_rebound_timescale(double eta, double rho, double g, double wavelength);

#endif /* TECTONICS_H */