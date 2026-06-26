/**
 * @file tectonics.c
 * @brief Plate kinematics, crustal deformation, stress analysis,
 *        and geodynamic processes.
 *
 * Knowledge: L1 (Plate boundaries, spreading, subduction),
 *            L2 (Plate theory, Wilson cycle),
 *            L3 (Stress/strain tensors, Mohr circle),
 *            L4 (Conservation laws, Navier-Stokes),
 *            L5 (Strain rate, Coulomb stress),
 *            L6 (Euler poles, plate kinematics),
 *            L7 (Earthquake triggering, post-glacial rebound)
 *
 * Reference: Turcotte & Schubert (2014), Geodynamics.
 *            Cox & Hart (1986), Plate Tectonics.
 *            Fowler (2004), The Solid Earth.
 */

#include "tectonics.h"
#include <math.h>
#include <float.h>

/* ================================================================
 * L1+L6: Great-circle distance 閳?spherical geometry
 * ================================================================
 *
 * 铻?= acos( sin(锠侀埀?璺痵in(锠侀埀? + cos(锠侀埀?璺痗os(锠侀埀?璺痗os(铻栦綅) )
 *
 * Using the haversine formula variant for numerical stability
 * at small distances.
 *
 * This is the foundation for computing plate velocities,
 * paleogeographic reconstructions, and geodesy.
 */
double great_circle_distance(double lat1, double lon1,
                              double lat2, double lon2)
{
    double dlon = lon2 - lon1;
    double sin_dlat_2 = sin((lat2 - lat1) / 2.0);
    double sin_dlon_2 = sin(dlon / 2.0);

    double a = sin_dlat_2 * sin_dlat_2
             + cos(lat1) * cos(lat2) * sin_dlon_2 * sin_dlon_2;

    if (a > 1.0) a = 1.0;
    if (a < 0.0) a = 0.0;

    return 2.0 * atan2(sqrt(a), sqrt(1.0 - a));
}

/* ================================================================
 * L6: Plate velocity on a sphere (Euler pole kinematics)
 * ================================================================
 *
 * Plates move as rigid spherical caps rotating about Euler poles.
 * The linear velocity at latitude 锠?is:
 *
 * v = 锠?璺?R 璺?sin(铻?
 *
 * where 铻?= angular distance from Euler pole to the point.
 *
 * This is the mathematical statement of plate tectonic theory.
 * Morgan (1968), McKenzie & Parker (1967).
 */
double plate_velocity_at_point(double omega, double angular_dist, double Re)
{
    return omega * Re * sin(angular_dist);
}

double half_spreading_rate(double distance_from_axis, double age)
{
    if (age <= 0.0) return -1.0;
    return distance_from_axis / age;
}

double seafloor_age_from_distance(double distance_from_axis, double spreading_rate)
{
    if (spreading_rate <= 0.0) return -1.0;
    return distance_from_axis / spreading_rate;
}

/* ================================================================
 * L1+L3: Stress and strain 閳?basic definitions
 * ================================================================
 *
 * Stress 锜?= F/A [Pa = N/m铏廬
 * Strain 钄?= 铻朙/L閳р偓 [dimensionless]
 *
 * Typical tectonic stresses:
 *   Lithostatic at 10 km: 锜絖v 閳?锜昏矾g璺痾 閳?275 MPa
 *   Tectonic differential stress: 10-100 MPa
 *   Earthquake stress drop: 1-10 MPa
 */
double normal_stress(double force, double area)
{
    if (area <= 0.0) return -DBL_MAX;
    return force / area;
}

double shear_stress(double shear_force, double area)
{
    if (area <= 0.0) return -DBL_MAX;
    return shear_force / area;
}

double linear_strain(double delta_L, double L0)
{
    if (L0 <= 0.0) return -DBL_MAX;
    return delta_L / L0;
}

double hookes_law_stress(double E, double eps)
{
    if (E <= 0.0) return -DBL_MAX;
    return E * eps;
}

double lithostatic_pressure(double rho, double g, double z)
{
    if (z < 0.0) return -DBL_MAX;
    return rho * g * z;
}

/* ================================================================
 * L3: Effective stress 閳?Terzaghi's principle (1925)
 * ================================================================
 *
 * 锜? = 锜絖n - P_p
 *
 * In saturated porous rocks, pore pressure reduces the effective
 * normal stress. This is crucial for:
 *  - Fault mechanics (Hubbert & Rubey 1959)
 *  - Soil mechanics
 *  - Induced seismicity (fluid injection 閳?reduced 锜? 閳?failure)
 */
double effective_normal_stress(double sigma_n, double Pp)
{
    return sigma_n - Pp;
}

/* ================================================================
 * L3+L6: Mohr-Coulomb failure criterion
 * ================================================================
 *
 * 锜?= c + 锜絖n' 璺?tan(锠?
 *
 * c = cohesion (Pa) 閳?resistance to shear at zero normal stress
 * 锠?= internal friction angle 閳?typically 25-40鎺?for rocks
 *
 * This criterion defines the strength envelope of the brittle crust.
 * At depths > 15-20 km, ductile flow (power-law creep) dominates.
 *
 * Coulomb (1773): Essai sur une application des regles de
 * maximis et minimis a quelques problemes de statique.
 */
double mohr_coulomb_shear_strength(double c, double phi_rad, double sigma_n_eff)
{
    return c + sigma_n_eff * tan(phi_rad);
}

int mohr_coulomb_failure(double tau, double sigma_n_eff, double c, double phi_rad)
{
    double strength = mohr_coulomb_shear_strength(c, phi_rad, sigma_n_eff);
    return (fabs(tau) >= strength) ? 1 : 0;
}

/* ================================================================
 * L6: Byerlee's law of rock friction
 * ================================================================
 *
 * Byerlee (1978) compiled hundreds of friction experiments and
 * found that for most rock types:
 *
 * 锜?= 0.85璺熃_n    for 锜絖n < 200 MPa
 * 锜?= 50 + 0.6璺熃_n  [MPa]  for 锜絖n > 200 MPa
 *
 * This universality is remarkable 閳?it implies fault strength
 * depends mainly on normal stress, not rock type.
 *
 * Consequence: the brittle crust has a nearly constant friction
 * coefficient of ~0.6-0.85, independent of lithology.
 */
double byerlee_law(double sigma_n)
{
    if (sigma_n < 0.0) return -1.0;
    if (sigma_n <= 200.0e6) {
        return 0.85 * sigma_n;
    } else {
        return 50.0e6 + 0.6 * sigma_n;
    }
}

/* ================================================================
 * L3: Mohr circle construction
 * ================================================================
 *
 * The Mohr circle (Mohr 1882) is a graphical representation of
 * the state of stress at a point.
 *
 * For principal stresses 锜介埀?閳?锜介埀?閳?锜介埀?
 *   Center C = (锜介埀?+ 锜介埀?/2
 *   Radius R = (锜介埀?- 锜介埀?/2
 *
 * On a plane whose normal makes angle 鑳?with 锜介埀?
 *   锜絖n = C + R璺痗os(2鑳?
 *   锜?  = R璺痵in(2鑳?
 *
 * Failure occurs when the Mohr circle touches the failure
 * envelope 锜?= c + 锜絖n璺痶an(锠?.
 */
void mohr_circle_params(double sigma1, double sigma3, double *center, double *radius)
{
    if (!center || !radius) return;
    *center = (sigma1 + sigma3) / 2.0;
    *radius = (sigma1 - sigma3) / 2.0;
}

void stresses_on_plane(double theta_rad, double sigma1, double sigma3,
                        double *sigma_n, double *tau)
{
    if (!sigma_n || !tau) return;
    double center, radius;
    mohr_circle_params(sigma1, sigma3, &center, &radius);
    *sigma_n = center + radius * cos(2.0 * theta_rad);
    *tau = radius * sin(2.0 * theta_rad);
}

/* Optimal fault angle for Coulomb failure:
 * 鑳僟opt = 锜?4 + 锠?2 (angle from 锜介埀?to fault plane normal)
 *
 * For 锠?= 30鎺? 鑳僟opt = 60鎺? This means optimal faults
 * are oriented ~30鎺?from 锜介埀?direction (since fault plane
 * normal is at 60鎺?from 锜介埀? fault plane is at 30鎺?.
 *
 * Anderson's theory of faulting predicts:
 *   Normal faults: ~60鎺?dip  (锜介埀?vertical)
 *   Thrust faults:  ~30鎺?dip  (锜介埀?horizontal)
 *   Strike-slip: vertical     (锜介埀? 锜介埀?horizontal)
 */
double optimal_fault_angle(double phi_rad)
{
    return M_PI / 4.0 + phi_rad / 2.0;
}

/* ================================================================
 * L5: 2D strain rate tensor from GPS velocities
 * ================================================================
 *
 * For three GPS stations forming a triangle, the velocity
 * gradient tensor L_ij = 閳€俖i/閳€刜j is solved from:
 *
 * [铻杣_i] = [铻杧_i  铻杫_i] 璺?[閳€?閳€? 閳€?閳€匽宀偓
 * [铻杤_i] = [铻杧_i  铻杫_i] 璺?[閳€?閳€? 閳€?閳€匽宀偓
 *
 * Using least squares for 3 equations in 2 unknowns.
 *
 * This is the standard method for geodetic strain rate
 * estimation (Savage et al. 2001, JGR).
 */
void strain_rate_tensor_2d(const double dx[3], const double dy[3],
                            const double du[3], const double dv[3],
                            double *exx, double *exy, double *eyx, double *eyy)
{
    if (!dx || !dy || !du || !dv || !exx || !exy || !eyx || !eyy) return;

    /* Assemble normal equations: A宀偓A 璺?m = A宀偓d */
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;
    double sum_xu = 0.0, sum_yu = 0.0, sum_xv = 0.0, sum_yv = 0.0;

    for (int i = 0; i < 3; i++) {
        sum_xx += dx[i] * dx[i];
        sum_xy += dx[i] * dy[i];
        sum_yy += dy[i] * dy[i];
        sum_xu += dx[i] * du[i];
        sum_yu += dy[i] * du[i];
        sum_xv += dx[i] * dv[i];
        sum_yv += dy[i] * dv[i];
    }

    /* Solve 2x2 system */
    double det = sum_xx * sum_yy - sum_xy * sum_xy;
    if (fabs(det) < 1e-20) {
        *exx = *exy = *eyx = *eyy = 0.0;
        return;
    }

    double du_dx = (sum_yy * sum_xu - sum_xy * sum_yu) / det;
    double du_dy = (sum_xx * sum_yu - sum_xy * sum_xu) / det;
    double dv_dx = (sum_yy * sum_xv - sum_xy * sum_yv) / det;
    double dv_dy = (sum_xx * sum_yv - sum_xy * sum_xv) / det;

    /* Strain rate tensor: 钄歘ij = (1/2)璺?閳€俖i/閳€刜j + 閳€俖j/閳€刜i) */
    *exx = du_dx;
    *exy = 0.5 * (du_dy + dv_dx);
    *eyx = *exy;  /* symmetric */
    *eyy = dv_dy;
}

/* ================================================================
 * L5: Principal strain rates
 * ================================================================
 *
 * 钄氶埀?閳?= (钄歘xx+钄歘yy)/2 鍗?閳?((钄歘xx-钄歘yy)/2)铏?+ 钄歘xy铏?
 *
 * 钄氶埀?= most extensional (or least compressional)
 * 钄氶埀?= least extensional (or most compressional)
 *
 * Used to determine the style of deformation:
 *   钄氶埀?0, 钄氶埀?0 閳?strike-slip regime
 *   钄氶埀?钄氶埀?0   閳?extensional regime
 *   0>钄氶埀?钄氶埀?  閳?compressional regime
 */
void principal_strain_rates(double exx, double exy, double eyy,
                             double *e1, double *e2)
{
    if (!e1 || !e2) return;
    double mean = (exx + eyy) / 2.0;
    double diff = (exx - eyy) / 2.0;
    double rsq = diff * diff + exy * exy;
    double r = sqrt(rsq);
    *e1 = mean + r;
    *e2 = mean - r;
}

double rotation_rate_2d(double du_dy, double dv_dx)
{
    return (dv_dx - du_dy) / 2.0;
}

double dilatation_rate_2d(double exx, double eyy)
{
    return exx + eyy;
}

/* ================================================================
 * L6: Subduction zone parameters
 * ================================================================
 *
 * Slab dip controls the thermal structure of subduction zones.
 * Steep slabs (old, cold lithosphere): dip > 60鎺? * Shallow slabs (young, buoyant lithosphere): dip < 30鎺? *
 * Flat-slab subduction (dip ~ 0-10鎺? occurs in ~10% of
 * subduction zones (e.g., central Chile, Peru, SW Japan).
 * Associated with buoyant oceanic plateaus and aseismic ridges.
 */
double slab_dip_angle(double depth_km, double trench_dist_km)
{
    if (trench_dist_km <= 0.0) return -DBL_MAX;
    return atan(depth_km / trench_dist_km);
}

/* Thermal parameter: 锠?= age 璺?V閳?璺?sin(dip)
 * Controls whether slab dehydrates before reaching melting
 * conditions. Low 锠?閳?warm subduction 閳?arc magmatism.
 * High 锠?閳?cold subduction 閳?deep earthquakes, no arc.
 *
 * Kirby et al. (1996): intermediate-depth earthquakes and
 * slab dehydration.
 */
double thermal_parameter_slab(double slab_age_Myr, double v_convergence,
                               double dip_rad)
{
    if (slab_age_Myr < 0.0 || v_convergence <= 0.0) return -1.0;
    return slab_age_Myr * v_convergence * sin(dip_rad);
}

/* ================================================================
 * L7: Coulomb stress change 閳?earthquake triggering
 * ================================================================
 *
 * 铻朇FS = 铻栬熆 + 娓?璺灃锜絖n
 *
 * Positive 铻朇FS 閳?fault brought closer to failure 閳?triggered
 * Positive 铻栬熃_n 閳?unclamping 閳?reduced normal stress 閳?failure
 *   promoted.
 *
 * The 1992 Landers earthquake (Mw 7.3, California) produced
 * 铻朇FS of 0.2-0.5 bar on neighboring faults, triggering the
 * Big Bear earthquake 3 hours later.
 *
 * 娓? (apparent friction coefficient) = 0.4 is commonly used,
 * based on laboratory data and aftershock distribution fitting.
 */
double coulomb_stress_change(double delta_tau, double delta_sigma, double mu_prime)
{
    return delta_tau + mu_prime * delta_sigma;
}

/* ================================================================
 * L6: McKenzie (1978) pure shear stretching model
 * ================================================================
 *
 * Instantaneous uniform stretching by factor 灏?
 * 灏?= initial thickness / final thickness
 *
 * Initial subsidence: S_i = function(灏? crustal thickness, a, Tm)
 * Thermal subsidence: S_t(t) = E閳р偓璺熬璺痵in(锜?灏?璺?1-exp(-t/锜?)
 *
 * This model explains:
 *  - Passive margin subsidence history (e.g., US Atlantic margin)
 *  - Sedimentary basin formation (e.g., North Sea)
 *  - The "steer's head" geometry of rift basins
 *
 * Simplified S_i calculation for 灏?< ~3:
 *   S_i 閳?a璺痆(锜籣m-锜籣c)璺?T_c/a)璺?1-浼矾Tm璺疶_c/(2a))
 *          - 浼矾Tm璺熁_m/(锜籣m-锜籣w)璺?1-1/灏?]
 *
 * This simplified version returns approximate tectonic subsidence.
 */
double mckenzie_subsidence(double beta, double crust_thick, double a, double Tm)
{
    if (beta < 1.0 || crust_thick <= 0.0 || a <= 0.0 || Tm <= 0.0)
        return -DBL_MAX;

    /* Simplified: total subsidence scales with stretching factor and
     * the amount of crustal thinning. */
    if (beta <= 1.0) return 0.0;

    /* The subsidence is primarily due to crustal thinning:
     * thinned crust is replaced by higher-density mantle,
     * causing isostatic subsidence. */
    /* crust_thinned = crust_thick/beta, used for isostatic compensation */
    /* delta_crust = crust_thick - crust_thinned (isostatic compensation) */

    /* Isostatic compensation (Airy): subsidence 閳?铻杊璺?锜籣m-锜籣c)/锜籣m */
    /* For basic approximation: S 閳?3.5璺?1 - 1/灏? [km] for typical continental lithosphere */
    double S_max = 3.5; /* maximum tectonic subsidence in km */
    return S_max * (1.0 - 1.0 / beta);
}

/* McKenzie heat flow after stretching:
 * q(t) = (k璺疶m/a)璺痆1 + 灏捐矾sin(锜?灏?璺痚xp(-t/锜? - (灏?1)]
 * where 锜?= a铏?(锜鸿檹榄? */
double mckenzie_heatflow(double t, double beta, double a, double Tm,
                          double k, double kappa)
{
    if (t < 0.0 || beta < 1.0 || a <= 0.0 || Tm <= 0.0 || k <= 0.0 || kappa <= 0.0)
        return -DBL_MAX;

    double tau = a * a / (M_PI * M_PI * kappa);
    double q0 = k * Tm / a;
    double decay = exp(-t / tau);

    /* At t=0: q = q0璺?灏?+ 灏捐矾sin(锜?灏?)
     * As t閳巻鍨? q 閳?q0  (equilibrium) */
    double sin_pi_beta = (beta < 2.0) ? sin(M_PI / beta) : sin(M_PI / beta);
    double anomaly = beta * sin_pi_beta * decay;

    return q0 * (1.0 + anomaly);
}

/* ================================================================
 * L7: Mantle viscosity from post-glacial rebound
 * ================================================================
 *
 * The Fennoscandian and Laurentide ice sheets depressed the
 * crust by hundreds of meters. After melting (~10 ka BP),
 * the crust is still rebounding.
 *
 * Maxwell viscoelastic relaxation time:
 * 锜縚M = 鐣?娓? (Maxwell time)
 *
 * For the mantle: 锜縚M 閳?300 years
 * 閳?鐣?= 锜縚M 璺?娓?閳?300璺?.16鑴?0閳?璺?7鑴?0楣块垿?閳?6.6鑴?0铏忛垿?Pa璺痵
 *
 * More precisely from glacial rebound modeling:
 * 鐣廮upper_mantle 閳?(0.5-1)鑴?0铏忛箍 Pa璺痵
 * 鐣廮lower_mantle 閳?(1-3)鑴?0铏忚檹 Pa璺痵
 */
double mantle_viscosity_from_relaxation(double relaxation_time, double shear_modulus)
{
    if (relaxation_time <= 0.0 || shear_modulus <= 0.0) return -1.0;
    return relaxation_time * shear_modulus;
}

/* Relaxation timescale for a load of wavelength 浣?
 * 锜?閳?鐣?(锜昏矾g璺綅)
 *
 * Short wavelengths relax faster (isostasy is local).
 * Long wavelengths relax slower (require deep mantle flow).
 *
 * The wavelength-dependent relaxation is key to constraining
 * mantle viscosity structure (e.g., Haskell 1935, Mitrovica 1996).
 */
double glacial_rebound_timescale(double eta, double rho, double g, double wavelength)
{
    if (rho <= 0.0 || g <= 0.0 || wavelength <= 0.0) return -DBL_MAX;
    return eta / (rho * g * wavelength);
}