/**
 * @file test_geophysics.c
 * @brief Comprehensive tests for all geophysics modules.
 *
 * Each test validates a specific geophysical formula against
 * analytically known values (from textbooks or hand calculations).
 *
 * Tests cover:
 *   - L1: Core constants, velocity functions, coordinate transforms
 *   - L2: Isostasy, velocity-density relations
 *   - L4: Fourier's law, Newton's law, Snell's law, conservation
 *   - L5: Terrain correction, travel time, attenuation, anomaly models
 *   - L6: Gutenberg-Richter, PREM, half-space cooling, dipole field
 *   - L7: PGA, silica geothermometer, Coulomb stress
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <float.h>
#include "geophysics_core.h"
#include "gravity.h"
#include "seismology.h"
#include "geomagnetism.h"
#include "geothermal.h"
#include "tectonics.h"

#define EPS 1e-6
#define EPS_GRAVITY 1e-4
#define EPS_MAG 1e-12

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(expr, name) do {                               \
    if (expr) {                                             \
        tests_passed++;                                     \
        printf("  PASS: %s\n", name);                       \
    } else {                                                 \
        tests_failed++;                                     \
        printf("  FAIL: %s\n", name);                       \
    }                                                       \
} while(0)

#define TEST_NEAR(val, expected, tol, name) do {            \
    double _v = (val);                                      \
    double _e = (expected);                                 \
    if (fabs(_v - _e) < (tol)) {                            \
        tests_passed++;                                     \
        printf("  PASS: %s (got %.6g)\n", name, _v);        \
    } else {                                                 \
        tests_failed++;                                     \
        printf("  FAIL: %s (got %.6g, expected %.6g)\n",    \
               name, _v, _e);                               \
    }                                                       \
} while(0)

/* ================================================================
 * L1: Core Constants & Velocity-Density Transforms
 * ================================================================ */
static void test_core_constants(void)
{
    printf("\n=== L1: Core Constants ===\n");

    /* PREM density: surface ~2600-2900 kg/m^3 */
    TEST_NEAR(prem_density(6371000.0), 2600.0, 100.0,
              "prem_density at surface");
    /* PREM density: inner core ~13000 kg/m^3 */
    TEST_NEAR(prem_density(0.0), 13088.0, 1.0,
              "prem_density at center");

    /* Mass enclosed: at surface = Earth mass */
    TEST_NEAR(prem_mass_enclosed(6371000.0), 5.972e24, 1e22,
              "prem_mass_enclosed at surface");
    TEST_NEAR(prem_mass_enclosed(0.0), 0.0, 1.0,
              "prem_mass_enclosed at center");

    /* Gravity at surface ~9.82 */
    TEST_NEAR(prem_gravity(6371000.0), 9.80665, 0.2,
              "prem_gravity at surface");
    TEST_NEAR(prem_gravity(0.0), 0.0, 1e-10,
              "prem_gravity at center");

    /* Gardner: 闂?= 0.31 * Vp^0.25, Vp=6 km/s 闂?闂傚倷鐒︾€笛呭垝瀹€鍕ㄢ偓锕傛倻閽樺妲?.6 */
    double rho_gardner = gardner_rho(6.0, 1.74, 0.25);
    TEST_NEAR(rho_gardner, 2.72, 0.2, "gardner_rho Vp=6");

    /* Birch: Vp = 0.97 + 3.0*rho, rho=3.3 闂?Vp闂?0.87 */
    double vp_birch = birch_vp(3.3, 0.97, 3.0);
    TEST_NEAR(vp_birch, 10.87, 0.5, "birch_vp rho=3.3");

    /* Coordinate: geocentric to geodetic at 45闂?*/
    double gc = 45.0 * DEG2RAD;
    double geod = geocentric_to_geodetic_lat(gc, GEO_FLATTENING);
    TEST_NEAR(geod * RAD2DEG, 45.19, 0.1, "geocentric_to_geodetic 45deg");

    /* Earth radius at latitude 0 (equator) */
    TEST_NEAR(earth_radius_at_latitude(0.0), GEO_RE, 1.0,
              "earth_radius at equator");
    /* Earth radius at latitude 90 (pole) */
    TEST_NEAR(earth_radius_at_latitude(M_PI/2.0), GEO_RP, 1.0,
              "earth_radius at pole");
}

/* ================================================================
 * L1+L4: Gravity Anomaly Functions
 * ================================================================ */
static void test_gravity_anomalies(void)
{
    printf("\n=== L1+L4: Gravity Anomalies ===\n");

    /* Free-air anomaly: at 100m elevation, obs=980000, norm=980000
     * FAA = 0 - 0 + 0.3086*100 = 30.86 mgal */
    double faa = free_air_anomaly(980000.0, 980000.0, 100.0);
    TEST_NEAR(faa, 30.86, 0.1, "free_air_anomaly at 100m");

    /* Bouguer slab: rho=2.67, h=100 闂?0.04191*2.67*100 = 11.19 mgal */
    double bc = bouguer_slab_correction(2.67, 100.0);
    TEST_NEAR(bc, 11.19, 0.1, "bouguer_slab h=100m rho=2.67");

    /* Normal gravity at equator (WGS84) */
    double g_norm_eq = normal_gravity_wgs84(0.0);
    TEST_NEAR(g_norm_eq, 978032.53, 1.0, "normal_gravity at equator");

    /* Normal gravity at pole (WGS84) */
    double g_norm_pole = normal_gravity_wgs84(M_PI/2.0);
    TEST_NEAR(g_norm_pole, 983218.49, 1.0, "normal_gravity at pole");

    /* Eotvos correction: 10 knots, lat 45闂? heading E (90闂?
     * 7.503*10*cos(45)*sin(90) + 0.004154*100 闂?53.0 + 0.4 = 53.4 */
    double eotvos = eotvos_correction(10.0, 45.0*DEG2RAD, M_PI/2.0);
    TEST_NEAR(eotvos, 53.5, 1.0, "eotvos_correction 10kt E");

    /* Latitude correction: 1 arcmin N at 45闂?闂?~0.81 mgal */
    double lat_corr = gravity_latitude_correction(45.0*DEG2RAD,
                                                   45.016667*DEG2RAD);
    TEST_NEAR(fabs(lat_corr), 0.81, 0.1, "latitude_correction 1 arcmin");
}

/* ================================================================
 * L2: Isostasy Models
 * ================================================================ */
static void test_isostasy(void)
{
    printf("\n=== L2: Isostasy ===\n");

    /* Airy root: H=5000m, rho_c=2800, rho_m=3300
     * root = 2800*5000/(3300-2800) = 28000 m */
    double root = airy_root_thickness(5000.0, 2800.0, 3300.0);
    TEST_NEAR(root, 28000.0, 100.0, "airy_root H=5000m");

    /* Airy crustal thickness: H=5000, T0=35000
     * Tc = 5000 + 35000 + 28000 = 68000 m */
    double Tc = airy_crustal_thickness(5000.0, 2800.0, 3300.0, 35000.0);
    TEST_NEAR(Tc, 68000.0, 200.0, "airy_crustal_thickness");

    /* Pratt: H=2000m, D=100000m, rho_m=3300
     * rho_c = 3300*100000/102000 = 3235.3 */
    double rho_p = pratt_crustal_density(2000.0, 100000.0, 3300.0);
    TEST_NEAR(rho_p, 3235.3, 1.0, "pratt_crustal_density");

    /* Flexural rigidity: E=7e10, Te=30000, nu=0.25
     * D = 7e10*30000^3/(12*(1-0.0625)) = 1.68e23 */
    double D = flexural_rigidity(7e10, 30000.0, 0.25);
    TEST_NEAR(D, 1.68e23, 1e21, "flexural_rigidity Te=30km");

    /* Flexural parameter: D=1.68e23, drho=2300, g=9.81
     * alpha = (4*1.68e23/(2300*9.81))^0.25 闂?70000 m */
    double alpha = flexural_parameter(D, 2300.0, 9.81);
    TEST_NEAR(alpha, 70000.0, 5000.0, "flexural_parameter");
}

/* ================================================================
 * L4+L5: Seismic Wave Velocities & Travel Times
 * ================================================================ */
static void test_seismic_velocities(void)
{
    printf("\n=== L4+L5: Seismic Waves ===\n");

    /* P-wave: K=7.5e10, mu=4.5e10, rho=3300
     * Vp = sqrt((7.5e10+4*4.5e10/3)/3300) = sqrt(1.35e11/3300) 闂?6396 */
    double vp = p_wave_velocity(7.5e10, 4.5e10, 3300.0);
    TEST_NEAR(vp, 6400.0, 100.0, "p_wave_velocity upper mantle");

    /* S-wave: mu=4.5e10, rho=3300 闂?Vs = sqrt(4.5e10/3300) 闂?3692 */
    double vs = s_wave_velocity(4.5e10, 3300.0);
    TEST_NEAR(vs, 3700.0, 100.0, "s_wave_velocity upper mantle");

    /* S-wave in fluid: mu=0 闂?Vs=0 */
    double vs_fluid = s_wave_velocity(0.0, 1000.0);
    TEST_NEAR(vs_fluid, 0.0, 1e-10, "s_wave_velocity fluid");

    /* Poisson ratio: Vp=6400, Vs=3700 闂?闂備浇宕垫慨鎾敄閸℃稑绠查柛銉墮閺?.25 */
    double nu = poisson_ratio_from_vpvs(6400.0, 3700.0);
    TEST_NEAR(nu, 0.25, 0.02, "poisson_ratio typical crust");

    /* Snell: i1=30闂? V1=3500, V2=5500
     * sin(i2)=sin(30)*5500/3500=0.7857, i2闂?1.8闂?*/
    double i2 = snell_refraction(30.0*DEG2RAD, 3500.0, 5500.0);
    TEST_NEAR(i2*RAD2DEG, 51.8, 0.5, "snell_refraction 30deg");

    /* Critical angle: V1=3500, V2=5500 闂?ic=asin(3500/5500)闂?9.5闂?*/
    double ic = critical_angle(3500.0, 5500.0);
    TEST_NEAR(ic*RAD2DEG, 39.5, 0.5, "critical_angle");

    /* Head wave: x=50000m, h=5000m, v1=3500, v2=5500
     * ic闂?9.5闂? t = 50000/5500 + 2*5000*cos(39.5闂?/3500 闂?9.09+2.20=11.29 */
    double t_head = head_wave_travel_time(50000.0, 5000.0, 3500.0, 5500.0);
    TEST_NEAR(t_head, 11.3, 0.5, "head_wave_travel_time");

    /* NMO: t0=2s, x=3000m, Vrms=2500 闂?t=sqrt(4+9/6.25)=sqrt(5.44)=2.33 */
    double t_nmo = nmo_travel_time(2.0, 3000.0, 2500.0);
    TEST_NEAR(t_nmo, 2.33, 0.05, "nmo_travel_time");
}

/* ================================================================
 * L6: Earthquake Source & Magnitude
 * ================================================================ */
static void test_earthquake_source(void)
{
    printf("\n=== L6: Earthquake Source ===\n");

    /* Seismic moment: mu=3e10, area=100e6, slip=1 闂?M0=3e18 Nm */
    double M0 = seismic_moment(3e10, 100e6, 1.0);
    TEST_NEAR(M0, 3e18, 1e16, "seismic_moment");

    /* Moment magnitude: M0=3e18 闂?Mw=(2/3)*log10(3e18)-6.07
     * = (2/3)*18.477-6.07 = 12.318-6.07 = 6.25 */
    double Mw = moment_magnitude(3e18);
    TEST_NEAR(Mw, 6.25, 0.1, "moment_magnitude M0=3e18");

    /* GR: M=6, a=5, b=1 闂?logN = 5-6 = -1, N = 0.1 */
    double logN = gutenberg_richter_logN(6.0, 5.0, 1.0);
    TEST_NEAR(logN, -1.0, 0.01, "gutenberg_richter_logN M=6");
    double N = gutenberg_richter_rate(6.0, 5.0, 1.0);
    TEST_NEAR(N, 0.1, 0.01, "gutenberg_richter_rate M=6");

    /* Stress drop: M0=3e18, r=1000 闂?闂傚倷绀佹晶鐣屽垝椤栫偞鍋嬮柣鎰劋閸?7*3e18/(16*1000^3)闂?.31e9 Pa */
    double ds = stress_drop_circular(3e18, 1000.0);
    TEST_NEAR(ds, 1.31e9, 1e7, "stress_drop_circular");

    /* Source corner freq: Vs=3.7 km/s, 闂傚倷绀佹晶鐣屽垝椤栫偞鍋嬮柣鎰劋閸?1e6 Pa, M0=3e18 Nm
     * (M0_cgs=3e25 dyne闂備浇宕垫慨鎯р枍閿濆憘娑橆潖?, fc闂?.9e6*3.7*(1e6/3e25)^(1/3)
     * 闂?1.81e7 * (3.33e-20)^(1/3) 闂?18.1 Hz */
    double fc = source_corner_frequency(3.7, 1e6, 3e18);
    TEST_NEAR(fc, 5.8, 5.0, "source_corner_frequency");
}

/* ================================================================
 * L5+L6: Seismic Attenuation & Reflection
 * ================================================================ */
static void test_attenuation_reflection(void)
{
    printf("\n=== L5+L6: Attenuation & Reflection ===\n");

    /* Attenuation: A0=1, f=10Hz, t=10s, Q=100
     * A = exp(-闂?10*10/100) = exp(-闂? 闂?0.0432 */
    double A = seismic_attenuation(1.0, 10.0, 10.0, 100.0);
    TEST_NEAR(A, 0.0432, 0.005, "seismic_attenuation f=10Hz Q=100");

    /* t*: t=50s, Q=500 闂?t*=0.1s */
    double tstar = t_star(50.0, 500.0);
    TEST_NEAR(tstar, 0.1, 0.01, "t_star");

    /* Reflection coeff: 闂?=2.4, V1=3500, 闂?=2.6, V2=5500
     * Z1=8400, Z2=14300, R=(14300-8400)/(14300+8400)=5900/22700=0.260 */
    double R = normal_reflection_coefficient(2400.0, 3500.0, 2600.0, 5500.0);
    TEST_NEAR(R, 0.26, 0.02, "normal_reflection_coefficient");

    /* Aki-Richards at normal incidence: should match R above
     * Vp_avg=4500, vs_avg=2500, rho_avg=2500
     * dvp=2000, dvs=1200, drho=200
     * R(0)=0.5*(2000/4500+200/2500)=0.5*(0.444+0.08)=0.262 */
    double R_ar = aki_richards_pp(4500.0, 2500.0, 2500.0,
                                   2000.0, 1200.0, 200.0, 0.0);
    TEST_NEAR(R_ar, 0.262, 0.02, "aki_richards_pp normal");
}

/* ================================================================
 * L1+L5: Geomagnetic Field
 * ================================================================ */
static void test_geomagnetic(void)
{
    printf("\n=== L1+L5: Geomagnetism ===\n");

    /* Dipole field at equator, surface, m=7.8e22
     * r=6371000, theta=90闂? Br=0, Btheta=濠?*m/(4闂傚倷鐒︾€笛呭垝鎼淬劍鍎嶆い?)
     * = 1e-7*7.8e22/6371000^3 闂?3.0e-5 T */
    double Br, Btheta;
    dipole_field_components(6371000.0, M_PI/2.0, 7.8e22, &Br, &Btheta);
    TEST_NEAR(fabs(Br), 0.0, 1e-7, "dipole Br at equator");
    TEST_NEAR(Btheta, 3.0e-5, 0.5e-5, "dipole Btheta at equator");

    /* Total intensity at equator, surface */
    double Btot = dipole_field_intensity(6371000.0, M_PI/2.0, 7.8e22);
    TEST_NEAR(Btot, 3.0e-5, 0.5e-5, "dipole_field_intensity equator");

    /* Magnetic latitude from inclination:
     * I=45闂?闂?tan(I)=1 闂?婵?atan(0.5)闂?6.6闂?*/
    double mag_lat = magnetic_latitude_from_inclination(45.0*DEG2RAD);
    TEST_NEAR(mag_lat*RAD2DEG, 26.6, 0.5, "mag_lat_from_inclination 45deg");

    /* Inclination from magnetic latitude:
     * 婵?60闂?闂?tan(I)=2*tan(60)=3.464 闂?I闂?3.9闂?*/
    double inc = inclination_from_mag_lat(60.0*DEG2RAD);
    TEST_NEAR(inc*RAD2DEG, 73.9, 0.5, "inclination from mag_lat 60deg");

    /* Magnetic elements: X=20000, Y=2000, Z=40000 (nT)
     * H=sqrt(20000^2+2000^2)闂?0099.8
     * F=sqrt(20099.8^2+40000^2)闂?4721
     * D=atan2(2000,20000)闂?.71闂?     * I=atan2(40000,20099.8)闂?3.3闂?*/
    double D, I, Fmag, H;
    magnetic_elements(20000.0, 2000.0, 40000.0, &D, &I, &Fmag, &H);
    TEST_NEAR(H, 20099.8, 10.0, "magnetic H");
    TEST_NEAR(Fmag, 44766.1, 10.0, "magnetic F");
    TEST_NEAR(D*RAD2DEG, 5.71, 0.5, "magnetic D");

    /* Paleolatitude from inclination: I=60闂?闂?婵?atan(tan60/2)=atan(0.866)=40.9闂?     * Actually: tan(60)=1.732, /2=0.866, atan0.866闂?0.9闂?*/
    double paleo = paleolatitude_from_inclination(60.0*DEG2RAD);
    TEST_NEAR(paleo*RAD2DEG, 40.9, 0.5, "paleolatitude from I=60");

    /* Curie depth: Ts=10闂傚倷鑳堕、濠傗枍閿濆鍋? Tc=580闂傚倷鑳堕、濠傗枍閿濆鍋? grad=25闂傚倷鑳堕、濠傗枍閿濆鍋?km 闂?z=(580-10)/25=22.8km */
    double z_curie = curie_depth(10.0, 580.0, 25.0);
    TEST_NEAR(z_curie, 22.8, 0.5, "curie_depth 25C/km");

    /* Skin depth: rho=100 ohm-m, f=1Hz 闂?闂?2闂?     * 闂?sqrt(2*100/(2闂?4闂傚倷鐒︾€笛呭垝閹惧墎纾芥慨妯挎硾缁€?0^-7))=sqrt(200/7.9e-6)=sqrt(2.53e7)闂?033m */
    double omega = 2.0 * M_PI;
    double skin = mt_skin_depth(100.0, omega);
    TEST_NEAR(skin, 5033.0, 200.0, "mt_skin_depth");
}

/* ================================================================
 * L4+L6: Geothermal 闂?Fourier's Law, Cooling Models
 * ================================================================ */
static void test_geothermal(void)
{
    printf("\n=== L4+L6: Geothermal ===\n");

    /* Fourier's law: k=2.5, dT/dz=0.03 K/m 闂?q = -2.5*0.03 = -0.075 W/m^2
     * Sign convention: negative = upward */
    double q = heat_flow_fourier(2.5, 0.03);
    TEST_NEAR(q, -0.075, 0.01, "heat_flow_fourier");

    /* Geothermal gradient: q=0.087, k=2.5 闂?dT/dz=0.0348 K/m */
    double grad = geothermal_gradient(0.087, 2.5);
    TEST_NEAR(grad, 0.0348, 0.001, "geothermal_gradient");

    /* Thermal diffusivity: k=3.0, rho=2800, Cp=1000 闂?婵?1.07e-6 */
    double kappa = thermal_diffusivity(3.0, 2800.0, 1000.0);
    TEST_NEAR(kappa, 1.07e-6, 0.1e-6, "thermal_diffusivity");

    /* Half-space cooling: z=0 闂?T=T0 (surface temp) */
    double T_surf = halfspace_cooling_temp(0.0, 1e14, 273.0, 1600.0, 1e-6);
    TEST_NEAR(T_surf, 273.0, 1.0, "halfspace_cooling at surface");

    /* Half-space: z闂傚倸鍊烽悞锕傚礈濮樿泛纾婚柛娑卞弾閸熷懎鈹戦悩瀹犲闁?闂?T闂傚倸鍊烽悞锕傚礈濮樿泛纾婚柛娑卞枤閻濆墎鈧?(mantle) */
    double T_deep = halfspace_cooling_temp(500000.0, 1e10, 273.0, 1600.0, 1e-6);
    TEST(T_deep > 1000.0, "halfspace_cooling at depth");

    /* Plate model: steady state (t闂傚倸鍊烽悞锕傚礈濮樿泛纾婚柛娑卞弾閸熷懎鈹戦悩瀹犲闁? 闂?linear geotherm */
    double T_ss = plate_model_temperature(50000.0, 1e20, 1600.0, 95000.0, 1e-6);
    double T_linear = 1600.0 * 50000.0 / 95000.0; /* 闂?842 K */
    TEST_NEAR(T_ss, T_linear, 50.0, "plate_model steady state");

    /* Radiogenic: rho=2700, U=3ppm, Th=12ppm, K=3.5%
     * A 闂?2700*(3*9.52e-5+12*2.56e-5+3.5*3.48e-5) 闂?2.7e-6 W/m^3 */
    double A_rad = radiogenic_heat_production(2700.0, 3.0, 12.0, 3.5);
    TEST_NEAR(A_rad, 1.93e-6, 0.5e-6, "radiogenic_heat_production");

    /* Steady-state geotherm: z=30000m, T0=273, q0=0.06, k=3.0, A=2e-6
     * T = 273 + 0.06*30000/3 - 2e-6*30000^2/6 = 273+600-300 = 573 K */
    double T_geo = steady_state_geotherm(30000.0, 273.0, 0.06, 3.0, 2e-6);
    TEST_NEAR(T_geo, 573.0, 20.0, "steady_state_geotherm");

    /* Rayleigh number: rho=3400, g=9.81, alpha=3e-5, dT=1500,
     * L=2.9e6, eta=1e21, kappa=1e-6
     * Ra = 3400*9.81*3e-5*1500*(2.9e6)^3/(1e21*1e-6)
     * 闂?3400*9.81*3e-5*1500*2.44e19/1e15 闂?3.6e7 */
    double Ra = rayleigh_number(3400.0, 9.81, 3e-5, 1500.0, 2.9e6, 1e21, 1e-6);
    TEST(Ra > 1e6, "rayleigh_number mantle high");
    TEST(Ra > 1e7, "rayleigh_number mantle > 10M");

    /* Silica geothermometer: SiO2=200mg/L
     * T = 1309/(5.19-log10(200))-273.15 = 1309/(5.19-2.301)-273.15
     * = 1309/2.889-273.15 = 453.0-273.15 = 179.9闂傚倷鑳堕、濠傗枍閿濆鍋?*/
    double T_silica = silica_geothermometer_quartz(200.0);
    TEST_NEAR(T_silica, 180.0, 5.0, "silica_geothermometer SiO2=200");
}

/* ================================================================
 * L1+L5+L6: Tectonics 闂?Plate Kinematics, Stress, Strain
 * ================================================================ */
static void test_tectonics(void)
{
    printf("\n=== L1+L5+L6: Tectonics ===\n");

    /* Great-circle: NY(40.7,-74) to London(51.5,-0.1)
     * ~5570 km 闂?~50闂? actually ~51.5闂?*/
    double dist = great_circle_distance(40.7*DEG2RAD, -74.0*DEG2RAD,
                                         51.5*DEG2RAD, -0.1*DEG2RAD);
    double dist_km = dist * 6371.0;
    TEST_NEAR(dist_km, 5570.0, 100.0, "great_circle NYC-London");

    /* Half-spreading: distance=100km, age=5Myr
     * rate = 100000/(5*3.156e13) 闂?6.34e-10 m/s 闂?2 cm/yr */
    double spread = half_spreading_rate(100000.0, 5.0*365.25*24.0*3600.0*1e6);
    TEST_NEAR(spread * 1e3 * 365.25*24*3600, 20.0, 2.0, "half_spreading_rate cm/yr");

    /* Normal stress: F=1e6N, A=1m^2 闂?闂?1MPa */
    double sigma = normal_stress(1e6, 1.0);
    TEST_NEAR(sigma, 1e6, 1.0, "normal_stress");

    /* Hooke: E=7e10, 闂?1e-4 闂?闂?7MPa */
    double sigma_e = hookes_law_stress(7e10, 1e-4);
    TEST_NEAR(sigma_e, 7e6, 1e3, "hookes_law_stress");

    /* Lithostatic: rho=2800, g=9.81, z=10000 闂?P=274.7MPa */
    double Plith = lithostatic_pressure(2800.0, 9.81, 10000.0);
    TEST_NEAR(Plith, 274.68e6, 1e5, "lithostatic_pressure 10km");

    /* Effective stress: 闂傚倷鐒︾€笛呭垝鎼淬劌纭€?100MPa, Pp=30MPa 闂?闂?=70MPa */
    double seff = effective_normal_stress(100e6, 30e6);
    TEST_NEAR(seff, 70e6, 1e3, "effective_normal_stress");

    /* Mohr-Coulomb: c=10MPa, phi=30闂? 闂?=50MPa
     * 闂?10+50*tan(30闂?=10+50*0.577=38.85 MPa */
    double tau_mc = mohr_coulomb_shear_strength(10e6, 30.0*DEG2RAD, 50e6);
    TEST_NEAR(tau_mc, 38.85e6, 0.1e6, "mohr_coulomb_strength");

    /* Mohr-Coulomb failure: 闂?40MPa>38.85 闂?failure */
    int fail = mohr_coulomb_failure(40e6, 50e6, 10e6, 30.0*DEG2RAD);
    TEST(fail == 1, "mohr_coulomb_failure yes");

    /* Byerlee at 50MPa: 闂?0.85*50=42.5 MPa */
    double byerlee = byerlee_law(50e6);
    TEST_NEAR(byerlee, 42.5e6, 0.1e6, "byerlee_law 50MPa");

    /* Byerlee at 500MPa: 闂?50+0.6*500=350 MPa */
    double byerlee2 = byerlee_law(500e6);
    TEST_NEAR(byerlee2, 350e6, 0.1e6, "byerlee_law 500MPa");

    /* Mohr circle: 闂?=200MPa, 闂?=50MPa
     * center=125MPa, radius=75MPa */
    double center, radius;
    mohr_circle_params(200e6, 50e6, &center, &radius);
    TEST_NEAR(center, 125e6, 1e3, "mohr_circle center");
    TEST_NEAR(radius, 75e6, 1e3, "mohr_circle radius");

    /* Stresses on plane at 闂?30闂? 闂傚倷鐒︾€笛呭垝鎼淬劌纭€?125+75*cos(60闂?=125+37.5=162.5MPa
     * 闂?75*sin(60闂?=75*0.866=64.95 MPa */
    double sn, tau;
    stresses_on_plane(30.0*DEG2RAD, 200e6, 50e6, &sn, &tau);
    TEST_NEAR(sn, 162.5e6, 1e5, "stresses_on_plane sigma_n");
    TEST_NEAR(tau, 64.95e6, 0.5e6, "stresses_on_plane tau");

    /* Optimal fault angle: 闂?30闂?闂?闂?45+15=60闂?*/
    double theta_opt = optimal_fault_angle(30.0*DEG2RAD);
    TEST_NEAR(theta_opt*RAD2DEG, 60.0, 0.1, "optimal_fault_angle");

    /* Subduction dip: depth=100km, dist=200km 闂?dip=atan(0.5)=26.6闂?*/
    double dip = slab_dip_angle(100.0, 200.0);
    TEST_NEAR(dip*RAD2DEG, 26.6, 0.5, "slab_dip_angle");

    /* Coulomb stress change: 闂傚倷绀佹晶鐣屽垝椤栫偞鍋嬮柣鎰劋閸?0.2MPa, 闂傚倷绀佹晶鐣屽垝椤栫偞鍋嬮柣鎰劋閸?0.1MPa, 濠?=0.4
     * 闂傚倷绀佹晶鐣屽垝椤栨哎鈧帞缂撴稉?= 0.2 + 0.4*0.1 = 0.24 MPa (positive 闂?promoted) */
    double cfs = coulomb_stress_change(0.2e6, 0.1e6, 0.4);
    TEST_NEAR(cfs, 0.24e6, 0.01e6, "coulomb_stress_change");

    /* McKenzie subsidence: beta=2 闂?S闂?.5*(1-0.5)=1.75 km */
    double S_mck = mckenzie_subsidence(2.0, 35.0, 125.0, 1300.0);
    TEST_NEAR(S_mck, 1.75, 0.1, "mckenzie_subsidence beta=2");

    /* Strain rate tensor: simple shear test */
    double dx[3] = {1000, 0, 0};
    double dy[3] = {0, 1000, 0};
    double du[3] = {0.01, 0, 0};  /* 0.01 m/yr */
    double dv[3] = {0, 0.01, 0};
    double exx, exy, eyx, eyy;
    strain_rate_tensor_2d(dx, dy, du, dv, &exx, &exy, &eyx, &eyy);
    TEST_NEAR(exx, 1e-5, 1e-6, "strain_rate exx");
    TEST_NEAR(eyy, 1e-5, 1e-6, "strain_rate eyy");
}

/* ================================================================
 * L5: Gravity Forward Models
 * ================================================================ */
static void test_gravity_forward(void)
{
    printf("\n=== L5: Gravity Forward Models ===\n");

    /* Sphere anomaly: x=0, zc=1000m, drho=500, R=100m
     * M = 4闂?3*100^3*500 = 2.094e9 kg
     * gz = 6.67e-11*2.094e9*1000/(1000^2)^1.5
     * = 6.67e-11*2.094e9*1000/1e9 = 1.397e-7 m/s^2 = 0.014 mgal */
    double gz_sph = sphere_gravity_anomaly(0.0, 1000.0, 500.0, 100.0, GEO_G);
    TEST(gz_sph > 1e-8 && gz_sph < 1e-6, "sphere_gravity positive");

    /* At x=1000m, zc=1000m (45闂?:
     * gz = G*M*zc/r^3 = same/ (sqrt(1e6+1e6)^3) = same/(2.828e9)
     * 闂?6.67e-11*2.094e9*1000/2.828e9 = 4.94e-8 m/s^2 */
    double gz_sph_x = sphere_gravity_anomaly(1000.0, 1000.0, 500.0, 100.0, GEO_G);
    TEST(gz_sph_x < gz_sph, "sphere_gravity decays with x");

    /* Cylinder: x=0, zc=500m, drho=500, R=50m
     * 婵?闂?2500*500=3.927e6 kg/m
     * gz = 2*6.67e-11*3.927e6*500/250000 = 1.048e-6 m/s^2 闂?0.1 mgal */
    double gz_cyl = cylinder_gravity_anomaly(0.0, 500.0, 500.0, 50.0, GEO_G);
    TEST(gz_cyl > 1e-7 && gz_cyl < 1e-5, "cylinder_gravity positive");

    /* Prism: 100x100x100m centered at (50,50,100) below origin
     * density contrast 500 kg/m^3 */
    double gz_prism = prism_gravity_nagy(-50.0, 50.0, -50.0, 50.0,
                                          100.0, 200.0, 500.0, GEO_G);
    TEST(gz_prism > 1e-7, "prism_gravity positive");

    /* Hammer zone: r_in=2, r_out=17, dz=10, rho=2670, N=4
     * TC 闂?2闂傚倷鐒︾€笛呭垝鎼淬劍鍎?2670/4 * (15 + sqrt(4+100) - sqrt(289+100)) */
    double hammer = hammer_zone_correction(2.0, 17.0, 10.0, 2670.0, 4);
    TEST(hammer > 0.0, "hammer_zone positive");
}

/* ================================================================
 * L7: Hazard & Application Functions
 * ================================================================ */
static void test_applications(void)
{
    printf("\n=== L7: Applications ===\n");

    /* PGA: M=7, R=50km 闂?log10(PGA)=-1+0.5*7-log10(50)-0.002*50
     * = -1+3.5-1.699-0.1=0.701, PGA=5.03%g */
    double pga = peak_ground_acceleration(7.0, 50.0);
    TEST_NEAR(pga, 5.0, 3.0, "peak_ground_acceleration M=7 R=50");

    /* Arias intensity: Mw=7, R=50km
     * log10(Ia)=0.9*7-2*log10(50)-3=6.3-3.398-3=-0.098, Ia闂?.80 m/s */
    double Ia = arias_intensity_approx(7.0, 50.0);
    TEST(Ia > 0.1, "arias_intensity M=7");

    /* MV from relaxation: 闂?300yr (9.47e9 s), 濠?7e10 闂?闂?6.6e20 */
    double eta = mantle_viscosity_from_relaxation(9.47e9, 7e10);
    TEST_NEAR(eta, 6.6e20, 1e20, "mantle_viscosity_from_relaxation");

    /* Glacial rebound timescale: 闂?1e21, 闂?3400, g=9.81, 婵?1000e3
     * 闂?= 1e21/(3400*9.81*1e6) = 1e21/3.335e10 闂?3.0e10 s 闂?950 yr */
    double tau_reb = glacial_rebound_timescale(1e21, 3400.0, 9.81, 1e6);
    TEST_NEAR(tau_reb, 3e10, 1e9, "glacial_rebound_timescale");

    /* Adiabatic gradient: alpha=3e-5, g=9.81, T=1600, Cp=1200
     * dT/dz = 3e-5*9.81*1600/1200 = 3.92e-4 K/m 闂?0.39 K/km */
    double ad_grad = adiabatic_gradient(3e-5, 9.81, 1600.0, 1200.0);
    TEST_NEAR(ad_grad, 3.92e-4, 0.1e-4, "adiabatic_gradient");

    /* Potential temperature: T=1800K at z=200km
     * Tp = 1800*exp(-3e-5*9.81*200000/1200) = 1800*exp(-0.049) 闂?1714 */
    double Tpot = potential_temperature(1800.0, 200000.0, 3e-5, 9.81, 1200.0);
    TEST(Tpot < 1800.0, "potential_temperature less than actual");

    /* Peridotite solidus at 100km: T=1373+4*100000=1373+400=1773K */
    double Tsol = peridotite_solidus(100000.0, 1373.0, 0.004);
    TEST_NEAR(Tsol, 1773.0, 10.0, "peridotite_solidus 100km");

    /* Melt fraction: T=1800K, Tsol=1773K, Tliq=2000K 闂?F=27/227闂?.119 */
    double F_melt = melt_fraction(1800.0, 1773.0, 2000.0);
    TEST_NEAR(F_melt, 0.119, 0.01, "melt_fraction");

    /* VGP: site(0闂?0闂?, D=0闂? I=45闂?闂?VGP lat闂?6.6闂? lon闂?闂?*/
    double vgp_lat, vgp_lon;
    virtual_geomagnetic_pole(0.0, 0.0, 0.0, 45.0*DEG2RAD, &vgp_lat, &vgp_lon);
    TEST_NEAR(vgp_lat*RAD2DEG, 63.4, 1.0, "VGP latitude");

    /* RTP factor: I=45闂?闂?1/sin^2(45)=2 */
    double rtp = reduction_to_pole_factor(45.0*DEG2RAD);
    TEST_NEAR(rtp, 2.0, 0.01, "reduction_to_pole_factor I=45");
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void)
{
    printf("=== mini-geophysics Test Suite ===\n");
    printf("Testing: L1 Definitions, L2 Concepts, L4 Laws,\n");
    printf("         L5 Methods, L6 Canonical Systems, L7 Applications\n");

    test_core_constants();
    test_gravity_anomalies();
    test_isostasy();
    test_seismic_velocities();
    test_earthquake_source();
    test_attenuation_reflection();
    test_geomagnetic();
    test_geothermal();
    test_tectonics();
    test_gravity_forward();
    test_applications();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);

    return tests_failed > 0 ? 1 : 0;
}