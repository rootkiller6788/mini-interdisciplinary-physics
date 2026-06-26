/**
 * @file geothermal.c
 * @brief Heat flow, thermal structure, radiogenic heating, and
 *        geothermal reservoir estimation.
 *
 * Knowledge: L1 (Fourier's law), L2 (Mantle convection, radiogenics),
 *            L3 (Heat equation), L4 (Conservation of energy),
 *            L5 (FD thermal modeling, cooling models),
 *            L6 (Oceanic lithosphere, half-space/plate models),
 *            L7 (Geothermometry, reservoir temperature)
 *
 * Reference: Turcotte & Schubert (2014), Geodynamics.
 *            Beardsmore & Cull (2001), Crustal Heat Flow.
 *            Stein & Stein (1992), Nature 359, 123-129.
 */

#include "geothermal.h"
#include <math.h>
#include <float.h>
#include <string.h>

/* ================================================================
 * L1+L4: Fourier's Law 闁?the defining equation of heat conduction
 * ================================================================
 *
 * q = -k 鐠?闁愁厼妲? *
 * In 1D (vertical): q = -k 鐠?dT/dz
 *
 * Vector form: heat flows from hot to cold, proportional to
 * thermal conductivity and temperature gradient.
 *
 * Earth's mean surface heat flow: 87 閸?2 mW/m閾?(Pollack et al. 1993)
 * Total heat loss: 44.2 閸?1.0 TW
 *
 * Sources: ~50% radiogenic (crust + mantle), ~50% secular cooling
 * (Korenaga 2008, Rev. Geophys.).
 */
double heat_flow_fourier(double k, double dT_dz)
{
    if (k <= 0.0) return -DBL_MAX;
    /* Sign convention: positive dT/dz (T increases downward)
     * 闁?negative q (upward flow). We return magnitude with
     * sign convention: positive = upward (out of Earth). */
    return -k * dT_dz;
}

double geothermal_gradient(double q, double k)
{
    if (k <= 0.0) return -DBL_MAX;
    return q / k;
}

double thermal_diffusivity(double k, double rho, double Cp)
{
    if (rho <= 0.0 || Cp <= 0.0) return -1.0;
    return k / (rho * Cp);
}

/* ================================================================
 * L6: Half-space cooling model of oceanic lithosphere
 * ================================================================
 *
 * This is one of the great triumphs of geophysics: predicting
 * seafloor depth, heat flow, and geoid from a simple thermal
 * model.
 *
 * T(z,t) = T闁逞€鍋?+ (T_m - T闁逞€鍋?鐠虹棜rf(z/(2闁?姒勫紨)))
 *
 * erf(x) = (2/闁愁厽顕抽埀?鐠侯垶鍩堥鐔封偓瀣偓?exp(-u閾? du
 *
 * The key physics: hot mantle material upwells at ridges,
 * cools conductively as it spreads away. The thermal boundary
 * layer thickens as 闁?姒勫紨).
 *
 * Parker & Oldenburg (1973), Davis & Lister (1974).
 */

/* Approximation of error function (Abramowitz & Stegun 7.1.26) */
static double erf_approx(double x)
{
    if (x < 0.0) return -erf_approx(-x);
    if (x > 6.0) return 1.0;

    const double a1 = 0.254829592;
    const double a2 = -0.284496736;
    const double a3 = 1.421413741;
    const double a4 = -1.453152027;
    const double a5 = 1.061405429;
    const double p = 0.3275911;

    double t = 1.0 / (1.0 + p * x);
    double y = 1.0 - (((((a5 * t + a4) * t) + a3) * t + a2) * t + a1) * t * exp(-x * x);
    return y;
}

double halfspace_cooling_temp(double z, double t, double T0, double Tm, double kappa)
{
    if (z < 0.0 || t < 0.0 || kappa <= 0.0) return -DBL_MAX;
    if (t == 0.0) return Tm; /* at ridge axis, T = Tm everywhere */

    double arg = z / (2.0 * sqrt(kappa * t));
    return T0 + (Tm - T0) * erf_approx(arg);
}

double halfspace_cooling_heatflow(double t, double Tm, double T0,
                                   double k, double kappa)
{
    if (t <= 0.0 || k <= 0.0 || kappa <= 0.0) return -DBL_MAX;
    return k * (Tm - T0) / sqrt(M_PI * kappa * t);
}

/* ================================================================
 * L6: GDH1 Plate model (Stein & Stein 1992)
 * ================================================================
 *
 * The half-space model predicts heat flow 闁?0 for old lithosphere,
 * but observed heat flow asymptotes to ~48 mW/m閾? The plate model
 * fixes this by imposing a constant-temperature bottom boundary
 * at depth a 闁?95 km.
 *
 * Key insight: the oldest ocean floor (~180 Ma) is underlain by
 * a thermal boundary layer that has reached steady state.
 *
 * T(z,t) = T_m鐠虹梿z/a + 閸?(2/n閿?鐠虹椀in(n閿滅皵/a)鐠虹棜xp(-姒勫級閾忓繗鐔€閾忓紨/a閾?]
 *
 * This simplified version uses the first-mode approximation.
 */
double plate_model_temperature(double z, double t, double Tm,
                                double plate_thick, double kappa)
{
    if (z < 0.0 || z > plate_thick || plate_thick <= 0.0 || kappa <= 0.0)
        return -DBL_MAX;

    if (t <= 0.0) return Tm; /* initial: isothermal at Tm */

    double tau = plate_thick * plate_thick / (M_PI * M_PI * kappa);
    double decay = exp(-t / tau);

    /* Linear geotherm + first Fourier mode */
    double T_steady = Tm * z / plate_thick;
    double T_transient = (2.0 * Tm / M_PI)
                       * sin(M_PI * z / plate_thick) * decay;

    return T_steady + T_transient;
}

double plate_model_heatflow(double t, double Tm, double plate_thick,
                             double k, double kappa)
{
    if (t < 0.0 || plate_thick <= 0.0 || k <= 0.0 || kappa <= 0.0)
        return -DBL_MAX;

    double tau = plate_thick * plate_thick / (M_PI * M_PI * kappa);
    double decay = exp(-t / tau);

    /* q = k鐠虹柖m/a 鐠?[1 + 2鐠虹棜xp(-姒勫繗鐭鹃敎楦挎鐠虹椂/a閾?]  (first mode) */
    return (k * Tm / plate_thick) * (1.0 + 2.0 * decay);
}

/* ================================================================
 * L6: Oceanic subsidence 闁?thermal contraction
 * ================================================================
 *
 * As oceanic lithosphere cools, it contracts and the seafloor
 * subsides. The depth-age relationship is:
 *
 * d(t) = d闁逞€鍋?+ (2娴碱亣鐭鹃敎绫鐠侯垵鐏僒/閾绘牞鐔?鐠侯垶鍩?姒勫繗鐭総/閿?
 *
 * For typical parameters:
 *   d(t) 闁?2500 + 350鐠侯垶鍩堝? [m, t in Myr]
 *
 * This relationship was key evidence for plate tectonics.
 * Hess (1962) and Dietz (1961) used it to argue for seafloor
 * spreading.
 */
double oceanic_subsidence_halfspace(double t, double alpha, double Tm, double T0,
                                     double rho_m, double rho_w, double kappa)
{
    if (t < 0.0 || alpha <= 0.0 || rho_m <= rho_w || kappa <= 0.0)
        return -DBL_MAX;

    if (t == 0.0) return 2500.0; /* ridge crest depth (~2.5 km) */

    double dT = Tm - T0;
    double drho = rho_m - rho_w;
    double subsidence = (2.0 * alpha * rho_m * dT / drho) * sqrt(kappa * t / M_PI);

    return 2500.0 + subsidence;
}

/* ================================================================
 * L2: Radiogenic heat production
 * ================================================================
 *
 * The four main heat-producing isotopes in Earth:
 *   閾忓繘鐬鹃柍锔绢€?(t闂?= 4.47 Ga), 閾忓繘鐬鹃柍锔俱亝 (t闂?= 0.704 Ga),
 *   閾忓繘鐬鹃搹寤 (t闂?= 14.0 Ga), 闁筹妇琛ユ导鍜?(t闂?= 1.25 Ga).
 *
 * Heat production per unit mass:
 *   U: 9.52閼?0闁筹妇鍎垫导?W/kg per ppm
 *   Th: 2.56閼?0闁筹妇鍎垫导?W/kg per ppm
 *   K: 3.48閼?0闁筹妇鍎垫导?W/kg per wt% (or 3.48閼?0闁筹妇鍎垫导?W/kg per %)
 *
 * A [W/m妞翠箽 = 閿?鐠?閸?c_i 鐠?H_i)
 */
double radiogenic_heat_production(double rho, double C_U, double C_Th, double C_K)
{
    /* Heat production constants (W/kg per concentration unit) */
    /* Heat production: A [muW/m^3] = 1e-5 * rho * (9.52*U_ppm + 2.56*Th_ppm + 3.48*K_pct) */
    /* Convert muW/m^3 to W/m^3 by factor 1e-6 */
    /* 1e-5 * 1e-6 = 1e-11 applied below */

    if (rho <= 0.0 || C_U < 0.0 || C_Th < 0.0 || C_K < 0.0) return -1.0;

    /* C_K: input in wt%, H_K is per wt% */
    /* C_K is in weight %, convert to ppm-equivalent: wt% 閼?10000 = ppm */
    /* Standard radiogenic heat production formula */
    double A_muW_per_m3 = rho * (9.52 * C_U + 2.56 * C_Th + 3.48 * C_K);

    return A_muW_per_m3 * 1e-11;  /* convert to W/m^3 */
}

double exponential_heat_production(double z, double A0, double D)
{
    if (z < 0.0 || D <= 0.0 || A0 < 0.0) return -1.0;
    return A0 * exp(-z / D);
}

/* ================================================================
 * L5: 1D Steady-state conductive geotherm
 * ================================================================
 *
 * Heat equation at steady state with uniform heat production A闁逞€鍋?
 *   d閾忓弧/dz閾?= -A闁逞€鍋?k
 * 闁?T(z) = T闁逞€鍋?+ (q闁逞€鍋?k)鐠虹椌 - (A闁逞€鍋?(2k))鐠虹椌閾? *
 * The parabolic geotherm means temperatures in the deep crust
 * are higher than a simple linear extrapolation would suggest.
 * This is important for understanding lower crustal strength
 * (brittle-ductile transition).
 */
double steady_state_geotherm(double z, double T0, double q0, double k, double A)
{
    if (k <= 0.0) return -DBL_MAX;
    return T0 + q0 * z / k - A * z * z / (2.0 * k);
}

/* ================================================================
 * L5: Multi-layer 1D steady-state geotherm
 * ================================================================
 *
 * Builds temperature profile through layered crust with
 * different thermal properties in each layer.
 *
 * For layer i (between depths z_{i-1} and z_i):
 *   T(z) = T(z_{i-1}) + (q_{i-1}/k_i)鐠?z-z_{i-1}) - (A_i/(2k_i))鐠?z-z_{i-1})閾? *   q(z) = q_{i-1} - A_i鐠?z-z_{i-1})
 *
 * Application: crustal geotherm modeling for geothermal
 * exploration (e.g., Cooper Basin, Australia; Iceland).
 */
void multilayer_geotherm(const double *z, int nz,
                          const double *layer_top, const double *k,
                          const double *A, double T0, double q0,
                          int n_layers, double *T_out)
{
    if (!z || !layer_top || !k || !A || !T_out) return;
    if (nz <= 0 || n_layers <= 0) return;

    for (int iz = 0; iz < nz; iz++) {
        double depth = z[iz];
        double T = T0;
        double q = q0;

        for (int il = 0; il < n_layers; il++) {
            double z_top = layer_top[il];
            double z_bot = layer_top[il + 1];

            if (depth <= z_top) break;

            double dz_in_layer;
            if (depth <= z_bot) {
                dz_in_layer = depth - z_top;
            } else {
                dz_in_layer = z_bot - z_top;
            }

            if (dz_in_layer > 0.0 && k[il] > 0.0) {
                T += q * dz_in_layer / k[il]
                   - A[il] * dz_in_layer * dz_in_layer / (2.0 * k[il]);
                q -= A[il] * dz_in_layer;
            }
        }
        T_out[iz] = T;
    }
}

/* ================================================================
 * L7: Mantle adiabat and melting
 * ================================================================
 *
 * (dT/dz)_S = 娴碱亣鐭緂鐠虹柖 / Cp  [adiabatic gradient]
 *
 * For upper mantle: 闁?0.4 K/km
 * For lower mantle: 闁?0.3 K/km
 *
 * Total adiabatic temperature increase from surface to CMB:
 * 闁?1500-2000 K 闁?CMB temperature 闁?3500-4000 K.
 */
double adiabatic_gradient(double alpha, double g, double T, double Cp)
{
    if (Cp <= 0.0) return -DBL_MAX;
    return alpha * g * T / Cp;
}

double potential_temperature(double T, double z, double alpha, double g, double Cp)
{
    if (Cp <= 0.0) return -DBL_MAX;
    /* T_pot = T鐠虹棜xp(-娴碱亣鐭緂鐠虹椌/Cp) 闁?T鐠?1 - 娴碱亣鐭緂鐠虹椌/Cp) (linearized) */
    return T * exp(-alpha * g * z / Cp);
}

/* Peridotite solidus (simplified, Hirschmann 2000):
 * T_sol 闁?1373 + 130鐠虹枿  [K, P in GPa]
 * or T_sol(z) 闁?1373 + ~4.3鐠虹椌 [K, z in km]
 */
double peridotite_solidus(double z, double T0_sol, double dT_dz)
{
    return T0_sol + dT_dz * z;
}

/* Linear melt fraction: F = (T - T_sol) / (T_liq - T_sol)
 * Clamped to [0, 1]
 *
 * Application: mid-ocean ridge basalt genesis.
 * MORB is produced by ~10-20% partial melting of peridotite
 * at 30-80 km depth, temperatures 1400-1600 K.
 */
double melt_fraction(double T, double T_solidus, double T_liquidus)
{
    if (T_liquidus <= T_solidus) return -1.0;
    if (T <= T_solidus) return 0.0;
    if (T >= T_liquidus) return 1.0;
    return (T - T_solidus) / (T_liquidus - T_solidus);
}

/* ================================================================
 * L7: Effective thermal conductivity (geometric mean)
 * ================================================================
 *
 * For porous rocks saturated with fluid:
 *   k_eff = k_s^{(1-閿?} 鐠?k_f^閿? *
 * For water-saturated sandstone (閿?0.2, k_s=4, k_f=0.6):
 *   k_eff = 4^0.8 鐠?0.6^0.2 闁?2.7 W/(m鐠虹枩)
 *
 * Alternative: arithmetic mean (parallel), harmonic mean (series).
 * Geometric mean is often best for random pore distributions.
 */
double effective_thermal_conductivity(double k_s, double k_f, double phi)
{
    if (k_s <= 0.0 || k_f <= 0.0 || phi < 0.0 || phi > 1.0) return -1.0;
    return pow(k_s, 1.0 - phi) * pow(k_f, phi);
}

/* ================================================================
 * L2: Rayleigh number 闁?onset of convection
 * ================================================================
 *
 * Ra = (閿滄槒鐭緂鐠侯垯鍚夌捄顖濈亙T鐠虹枮妞? / (閻ｅ繗鐭炬?
 *
 * Ra < Ra_crit (~1708 for free-slip, ~657 for fixed boundaries):
 *   purely conductive heat transfer.
 * Ra > Ra_crit:
 *   convective instability 闁?mantle convection.
 *
 * Earth's mantle: Ra 闁?3閼?0闁?to 10闁?闁?vigorous time-dependent
 * convection, the engine of plate tectonics.
 *
 * The high Ra explains why mantle is ~10閾忓繘绠?Pa鐠虹椀 viscosity:
 * only by being extremely viscous is convection slow enough
 * (cm/yr) to match observed plate velocities.
 */
double rayleigh_number(double rho, double g, double alpha, double dT,
                        double L, double eta, double kappa)
{
    if (L <= 0.0 || eta <= 0.0 || kappa <= 0.0) return -DBL_MAX;
    return rho * g * alpha * dT * L * L * L / (eta * kappa);
}

/* ================================================================
 * L7: Silica geothermometer (quartz, conductive cooling)
 * ================================================================
 *
 * Dissolved SiO闁?concentration in geothermal waters is
 * temperature-dependent. The quartz geothermometer relates:
 *
 * T(閹虹煰) = 1309/(5.19 - log闁逞傝閸?SiO闁?) - 273.15
 *
 * Fournier & Potter (1982): revised quartz geothermometer.
 *
 * Application: estimate deep reservoir temperature from
 * hot spring chemistry without drilling.
 * Used in geothermal exploration worldwide.
 *
 * Typical values:
 *   SiO闁?= 100 mg/L 闁?T 闁?180閹虹煰
 *   SiO闁?= 300 mg/L 闁?T 闁?250閹虹煰
 *   SiO闁?= 500 mg/L 闁?T 闁?280閹虹煰
 */
double silica_geothermometer_quartz(double SiO2_mgL)
{
    if (SiO2_mgL <= 0.0) return -1.0;
    double log_SiO2 = log10(SiO2_mgL);
    double denom = 5.19 - log_SiO2;
    if (denom <= 0.0) return -1.0;
    return 1309.0 / denom - 273.15;
}