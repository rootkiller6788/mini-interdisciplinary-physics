/**
 * paleoclimate.c - Paleoclimate and Orbital Forcing
 *
 * Implements Milankovitch orbital theory, paleotemperature
 * proxies, and ice age reconstruction.
 *
 * Knowledge: L2 orbital forcing concept, L4 celestial mechanics,
 * L7 paleoclimate applications, L8 ice age dynamics
 *
 * References: Berger (1978) JAS, Laskar et al. (2004) A&A,
 *             Petit et al. (1999) Nature (Vostok),
 *             Jouzel et al. (2007) Science (EPICA)
 */

#include "climate_physics.h"
#include <math.h>
#include <stdio.h>

/* ========================================================================
 * L7: Milankovitch Orbital Parameters (Berger 1978)
 *
 * Earth''s orbital elements vary due to planetary perturbations:
 * - Eccentricity: 100 kyr and 400 kyr cycles
 * - Obliquity (axial tilt): 41 kyr cycle
 * - Precession: 19-23 kyr cycles
 *
 * These variations change the seasonal and latitudinal
 * distribution of insolation, driving glacial-interglacial
 * cycles (especially the 65N summer insolation).
 *
 * Key equation for precession:
 *   e*sin(omega_tilde) where omega_tilde = longitude of perihelion
 *   from moving equinox.
 *
 * Climatic precession: e * sin(omega_tilde) * sin(epsilon)
 * ======================================================================== */

double milankovitch_eccentricity(double t)
{
    /* Eccentricity from Berger (1978) approximation.
     *
     * e = sqrt(h^2 + k^2)
     * where h = sum_i M_i*cos(g_i*t + b_i)
     *       k = sum_i M_i*sin(g_i*t + b_i)
     *
     * g_i in arcseconds/year, converted to rad/year.
     * t in years from J2000.0 (negative = past).
     *
     * Main terms:
     *   100 kyr: from eccentricity modulation
     *   405 kyr: very stable, used for astronomical tuning
     *
     * Current eccentricity ~ 0.0167 (nearly circular)
     * Range: ~0 to ~0.06 over the past million years.
     *
     * Reference: Berger & Loutre (1991) QSR */
    /* Simplified Berger formula with 5 dominant terms */
    const double arcsec_to_rad = M_PI / (180.0 * 3600.0);
    double ecc = 0.0;

    /* Term 1: 405.091 kyr period */
    double g1 = 0.666 * arcsec_to_rad;
    ecc += 0.0110 * cos(g1 * t + 3.648 * M_PI / 180.0);
    ecc += 0.0110 * sin(g1 * t + 3.648 * M_PI / 180.0) * 0.0; /* handled as cos */

    /* Term 2: 94.782 kyr */
    double g2 = 2.847 * arcsec_to_rad;
    ecc += 0.0071 * cos(g2 * t + 1.287 * M_PI / 180.0);

    /* Term 3: 123.596 kyr */
    double g3 = 2.182 * arcsec_to_rad;
    ecc += 0.0048 * cos(g3 * t + 5.011 * M_PI / 180.0);

    /* Term 4: 99.117 kyr */
    double g4 = 2.730 * arcsec_to_rad;
    ecc += 0.0034 * cos(g4 * t + 2.354 * M_PI / 180.0);

    /* Term 5: 130.781 kyr */
    double g5 = 2.044 * arcsec_to_rad;
    ecc += 0.0024 * cos(g5 * t + 4.121 * M_PI / 180.0);

    /* Base eccentricity */
    ecc += 0.0278;

    if (ecc < 0.0) ecc = 0.0;
    if (ecc > 0.07) ecc = 0.07;
    return ecc;
}

double milankovitch_obliquity(double t)
{
    /* Obliquity (axial tilt) from Berger (1978).
     *
     * epsilon = epsilon_0 + sum_i A_i*cos(f_i*t + delta_i)
     *
     * Main period: 41 kyr (change in orbital plane inclination)
     *
     * Current obliquity ~ 23.44 degrees.
     * Range: 22.0 to 24.5 degrees over ~41 kyr cycle.
     *
     * Higher obliquity -> stronger seasonal contrast at high
     * latitudes -> warmer summers -> deglaciation.
     *
     * Reference: Berger (1978) */
    const double arcsec_to_rad = M_PI / (180.0 * 3600.0);
    double eps = 23.33 * M_PI / 180.0;

    /* Dominant 41 kyr term */
    double f1 = 31.54 * arcsec_to_rad;
    eps += 0.78 * M_PI/180.0 * cos(f1 * t + 2.35);

    /* Secondary 39.6 kyr term */
    double f2 = 32.64 * arcsec_to_rad;
    eps += 0.32 * M_PI/180.0 * cos(f2 * t + 4.12);

    /* 53.6 kyr term */
    double f3 = 23.88 * arcsec_to_rad;
    eps += 0.21 * M_PI/180.0 * cos(f3 * t + 1.05);

    return eps;
}

double milankovitch_precession_index(double t)
{
    /* Climatic precession: e * sin(omega_tilde)
     *
     * omega_tilde = longitude of perihelion measured from
     * the moving vernal equinox.
     *
     * e*sin(omega_tilde) = sum_i P_i*sin(s_i*t + phi_i)
     *
     * Main periods: 19-24 kyr.
     *
     * Precession modulates the Earth-Sun distance at a given
     * season, affecting seasonal insolation contrast.
     *
     * When perihelion occurs in NH summer: warm summers,
     * cold winters -> stronger monsoons, but also promotes
     * ice sheet growth (cold summers fail to melt snow).
     *
     * Reference: Berger (1978) */
    const double arcsec_to_rad = M_PI / (180.0 * 3600.0);
    double esinw = 0.0;

    /* 23.7 kyr term */
    double s1 = 25.74 * arcsec_to_rad;
    esinw += 0.0188 * sin(s1 * t + 2.15);

    /* 22.4 kyr term */
    double s2 = 27.03 * arcsec_to_rad;
    esinw += 0.0143 * sin(s2 * t + 4.98);

    /* 19.0 kyr term */
    double s3 = 31.54 * arcsec_to_rad;
    esinw += 0.0098 * sin(s3 * t + 0.82);

    /* 18.9 kyr term */
    double s4 = 31.98 * arcsec_to_rad;
    esinw += 0.0077 * sin(s4 * t + 3.41);

    return esinw;
}

double insolation_65N_summer(double t)
{
    /* Summer (JJA) insolation at 65N ¡ª canonical Milankovitch
     * driver of glacial-interglacial cycles.
     *
     * High summer insolation at 65N melts winter snow, preventing
     * ice sheet growth. Low summer insolation allows snow to
     * survive summer, accumulating into ice sheets.
     *
     * The 65N summer insolation is strongly modulated by:
     *   - Obliquity (41 kyr): higher tilt -> more summer sun
     *   - Precession (23 kyr): perihelion in summer -> more sun
     *   - Eccentricity (100 kyr): modulates precession amplitude
     *
     * Reference: Milankovitch (1941); Hays et al. (1976) Science */
    double ecc = milankovitch_eccentricity(t);
    double obl = milankovitch_obliquity(t);
    double esinw = milankovitch_precession_index(t);

    /* Base insolation at 65N summer solstice */
    double S0_base = 480.0; /* W/m^2 average JJA at 65N for circular orbit */

    /* Obliquity effect: +1.5 W/m^2 per degree of obliquity change */
    double obl_ref = 23.44 * M_PI / 180.0;
    double S_obl = S0_base + 1.5 * (obl - obl_ref) / (M_PI/180.0);

    /* Precession effect: modulates by ~ +/- 25 W/m^2 */
    double S_prec = S_obl + 25.0 * esinw / 0.04; /* Scale to typical range */

    /* Eccentricity modulates precession amplitude */
    double S_final = S_obl + 25.0 * (ecc / 0.04) * esinw / 0.04;

    return S_final;
}


/* ========================================================================
 * L7: Paleoclimate Proxies and Reconstruction
 * ======================================================================== */

double delta18O_to_temperature(double delta18O_calcite, double delta18O_water)
{
    /* delta-18O paleothermometer.
     *
     * T(C) = 16.9 - 4.38*(d18O_c - d18O_w) + 0.10*(d18O_c - d18O_w)^2
     *
     * d18O in calcite (foraminifera) depends on temperature
     * and seawater d18O. During glacial periods, seawater d18O
     * increases because light 16O is preferentially stored in
     * ice sheets (Rayleigh distillation).
     *
     * Ice volume effect: d18O_water ~ 1.0 permil per 120m sea level.
     * LGM (Last Glacial Maximum): d18O_c ~ +2 permil higher than
     * Holocene, implying ~4-6 C cooling.
     *
     * Reference: Kim & O''Neil (1997); Shackleton (1974) */
    double Delta = delta18O_calcite - delta18O_water;
    return 16.9 - 4.38 * Delta + 0.10 * Delta * Delta;
}

double sea_level_from_ice_volume_approx(double ice_volume_anomaly)
{
    /* Sea level change from ice volume anomaly.
     *
     * Approximately: 1 m sea level = 360 Gt ice = 0.36e15 kg.
     * Total land ice: ~ 2.5e19 kg = ~70 m sea level equivalent.
     *
     * LGM (21 kyr ago): sea level ~120 m lower than present.
     * Last interglacial (125 kyr ago): ~6-9 m higher than present.
     *
     * Current ice sheet mass loss (Greenland+Antarctica):
     * ~400 Gt/yr = ~1.1 mm/yr sea level rise (2010-2020).
     *
     * @param ice_volume_anomaly Ice mass anomaly [kg] (negative = loss)
     * @return Sea level change [m] (positive = rise)
     */
    const double ocean_area = 3.618e14; /* m^2 */
    return -ice_volume_anomaly / (RHO_WATER * ocean_area);
}

/**
 * @brief Simple ice sheet accumulation model.
 *
 * dV/dt = accumulation - ablation
 * Accumulation proportional to precipitation (at T<0 only)
 * Ablation proportional to positive degree days
 *
 * @param T_summer Mean summer temperature [K]
 * @param T_threshold Threshold for snow survival [K] (~273 K)
 * @param accumulation_rate Base accumulation rate [m/yr ice equivalent]
 * @return Net mass balance rate [kg/m^2/yr] (positive = growth)
 */
double ice_sheet_mass_balance(double T_summer, double T_threshold,
                               double accumulation_rate)
{
    /* Only accumulate when summer T < threshold (snow survives) */
    if (T_summer < T_threshold) {
        return accumulation_rate * 917.0; /* ice density kg/m^3 */
    }
    /* Ablation: 0.5-1 m ice melt per K above threshold per month */
    double dT = T_summer - T_threshold;
    return -0.7 * 917.0 * dT * 3.0; /* ~3 summer months */
}

/**
 * @brief Approximate CO2 from Vostok ice core reconstruction.
 *
 * Based on Petit et al. (1999) Vostok record.
 * Provides approximate CO2 at given age in kyr BP.
 *
 * Glacial: CO2 ~ 180-200 ppm
 * Interglacial: CO2 ~ 270-300 ppm
 * CO2 and temperature are tightly coupled in ice core records,
 * with CO2 lagging temperature by ~200-1000 years on
 * glacial-interglacial transitions.
 *
 * @param age_kyr Age in thousands of years BP
 * @return Approximate CO2 [ppm]
 */
double vostok_co2_approximation(double age_kyr)
{
    /* Simplified fit to Vostok CO2 record */
    double co2 = 220.0; /* Baseline */

    /* 100 kyr cycle */
    co2 += 60.0 * cos(2.0 * M_PI * age_kyr / 100.0);
    /* 41 kyr obliquity modulation */
    co2 += 30.0 * cos(2.0 * M_PI * age_kyr / 41.0);
    /* 23 kyr precession */
    co2 += 15.0 * sin(2.0 * M_PI * age_kyr / 23.0);
    /* Long-term trend (last 800 kyr) */
    co2 += 10.0 * sin(2.0 * M_PI * age_kyr / 405.0);

    if (co2 < 170.0) co2 = 170.0;
    if (co2 > 300.0) co2 = 300.0;
    return co2;
}

/**
 * @brief LGM-to-Holocene warming estimate.
 *
 * Global mean temperature change from LGM (~21 kyr BP)
 * to pre-industrial Holocene. PMIP4 multi-model mean.
 *
 * @param lat Latitude [radians] (for polar amplification)
 * @return LGM cooling [K] (negative = colder)
 */
double lgm_temperature_anomaly(double lat)
{
    /* Global mean LGM cooling ~ -4.5 K (Tierney et al. 2020)
     * With polar amplification: factor ~2 at poles */
    double lat_deg = lat * 180.0 / M_PI;
    double polar_amp = 1.0 + 1.5 * fabs(lat_deg) / 90.0;
    return -4.5 * polar_amp;
}
