/**
 * climate_utility.c - Climate Utility and Impact Functions
 *
 * Implements: utility allocators, TCRE, carbon budget,
 * sea level rise, extreme precipitation scaling,
 * and climate state initialization.
 *
 * Knowledge: L5 numerical methods, L7 applications,
 * L8 carbon budget/TCRE framework
 *
 * References: IPCC AR6 WG1, IPCC SR1.5
 */

#include "climate_physics.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

/* ========================================================================
 * Utility: Memory Management
 * ======================================================================== */

VerticalProfile* vertical_profile_alloc(int nlev)
{
    VerticalProfile *vp = (VerticalProfile*)malloc(sizeof(VerticalProfile));
    if (!vp) return NULL;
    vp->nlev = nlev;
    vp->p = (double*)calloc(nlev, sizeof(double));
    vp->p_half = (double*)calloc(nlev + 1, sizeof(double));
    vp->T = (double*)calloc(nlev, sizeof(double));
    vp->z = (double*)calloc(nlev, sizeof(double));
    vp->rho = (double*)calloc(nlev, sizeof(double));
    vp->q = (double*)calloc(nlev, sizeof(double));
    if (!vp->p || !vp->p_half || !vp->T || !vp->z || !vp->rho || !vp->q) {
        vertical_profile_free(vp);
        return NULL;
    }
    return vp;
}

void vertical_profile_free(VerticalProfile *vp)
{
    if (!vp) return;
    free(vp->p); free(vp->p_half); free(vp->T);
    free(vp->z); free(vp->rho); free(vp->q);
    free(vp);
}

void vertical_profile_init_pressure(VerticalProfile *vp, double ps, double ptop)
{
    /* Initialize pressure levels with log-linear spacing.
     * p_k = ps * (ptop/ps)^(k/(nlev-1))
     * This gives higher resolution near the surface where
     * most atmospheric mass resides. */
    if (!vp || vp->nlev < 2) return;
    for (int k = 0; k < vp->nlev; k++) {
        double frac = (double)k / (double)(vp->nlev - 1);
        vp->p[k] = ps * pow(ptop / ps, frac);
    }
    /* Half-level pressures (interfaces) */
    vp->p_half[0] = ps;
    for (int k = 1; k < vp->nlev; k++) {
        double log_p_avg = 0.5 * (log(vp->p[k-1]) + log(vp->p[k]));
        vp->p_half[k] = exp(log_p_avg);
    }
    vp->p_half[vp->nlev] = ptop;
}

RadiativeFluxProfile* radiative_flux_profile_alloc(int nlev)
{
    RadiativeFluxProfile *rfp = (RadiativeFluxProfile*)malloc(sizeof(RadiativeFluxProfile));
    if (!rfp) return NULL;
    rfp->nlev = nlev;
    rfp->SW_up = (double*)calloc(nlev, sizeof(double));
    rfp->SW_down = (double*)calloc(nlev, sizeof(double));
    rfp->LW_up = (double*)calloc(nlev, sizeof(double));
    rfp->LW_down = (double*)calloc(nlev, sizeof(double));
    rfp->net_flux = (double*)calloc(nlev, sizeof(double));
    rfp->TOA_SW_net = 0.0;
    rfp->TOA_LW_out = 0.0;
    rfp->surface_LW_net = 0.0;
    rfp->surface_SW_net = 0.0;
    if (!rfp->SW_up || !rfp->SW_down || !rfp->LW_up
        || !rfp->LW_down || !rfp->net_flux) {
        radiative_flux_profile_free(rfp);
        return NULL;
    }
    return rfp;
}

void radiative_flux_profile_free(RadiativeFluxProfile *rfp)
{
    if (!rfp) return;
    free(rfp->SW_up); free(rfp->SW_down);
    free(rfp->LW_up); free(rfp->LW_down);
    free(rfp->net_flux);
    free(rfp);
}

ZonalMeanState* zonal_mean_alloc(int nlat, int nlev)
{
    ZonalMeanState *zm = (ZonalMeanState*)malloc(sizeof(ZonalMeanState));
    if (!zm) return NULL;
    zm->nlat = nlat; zm->nlev = nlev;
    zm->lat = (double*)calloc(nlat, sizeof(double));
    zm->sin_lat = (double*)calloc(nlat, sizeof(double));
    zm->lev = (double*)calloc(nlev, sizeof(double));
    int ntotal = nlat * nlev;
    zm->T = (double*)calloc(ntotal, sizeof(double));
    zm->u = (double*)calloc(ntotal, sizeof(double));
    zm->v = (double*)calloc(ntotal, sizeof(double));
    zm->omega = (double*)calloc(ntotal, sizeof(double));
    zm->psi = (double*)calloc(ntotal, sizeof(double));
    zm->q = (double*)calloc(ntotal, sizeof(double));
    return zm;
}

void zonal_mean_free(ZonalMeanState *zm)
{
    if (!zm) return;
    free(zm->lat); free(zm->sin_lat); free(zm->lev);
    free(zm->T); free(zm->u); free(zm->v);
    free(zm->omega); free(zm->psi); free(zm->q);
    free(zm);
}


/* ========================================================================
 * L7: Climate Impacts ¡ª TCRE, Carbon Budget, Sea Level
 *
 * TCRE (Transient Climate Response to cumulative carbon Emissions)
 * is the key metric linking cumulative CO2 to warming.
 * IPCC AR6: TCRE = 0.45 [0.27-0.63] K per 1000 PgC.
 *
 * This near-linear relationship lets us define carbon budgets
 * for temperature targets like 1.5C or 2.0C.
 * ======================================================================== */

double tcre(double TCR, double cum_emiss_2x)
{
    /* TCRE = TCR / cumulative_emissions_to_2xCO2
     *
     * TCR ~ 1.8 K, cumulative emissions for 2xCO2 ~ 4400 PgC
     * TCRE ~ 1.8/4400 = 0.00041 K/PgC = 0.41 K/1000PgC
     *
     * This approximately equals the IPCC AR6 best estimate of
     * 0.45 K per 1000 PgC.
     *
     * The near-linearity arises from a compensation between
     * the logarithmic CO2 forcing and ocean carbon uptake
     * (which also has log-like behavior).
     *
     * Reference: Matthews et al. (2009); IPCC AR6 Ch.5 Box 5.2 */
    if (cum_emiss_2x <= 0.0) return 0.0;
    return TCR / cum_emiss_2x;
}

double remaining_carbon_budget(double T_target, double T_historical,
                               double TCRE, double committed_future)
{
    /* Remaining carbon budget for warming target.
     *
     * Remaining = (T_target - T_historical - committed) / TCRE
     *
     * For 1.5C (from 2020, 67% probability):
     *   T_target=1.5, T_historical=1.1, committed~0.1
     *   -> Remaining ~ 0.3/0.00045 ~ 670 PgC
     *
     * Current annual emissions: ~11 PgC/yr -> budget exhausted
     * in ~60 years at current rate.
     *
     * Reference: IPCC SR1.5 (2018); IPCC AR6 WG1 Ch.5 */
    if (TCRE <= 0.0) return 1e99;
    double allowed_warming = T_target - T_historical - committed_future;
    if (allowed_warming <= 0.0) return 0.0;
    return allowed_warming / TCRE;
}

double sea_level_rise_thermal(double ocean_heat_uptake, double ocean_area)
{
    /* Thermosteric sea level rise from ocean thermal expansion.
     *
     * dSL = alpha * dT * z_mixed / ocean_area ... simplified
     *
     * More precisely: dSL = integral(gamma * dT * dz)
     * where gamma(T,S,p) is the thermal expansion coefficient.
     *
     * Typical gamma: 1e-4 to 4e-4 K^{-1} depending on T.
     *
     * For 1 K warming of top 700m:
     *   dSL ~ 3e-4 * 1 * 700 * 0.7 ~ 0.15 m = 15 cm
     *
     * Observed thermosteric SLR (1993-2020): ~1.4 mm/yr
     * Total SLR (1993-2020): ~3.3 mm/yr (rest from ice melt)
     *
     * @param ocean_heat_uptake Heat absorbed by ocean [J]
     * @param ocean_area Ocean surface area [m^2]
     * @return Thermosteric sea level rise [m]
     */
    const double cp_sw = 4184.0; /* J/kg/K */
    const double alpha_T = 2.5e-4; /* K^{-1}, typical thermal expansion coeff */
    const double H_mixed = 700.0; /* m, effective mixed depth */
    double dT = ocean_heat_uptake / (RHO_WATER * cp_sw * ocean_area * H_mixed);
    return alpha_T * dT * H_mixed;
}

double extreme_precipitation_scaling(double dT, double base_precip)
{
    /* Clausius-Clapeyron scaling of extreme precipitation.
     *
     * P_extreme(T+dT) = P_extreme(T) * exp(alpha * dT)
     *
     * where alpha ~ 0.07 K^{-1} (7% per K), consistent with
     * Clausius-Clapeyron for typical surface temperatures.
     *
     * However, observed scaling varies:
     *   - Hourly extremes: 7%/K (close to CC)
     *   - Daily extremes: 5-6%/K (less due to dynamical constraints)
     *   - Tropical: often super-CC (>7%/K) due to convective
     *     organization feedbacks
     *
     * Reference: O''Gorman (2015) Curr. Clim. Change Rep.;
     *            Westra et al. (2014) Rev. Geophys. */
    const double alpha = 0.07; /* K^{-1} */
    return base_precip * exp(alpha * dT);
}

/* ========================================================================
 * Climate State Initialization and Time Integration
 * ======================================================================== */

/**
 * @brief Initialize climate state to pre-industrial values.
 *
 * @param state ClimateState to initialize
 */
void climate_state_init_preindustrial(ClimateState *state)
{
    state->Ts = 0.0;
    state->To = 0.0;
    state->Td = 0.0;
    state->CO2 = 277.0;
    state->CH4 = 730.0;
    state->N2O = 270.0;
    state->aerosol = 0.02;
    state->ocean_heat = 0.0;
    state->sea_level = 0.0;
    state->ice_fraction = 0.10;
}

/**
 * @brief Initialize climate state to present-day (2025) values.
 */
void climate_state_init_present(ClimateState *state)
{
    state->Ts = 1.15;
    state->To = 0.8;
    state->Td = 0.1;
    state->CO2 = 420.0;
    state->CH4 = 1900.0;
    state->N2O = 335.0;
    state->aerosol = 0.04;
    state->ocean_heat = 3.8e23;
    state->sea_level = 0.24;
    state->ice_fraction = 0.08;
}

/**
 * @brief Simple forward integration of 2-box climate model.
 *
 * Integrates the 2-box EBM for a given number of years with
 * annual time steps. Forcing can vary with time (e.g., from
 * CO2 emission scenarios).
 *
 * @param state    Climate state (updated in place)
 * @param forcing  Array of annual forcing values [W/m^2], size nyears
 * @param nyears   Number of years to simulate
 * @param lambda   Feedback parameter [W/m^2/K]
 * @param gamma_up Upper ocean heat exchange [W/m^2/K]
 * @param gamma_dn Deep ocean heat exchange [W/m^2/K]
 */
void climate_model_integrate(ClimateState *state, const double *forcing,
                              int nyears, double lambda, double gamma_up,
                              double gamma_dn)
{
    const double C_up = 7.5e8;  /* Upper ocean heat capacity [J/m^2/K] */
    const double C_deep = 1.0e10; /* Deep ocean [J/m^2/K] */
    const double seconds_per_year = 365.25 * 86400.0;

    for (int yr = 0; yr < nyears; yr++) {
        double F = forcing[yr];
        state->Ts += (F - lambda * state->Ts
                    - gamma_up * (state->Ts - state->To))
                    / C_up * seconds_per_year;
        state->To += (gamma_up * (state->Ts - state->To)
                    - gamma_dn * (state->To - state->Td))
                    / C_deep * seconds_per_year;
        state->Td += gamma_dn * (state->To - state->Td)
                    / C_deep * seconds_per_year;
    }
}
