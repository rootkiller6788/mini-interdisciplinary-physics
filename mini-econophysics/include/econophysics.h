#ifndef ECONOPHYSICS_H
#define ECONOPHYSICS_H

/**
 * mini-econophysics ? Economic Physics / Econophysics
 *
 * Reference textbooks:
 *   Mantegna & Stanley, "An Introduction to Econophysics" (2000)
 *   Bouchaud & Potters, "Theory of Financial Risk" (2003)
 *   Santa Fe Institute Studies in the Sciences of Complexity
 *
 * Knowledge domains:
 *   L1: GBM, Pareto, Hurst, BS PDE, GARCH, Wishart, bid-ask spread
 *   L2: No-arbitrage, scaling laws, volatility clustering, EMH
 *   L3: Ito calculus, RMT, MLE, eigenvalue decomposition
 *   L4: Black-Scholes eq, Feynman-Kac, CLT, Zipf law, MP theorem
 *   L5: Euler-Maruyama, binomial tree, R/S, DFA, Jacobi eigen, MLE fit
 *   L6: BS model, GBM stock model, GARCH(1,1), Pareto wealth, RMT null
 *   L7: Portfolio opt, VaR, option hedging, financial correlation
 *   L8: Agent models, DFA, RMT filtering, market microstructure
 *   L9: Systemic risk, crypto econophysics
 */

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <string.h>
#include <float.h>
#include <time.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===========================================================
 * Common Constants
 * =========================================================== */
#define ECO_PI          3.14159265358979323846
#define ECO_E           2.71828182845904523536
#define ECO_SQRT2       1.41421356237309504880
#define ECO_SQRT2PI     2.50662827463100050241
#define ECO_MAX_PATH    10000
#define ECO_MAX_ASSETS  500
#define ECO_MAX_ITER    10000
#define ECO_TOL         1e-10
#define ECO_MAX_GRID    4096

/* ===========================================================
 * Box-Muller normal random number generator state
 * =========================================================== */
typedef struct {
    int          has_spare;
    double       spare;
    unsigned long seed;
} EcoRNG;

void eco_rng_init(EcoRNG *rng, unsigned long seed);
double eco_rng_gaussian(EcoRNG *rng);
double eco_rng_uniform(EcoRNG *rng);

/* Standard normal CDF (Abramowitz & Stegun 26.2.17 approximation) */
double eco_normal_cdf(double x);
double eco_normal_pdf(double x);

/* Standard normal quantile (inverse CDF) using Beasley-Springer-Moro */
double eco_normal_quantile(double p);

/* ===========================================================
 * Include all sub-module headers
 * =========================================================== */
#include "eco_sde.h"
#include "eco_options.h"
#include "eco_statistics.h"
#include "eco_rmt.h"
#include "eco_market.h"

#ifdef __cplusplus
}
#endif

#endif /* ECONOPHYSICS_H */
