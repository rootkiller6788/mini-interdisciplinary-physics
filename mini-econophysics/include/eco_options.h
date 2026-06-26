#ifndef ECO_OPTIONS_H
#define ECO_OPTIONS_H

/**
 * eco_options.h ? Option Pricing Theory for Econophysics
 *
 * L1: European call/put, BS PDE, risk-free rate, volatility
 * L2: No-arbitrage pricing, risk-neutral valuation, put-call parity, delta hedging
 * L3: Heat equation transform, Ito calculus, Feynman-Kac
 * L4: Black-Scholes-Merton formula (Nobel 1997), complete market paradigm
 */

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------- Black-Scholes Analytical --------------------- */

double eco_bs_call_price(double S, double K, double T, double r, double sigma);
double eco_bs_put_price(double S, double K, double T, double r, double sigma);

/* Greeks */
double eco_bs_delta_call(double S, double K, double T, double r, double sigma);
double eco_bs_delta_put(double S, double K, double T, double r, double sigma);
double eco_bs_gamma(double S, double K, double T, double r, double sigma);
double eco_bs_vega(double S, double K, double T, double r, double sigma);
double eco_bs_theta_call(double S, double K, double T, double r, double sigma);
double eco_bs_theta_put(double S, double K, double T, double r, double sigma);
double eco_bs_rho_call(double S, double K, double T, double r, double sigma);
double eco_bs_rho_put(double S, double K, double T, double r, double sigma);

/* --------------------- Implied Volatility --------------------- */

/**
 * Implied volatility via Newton-Raphson.
 * Solves BS(S,K,T,r,sigma_imp) = market_price.
 * Reference: Manaster & Koehler (1982) initial guess.
 * Returns -1 if no convergence.
 */
double eco_implied_vol(double market_price, double S, double K, double T,
                       double r, int is_call);

/* --------------------- Binomial Tree (CRR) --------------------- */

/**
 * Cox-Ross-Rubinstein binomial tree.
 * u=exp(sigma*sqrt(dt)), d=1/u, p=(exp(r*dt)-d)/(u-d)
 * Reference: CRR, J. Financial Economics (1979)
 */
double eco_binomial_call(double S, double K, double T, double r,
                         double sigma, int N);
double eco_binomial_put(double S, double K, double T, double r,
                        double sigma, int N);

/** Binomial tree for American put (with early exercise). O(N^2) */
double eco_binomial_american_put(double S, double K, double T, double r,
                                 double sigma, int N);

/* --------------------- Monte Carlo Pricing --------------------- */

void eco_monte_carlo_call(EcoRNG *rng, double S, double K, double T,
                          double r, double sigma, int M, int N,
                          double *price_out, double *se_out);
void eco_monte_carlo_put(EcoRNG *rng, double S, double K, double T,
                         double r, double sigma, int M, int N,
                         double *price_out, double *se_out);

/* --------------------- Barrier Options --------------------- */

double eco_barrier_up_out_call(double S, double K, double B, double T,
                               double r, double sigma);
double eco_barrier_down_out_call(double S, double K, double B, double T,
                                 double r, double sigma);

/* --------------------- Asian Options --------------------- */

double eco_asian_geom_call(double S, double K, double T, double r,
                           double sigma, int N);

/* --------------------- Utility --------------------- */

double eco_put_call_parity_check(double C, double P, double S, double K,
                                 double T, double r);

#ifdef __cplusplus
}
#endif

#endif /* ECO_OPTIONS_H */

