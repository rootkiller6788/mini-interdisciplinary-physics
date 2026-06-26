#ifndef ECO_SDE_H
#define ECO_SDE_H

/**
 * eco_sde.h ? Stochastic Differential Equations for Econophysics
 *
 * L1: Wiener process, GBM, Ito process, Ornstein-Uhlenbeck, log-return
 * L2: Random walk hypothesis (Bachelier 1900), Ito lemma, EMH (Fama 1970)
 * L3: Ito vs Stratonovich calculus, Fokker-Planck equation, martingale property
 * L4: Feynman-Kac formula, Girsanov theorem, CLT
 */

#ifdef __cplusplus
extern "C" {
#endif

/* Forward declaration of EcoRNG (defined in econophysics.h) */
/* --------------------- Wiener Process --------------------- */

/** Single Wiener increment: dW ~ N(0, dt) */
double eco_wiener_step(EcoRNG *rng, double dt);

/** Full Wiener path W[0..N] with N steps over time T */
void eco_wiener_path(EcoRNG *rng, double *W, int N, double T);

/* --------------------- Geometric Brownian Motion --------------------- */

/** Euler-Maruyama discretization of GBM: dS = mu*S*dt + sigma*S*dW */
void eco_gbm_euler(EcoRNG *rng, double *S, double mu, double sigma,
                   double T, int N);

/** Exact GBM solution: S(T) = S0*exp((mu-sigma^2/2)*T + sigma*W(T)) */
double eco_gbm_exact(double S0, double mu, double sigma, double T, double WT);

/** Multiple independent GBM paths for Monte Carlo */
void eco_gbm_multi_path(EcoRNG *rng, double *S_mat, int M, int N,
                        double S0, double mu, double sigma, double T);

/** Log-return statistics from price path: annualized mean and volatility */
void eco_gbm_stats(const double *prices, int N, double dt,
                   double *ann_mean_out, double *ann_vol_out);

/**
 * Correlated GBMs for multi-asset simulation.
 * Uses Cholesky decomposition of correlation matrix.
 */
void eco_gbm_correlated(EcoRNG *rng, double *S_mat, int K, int N,
                        const double *S0, const double *mu, const double *sigma,
                        const double *corr, double T);

/**
 * Ito lemma numerical verification.
 * Compares Ito-corrected vs Stratonovich (uncorrected) drift for f(S)=log(S).
 */
void eco_ito_verify(EcoRNG *rng, double S0, double mu, double sigma,
                    double T, int N, double *ito_mean,
                    double *strat_mean, double *expected);

/**
 * First-passage time probability for GBM hitting barrier B before time T.
 * P(tau_B <= T) using analytical formula from Karatzas & Shreve (1991).
 */
double eco_gbm_first_passage_prob(double S0, double B, double mu,
                                  double sigma, double T);

/* --------------------- Ornstein-Uhlenbeck --------------------- */

/**
 * Ornstein-Uhlenbeck process: dX = theta*(mu - X)*dt + sigma*dW
 * Reference: Vasicek (1977) interest rate model
 */
void eco_ou_simulate(EcoRNG *rng, double *X, double theta, double mu,
                     double sigma, double T, int N);

#ifdef __cplusplus
}
#endif

#endif /* ECO_SDE_H */

