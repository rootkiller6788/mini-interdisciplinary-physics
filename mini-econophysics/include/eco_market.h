#ifndef ECO_MARKET_H
#define ECO_MARKET_H

/**
 * eco_market.h ? Market Microstructure, Agent Models, and GARCH
 *
 * L1: GARCH(p,q), bid-ask spread, Kyle lambda
 * L2: Volatility clustering, leverage effect, microstructure noise
 * L3: MLE for GARCH, EGARCH, ARMA-GARCH
 * L4: Volatility mean reversion, information asymmetry
 * L7: Value-at-Risk from GARCH, portfolio risk management
 */

#ifdef __cplusplus
extern "C" {
#endif

/* ===========================================================
 *  GARCH Volatility Models
 * =========================================================== */

/**
 * Simulate GARCH(1,1): r_t = sigma_t*Z_t, Z_t~N(0,1)
 * sigma_t^2 = omega + alpha*r_{t-1}^2 + beta*sigma_{t-1}^2
 * Constraints: omega>0, alpha>=0, beta>=0, alpha+beta<1
 */
void eco_garch11_simulate(EcoRNG *rng, double *returns, double *sigma2,
                          int T, double omega, double alpha, double beta);

/** GARCH(1,1) log-likelihood */
double eco_garch11_loglik(const double *returns, int T,
                          double omega, double alpha, double beta);

/** Fit GARCH(1,1) parameters via MLE with simplex search */
int eco_garch11_fit(const double *returns, int T,
                    double *omega_out, double *alpha_out,
                    double *beta_out, double *loglik_out);

/** News impact curve: f(r) = omega + alpha*r^2 + beta*sigma_uncond^2 */
double eco_garch_news_impact(double r_prev, double omega, double alpha,
                             double beta, double sigma_uncond);

/** Multi-step volatility forecast from GARCH(1,1) */
void eco_garch_forecast(double sigma2_t1, double omega, double alpha,
                        double beta, double sigma_uncond,
                        int horizon, double *forecast);

/** Value-at-Risk from GARCH vol: VaR_alpha = sigma_t * Phi^{-1}(alpha) */
double eco_garch_var(double sigma_t, double alpha_conf);

/* ===========================================================
 *  Market Microstructure
 * =========================================================== */

/**
 * Roll (1984) bid-ask spread estimator.
 * spread = 2*sqrt(-Cov(dP_t, dP_{t-1}))
 */
double eco_roll_spread(const double *prices, int T);

/**
 * Kyle (1985) lambda: price impact per unit net order flow.
 * lambda = Cov(dP, Q_sign)/Var(Q_sign*|Q|)
 */
double eco_kyle_lambda(const double *prices, const double *volume,
                       const int *signs, int T);

/** Trade sign autocorrelation function */
void eco_trade_sign_acf(const int *signs, int T, int max_lag, double *acf_out);

/** Realized volatility from high-frequency tick data */
double eco_realized_volatility(const double *log_prices, int T, double *rv_out);

/* ===========================================================
 *  Agent-Based Market Model
 * =========================================================== */

/**
 * Simple agent-based market:
 * P_{t+1} = P_t + a*(P_f-P_t) + b*(P_t-P_{t-1}) + noise
 */
void eco_agent_market_price(EcoRNG *rng, double *prices, int T,
                            double P0, double P_fair, double a, double b,
                            double sigma_n);

/**
 * Multi-agent order-driven market with fundamentalists,
 * chartists, and noise traders.
 */
void eco_multi_agent_market(EcoRNG *rng, double *prices, double *returns,
                            int T, int N_fund, int N_chart, int N_noise,
                            double P_fair, double lambda);

/* ===========================================================
 *  Portfolio Optimization
 * =========================================================== */

/**
 * Minimum variance portfolio (Markowitz 1952).
 * min w^T*Sigma*w s.t. sum(w_i)=1, w_i>=0
 */
double eco_min_variance_portfolio(const double *cov_matrix, int N,
                                  double *weights);

#ifdef __cplusplus
}
#endif

#endif /* ECO_MARKET_H */

