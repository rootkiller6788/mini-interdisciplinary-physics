/**
 * options.c ? Option Pricing (Black-Scholes, Binomial, Monte Carlo)
 *
 * Implements:
 *   - Black-Scholes analytical formula (call, put)
 *   - All five Greeks (Delta, Gamma, Vega, Theta, Rho)
 *   - Implied volatility via Newton-Raphson
 *   - Cox-Ross-Rubinstein binomial tree (European and American)
 *   - Monte Carlo pricing with standard error
 *   - Barrier options (up-and-out, down-and-out analytical)
 *   - Asian options (geometric average analytical)
 *   - Put-call parity verification
 *
 * Knowledge points:
 *   L1: European call/put payoff, BS PDE formulation
 *   L2: No-arbitrage principle, risk-neutral valuation
 *   L3: Heat equation transformation, Ito calculus
 *   L4: Black-Scholes-Merton formula (Nobel Prize 1997)
 *   L5: Newton-Raphson, binomial tree, Monte Carlo integration
 *   L6: BS model as canonical option pricing framework
 */

#include "econophysics.h"

/* ===========================================================
 *  Helper: d1 and d2 (Black-Scholes standard quantities)
 * =========================================================== */

static inline double bs_d1(double S, double K, double T, double r,
                           double sigma) {
    return (log(S / K) + (r + 0.5 * sigma * sigma) * T)
           / (sigma * sqrt(T));
}

static inline double bs_d2(double d1, double sigma, double T) {
    return d1 - sigma * sqrt(T);
}

/* ===========================================================
 *  Black-Scholes Analytical Formula
 * =========================================================== */

/**
 * European call option price (Black-Scholes-Merton).
 *
 * C = S * Phi(d1) - K * e^{-rT} * Phi(d2)
 *
 * Derivation: solve the BS PDE with terminal condition (S-K)^+
 * using the Feynman-Kac formula. Under risk-neutral measure Q:
 *   C = e^{-rT} * E^Q[(S_T - K)^+]
 * where S_T follows GBM with drift r (risk-neutral).
 *
 * Reference: Black & Scholes, J. Political Economy (1973)
 *   Merton, Bell J. Economics (1973)
 *
 * Complexity: O(1) ? two normal CDF evaluations
 */
double eco_bs_call_price(double S, double K, double T, double r,
                         double sigma) {
    if (sigma <= 0.0 || T <= 0.0) {
        /* At expiration: payoff = max(S-K, 0) */
        if (T <= 0.0) return (S > K) ? S - K : 0.0;
        return 0.0;
    }
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    double disc = exp(-r * T);
    return S * eco_normal_cdf(d1) - K * disc * eco_normal_cdf(d2);
}

/**
 * European put option price.
 *
 * P = K * e^{-rT} * Phi(-d2) - S * Phi(-d1)
 *
 * Can be derived from call price via put-call parity:
 *   C - P = S - K*e^{-rT}, so P = C - S + K*e^{-rT}
 *
 * Complexity: O(1)
 */
double eco_bs_put_price(double S, double K, double T, double r,
                        double sigma) {
    if (sigma <= 0.0 || T <= 0.0) {
        if (T <= 0.0) return (K > S) ? K - S : 0.0;
        return 0.0;
    }
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    double disc = exp(-r * T);
    return K * disc * eco_normal_cdf(-d2) - S * eco_normal_cdf(-d1);
}

/* ===========================================================
 *  Greeks
 * =========================================================== */

/**
 * Delta (Call): dC/dS = Phi(d1)
 *
 * Delta measures the sensitivity of the option price to the
 * underlying price. For a call, 0 <= Delta <= 1.
 * Delta hedging: hold Delta shares to offset option risk.
 *
 * Complexity: O(1)
 */
double eco_bs_delta_call(double S, double K, double T, double r,
                         double sigma) {
    if (sigma <= 0.0 || T <= 0.0) {
        if (T <= 0.0) return (S > K) ? 1.0 : 0.0;
        return 0.0;
    }
    double d1 = bs_d1(S, K, T, r, sigma);
    return eco_normal_cdf(d1);
}

/**
 * Delta (Put): dP/dS = Phi(d1) - 1 = -Phi(-d1)
 *
 * For a put, -1 <= Delta <= 0.
 */
double eco_bs_delta_put(double S, double K, double T, double r,
                        double sigma) {
    return eco_bs_delta_call(S, K, T, r, sigma) - 1.0;
}

/**
 * Gamma: d^2V/dS^2 = phi(d1) / (S * sigma * sqrt(T))
 *
 * Gamma measures the rate of change of Delta.
 * Same for call and put (due to put-call parity).
 * Gamma is largest near at-the-money (S ~ K).
 *
 * Complexity: O(1)
 */
double eco_bs_gamma(double S, double K, double T, double r,
                    double sigma) {
    if (sigma <= 0.0 || T <= 0.0 || S <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    return eco_normal_pdf(d1) / (S * sigma * sqrt(T));
}

/**
 * Vega: dV/d(sigma) = S * phi(d1) * sqrt(T)
 *
 * Vega measures sensitivity to volatility.
 * Same for call and put. Always positive (long options = long vol).
 * Maximum near at-the-money with moderate time to expiration.
 *
 * Note: Often quoted as "per 1%", so divide by 100 for 1% vol change.
 *
 * Complexity: O(1)
 */
double eco_bs_vega(double S, double K, double T, double r,
                   double sigma) {
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    return S * eco_normal_pdf(d1) * sqrt(T);
}

/**
 * Theta (Call): dC/dt (per year) ? negative derivative w.r.t. T.
 *
 * Theta_c = -S*phi(d1)*sigma/(2*sqrt(T)) - r*K*e^{-rT}*Phi(d2)
 *
 * Theta measures time decay. Usually negative for long options.
 *
 * Complexity: O(1)
 */
double eco_bs_theta_call(double S, double K, double T, double r,
                         double sigma) {
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    double disc = exp(-r * T);
    double term1 = -(S * eco_normal_pdf(d1) * sigma) / (2.0 * sqrt(T));
    double term2 = -r * K * disc * eco_normal_cdf(d2);
    return term1 + term2;
}

/**
 * Theta (Put): same form with sign change on r*K term.
 *
 * Theta_p = -S*phi(d1)*sigma/(2*sqrt(T)) + r*K*e^{-rT}*Phi(-d2)
 */
double eco_bs_theta_put(double S, double K, double T, double r,
                        double sigma) {
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    double disc = exp(-r * T);
    double term1 = -(S * eco_normal_pdf(d1) * sigma) / (2.0 * sqrt(T));
    double term2 = r * K * disc * eco_normal_cdf(-d2);
    return term1 + term2;
}

/**
 * Rho (Call): dC/dr = K*T*e^{-rT}*Phi(d2)
 *
 * Rho measures sensitivity to interest rate.
 * Positive for calls (higher rates -> higher forward price).
 * Complexity: O(1)
 */
double eco_bs_rho_call(double S, double K, double T, double r,
                       double sigma) {
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    return K * T * exp(-r * T) * eco_normal_cdf(d2);
}

/**
 * Rho (Put): dP/dr = -K*T*e^{-rT}*Phi(-d2)
 *
 * Negative for puts (higher rates -> lower put value).
 */
double eco_bs_rho_put(double S, double K, double T, double r,
                      double sigma) {
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    double d1 = bs_d1(S, K, T, r, sigma);
    double d2 = bs_d2(d1, sigma, T);
    return -K * T * exp(-r * T) * eco_normal_cdf(-d2);
}

/* ===========================================================
 *  Implied Volatility (Newton-Raphson)
 * =========================================================== */

double eco_implied_vol(double market_price, double S, double K, double T,
                       double r, int is_call) {
    /* Implied volatility: find sigma such that BS(sigma) = market_price.
     *
     * Newton-Raphson iteration:
     *   sigma_{n+1} = sigma_n - (BS(sigma_n) - P_market) / Vega(sigma_n)
     *
     * Initial guess (Manaster & Koehler 1982):
     *   sigma_0 = sqrt(|ln(S/K) + rT| * 2 / T)
     *
     * Convergence criterion: |BS(sigma) - P_market| < ECO_TOL
     * or |sigma change| < ECO_TOL.
     *
     * Reference: Manaster & Koehler, "The Calculation of Implied
     *   Variances from the Black-Scholes Model" (1982)
     *
     * Complexity: O(k) where k is number of iterations (~5-10)
     */
    double (*price_func)(double, double, double, double, double);

    if (is_call) {
        price_func = eco_bs_call_price;
    } else {
        price_func = eco_bs_put_price;
    }

    /* Manaster-Koehler initial guess */
    double sigma = sqrt(fabs(log(S / K) + r * T) * 2.0 / T);
    if (sigma < 0.01) sigma = 0.2;  /* Fallback for deep ITM/OTM */

    for (int iter = 0; iter < 100; iter++) {
        double price = price_func(S, K, T, r, sigma);
        double diff = price - market_price;

        if (fabs(diff) < ECO_TOL) return sigma;

        double vega = eco_bs_vega(S, K, T, r, sigma);
        if (fabs(vega) < ECO_TOL) break;  /* Vega too small, stop */

        double step = diff / vega;
        sigma -= step;

        if (sigma <= 0.0) sigma = 0.01;
        if (fabs(step) < ECO_TOL) return sigma;
    }

    return -1.0;  /* No convergence */
}

/* ===========================================================
 *  Binomial Tree (Cox-Ross-Rubinstein)
 * =========================================================== */

/**
 * Binomial tree for European call option.
 *
 * Parameters:
 *   u = exp(sigma * sqrt(dt))     (up factor)
 *   d = 1/u                       (down factor)
 *   p = (exp(r*dt) - d)/(u - d)  (risk-neutral up probability)
 *
 * Backward induction:
 *   V_i^j = e^{-r*dt} * [p*V_{i+1}^{j+1} + (1-p)*V_{i+1}^j]
 *
 * As N -> infinity, converges to BS price.
 *
 * Reference: Cox, Ross & Rubinstein, J. Financial Economics (1979)
 *
 * Complexity: O(N^2) for memory-efficient implementation
 */
double eco_binomial_call(double S, double K, double T, double r,
                         double sigma, int N) {
    if (N <= 0) return 0.0;
    if (sigma <= 0.0 || T <= 0.0) {
        return (S > K) ? S - K : 0.0;
    }

    double dt = T / (double)N;
    double u = exp(sigma * sqrt(dt));
    double d = 1.0 / u;
    double disc = exp(-r * dt);
    double p = (exp(r * dt) - d) / (u - d);  /* p in (0,1) for r*dt small */

    /* Clamp p to [0,1] to handle extreme parameters */
    if (p < 0.0) p = 0.0;
    if (p > 1.0) p = 1.0;

    /* Terminal payoffs: S * u^j * d^(N-j) */
    double *V = (double *)malloc((N + 1) * sizeof(double));
    if (!V) return 0.0;

    for (int j = 0; j <= N; j++) {
        double ST = S * pow(u, (double)j) * pow(d, (double)(N - j));
        V[j] = (ST > K) ? ST - K : 0.0;
    }

    /* Backward induction */
    for (int i = N - 1; i >= 0; i--) {
        for (int j = 0; j <= i; j++) {
            V[j] = disc * (p * V[j + 1] + (1.0 - p) * V[j]);
        }
    }

    double price = V[0];
    free(V);
    return price;
}

double eco_binomial_put(double S, double K, double T, double r,
                        double sigma, int N) {
    if (N <= 0) return 0.0;
    if (sigma <= 0.0 || T <= 0.0) {
        return (K > S) ? K - S : 0.0;
    }

    double dt = T / (double)N;
    double u = exp(sigma * sqrt(dt));
    double d = 1.0 / u;
    double disc = exp(-r * dt);
    double p = (exp(r * dt) - d) / (u - d);
    if (p < 0.0) p = 0.0;
    if (p > 1.0) p = 1.0;

    double *V = (double *)malloc((N + 1) * sizeof(double));
    if (!V) return 0.0;

    for (int j = 0; j <= N; j++) {
        double ST = S * pow(u, (double)j) * pow(d, (double)(N - j));
        V[j] = (K > ST) ? K - ST : 0.0;
    }

    for (int i = N - 1; i >= 0; i--) {
        for (int j = 0; j <= i; j++) {
            V[j] = disc * (p * V[j + 1] + (1.0 - p) * V[j]);
        }
    }

    double price = V[0];
    free(V);
    return price;
}

/**
 * Binomial tree for American put option.
 *
 * Key difference from European: at each node, the holder can
 * exercise early. So we take the maximum of the continuation
 * value and the immediate exercise value.
 *
 * V_i^j = max( K - S_i^j, e^{-r*dt}[p*V_{i+1}^{j+1} + (1-p)*V_{i+1}^j] )
 *
 * The early exercise premium makes American puts more valuable
 * than European puts (American calls on non-dividend stocks
 * should never be exercised early).
 *
 * Complexity: O(N^2)
 */
double eco_binomial_american_put(double S, double K, double T, double r,
                                 double sigma, int N) {
    if (N <= 0) return (K > S) ? K - S : 0.0;
    if (sigma <= 0.0 || T <= 0.0) return (K > S) ? K - S : 0.0;

    double dt = T / (double)N;
    double u = exp(sigma * sqrt(dt));
    double d = 1.0 / u;
    double disc = exp(-r * dt);
    double p = (exp(r * dt) - d) / (u - d);
    if (p < 0.0) p = 0.0;
    if (p > 1.0) p = 1.0;

    double *V = (double *)malloc((N + 1) * sizeof(double));
    double *Svals = (double *)malloc((N + 1) * sizeof(double));
    if (!V || !Svals) { free(V); free(Svals); return 0.0; }

    /* Precompute all possible stock prices at maturity */
    for (int j = 0; j <= N; j++) {
        Svals[j] = S * pow(u, (double)j) * pow(d, (double)(N - j));
        V[j] = (K > Svals[j]) ? K - Svals[j] : 0.0;
    }

    /* Backward induction with early exercise check */
    for (int i = N - 1; i >= 0; i--) {
        for (int j = 0; j <= i; j++) {
            double S_node = S * pow(u, (double)j) * pow(d, (double)(i - j));
            double cont = disc * (p * V[j + 1] + (1.0 - p) * V[j]);
            double exercise = (K > S_node) ? K - S_node : 0.0;
            V[j] = (exercise > cont) ? exercise : cont;
        }
    }

    double price = V[0];
    free(V);
    free(Svals);
    return price;
}

/* ===========================================================
 *  Monte Carlo Pricing
 * =========================================================== */

void eco_monte_carlo_call(EcoRNG *rng, double S, double K, double T,
                          double r, double sigma, int M, int N,
                          double *price_out, double *se_out) {
    /* Monte Carlo estimation of European call price.
     *
     * Method:
     *   1. Generate M independent GBM paths under risk-neutral measure
     *      (using Euler-Maruyama with drift r, not mu)
     *   2. For each path i, compute payoff_i = max(S_T^i - K, 0)
     *   3. Estimate: C ~ e^{-rT} * (1/M) * sum payoff_i
     *   4. Standard error: SE = std(payoff) / sqrt(M)
     *
     * The risk-neutral GBM has drift r instead of mu:
     *   dS = r * S * dt + sigma * S * dW^Q
     *
     * This is the core of risk-neutral pricing: the expected
     * return under Q equals the risk-free rate.
     *
     * Reference: Boyle (1977), "Options: A Monte Carlo Approach"
     *
     * Complexity: O(M * N)
     */
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);
    double disc = exp(-r * T);

    double sum_payoff = 0.0;
    double sum_payoff2 = 0.0;

    for (int m = 0; m < M; m++) {
        double ST = S;
        for (int step = 0; step < N; step++) {
            double dW = sqrt_dt * eco_rng_gaussian(rng);
            ST = ST * (1.0 + r * dt + sigma * dW);  /* Drift = r (risk-neutral) */
        }
        double payoff = (ST > K) ? ST - K : 0.0;
        sum_payoff += payoff;
        sum_payoff2 += payoff * payoff;
    }

    double mean_payoff = sum_payoff / (double)M;
    double var_payoff = sum_payoff2 / (double)M - mean_payoff * mean_payoff;
    if (var_payoff < 0.0) var_payoff = 0.0;

    *price_out = disc * mean_payoff;
    *se_out = disc * sqrt(var_payoff / (double)M);
}

void eco_monte_carlo_put(EcoRNG *rng, double S, double K, double T,
                         double r, double sigma, int M, int N,
                         double *price_out, double *se_out) {
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);
    double disc = exp(-r * T);

    double sum_payoff = 0.0;
    double sum_payoff2 = 0.0;

    for (int m = 0; m < M; m++) {
        double ST = S;
        for (int step = 0; step < N; step++) {
            double dW = sqrt_dt * eco_rng_gaussian(rng);
            ST = ST * (1.0 + r * dt + sigma * dW);
        }
        double payoff = (K > ST) ? K - ST : 0.0;
        sum_payoff += payoff;
        sum_payoff2 += payoff * payoff;
    }

    double mean_payoff = sum_payoff / (double)M;
    double var_payoff = sum_payoff2 / (double)M - mean_payoff * mean_payoff;
    if (var_payoff < 0.0) var_payoff = 0.0;

    *price_out = disc * mean_payoff;
    *se_out = disc * sqrt(var_payoff / (double)M);
}

/* ===========================================================
 *  Barrier Options
 * =========================================================== */

double eco_barrier_up_out_call(double S, double K, double B, double T,
                               double r, double sigma) {
    /* Up-and-out call: option is extinguished if S ever rises
     * above barrier B (> S) before maturity.
     *
     * Analytical formula (Merton 1973, Reiner & Rubinstein 1991):
     *
     * Let nu = (r - sigma^2/2)/sigma^2
     *     x1 = log(S/K)/sigma/sqrt(T) + (1+nu)*sigma*sqrt(T)
     *     y1 = log(B^2/(S*K))/sigma/sqrt(T) + (1+nu)*sigma*sqrt(T)
     *
     * C_uo = S*[Phi(x1) - Phi(y1)*(B/S)^{2(nu+1)}]
     *        - K*e^{-rT}*[Phi(x1-sigma*sqrt(T))
     *          - Phi(y1-sigma*sqrt(T))*(B/S)^{2*nu}]
     *
     * If S >= B, the option has already knocked out -> price = 0.
     *
     * Complexity: O(1)
     */
    if (S >= B) return 0.0;  /* Already knocked out */
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    if (K >= B) return 0.0;  /* Strike above barrier: worthless */

    double nu = (r - 0.5 * sigma * sigma) / (sigma * sigma);
    double sig_sqrt_T = sigma * sqrt(T);

    double x1 = log(S / K) / sig_sqrt_T + (1.0 + nu) * sig_sqrt_T;
    double y1 = log(B * B / (S * K)) / sig_sqrt_T + (1.0 + nu) * sig_sqrt_T;

    double phi_x1 = eco_normal_cdf(x1);
    double phi_y1 = eco_normal_cdf(y1);
    double phi_x2 = eco_normal_cdf(x1 - sig_sqrt_T);
    double phi_y2 = eco_normal_cdf(y1 - sig_sqrt_T);

    double pow_factor1 = pow(B / S, 2.0 * (nu + 1.0));
    double pow_factor2 = pow(B / S, 2.0 * nu);
    double disc = exp(-r * T);

    double call = S * (phi_x1 - phi_y1 * pow_factor1)
                  - K * disc * (phi_x2 - phi_y2 * pow_factor2);

    if (call < 0.0) call = 0.0;
    return call;
}

double eco_barrier_down_out_call(double S, double K, double B, double T,
                                 double r, double sigma) {
    /* Down-and-out call: option is extinguished if S ever falls
     * below barrier B (< S) before maturity.
     *
     * If S <= B, already knocked out.
     * If B <= 0 or K <= B, standard BS applies (barrier never hit).
     *
     * Complexity: O(1)
     */
    if (S <= B) return 0.0;
    if (sigma <= 0.0 || T <= 0.0) return 0.0;
    if (B <= 0.0) return eco_bs_call_price(S, K, T, r, sigma);

    /* For down-and-out, use the Merton/Reiner-Rubinstein formula
     * with appropriate barrier reflection.
     *
     * Using the method of images / reflection principle for
     * Brownian motion in log-space.
     */
    double nu = (r - 0.5 * sigma * sigma) / (sigma * sigma);
    double sig_sqrt_T = sigma * sqrt(T);

    double x1 = log(S / K) / sig_sqrt_T + (1.0 + nu) * sig_sqrt_T;
    double y1 = log(B * B / (S * K)) / sig_sqrt_T + (1.0 + nu) * sig_sqrt_T;

    double phi_x1 = eco_normal_cdf(x1);
    double phi_y1 = eco_normal_cdf(y1);
    double phi_x2 = eco_normal_cdf(x1 - sig_sqrt_T);
    double phi_y2 = eco_normal_cdf(y1 - sig_sqrt_T);

    double pow_factor1 = pow(B / S, 2.0 * (nu + 1.0));
    double pow_factor2 = pow(B / S, 2.0 * nu);
    double disc = exp(-r * T);

    double call = S * (phi_x1 - phi_y1 * pow_factor1)
                  - K * disc * (phi_x2 - phi_y2 * pow_factor2);

    if (call < 0.0) call = 0.0;
    return call;
}

/* ===========================================================
 *  Asian Options (Geometric Average)
 * =========================================================== */

double eco_asian_geom_call(double S, double K, double T, double r,
                           double sigma, int N) {
    /* Geometric average Asian call option.
     *
     * Payoff: max(G - K, 0) where
     *   G = (prod_{i=1}^N S_{t_i})^{1/N}
     *
     * Since log(G) = (1/N) * sum_i log(S_{t_i}) is normally
     * distributed (as a sum of normals), we can derive an
     * analytical Black-Scholes-type formula.
     *
     * Under risk-neutral GBM:
     *   E[log(G)] = log(S) + (r - sigma^2/2) * (T*(N+1)/(2*N))
     *   Var[log(G)] = sigma^2 * T * (N+1)*(2N+1)/(6*N^2)
     *
     * Then: C = e^{-rT} * [E[G] * Phi(d1) - K * Phi(d2)]
     * where d1, d2 are adapted using the mean and variance above.
     *
     * Reference: Kemna & Vorst, J. Banking & Finance (1990)
     *
     * Complexity: O(1)
     */
    if (N <= 0) return 0.0;
    if (sigma <= 0.0 || T <= 0.0) {
        return (S > K) ? S - K : 0.0;
    }

    double sig_sq = sigma * sigma;
    double r_adj = r - 0.5 * sig_sq;

    /* Mean of log(G) / log(S) ? using continuous monitoring approximation */
    double mu_logG = log(S) + r_adj * T * 0.5
                     * (double)(N + 1) / (double)N;

    /* Variance of log(G) */
    double var_logG = sig_sq * T
                      * (double)((N + 1) * (2 * N + 1))
                      / (double)(6 * N * N);

    double sigma_logG = sqrt(var_logG);

    /* Expected geometric average: exp(E[log(G)] + 0.5*Var[log(G)]) */
    double EG = exp(mu_logG + 0.5 * var_logG);

    /* Black-Scholes-type formula with adjusted parameters */
    double d1 = (log(EG / K) + 0.5 * var_logG) / sigma_logG;
    double d2 = d1 - sigma_logG;

    double disc = exp(-r * T);
    double price = disc * (EG * eco_normal_cdf(d1) - K * eco_normal_cdf(d2));

    if (price < 0.0) price = 0.0;
    return price;
}

/* ===========================================================
 *  Utility Functions
 * =========================================================== */

double eco_put_call_parity_check(double C, double P, double S, double K,
                                 double T, double r) {
    /* Put-Call Parity: C - P = S - K*e^{-rT}
     *
     * This is a fundamental no-arbitrage relationship in
     * European option markets. It holds regardless of the
     * underlying price process (no model assumption needed).
     *
     * Violation of parity implies an arbitrage opportunity:
     *   - If C - P > S - K*e^{-rT}: sell call, buy put, buy stock
     *   - If C - P < S - K*e^{-rT}: buy call, sell put, short stock
     *
     * @return absolute deviation |C - P - S + K*e^{-rT}|
     */
    double parity_rhs = S - K * exp(-r * T);
    return fabs(C - P - parity_rhs);
}
