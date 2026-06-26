/**
 * market_micro.c ? Market Microstructure, Agent Models, and Portfolio Theory
 *
 * Implements:
 *   - Roll (1984) bid-ask spread estimator
 *   - Kyle (1985) lambda for price impact
 *   - Trade sign autocorrelation analysis
 *   - Realized volatility from high-frequency data
 *   - Agent-based market models (simple and multi-agent)
 *   - Minimum variance portfolio optimization (Markowitz 1952)
 *
 * Knowledge points:
 *   L1: Bid-ask spread, Kyle lambda, order flow
 *   L2: Market microstructure, asymmetric information
 *   L3: Covariance estimation from tick data
 *   L4: Efficient price discovery
 *   L5: Gradient projection for constrained optimization
 *   L6: Roll model, Kyle model as canonical microstructure models
 *   L7: Portfolio optimization (real-world risk management)
 *   L8: Agent-based market simulation (Lux-Marchesi style)
 */

#include "econophysics.h"

/* ===========================================================
 *  Roll (1984) Bid-Ask Spread Estimator
 * =========================================================== */

double eco_roll_spread(const double *prices, int T) {
    /* Estimate effective bid-ask spread from transaction prices.
     *
     * Model: In an efficient market with bid-ask bounce,
     * observed prices oscillate between bid and ask:
     *
     *   P_t = P_t^* + (S/2) * Q_t
     *
     * where P_t^* is the efficient price (random walk),
     * S is the spread, and Q_t = +/-1 is trade direction.
     *
     * Under the assumption of no serial correlation in Q_t,
     * the autocovariance of price changes is:
     *
     *   Cov(dP_t, dP_{t-1}) = -(S/2)^2 * 2 = -S^2/4
     *
     * Therefore: spread = 2 * sqrt(-Cov(dP_t, dP_{t-1}))
     *
     * Limitations:
     *   - Fails if positive autocorrelation exists
     *   - Sensitive to market frictions beyond bid-ask bounce
     *   - Requires trade direction independence (no order splitting)
     *
     * Reference: Roll, "A Simple Implicit Measure of the Effective
     *   Bid-Ask Spread in an Efficient Market",
     *   Journal of Finance 39(4), 1127-1139 (1984)
     *
     * Complexity: O(T)
     */
    if (T < 3) return -1.0;

    /* Compute price changes: dP_t = P_t - P_{t-1} */
    double *dp = (double *)malloc((T - 1) * sizeof(double));
    if (!dp) return -1.0;

    double sum_dp = 0.0;
    for (int i = 1; i < T; i++) {
        dp[i - 1] = prices[i] - prices[i - 1];
        sum_dp += dp[i - 1];
    }

    /* Autocovariance at lag 1 */
    int n_dp = T - 1;
    if (n_dp < 2) { free(dp); return -1.0; }

    double mean_dp = sum_dp / (double)n_dp;
    double cov = 0.0;
    for (int i = 0; i < n_dp - 1; i++) {
        cov += (dp[i] - mean_dp) * (dp[i + 1] - mean_dp);
    }
    cov /= (double)(n_dp - 1);  /* Unbiased estimate */

    free(dp);

    if (cov >= 0.0) return -1.0;  /* No negative covariance -> no bounce */

    return 2.0 * sqrt(-cov);
}

/* ===========================================================
 *  Kyle (1985) Lambda
 * =========================================================== */

double eco_kyle_lambda(const double *prices, const double *volume,
                       const int *signs, int T) {
    /* Estimate Kyle's lambda (price impact coefficient).
     *
     * Kyle (1985) model: market maker observes net order flow Q
     * and sets price according to:
     *
     *   dP = lambda * Q_sign * |Q| + noise
     *
     * where lambda measures the permanent price impact per unit
     * of signed volume. Higher lambda = less liquid market.
     *
     * Estimation via linear regression:
     *   dP_t = lambda * (sign_t * volume_t) + epsilon_t
     *
     * Lambda = Cov(dP, sign*volume) / Var(sign*volume)
     *
     * Applications:
     *   - Market liquidity measurement
     *   - Optimal execution strategies (Almgren-Chriss)
     *   - High-frequency trading alpha
     *
     * Reference: Kyle, "Continuous Auctions and Insider Trading",
     *   Econometrica 53(6), 1315-1335 (1985)
     *
     * Complexity: O(T)
     */
    if (T < 3) return 0.0;

    int n = T - 1;
    double *signed_vol = (double *)malloc(n * sizeof(double));
    double *dp = (double *)malloc(n * sizeof(double));
    if (!signed_vol || !dp) {
        free(signed_vol);
        free(dp);
        return 0.0;
    }

    double sum_dp = 0.0, sum_sv = 0.0;
    for (int t = 0; t < n; t++) {
        dp[t] = prices[t + 1] - prices[t];
        signed_vol[t] = (double)signs[t] * volume[t];
        sum_dp += dp[t];
        sum_sv += signed_vol[t];
    }

    double mean_dp = sum_dp / (double)n;
    double mean_sv = sum_sv / (double)n;

    double cov = 0.0, var_sv = 0.0;
    for (int t = 0; t < n; t++) {
        double dev_sv = signed_vol[t] - mean_sv;
        cov += dev_sv * (dp[t] - mean_dp);
        var_sv += dev_sv * dev_sv;
    }

    free(signed_vol);
    free(dp);

    if (fabs(var_sv) < 1e-15) return 0.0;
    return cov / var_sv;
}

/* ===========================================================
 *  Trade Sign Autocorrelation
 * =========================================================== */

void eco_trade_sign_acf(const int *signs, int T, int max_lag, double *acf_out) {
    /* Compute autocorrelation function of trade signs.
     *
     * ACF(lag) = E[(s_t - mu)(s_{t+lag} - mu)] / Var(s_t)
     *
     * In efficient markets, trade signs should be uncorrelated
     * (random order arrival). Significant autocorrelation suggests
     * order splitting, herding, or market impact.
     *
     * First-order autocorrelation is used in the Roll model
     * to detect bid-ask bounce.
     *
     * Complexity: O(T * max_lag)
     */
    if (T < 3 || max_lag < 1) return;

    double mean = 0.0;
    for (int t = 0; t < T; t++) mean += (double)signs[t];
    mean /= (double)T;

    double var = 0.0;
    for (int t = 0; t < T; t++) {
        double dev = (double)signs[t] - mean;
        var += dev * dev;
    }
    var /= (double)T;
    if (var <= 0.0) {
        for (int lag = 0; lag < max_lag; lag++) acf_out[lag] = 0.0;
        return;
    }

    acf_out[0] = 1.0;  /* Lag 0 ACF is always 1 */
    for (int lag = 1; lag < max_lag; lag++) {
        double cov = 0.0;
        int count = 0;
        for (int t = 0; t < T - lag; t++) {
            cov += ((double)signs[t] - mean) * ((double)signs[t + lag] - mean);
            count++;
        }
        if (count > 0) {
            acf_out[lag] = (cov / (double)count) / var;
        } else {
            acf_out[lag] = 0.0;
        }
    }
}

/* ===========================================================
 *  Realized Volatility
 * =========================================================== */

double eco_realized_volatility(const double *log_prices, int T,
                                double *rv_out) {
    /* Compute realized volatility from high-frequency log-price data.
     *
     * RV = sum_{t=1}^{T-1} (log(P_t/P_{t-1}))^2
     *
     * For data sampled at interval delta (e.g., 5 minutes),
     * annualized volatility = sqrt(RV * (252 / delta_in_years))
     *
     * Theory: As the sampling frequency increases (delta -> 0),
     * realized volatility converges to the integrated variance
     * of the underlying price process:
     *
     *   RV -> int_0^T sigma^2(s) ds
     *
     * This is the basis of "realized measure" theory pioneered
     * by Andersen, Bollerslev, Diebold, and Labys.
     *
     * Microstructure noise: at very high frequencies (< 1 min),
     * bid-ask bounce inflates RV. Optimal sampling frequency
     * typically 5-15 minutes for liquid equities.
     *
     * Reference: Andersen, Bollerslev, Diebold & Labys,
     *   "The Distribution of Realized Exchange Rate Volatility"
     *   J. American Statistical Association (2001)
     *
     * Complexity: O(T)
     */
    if (T < 2) {
        if (rv_out) *rv_out = 0.0;
        return 0.0;
    }

    double rv = 0.0;
    for (int t = 1; t < T; t++) {
        double r = log_prices[t] - log_prices[t - 1];
        rv += r * r;
    }

    if (rv_out) *rv_out = rv;
    return sqrt(rv);  /* Realized volatility (not annualized) */
}

/* ===========================================================
 *  Agent-Based Market Model (Simple)
 * =========================================================== */

void eco_agent_market_price(EcoRNG *rng, double *prices, int T,
                            double P0, double P_fair, double a, double b,
                            double sigma_n) {
    /* Simple agent-based price model.
     *
     * P_{t+1} = P_t + a*(P_fair - P_t) + b*(P_t - P_{t-1}) + epsilon_t
     *
     * where:
     *   - a*(P_fair - P_t): fundamentalists push toward fair value
     *   - b*(P_t - P_{t-1}): chartists create momentum (if b > 0)
     *   - epsilon_t ~ N(0, sigma_n^2): random noise
     *
     * This is a simple two-agent-type model that captures
     * both mean reversion (fundamentalists) and trend following
     * (chartists). The interplay between the two forces can
     * produce rich dynamics including bubbles and crashes.
     *
     * For b > 1 (strong momentum), the price can deviate
     * significantly from fundamental value, creating bubbles.
     *
     * Reference: Lux & Marchesi, "Volatility Clustering in
     *   Financial Markets: A Microsimulation of Interacting
     *   Agents", Int. J. Theoretical and Applied Finance (2000)
     *   Also: Farmer & Joshi, J. Econ. Behavior & Org. (2002)
     *
     * Complexity: O(T)
     */
    if (T < 2) return;

    prices[0] = P0;
    if (T >= 2) {
        prices[1] = P0 + a * (P_fair - P0) + sigma_n * eco_rng_gaussian(rng);
    }

    for (int t = 1; t < T - 1; t++) {
        double fundamental_force = a * (P_fair - prices[t]);
        double chartist_force = b * (prices[t] - prices[t - 1]);
        double noise = sigma_n * eco_rng_gaussian(rng);
        prices[t + 1] = prices[t] + fundamental_force + chartist_force + noise;
    }
}

/* ===========================================================
 *  Multi-Agent Order-Driven Market
 * =========================================================== */

void eco_multi_agent_market(EcoRNG *rng, double *prices, double *returns,
                            int T, int N_fund, int N_chart, int N_noise,
                            double P_fair, double lambda) {
    /* Multi-agent order-driven market simulation.
     *
     * Three agent types:
     *   - Fundamentalists: demand = k_fund * (P_fair - P_t) / P_t
     *     They buy when price is below fair value, sell when above.
     *
     *   - Chartists (trend followers): demand = k_chart * (P_t - P_{t-1}) / P_t
     *     They buy during uptrends, sell during downtrends.
     *
     *   - Noise traders: demand = normal(0, sigma_noise)
     *     They trade randomly, providing liquidity.
     *
     * Price update via linear price impact (Kyle model):
     *   P_{t+1} = P_t * (1 + lambda * total_demand)
     *
     * where total_demand is the sum of all agents' demands.
     *
     * Key emergent properties:
     *   - Excess volatility (beyond fundamental news)
     *   - Fat-tailed return distributions
     *   - Volatility clustering when agent populations are dynamic
     *
     * Reference: Cont & Bouchaud, "Herd Behavior and Aggregate
     *   Fluctuations in Financial Markets", Macroeconomic
     *   Dynamics 4, 170-196 (2000)
     *
     * Complexity: O(T * (N_fund + N_chart + N_noise))
     */
    if (T < 2) return;

    int N_total = N_fund + N_chart + N_noise;
    if (N_total == 0) return;

    /* Agent sensitivity parameters */
    double k_fund = 1.0;   /* Fundamentalist sensitivity */
    double k_chart = 0.5;  /* Chartist sensitivity */
    double sigma_noise = 0.1; /* Noise trader demand std */

    prices[0] = P_fair;  /* Start at fair value */

    for (int t = 0; t < T - 1; t++) {
        double total_demand = 0.0;

        /* Fundamentalists: each uses a noisy estimate of fair value */
        for (int i = 0; i < N_fund; i++) {
            double P_fair_est = P_fair * (1.0 + 0.02 * eco_rng_gaussian(rng));
            double demand = k_fund * (P_fair_est - prices[t]) / prices[t];
            total_demand += demand;
        }

        /* Chartists: respond to recent price trend */
        for (int i = 0; i < N_chart; i++) {
            double trend;
            if (t > 0) {
                trend = (prices[t] - prices[t - 1]) / prices[t];
            } else {
                trend = 0.0;
            }
            /* Individual chartist sensitivity varies */
            double k_indiv = k_chart * (0.5 + eco_rng_uniform(rng));
            double demand = k_indiv * trend;
            total_demand += demand;
        }

        /* Noise traders */
        for (int i = 0; i < N_noise; i++) {
            total_demand += sigma_noise * eco_rng_gaussian(rng);
        }

        /* Price update via linear price impact */
        prices[t + 1] = prices[t] * (1.0 + lambda * total_demand / (double)N_total);

        /* Prevent negative prices */
        if (prices[t + 1] <= 0.0) {
            prices[t + 1] = prices[t] * 0.99;
        }
    }

    /* Compute log-returns */
    if (returns) {
        for (int t = 0; t < T - 1; t++) {
            returns[t] = log(prices[t + 1] / prices[t]);
        }
    }
}

/* ===========================================================
 *  Minimum Variance Portfolio (Markowitz 1952)
 * =========================================================== */

double eco_min_variance_portfolio(const double *cov_matrix, int N,
                                  double *weights) {
    /* Compute minimum variance portfolio weights.
     *
     * Problem (Markowitz 1952):
     *   minimize    w^T * Sigma * w
     *   subject to  sum_i w_i = 1
     *               w_i >= 0  (no short selling)
     *
     * where Sigma is the N x N covariance matrix of asset returns.
     *
     * Solution via gradient projection:
     *   1. Initialize w_i = 1/N (equal weight)
     *   2. Compute gradient: g = Sigma * w
     *   3. Project onto feasible set (simplex)
     *   4. Line search along projected gradient
     *   5. Repeat until convergence
     *
     * The minimum variance portfolio is the leftmost point on
     * the efficient frontier. It has special significance as
     * the only portfolio on the frontier that does not require
     * expected return estimates (which are notoriously noisy).
     *
     * Reference: Markowitz, "Portfolio Selection",
     *   Journal of Finance 7(1), 77-91 (1952)
     *   (Nobel Prize in Economics 1990)
     *
     * Complexity: O(iterations * N^2)
     */
    if (N <= 0 || !cov_matrix || !weights) return 0.0;

    /* Initialize equal weights */
    double invN = 1.0 / (double)N;
    for (int i = 0; i < N; i++) {
        weights[i] = invN;
    }

    double *gw = (double *)malloc(N * sizeof(double));
    double *dir = (double *)malloc(N * sizeof(double));
    if (!gw || !dir) {
        free(gw); free(dir);
        /* Return variance of equal-weight portfolio */
        double var = 0.0;
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) {
                var += invN * invN * cov_matrix[i * N + j];
            }
        }
        return var;
    }

    const int max_iter = 1000;
    const double tol = 1e-8;
    double step_size = 0.01;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute gradient: g = 2 * Sigma * w */
        for (int i = 0; i < N; i++) {
            gw[i] = 0.0;
            for (int j = 0; j < N; j++) {
                gw[i] += 2.0 * cov_matrix[i * N + j] * weights[j];
            }
        }

        /* Compute projected gradient direction.
         * For simplex constraints, we identify active set
         * and move along the projected gradient. */

        /* Simple projection: move along negative gradient,
         * then project onto simplex */
        for (int i = 0; i < N; i++) {
            dir[i] = -step_size * gw[i];
        }

        /* Take step */
        double *w_new = (double *)malloc(N * sizeof(double));
        if (!w_new) { free(gw); free(dir); break; }

        for (int i = 0; i < N; i++) {
            w_new[i] = weights[i] + dir[i];
            if (w_new[i] < 0.0) w_new[i] = 0.0;
        }

        /* Project onto unit simplex (sum = 1, w_i >= 0) */
        double sum_w = 0.0;
        for (int i = 0; i < N; i++) sum_w += w_new[i];

        if (sum_w > 0.0) {
            for (int i = 0; i < N; i++) w_new[i] /= sum_w;
        } else {
            /* All zeros: revert to equal weights */
            for (int i = 0; i < N; i++) w_new[i] = invN;
        }

        /* Check convergence */
        double max_change = 0.0;
        for (int i = 0; i < N; i++) {
            double change = fabs(w_new[i] - weights[i]);
            if (change > max_change) max_change = change;
        }

        memcpy(weights, w_new, N * sizeof(double));
        free(w_new);

        if (max_change < tol) break;

        /* Adaptive step size: decrease over time */
        step_size *= 0.995;
    }

    /* Compute portfolio variance: sigma_p^2 = w^T * Sigma * w */
    double var_p = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            var_p += weights[i] * weights[j] * cov_matrix[i * N + j];
        }
    }

    free(gw);
    free(dir);
    return var_p;
}
