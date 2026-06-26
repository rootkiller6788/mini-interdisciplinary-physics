/**
 * garch.c ? GARCH Volatility Models for Financial Time Series
 *
 * Implements:
 *   - GARCH(1,1) simulation
 *   - GARCH(1,1) log-likelihood computation
 *   - MLE fitting via simplex (Nelder-Mead) search
 *   - News impact curve
 *   - Multi-step volatility forecast
 *   - Value-at-Risk from GARCH volatility
 *
 * Knowledge points:
 *   L1: GARCH(p,q) definition, conditional heteroskedasticity
 *   L2: Volatility clustering, leverage effect
 *   L3: MLE for GARCH, recursive sigma computation
 *   L4: Volatility persistence (alpha+beta)
 *   L5: Simplex optimization, recursive filtering
 *   L6: GARCH(1,1) as canonical volatility model
 *   L7: Value-at-Risk computation from dynamic volatility
 */

#include "econophysics.h"

/* ===========================================================
 *  GARCH(1,1) Simulation
 * =========================================================== */

void eco_garch11_simulate(EcoRNG *rng, double *returns, double *sigma2,
                          int T, double omega, double alpha, double beta) {
    /* Simulate GARCH(1,1) process (Bollerslev 1986).
     *
     * Model equations:
     *   r_t = sigma_t * Z_t,     Z_t ~ N(0,1) i.i.d.
     *   sigma_t^2 = omega + alpha * r_{t-1}^2 + beta * sigma_{t-1}^2
     *
     * Constraints for covariance stationarity:
     *   omega > 0, alpha >= 0, beta >= 0, alpha + beta < 1
     *
     * Under these conditions, the unconditional variance exists:
     *   sigma_uncond^2 = omega / (1 - alpha - beta)
     *
     * The GARCH model captures key stylized facts of financial returns:
     *   - Volatility clustering (large returns -> large future vol)
     *   - Fat-tailed unconditional distribution
     *   - Slow decay of autocorrelation in squared returns
     *
     * Engle (1982) introduced ARCH; Bollerslev (1986) generalized to GARCH.
     * Engle won the 2003 Nobel Prize in Economics for this work.
     *
     * Reference: Bollerslev, "Generalized Autoregressive Conditional
     *   Heteroskedasticity", J. Econometrics 31, 307-327 (1986)
     *
     * Complexity: O(T)
     */
    if (omega <= 0.0 || alpha < 0.0 || beta < 0.0 || alpha + beta >= 1.0) {
        /* Degenerate case: simulate uncorrelated noise */
        for (int t = 0; t < T; t++) {
            returns[t] = sqrt(omega) * eco_rng_gaussian(rng);
            if (sigma2) sigma2[t] = omega;
        }
        return;
    }

    /* Initialize with unconditional variance */
    double sigma2_uncond = omega / (1.0 - alpha - beta);
    double sig2 = sigma2_uncond;

    for (int t = 0; t < T; t++) {
        if (sigma2) sigma2[t] = sig2;
        double sigma_t = sqrt(sig2);
        returns[t] = sigma_t * eco_rng_gaussian(rng);

        /* Update for next period */
        sig2 = omega + alpha * returns[t] * returns[t] + beta * sig2;
    }
}

/* ===========================================================
 *  GARCH(1,1) Log-Likelihood
 * =========================================================== */

double eco_garch11_loglik(const double *returns, int T,
                          double omega, double alpha, double beta) {
    /* Log-likelihood of GARCH(1,1) under Gaussian innovations.
     *
     * L(theta) = sum_{t=0}^{T-1} l_t   where
     *   l_t = -1/2 * [log(2*pi) + log(sigma_t^2) + r_t^2/sigma_t^2]
     *
     * where sigma_t^2 = omega + alpha*r_{t-1}^2 + beta*sigma_{t-1}^2
     *
     * The first observation (t=0) uses the unconditional variance:
     *   sigma_0^2 = omega / (1 - alpha - beta)
     *
     * Key properties:
     *   - Requires alpha + beta < 1 for initialization
     *   - The likelihood surface may have multiple local optima
     *   - Typical financial data gives alpha ~ 0.05-0.1, beta ~ 0.85-0.9
     *
     * Complexity: O(T)
     */
    if (omega <= 0.0 || alpha < 0.0 || beta < 0.0 || alpha + beta >= 1.0) {
        return -1e308;  /* Invalid parameters */
    }

    if (T < 2) return 0.0;

    /* Initialize with unconditional variance */
    double sigma2_uncond = omega / (1.0 - alpha - beta);
    double sig2 = sigma2_uncond;

    double logL = -0.5 * T * log(2.0 * ECO_PI);

    for (int t = 0; t < T; t++) {
        logL += -0.5 * (log(sig2) + returns[t] * returns[t] / sig2);

        /* Update variance for next period */
        sig2 = omega + alpha * returns[t] * returns[t] + beta * sig2;
        if (sig2 <= 1e-15) sig2 = 1e-15;  /* Prevent log(0) */
    }

    return logL;
}

/* ===========================================================
 *  GARCH(1,1) MLE Fitting (Simplex / Nelder-Mead)
 * =========================================================== */

/* Negative log-likelihood wrapper for optimization */
static double neg_loglik(const double *returns, int T,
                         double omega, double alpha, double beta) {
    return -eco_garch11_loglik(returns, T, omega, alpha, beta);
}

int eco_garch11_fit(const double *returns, int T,
                    double *omega_out, double *alpha_out,
                    double *beta_out, double *loglik_out) {
    /* Fit GARCH(1,1) parameters via constrained Nelder-Mead simplex.
     *
     * Search space constraints:
     *   omega > 0, alpha >= 0, beta >= 0, alpha + beta < 1
     *
     * The simplex method (Nelder & Mead 1965) is a derivative-free
     * optimization algorithm that works by reflecting, expanding,
     * contracting, and shrinking a simplex of n+1 points.
     *
     * For the 3-parameter GARCH(1,1) model, the simplex has 4 points.
     *
     * Typical convergence: 50-200 iterations for financial data.
     *
     * Reference: Nelder & Mead, "A Simplex Method for Function
     *   Minimization", Computer Journal 7, 308-313 (1965)
     *
     * Complexity: O(iterations * T)
     */
    if (T < 10) return -1;

    /* Initialize with plausible starting values for daily returns */
    double var_returns = 0.0;
    {
        double mean_r = 0.0;
        for (int t = 0; t < T; t++) mean_r += returns[t];
        mean_r /= (double)T;
        for (int t = 0; t < T; t++) {
            double dev = returns[t] - mean_r;
            var_returns += dev * dev;
        }
        var_returns /= (double)T;
    }

    /* Initial guess: omega ~ var*(1-alpha-beta), alpha ~ 0.05, beta ~ 0.90 */
    double omega0 = var_returns * 0.05;
    double alpha0 = 0.05;
    double beta0 = 0.90;

    if (alpha0 + beta0 >= 1.0) beta0 = 0.90 - alpha0;

    /* Simplex: 4 points (simplex in 3D) */
    double simplex[4][3];
    double fvals[4];

    /* Point 0: initial guess */
    simplex[0][0] = omega0;
    simplex[0][1] = alpha0;
    simplex[0][2] = beta0;
    fvals[0] = neg_loglik(returns, T, simplex[0][0], simplex[0][1], simplex[0][2]);

    /* Points 1-3: perturb along each axis */
    double delta = 0.1;
    for (int i = 1; i < 4; i++) {
        simplex[i][0] = (i == 1) ? omega0 * (1.0 + delta) : omega0;
        simplex[i][1] = (i == 2) ? alpha0 + delta * 0.1 : alpha0;
        simplex[i][2] = (i == 3) ? beta0 - delta * 0.1 : beta0;

        /* Ensure constraints */
        if (simplex[i][0] <= 1e-8) simplex[i][0] = 1e-6;
        if (simplex[i][1] < 0.0) simplex[i][1] = 0.01;
        if (simplex[i][2] < 0.0) simplex[i][2] = 0.01;
        if (simplex[i][1] + simplex[i][2] >= 0.999) {
            simplex[i][1] = 0.05;
            simplex[i][2] = 0.90;
        }

        fvals[i] = neg_loglik(returns, T,
                              simplex[i][0], simplex[i][1], simplex[i][2]);
    }

    /* Nelder-Mead iteration */
    const int max_iter = 500;
    const double ftol = 1e-6;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Sort simplex by function value (ascending) */
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                if (fvals[j] < fvals[i]) {
                    double tf = fvals[i]; fvals[i] = fvals[j]; fvals[j] = tf;
                    for (int k = 0; k < 3; k++) {
                        double tx = simplex[i][k];
                        simplex[i][k] = simplex[j][k];
                        simplex[j][k] = tx;
                    }
                }
            }
        }

        /* Convergence check */
        double range = fabs(fvals[3] - fvals[0]);
        if (range < ftol * (1.0 + fabs(fvals[0]))) break;

        /* Centroid of best n points (excluding worst) */
        double cent[3] = {0, 0, 0};
        for (int i = 0; i < 3; i++) {
            for (int k = 0; k < 3; k++) cent[k] += simplex[i][k];
            cent[0] /= 3.0;
            cent[1] /= 3.0;
            cent[2] /= 3.0;
        }

        /* Reflection */
        double refl[3];
        for (int k = 0; k < 3; k++)
            refl[k] = cent[k] + 1.0 * (cent[k] - simplex[3][k]);

        /* Constrain */
        if (refl[0] < 1e-8) refl[0] = 1e-6;
        if (refl[1] < 0.0) refl[1] = 0.0;
        if (refl[2] < 0.0) refl[2] = 0.0;
        if (refl[1] + refl[2] >= 0.999) {
            refl[1] *= 0.9;
            refl[2] *= 0.9;
        }

        double f_refl = neg_loglik(returns, T, refl[0], refl[1], refl[2]);

        if (f_refl < fvals[2]) {
            /* Replace worst */
            for (int k = 0; k < 3; k++) simplex[3][k] = refl[k];
            fvals[3] = f_refl;

            /* Expansion */
            if (f_refl < fvals[0]) {
                double expn[3];
                for (int k = 0; k < 3; k++)
                    expn[k] = cent[k] + 2.0 * (refl[k] - cent[k]);

                if (expn[0] > 1e-8 && expn[1] >= 0 && expn[2] >= 0
                    && expn[1] + expn[2] < 1.0) {
                    double f_exp = neg_loglik(returns, T, expn[0], expn[1], expn[2]);
                    if (f_exp < f_refl) {
                        for (int k = 0; k < 3; k++) simplex[3][k] = expn[k];
                        fvals[3] = f_exp;
                    }
                }
            }
        } else {
            /* Contraction */
            double contr[3];
            for (int k = 0; k < 3; k++)
                contr[k] = cent[k] + 0.5 * (simplex[3][k] - cent[k]);

            if (contr[0] < 1e-8) contr[0] = 1e-6;
            if (contr[1] < 0.0) contr[1] = 0.0;
            if (contr[2] < 0.0) contr[2] = 0.0;
            if (contr[1] + contr[2] >= 0.999) {
                contr[1] *= 0.9;
                contr[2] *= 0.9;
            }

            double f_contr = neg_loglik(returns, T, contr[0], contr[1], contr[2]);

            if (f_contr < fvals[3]) {
                for (int k = 0; k < 3; k++) simplex[3][k] = contr[k];
                fvals[3] = f_contr;
            } else {
                /* Shrink toward best point */
                for (int i = 1; i < 4; i++) {
                    for (int k = 0; k < 3; k++)
                        simplex[i][k] = 0.5 * (simplex[i][k] + simplex[0][k]);
                    fvals[i] = neg_loglik(returns, T,
                                          simplex[i][0], simplex[i][1], simplex[i][2]);
                }
            }
        }
    }

    /* Return best point */
    *omega_out = simplex[0][0];
    *alpha_out = simplex[0][1];
    *beta_out = simplex[0][2];
    *loglik_out = -fvals[0];

    return 0;
}

/* ===========================================================
 *  News Impact Curve
 * =========================================================== */

double eco_garch_news_impact(double r_prev, double omega, double alpha,
                             double beta, double sigma_uncond) {
    /* News impact curve (Engle & Ng 1993).
     *
     * f(r_{t-1}) = omega + alpha * r_{t-1}^2 + beta * sigma_uncond^2
     *
     * Shows how the current return shock affects next-period
     * conditional variance, assuming sigma_{t-1}^2 at its
     * unconditional level.
     *
     * For the standard GARCH, the news impact curve is symmetric
     * in r (only r^2 matters). In EGARCH/GJR-GARCH, it becomes
     * asymmetric (negative returns have larger impact).
     *
     * Reference: Engle & Ng, "Measuring and Testing the Impact
     *   of News on Volatility", J. Finance (1993)
     *
     * Complexity: O(1)
     */
    return omega + alpha * r_prev * r_prev + beta * sigma_uncond * sigma_uncond;
}

/* ===========================================================
 *  Volatility Forecasting
 * =========================================================== */

void eco_garch_forecast(double sigma2_t1, double omega, double alpha,
                        double beta, double sigma_uncond, int horizon,
                        double *forecast) {
    /* Multi-step ahead volatility forecast from GARCH(1,1).
     *
     * For horizon h:
     *   E[sigma_{t+h}^2 | F_t] = sigma_uncond^2
     *     + (alpha + beta)^{h-1} * (sigma_{t+1}^2 - sigma_uncond^2)
     *
     * where sigma_uncond^2 = omega / (1 - alpha - beta)
     *
     * Key properties:
     *   - As h -> infinity, forecast converges to unconditional variance
     *   - Half-life of shock: h_half = log(0.5) / log(alpha + beta)
     *   - Typical half-life for daily data: 20-100 days
     *
     * Interpretation: volatility is mean-reverting toward the
     * unconditional level, with persistence measured by alpha+beta.
     *
     * Complexity: O(horizon)
     */
    double sigma_uncond2 = sigma_uncond * sigma_uncond;
    double persistence = alpha + beta;

    forecast[0] = sigma2_t1;

    for (int h = 1; h < horizon; h++) {
        forecast[h] = sigma_uncond2
                      + pow(persistence, (double)h) * (sigma2_t1 - sigma_uncond2);
        if (forecast[h] < 0.0) forecast[h] = 0.0;
    }
}

/* ===========================================================
 *  Value-at-Risk
 * =========================================================== */

double eco_garch_var(double sigma_t, double alpha_conf) {
    /* Value-at-Risk at confidence level alpha_conf.
     *
     * Assuming normally distributed conditional returns:
     *   VaR_{alpha} = sigma_t * Phi^{-1}(alpha)
     *
     * For 95% VaR: alpha_conf = 0.05, VaR = sigma * (-1.645)
     * For 99% VaR: alpha_conf = 0.01, VaR = sigma * (-2.326)
     *
     * Note: This returns the loss (positive value). For a long
     * position, you lose VaR with probability alpha_conf.
     *
     * Limitations: financial returns have fatter tails than normal,
     * so GARCH with normal innovations still underestimates VaR.
     * Extensions: use Student-t or GED innovations.
     *
     * Reference: Jorion, "Value at Risk" (2007)
     *
     * Complexity: O(1)
     */
    double z = eco_normal_quantile(alpha_conf);
    return -sigma_t * z;  /* Positive for loss */
}
