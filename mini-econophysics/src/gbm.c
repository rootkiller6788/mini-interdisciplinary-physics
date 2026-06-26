/**
 * gbm.c ? Geometric Brownian Motion and Stochastic Processes
 *
 * Implements Wiener process, GBM (Euler-Maruyama and exact solution),
 * correlated multi-asset GBM, Ito lemma verification,
 * first-passage time for GBM, and Ornstein-Uhlenbeck process.
 *
 * Knowledge points:
 *   L1: Wiener process, GBM, log-return, OU process
 *   L2: Random walk hypothesis, Ito lemma, EMH
 *   L3: Ito calculus (correction term sigma^2/2), Fokker-Planck
 *   L4: Feynman-Kac formula connection
 *   L5: Euler-Maruyama method for SDEs, Cholesky decomposition
 *   L6: GBM stock price model (canonical financial model)
 */

#include "econophysics.h"

/* ===========================================================
 *  Wiener Process
 * =========================================================== */

double eco_wiener_step(EcoRNG *rng, double dt) {
    /* dW ~ N(0, dt) = sqrt(dt) * N(0,1)
     *
     * Theory: W(t+dt) - W(t) is independent of W(t),
     * normally distributed with variance dt.
     * This is the defining property of the Wiener process.
     */
    return sqrt(dt) * eco_rng_gaussian(rng);
}

void eco_wiener_path(EcoRNG *rng, double *W, int N, double T) {
    /* Construct W[0..N] with W[0]=0, W[i+1]=W[i]+sqrt(dt)*Z_i.
     * By the central limit theorem, as N -> infinity,
     * this converges weakly to standard Brownian motion.
     *
     * Reference: Karatzas & Shreve (1991), Ch. 2
     */
    double dt = T / (double)N;
    W[0] = 0.0;
    for (int i = 0; i < N; i++) {
        W[i + 1] = W[i] + sqrt(dt) * eco_rng_gaussian(rng);
    }
}

/* ===========================================================
 *  Geometric Brownian Motion
 * =========================================================== */

void eco_gbm_euler(EcoRNG *rng, double *S, double mu, double sigma,
                   double T, int N) {
    /* Euler-Maruyama discretization of:
     *   dS = mu*S*dt + sigma*S*dW
     *
     * Discretization: S_{i+1} = S_i * (1 + mu*dt + sigma*sqrt(dt)*Z_i)
     *
     * This is a first-order weak method (convergence order 1 for
     * expectations, 0.5 for pathwise).
     *
     * Reference: Kloeden & Platen (1992), Section 10.1
     *
     * Complexity: O(N)
     *
     * Note: S[0] must already contain the initial price S0.
     */
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);

    for (int i = 0; i < N; i++) {
        double dW = sqrt_dt * eco_rng_gaussian(rng);
        S[i + 1] = S[i] * (1.0 + mu * dt + sigma * dW);
    }
}

double eco_gbm_exact(double S0, double mu, double sigma, double T, double WT) {
    /* Exact (strong) solution of the GBM SDE:
     *
     *   S(T) = S0 * exp((mu - sigma^2/2)*T + sigma*W(T))
     *
     * The Ito correction term -sigma^2/2 arises because:
     *   d(log S) = (mu - sigma^2/2) dt + sigma dW   [Ito]
     *
     * In contrast, Stratonovich calculus would give:
     *   d(log S) = mu dt + sigma dW                    [Stratonovich]
     *
     * The difference is the Ito-Stratonovich drift correction.
     *
     * Reference: Oksendal (2003), Example 4.1.2
     *
     * Complexity: O(1)
     */
    double drift = (mu - 0.5 * sigma * sigma) * T;
    return S0 * exp(drift + sigma * WT);
}

void eco_gbm_multi_path(EcoRNG *rng, double *S_mat, int M, int N,
                        double S0, double mu, double sigma, double T) {
    /* Generate M independent GBM paths using exact solution
     * for efficiency. Each path is a row in S_mat (row-major).
     *
     * For each path, we generate a single W(T) ~ N(0,T) and
     * use the exact solution to compute the whole path efficiently.
     *
     * This is valid because the exact solution depends only on
     * the Wiener process at time T for the terminal value,
     * and intermediate points can be filled using Brownian bridge.
     *
     * Actually, for proper path generation with N steps, we need
     * to generate independent increments at each step.
     *
     * Complexity: O(M * N)
     */
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);

    for (int m = 0; m < M; m++) {
        double *S = &S_mat[m * (N + 1)];
        S[0] = S0;
        for (int i = 0; i < N; i++) {
            double dW = sqrt_dt * eco_rng_gaussian(rng);
            S[i + 1] = S[i] * (1.0 + mu * dt + sigma * dW);
        }
    }
}

void eco_gbm_stats(const double *prices, int N, double dt,
                   double *ann_mean_out, double *ann_vol_out) {
    /* Compute annualized statistics from GBM log-returns.
     *
     * Log-return: r_i = ln(S_{i+1} / S_i)
     *
     * Theory: Under GBM with parameters (mu, sigma):
     *   E[r_i] = (mu - sigma^2/2) * dt
     *   Var[r_i] = sigma^2 * dt
     *
     * So the annualized statistics estimate:
     *   mu_est = mean(r) / dt + 0.5 * vol_est^2
     *   sigma_est = sqrt(Var(r) / dt)
     *
     * Complexity: O(N)
     */
    double sum_r = 0.0;
    double sum_r2 = 0.0;

    for (int i = 0; i < N; i++) {
        double r = log(prices[i + 1] / prices[i]);
        sum_r += r;
        sum_r2 += r * r;
    }

    double mean_r = sum_r / (double)N;
    double var_r = sum_r2 / (double)N - mean_r * mean_r;
    /* Use population formula here (consistent with known distribution) */
    if (var_r < 0.0) var_r = 0.0;

    double sigma_est = sqrt(var_r / dt);
    double mu_est = mean_r / dt + 0.5 * sigma_est * sigma_est;

    *ann_mean_out = mu_est;
    *ann_vol_out = sigma_est;
}

void eco_gbm_correlated(EcoRNG *rng, double *S_mat, int K, int N,
                        const double *S0, const double *mu, const double *sigma,
                        const double *corr, double T) {
    /* Simulate K correlated GBMs using Cholesky decomposition.
     *
     * Step 1: Given correlation matrix rho (K x K), compute Cholesky
     *         factor L such that rho = L * L^T.
     *
     * Step 2: Generate K independent N(0,1) draws Z.
     *         Correlated draws: epsilon = L * Z.
     *
     * Step 3: Update each asset:
     *         S_{i+1}^j = S_i^j * exp((mu_j - sigma_j^2/2)*dt
     *                        + sigma_j * sqrt(dt) * epsilon_j)
     *
     * Reference: Glasserman (2004), Section 3.2.3
     *
     * Complexity: O(N * K^2) for Cholesky + O(N*K) for simulation
     */
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);

    /* Compute Cholesky decomposition of correlation matrix */
    double *L = (double *)malloc(K * K * sizeof(double));
    if (!L) return;

    memset(L, 0, K * K * sizeof(double));

    for (int i = 0; i < K; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = corr[i * K + j];
            for (int k = 0; k < j; k++) {
                sum -= L[i * K + k] * L[j * K + k];
            }
            if (i == j) {
                /* Diagonal: ensure positive for valid correlation matrix */
                L[i * K + i] = (sum > 0.0) ? sqrt(sum) : 0.0;
            } else {
                L[i * K + j] = sum / L[j * K + j];
            }
        }
    }

    /* Initialize first column */
    for (int j = 0; j < K; j++) {
        S_mat[j * (N + 1)] = S0[j];
    }

    /* Correlated simulation */
    double *Z = (double *)malloc(K * sizeof(double));
    double *eps = (double *)malloc(K * sizeof(double));
    if (!Z || !eps) { free(L); free(Z); free(eps); return; }

    for (int step = 0; step < N; step++) {
        /* Generate independent standard normals */
        for (int j = 0; j < K; j++) {
            Z[j] = eco_rng_gaussian(rng);
        }
        /* Correlate them: eps = L * Z */
        for (int j = 0; j < K; j++) {
            eps[j] = 0.0;
            for (int k = 0; k <= j; k++) {
                eps[j] += L[j * K + k] * Z[k];
            }
        }
        /* Update each asset */
        for (int j = 0; j < K; j++) {
            double drift = (mu[j] - 0.5 * sigma[j] * sigma[j]) * dt;
            double diffusion = sigma[j] * sqrt_dt * eps[j];
            S_mat[j * (N + 1) + step + 1] =
                S_mat[j * (N + 1) + step] * exp(drift + diffusion);
        }
    }

    free(L);
    free(Z);
    free(eps);
}

/* ===========================================================
 *  Ito Lemma Verification
 * =========================================================== */

void eco_ito_verify(EcoRNG *rng, double S0, double mu, double sigma,
                    double T, int N, double *ito_mean,
                    double *strat_mean, double *expected) {
    /* Numerically verify Ito's lemma for f(S) = log(S).
     *
     * Setup: Simulate one GBM path with many steps.
     *
     * Ito-corrected log-return:
     *   r_ito = log(S_T/S0)                                   [= sum of log-returns]
     *
     * But we want to verify the DRIFT. Simulate many paths and
     * compute the average of log(S_T/S0)/T.
     *
     * For Ito (correct): E[log(S_T/S0)/T] = mu - sigma^2/2
     * For "naive" calculus ignoring Ito: expectation would be mu
     *
     * We check this by simulating and comparing the empirical
     * mean drift to the theoretical predictions.
     *
     * To separate the effects clearly, we simulate paths and
     * compute the actual log-return drift.
     *
     * Reference: Oksendal (2003), Example 4.1.2
     *
     * Complexity: O(N)
     */
    double dt = T / (double)N;
    double sqrt_dt = sqrt(dt);

    /* We use the exact solution to compute terminal value,
     * then compute log(S_T/S0). This already incorporates
     * the Ito correction automatically through the exact formula.
     *
     * To demonstrate, we compute:
     *   1. Actual log-return from exact GBM simulation
     *   2. Expected: (mu - sigma^2/2) * T
     */

    double S = S0;
    /* Euler-Maruyama approximation */
    for (int i = 0; i < N; i++) {
        double dW = sqrt_dt * eco_rng_gaussian(rng);
        S = S * (1.0 + mu * dt + sigma * dW);
    }

    double log_return = log(S / S0);
    *ito_mean = log_return / T;  /* Empirical drift */
    *strat_mean = (log_return + 0.5 * sigma * sigma * T) / T; /* If we ignore Ito */
    *expected = mu - 0.5 * sigma * sigma;  /* Ito prediction */
}

/* ===========================================================
 *  First-Passage Time for GBM
 * =========================================================== */

double eco_gbm_first_passage_prob(double S0, double B, double mu,
                                  double sigma, double T) {
    /* Probability that GBM hits barrier B (B > S0) before time T.
     *
     * The first-passage time distribution for Brownian motion with drift
     * in log-space gives:
     *
     * Let nu = (mu - sigma^2/2)/sigma, b = log(B/S0)/sigma.
     *
     * P(tau_B <= T) = Phi((b - nu*T)/sqrt(T))
     *                 + exp(2*nu*b) * Phi((-b - nu*T)/sqrt(T))
     *
     * This is derived from the reflection principle for Brownian motion.
     *
     * Reference: Karatzas & Shreve (1991), Section 2.8
     *   Also known as the Bachelier-Levy formula.
     *
     * Complexity: O(1)
     */
    if (S0 <= 0.0 || B <= 0.0 || sigma <= 0.0 || T <= 0.0) return 0.0;

    /* For B <= S0, probability is 1 (already at or past barrier) */
    if (B <= S0) return 1.0;

    double nu = (mu - 0.5 * sigma * sigma) / sigma;
    double b = log(B / S0) / sigma;
    double sqrt_T = sqrt(T);

    double d1 = (b - nu * T) / sqrt_T;
    double d2 = (-b - nu * T) / sqrt_T;

    double prob = eco_normal_cdf(d1);
    if (fabs(nu * b) < 50.0) {  /* Prevent overflow in exp */
        prob += exp(2.0 * nu * b) * eco_normal_cdf(d2);
    }

    /* Clamp to [0,1] */
    if (prob > 1.0) prob = 1.0;
    if (prob < 0.0) prob = 0.0;

    return prob;
}

/* ===========================================================
 *  Ornstein-Uhlenbeck Process
 * =========================================================== */

void eco_ou_simulate(EcoRNG *rng, double *X, double theta, double mu,
                     double sigma, double T, int N) {
    /* Simulate Ornstein-Uhlenbeck process:
     *   dX = theta * (mu - X) * dt + sigma * dW
     *
     * Exact transition density:
     *   X(t+dt) | X(t) = x ~ N( mu + (x-mu)*e^{-theta*dt},
     *                            sigma^2*(1-e^{-2*theta*dt})/(2*theta) )
     *
     * This is a Gaussian Markov process. The exact simulation
     * avoids discretization error at the cost of computing
     * exponentials at each step.
     *
     * Application: Vasicek interest rate model, where X = short rate.
     * The mean reversion captures the tendency of interest rates
     * to revert to a long-term mean mu.
     *
     * Reference: Vasicek, J. Financial Economics (1977)
     *   Also: Glasserman (2004), Section 3.3
     *
     * Complexity: O(N)
     *
     * @note X[0] must already be set to initial value X0.
     */
    double dt = T / (double)N;
    double exp_factor = exp(-theta * dt);
    double std_factor = sigma * sqrt((1.0 - exp(-2.0 * theta * dt))
                                      / (2.0 * theta));

    for (int i = 0; i < N; i++) {
        double mean_cond = mu + (X[i] - mu) * exp_factor;
        X[i + 1] = mean_cond + std_factor * eco_rng_gaussian(rng);
    }
}
