# Knowledge Graph — mini-econophysics

## L1: Definitions (Complete)

| # | Concept | C Struct/Function | Lean Definition |
|---|---------|-------------------|-----------------|
| 1 | Wiener process dW ~ N(0,dt) | eco_wiener_step() | — |
| 2 | Geometric Brownian Motion | eco_gbm_euler(), EcoRNG | Asset |
| 3 | Log-return r_t = ln(S_t/S_{t-1}) | eco_gbm_stats() | — |
| 4 | Ornstein-Uhlenbeck process | eco_ou_simulate() | — |
| 5 | European call/put payoff | eco_bs_call/put_price() | — |
| 6 | Black-Scholes PDE | eco_bs_* (all Greeks) | — |
| 7 | Pareto distribution | eco_pareto_pdf/cdf/quantile() | ParetoDist |
| 8 | Hurst exponent H ∈ (0,1) | eco_hurst_rs/dfa/variance() | — |
| 9 | GARCH(p,q) | eco_garch11_simulate() | GARCHParams |
| 10 | Wishart matrix | eco_wishart_generate() | — |
| 11 | Marcenko-Pastur distribution | eco_marcenko_pastur_density() | — |
| 12 | Bid-ask spread | eco_roll_spread() | — |
| 13 | Kyle's lambda (price impact) | eco_kyle_lambda() | — |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Random walk hypothesis | GBM simulation + stats in gbm.c |
| 2 | Ito lemma (correction term) | eco_ito_verify() in gbm.c |
| 3 | Efficient Market Hypothesis | R/S + DFA Hurst test in hurst.c |
| 4 | No-arbitrage pricing | Put-call parity check in options.c |
| 5 | Risk-neutral valuation | Monte Carlo with drift=r in options.c |
| 6 | Scaling laws in finance | Power law MLE + log-log fit in powerlaw.c |
| 7 | Volatility clustering | GARCH simulation in garch.c |
| 8 | Fat tails in returns | Sample kurtosis in hurst.c |
| 9 | Noise dressing (RMT) | RMT correlation cleaning in mt.c |
| 10 | Long-range dependence | Hurst exponent estimation in hurst.c |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Ito calculus (vs Stratonovich) | eco_ito_verify() — numerical verification |
| 2 | Fokker-Planck equation | Referenced in SDE docs |
| 3 | Cholesky decomposition | eco_gbm_correlated() in gbm.c |
| 4 | Newton-Raphson root finding | eco_implied_vol() in options.c |
| 5 | Maximum Likelihood Estimation | eco_powerlaw_mle(), eco_garch11_fit() |
| 6 | Kolmogorov-Smirnov test | eco_ks_test_powerlaw() |
| 7 | Jacobi eigenvalue algorithm | eco_jacobi_eigen() in mt.c |
| 8 | Marcenko-Pastur limit law | eco_marcenko_pastur_density() |
| 9 | Nelder-Mead simplex optimization | eco_garch11_fit() in garch.c |
| 10 | Wigner semicircle law | eco_wigner_semicircle_density() |

## L4: Fundamental Laws (Complete)

| # | Law/Theorem | Verification |
|---|-------------|-------------|
| 1 | Black-Scholes-Merton formula | eco_bs_call/put_price() + test_bs_call_price |
| 2 | Put-Call parity | eco_put_call_parity_check() + test assertion |
| 3 | Feynman-Kac formula | Referenced in BS derivation |
| 4 | Ito's lemma (drift correction) | eco_ito_verify() numerical check |
| 5 | Central Limit Theorem | Gaussian RNG used throughout |
| 6 | Marcenko-Pastur theorem | eco_marcenko_pastur_bounds() |
| 7 | Zipf's law (rank-frequency) | eco_zipf_generate() |
| 8 | Pareto principle (80-20 rule) | eco_pareto_pdf/cdf(), Gini coefficient |
| 9 | GARCH stationarity (alpha+beta<1) | eco_garch11_simulate() constraint |
| 10 | Roll (1984) bid-ask model | eco_roll_spread() |

## L5: Computational Methods (Complete)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Box-Muller transform | eco_rng_gaussian() |
| 2 | Euler-Maruyama method | eco_gbm_euler() |
| 3 | Cox-Ross-Rubinstein binomial tree | eco_binomial_call/put/american_put() |
| 4 | Monte Carlo integration | eco_monte_carlo_call/put() |
| 5 | R/S analysis | eco_hurst_rs() |
| 6 | Detrended Fluctuation Analysis | eco_hurst_dfa() |
| 7 | Variance-time method | eco_hurst_variance() |
| 8 | Jacobi eigenvalue decomposition | eco_jacobi_eigen() |
| 9 | RMT correlation cleaning | eco_rmt_clean_correlation() |
| 10 | GARCH MLE fitting (simplex) | eco_garch11_fit() |
| 11 | Gradient projection for portfolio opt | eco_min_variance_portfolio() |
| 12 | Spectral fBM synthesis | eco_fbm_generate() |

## L6: Canonical Systems (Complete)

| # | System | Implementation |
|---|--------|---------------|
| 1 | Black-Scholes stock-option model | eco_bs_* all functions |
| 2 | GBM stock price model | eco_gbm_exact/multi_path() |
| 3 | GARCH(1,1) volatility model | eco_garch11_* functions |
| 4 | Pareto wealth distribution | eco_pareto_*, Gini, Lorenz |
| 5 | Random matrix null hypothesis | eco_marcenko_pastur_* |
| 6 | Roll bid-ask bounce | eco_roll_spread() |

## L7: Applications (Partial+)

| # | Application | Implementation |
|---|------------|---------------|
| 1 | Portfolio risk management (VaR) | eco_garch_var() |
| 2 | Option hedging (Greeks) | eco_bs_delta/gamma/vega/theta/rho() |
| 3 | Financial correlation analysis | RMT cleaning, IPR, level spacing |

## L8: Advanced Topics (Partial+)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Agent-based market models | eco_agent_market_price(), eco_multi_agent_market() |
| 2 | Detrended Fluctuation Analysis | eco_hurst_dfa() |
| 3 | Market microstructure | Roll spread, Kyle lambda, trade signs |
| 4 | RMT-based correlation filtering | eco_rmt_clean_correlation() |

## L9: Research Frontiers (Partial — documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Systemic risk in banking networks | Documented in course-tree |
| 2 | Crypto-asset econophysics | Referenced in gap-report |
| 3 | Quantum finance | Future direction |
