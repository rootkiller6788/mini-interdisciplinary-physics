# Course Tree — mini-econophysics

## Prerequisites

`
mini-econophysics
│
├── Probability Theory
│   ├── Random variables, expectation, variance
│   ├── Normal distribution (CLT)
│   ├── Conditional probability
│   └── Limit theorems
│
├── Stochastic Processes
│   ├── Brownian motion / Wiener process
│   ├── Martingales
│   ├── Markov processes
│   └── Stationarity and ergodicity
│
├── Stochastic Calculus
│   ├── Ito integral and Ito processes
│   ├── Ito's lemma
│   ├── Stochastic differential equations (SDEs)
│   └── Feynman-Kac formula
│
├── Numerical Methods
│   ├── Monte Carlo simulation
│   ├── Root finding (Newton-Raphson)
│   ├── Optimization (simplex/Nelder-Mead)
│   └── Linear algebra (eigenvalue decomposition)
│
├── Statistical Inference
│   ├── Maximum likelihood estimation
│   ├── Hypothesis testing (KS test)
│   └── Bootstrap methods
│
└── Finance Basics
    ├── Time value of money (discounting)
    ├── Options, forwards, futures
    ├── Risk-neutral pricing
    └── Portfolio theory (Markowitz)
`

## Dependency Graph (What this module provides)

`
mini-econophysics
│
├── gbm.c ────────────── Stochastic models for asset prices
│   ├── eco_wiener_step/path
│   ├── eco_gbm_euler/exact/multi_path
│   ├── eco_gbm_correlated (Cholesky)
│   ├── eco_ito_verify
│   ├── eco_gbm_first_passage_prob
│   └── eco_ou_simulate
│
├── options.c ───────── Option pricing engine
│   ├── eco_bs_call/put_price (analytical)
│   ├── eco_bs_delta/gamma/vega/theta/rho (Greeks)
│   ├── eco_implied_vol (Newton-Raphson)
│   ├── eco_binomial_* (tree methods)
│   ├── eco_monte_carlo_* (simulation)
│   ├── eco_barrier_* and eco_asian_*
│   └── eco_put_call_parity_check
│
├── powerlaw.c ──────── Power law and inequality analysis
│   ├── eco_pareto_pdf/cdf/quantile
│   ├── eco_powerlaw_mle/loglog_fit/xmin_estimate
│   ├── eco_ks_test_powerlaw
│   ├── eco_gini_coefficient
│   ├── eco_lorenz_curve
│   └── eco_zipf_generate
│
├── hurst.c ─────────── Long-range dependence analysis
│   ├── eco_hurst_rs (R/S)
│   ├── eco_hurst_dfa (DFA)
│   ├── eco_hurst_variance
│   ├── eco_fbm_generate
│   ├── eco_hurst_bootstrap_ci
│   └── eco_sample_* statistics
│
├── rmt.c ───────────── Random matrix theory
│   ├── eco_wishart_generate
│   ├── eco_marcenko_pastur_density/bounds
│   ├── eco_wigner_semicircle_density
│   ├── eco_jacobi_eigen
│   ├── eco_rmt_clean_correlation
│   ├── eco_inverse_participation_ratio
│   └── eco_level_spacings
│
├── garch.c ─────────── Volatility modeling
│   ├── eco_garch11_simulate
│   ├── eco_garch11_loglik/fit
│   ├── eco_garch_news_impact
│   ├── eco_garch_forecast
│   └── eco_garch_var (VaR)
│
├── market_micro.c ──── Market microstructure & agents
│   ├── eco_roll_spread (Roll 1984)
│   ├── eco_kyle_lambda (Kyle 1985)
│   ├── eco_trade_sign_acf
│   ├── eco_realized_volatility
│   ├── eco_agent_market_price
│   ├── eco_multi_agent_market
│   └── eco_min_variance_portfolio (Markowitz 1952)
│
└── econophysics.lean ─ Formal verification
    ├── Asset, ReturnsSeries, ParetoDist, GARCHParams
    ├── no_arbitrage_law_of_one_price
    ├── put_call_parity
    ├── black_scholes_formula_statement
    ├── marcenko_pastur_theorem_statement
    ├── zipf_law_statement
    ├── garch_stationarity_condition
    ├── hurst_exponent_properties
    ├── ito_lemma_statement
    ├── sampleMean, sampleVariance, giniCoefficient
    └── variance_nonneg, gini_equal_distribution_zero
`

## Research Frontier Directions (L9)

1. **Systemic Risk**: Network-based measures (DebtRank, CoVaR, Granger causality networks)
   for detecting financial contagion and systemically important institutions.

2. **Crypto-asset Econophysics**: Power-law analysis of blockchain transaction graphs,
   volatility clustering in cryptocurrency markets, mining pool dynamics.

3. **Quantum Finance**: Quantum amplitude estimation for derivative pricing,
   quantum Monte Carlo methods offering quadratic speedup over classical MC.

4. **ML + Econophysics**: Neural SDEs for volatility surface calibration,
   graph neural networks for portfolio construction with RMT regularization.
