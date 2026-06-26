/**
 * example_options.c ? Option pricing and Greeks demonstration
 *
 * Demonstrates:
 *   - Black-Scholes pricing for calls and puts
 *   - All five Greeks
 *   - Implied volatility calculation
 *   - Put-call parity verification
 *
 * Knowledge: L4 (BS formula), L5 (Newton-Raphson), L6 (BS model)
 */
#include "econophysics.h"

int main(void) {
    /* AAPL-like option parameters */
    double S = 150.0;   /* Stock price */
    double K = 155.0;   /* Strike price */
    double T = 0.25;    /* 3 months to expiry */
    double r = 0.05;    /* Risk-free rate (5%) */
    double sigma = 0.30; /* Implied volatility (30%) */

    printf("=== Option Pricing Analysis ===\n");
    printf("S=%.2f, K=%.2f, T=%.2f yr, r=%.2f%%, sigma=%.2f%%\n\n",
           S, K, T, r*100, sigma*100);

    /* Price options */
    double call = eco_bs_call_price(S, K, T, r, sigma);
    double put = eco_bs_put_price(S, K, T, r, sigma);

    printf("Option Prices:\n");
    printf("  Call: $%.4f\n", call);
    printf("  Put:  $%.4f\n", put);
    printf("  Intrinsic (call): $%.4f\n", (S > K) ? S - K : 0.0);
    printf("  Time value (call): $%.4f\n", call - ((S > K) ? S - K : 0.0));

    /* Greeks */
    printf("\nGreeks (Call):\n");
    printf("  Delta:  %+.6f  (hedge ratio)\n", eco_bs_delta_call(S, K, T, r, sigma));
    printf("  Gamma:  %+.6f  (delta sensitivity)\n", eco_bs_gamma(S, K, T, r, sigma));
    printf("  Vega:   %+.6f  (per 1%% vol change: %.4f)\n",
           eco_bs_vega(S, K, T, r, sigma),
           eco_bs_vega(S, K, T, r, sigma) / 100.0);
    printf("  Theta:  %+.6f  (per day: %.4f)\n",
           eco_bs_theta_call(S, K, T, r, sigma),
           eco_bs_theta_call(S, K, T, r, sigma) / 365.0);
    printf("  Rho:    %+.6f  (per 1%% rate: %.4f)\n",
           eco_bs_rho_call(S, K, T, r, sigma),
           eco_bs_rho_call(S, K, T, r, sigma) / 100.0);

    /* Put-Call Parity */
    double parity = eco_put_call_parity_check(call, put, S, K, T, r);
    printf("\nPut-Call Parity Check:\n");
    printf("  C - P = %.6f\n", call - put);
    printf("  S - Ke^{-rT} = %.6f\n", S - K * exp(-r * T));
    printf("  Deviation: %.2e  (should be ~0)\n", parity);

    /* Implied Volatility */
    printf("\nImplied Volatility Demonstration:\n");
    double market_call = call * 1.05;  /* 5% above theoretical */
    double iv = eco_implied_vol(market_call, S, K, T, r, 1);
    printf("  Market call: $%.4f\n", market_call);
    printf("  Implied vol: %.2f%%\n", iv * 100.0);

    /* Price vs Strike */
    printf("\nOption Prices vs Strike (sigma=%.0f%%):\n", sigma*100);
    printf("  %-8s %-12s %-12s\n", "Strike", "Call", "Put");
    for (double ks = 130.0; ks <= 170.0; ks += 10.0) {
        double c = eco_bs_call_price(S, ks, T, r, sigma);
        double p = eco_bs_put_price(S, ks, T, r, sigma);
        printf("  %-8.0f $%-11.4f $%-11.4f\n", ks, c, p);
    }

    /* Binomial tree convergence */
    printf("\nBinomial Tree Convergence (ATM call):\n");
    printf("  %-8s %-12s %-12s\n", "Steps", "Price", "Error");
    double bs_price = eco_bs_call_price(S, 150.0, T, r, sigma);
    for (int n = 10; n <= 500; n *= 2) {
        double bt_price = eco_binomial_call(S, 150.0, T, r, sigma, n);
        printf("  %-8d $%-11.6f %-12.6f\n", n, bt_price, fabs(bt_price - bs_price));
    }

    return 0;
}
