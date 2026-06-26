/**
 * bayesian_theory_comparison.c — 贝叶斯理论比较端到端示例
 *
 * 知识点: L6 Canonical Problems — 贝叶斯方法在理论选择中的应用
 * 展示: 贝叶斯因子 → 模型选择 → 精细调节分析
 * 对比: BIC vs AIC 模型选择
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/bayesian_confirmation.h"

int main(void)
{
    printf("=================================================\n");
    printf("  Bayesian Theory Comparison — End-to-End Demo\n");
    printf("=================================================\n\n");

    /* ─── 1. Bayes Theorem Core ─── */
    printf("[1] Bayes Theorem demonstration\n");
    {
        double prior = 0.1;  /* P(H): 先验 — 理论成立的概率 */
        double likelihood = 0.8;  /* P(D|H): 似然 — 若理论成立, 观察到数据的概率 */
        double marginal = 0.1*0.8 + 0.9*0.2;  /* P(D): 边际似然 */
        double posterior = bayes_theorem(prior, likelihood, marginal);
        printf("    Prior P(H)        = %.4f\n", prior);
        printf("    Likelihood P(D|H) = %.4f\n", likelihood);
        printf("    Marginal P(D)     = %.4f\n", marginal);
        printf("    Posterior P(H|D)  = %.4f\n", posterior);
        printf("    Evidence for H: posterior/prior = %.2fx\n", posterior/prior);
    }

    /* ─── 2. Bayesian Confirmation Measure ─── */
    printf("\n[2] Carnap confirmation measure\n");
    {
        double conf = carnap_confirmation(0.3, 5.0);  /* LR=5 favors H */
        printf("    c(H,E) for prior=0.3, LR=5: %.4f\n", conf);
        conf = carnap_confirmation(0.3, 1.0);  /* LR=1 neutral */
        printf("    c(H,E) for prior=0.3, LR=1: %.4f\n", conf);
    }

    /* ─── 3. Bayes Factor Computation ─── */
    printf("\n[3] Bayes Factor: competing theories\n");
    {
        /* Theory A (simpler): fits well, 2 params */
        double ll_A = log(0.95);  /* log-likelihood */
        /* Theory B (complex): fits slightly better, 10 params */
        double ll_B = log(0.97);

        bayes_factor_result_t bf = compute_bayes_factor(ll_B, ll_A, 1.0);
        printf("    Theory A (simple):  logL = %.4f\n", ll_A);
        printf("    Theory B (complex): logL = %.4f\n", ll_B);
        printf("    BF_10 (B vs A)    = %.4f\n", bf.BF_10);
        printf("    Interpretation: %s\n", bayes_factor_interpretation(bf.BF_10));

        /* Posterior with strong prior favoring simplicity */
        bayes_factor_result_t bf2 = compute_bayes_factor(ll_B, ll_A, 0.1);
        printf("    With prior_odds=0.1 (favoring simple theory):\n");
        printf("    Posterior P(B|D)  = %.4f\n", bf2.posterior_prob_H1);
    }

    /* ─── 4. Model Comparison: BIC vs AIC ─── */
    printf("\n[4] Model comparison: BIC vs AIC\n");
    {
        double ll_simple = log(0.92);
        double ll_complex = log(0.96);
        int k_simple = 2, k_complex = 10;
        int n_data = 200;

        double bic_s = bic_approximation(ll_simple, k_simple, n_data);
        double bic_c = bic_approximation(ll_complex, k_complex, n_data);
        double aic_s = akaike_information_criterion(ll_simple, k_simple);
        double aic_c = akaike_information_criterion(ll_complex, k_complex);

        printf("    Simple model  (k=%d): BIC=%.2f, AIC=%.2f\n", k_simple, bic_s, aic_s);
        printf("    Complex model (k=%d): BIC=%.2f, AIC=%.2f\n", k_complex, bic_c, aic_c);
        printf("    BIC prefers: %s\n", bic_s < bic_c ? "SIMPLE" : "COMPLEX");
        printf("    AIC prefers: %s\n", aic_s < aic_c ? "SIMPLE" : "COMPLEX");
        printf("    BF_10 (BIC approx) = %.4f\n", bic_model_comparison(bic_s, bic_c));

        double aics[] = {aic_s, aic_c};
        double weights[2];
        akaike_weight(aics, 2, weights);
        printf("    Akaike weights: simple=%.4f, complex=%.4f\n",
               weights[0], weights[1]);
    }

    /* ─── 5. Laplace Rule of Succession ─── */
    printf("\n[5] Laplace's Rule of Succession (sunrise problem)\n");
    {
        int n_days = 5000 * 365;  /* ~5000 years of recorded sunrises */
        int n_successes = n_days;  /* sun rose every day */
        double p_tomorrow = laplace_rule_of_succession(n_successes, n_days);
        printf("    After %d consecutive sunrises in %d days:\n", n_successes, n_days);
        printf("    P(sun rises tomorrow) = %.10f\n", p_tomorrow);
        printf("    (very close to 1, but Laplace insists: never exactly 1!)\n");

        /* With fewer observations */
        double p_10 = laplace_rule_of_succession(10, 10);
        double p_8 = laplace_rule_of_succession(8, 10);
        printf("    10/10 successes: P(next) = %.4f\n", p_10);
        printf("    8/10 successes:  P(next) = %.4f\n", p_8);
    }

    /* ─── 6. Lindley's Paradox ─── */
    printf("\n[6] Lindley's Paradox: p-value vs Bayesian evidence\n");
    {
        double bf;
        lindley_paradox_test(0.05, 1.0, 10000, &bf);
        printf("    p=0.05, n=10,000, prior_variance=1.0:\n");
        printf("    Bayes Factor (approx) = %.4f\n", bf);
        printf("    Paradox: Frequentist says 'reject H0' (p<0.05),\n");
        printf("            but Bayesian says BF=%.2f favors H0!\n", bf);
        if (bf > 1.0) {
            printf("    Resolution: large n makes Bayes more conservative.\n");
        }
    }

    /* ─── 7. Bayesian Sequential Update ─── */
    printf("\n[7] Bayesian sequential updating\n");
    {
        double prior_mean = 0.0, prior_var = 100.0;
        double post_mean, post_var;
        double obs[] = {1.2, 2.1, 0.9, 1.8, 2.3};
        int n = 5;
        bayesian_sequential_update(&prior_mean, &prior_var, obs, n,
                                    1.0, &post_mean, &post_var);
        printf("    Prior: N(%.2f, %.2f)\n", 0.0, 100.0);
        printf("    After %d observations (mean=%.2f):\n", n,
               (1.2+2.1+0.9+1.8+2.3)/5.0);
        printf("    Posterior: N(%.4f, %.4f)\n", post_mean, post_var);
        printf("    Note: uncertainty shrinks from 100 → %.2f as data accumulates\n",
               post_var);
    }

    /* ─── 8. Fine-Tuning Bayesian Analysis ─── */
    printf("\n[8] Fine-tuning analysis (cosmological constant)\n");
    {
        /* Observed value ~10^-122 Planck units vs natural range ~1 */
        double posterior = fine_tuning_bayesian_analysis(
            1e-122, 0.0, 1.0, 1.0, 1.0);
        printf("    Observed Lambda ~ 10^-122 (Planck units)\n");
        printf("    Natural range: [0, 1]\n");
        printf("    With equal priors (P(design)=P(natur)=0.5):\n");
        printf("    P(Design|Data) ≈ %.10f\n", posterior);
        printf("    Bayes factor strongly favors design-like explanation\n");
    }

    /* ─── 9. Shannon Entropy ─── */
    printf("\n[9] Shannon entropy of scientific belief distribution\n");
    {
        double beliefs[4] = {0.7, 0.2, 0.07, 0.03};
        double H = shannon_entropy(beliefs, 4);
        printf("    Belief distribution: [%.2f, %.2f, %.2f, %.2f]\n",
               beliefs[0], beliefs[1], beliefs[2], beliefs[3]);
        printf("    Shannon entropy H = %.4f bits\n", H / log(2.0));
        printf("    Low entropy → high confidence in dominant theory\n");
    }

    /* ─── 10. Bayesian Meta-Analysis ─── */
    printf("\n[10] Bayesian meta-analysis of physics experiments\n");
    {
        double effects[] = {1.1, 0.9, 1.3, 0.8, 1.2};
        double vars[]    = {0.05, 0.08, 0.04, 0.10, 0.06};
        double pooled_eff, pooled_var;
        bayesian_meta_analysis(effects, 5, vars, 1.0, 0.5,
                                &pooled_eff, &pooled_var);
        printf("    5 experiments: effects = [1.1, 0.9, 1.3, 0.8, 1.2]\n");
        printf("    Pooled effect estimate: %.4f +/- %.4f\n",
               pooled_eff, sqrt(pooled_var));
        printf("    Pooling reduces uncertainty through multiple data sources.\n");
    }

    printf("\n=================================================\n");
    printf("  Demo complete.\n");
    printf("=================================================\n");
    return 0;
}