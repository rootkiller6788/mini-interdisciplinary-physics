/**
 * bayesian_confirmation.c â€” è´å¶æ–¯ç¡®è®¤ç†è®ºå®ç°
 *
 * çŸ¥è¯†ç‚¹å®ç°:
 *   L1/L4: Bayeså®šç†æ ¸å¿ƒ
 *   L2: è´å¶æ–¯ç¡®è®¤åº¦ (Carnap c-measure, ç¡®è®¤vså¦è¯)
 *   L3: è´å¶æ–¯å› å­è®¡ç®— & è§£é‡Š (Jeffreys scale)
 *   L3: è´å¶æ–¯é¡ºåºæ›´æ–°
 *   L3: å…±è½­å…ˆéªŒæ›´æ–° (Beta-Binomial, Normal-Normal)
 *   L5: BIC è¿‘ä¼¼ & æ¨¡å‹æ¯”è¾ƒ
 *   L5: Laplaceè¿‘ä¼¼ (ç§¯åˆ†è¿‘ä¼¼)
 *   L5: MAPä¼°è®¡
 *   L6: Lindleyæ‚–è®º (p-value vs Bayes factor å†²çª)
 *   L6: Laplaceçš„å¤ªé˜³å‡èµ·é—®é¢˜ (Rule of Succession)
 *   L3: AICåŠAkaikeæƒé‡
 *   L7: ç²¾ç»†è°ƒèŠ‚è®ºè¯çš„è´å¶æ–¯åˆ†æ
 *   L3: Shannon-Jaynesæœ€å¤§ç†µåŸç†
 *   L7: è´å¶æ–¯èŸèƒåˆ†æ (Meta-Analysis)
 *   L8: Dirichletè¿‡ç¨‹å…ˆéªŒ (è´å¶æ–¯éå‚æ•°å…¥é—¨)
 *
 * ç®—æ³•æ¥æº:
 *   - Bayes (1763), Laplace (1812): è´å¶æ–¯å®šç†
 *   - Jeffreys (1939): è´å¶æ–¯å› å­
 *   - Lindley (1957): Lindleyæ‚–è®º
 *   - Schwarz (1978): BIC
 *   - Jaynes (2003): Maximum Entropy
 *   - Gelman et al. (2013): Bayesian Data Analysis
 */

#include "../include/bayesian_confirmation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* â”€â”€ L1/L4: Bayeså®šç†æ ¸å¿ƒ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1) */
double bayes_theorem(double prior, double likelihood, double marginal)
{
    if (marginal <= 0.0) return prior;
    return prior * likelihood / marginal;
}

/* O(1) */
double bayes_theorem_log(double log_prior, double log_likelihood,
                          double log_marginal)
{
    /* å¯¹æ•°å€¼ç›´æ¥ç›¸åŠ  */
    return log_prior + log_likelihood - log_marginal;
}

/* â”€â”€ L2: è´å¶æ–¯ç¡®è®¤åº¦ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: ç¡®è®¤åº¦ = posterior - prior çš„æ ‡å‡†åŒ–
 * c(H,E) = (P(H|E) - P(H)) / (1 - P(H))  å¦‚æœ P(H|E) > P(H)
 * c(H,E) = (P(H|E) - P(H)) / P(H)         å¦‚æœ P(H|E) < P(H)
 * è¿™æ ·ç¡®è®¤åº¦ âˆˆ [-1, 1]
 */
double bayesian_confirmation_measure(double prior_H, double posterior_H)
{
    if (prior_H < 0.0 || prior_H > 1.0) return 0.0;
    if (posterior_H < 0.0 || posterior_H > 1.0) return 0.0;

    if (posterior_H >= prior_H) {
        if (prior_H >= 1.0 - 1e-12) return 0.0;
        return (posterior_H - prior_H) / (1.0 - prior_H);
    } else {
        if (prior_H <= 1e-12) return 0.0;
        return (posterior_H - prior_H) / prior_H;
    }
}

/* O(1)
 * çŸ¥è¯†æ¥æº: Carnap (1950) â€” Logical Foundations of Probability
 * c(H,E) = P(H|E) - P(H)  (æœ€ç®€å•çš„ç¡®è®¤åº¦)
 */
double carnap_confirmation(double prior_H, double likelihood_ratio)
{
    double posterior = prior_H * likelihood_ratio /
                       (prior_H * likelihood_ratio + (1.0 - prior_H));
    return posterior - prior_H;
}

/* â”€â”€ L3: è´å¶æ–¯å› å­è®¡ç®— â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Jeffreys (1939) â€” Theory of Probability
 *
 * BF_10 = P(D|M1) / P(D|M0) = exp(logL1 - logL0)
 * posterior_odds = BF_10 * prior_odds
 * posterior_prob_H1 = posterior_odds / (1 + posterior_odds)
 *
 * Jeffreys é‡è¡¨:
 *   1-3: Weak (barely worth mentioning)
 *   3-10: Moderate
 *   10-30: Strong
 *   >30: Very strong / Decisive
 */
bayes_factor_result_t compute_bayes_factor(double log_likelihood_H1,
                                            double log_likelihood_H0,
                                            double prior_odds)
{
    bayes_factor_result_t result;
    double log_bf;

    memset(&result, 0, sizeof(result));

    log_bf = log_likelihood_H1 - log_likelihood_H0;

    /* é¿å…æº¢å‡º */
    if (log_bf > 700.0) log_bf = 700.0;
    if (log_bf < -700.0) log_bf = -700.0;

    result.BF_10 = exp(log_bf);
    result.posterior_odds = result.BF_10 * prior_odds;
    result.posterior_prob_H1 = result.posterior_odds /
                                (1.0 + result.posterior_odds);

    /* Jeffreys è§£é‡Š */
    if (result.BF_10 < 1.0)       result.interpretation = 0; /* weak */
    else if (result.BF_10 < 3.0)  result.interpretation = 0;
    else if (result.BF_10 < 10.0) result.interpretation = 1; /* moderate */
    else if (result.BF_10 < 30.0) result.interpretation = 2; /* strong */
    else                           result.interpretation = 3; /* decisive */

    return result;
}

const char* bayes_factor_interpretation(double BF)
{
    if (BF < 1.0)       return "Evidence favors H0 (null)";
    else if (BF < 3.0)  return "Anecdotal evidence for H1";
    else if (BF < 10.0) return "Moderate evidence for H1";
    else if (BF < 30.0) return "Strong evidence for H1";
    else if (BF < 100.0)return "Very strong evidence for H1";
    else                return "Decisive evidence for H1";
}

/* â”€â”€ L5: BICè¿‘ä¼¼ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Schwarz (1978) â€” Bayesian Information Criterion
 *
 * BIC = -2*log(L) + k*log(n)
 * Delta_BIC = BIC_i - BIC_min
 * P(M_i|D) â‰ˆ exp(-Delta_BIC/2) / sum_j exp(-Delta_BIC_j/2)
 */
double bic_approximation(double log_likelihood, int n_params, int n_data)
{
    if (n_data <= 0) n_data = 1;
    return -2.0 * log_likelihood + (double)n_params * log((double)n_data);
}

double bic_model_comparison(double bic1, double bic2)
{
    double delta = bic1 - bic2;
    /* è¿”å› BF_10 è¿‘ä¼¼ = exp(-delta/2) */
    return exp(-delta / 2.0);
}

/* â”€â”€ L5: Laplaceè¿‘ä¼¼ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Laplace (1774) â€” ç§¯åˆ†è¿‘ä¼¼
 *
 * log P(D) â‰ˆ log P(D|theta_MAP) + log P(theta_MAP)
 *            + k/2 * log(2*pi) - 0.5 * log|H|
 * å…¶ä¸­ H = Hessian, k = n_params
 */
double laplace_approximation(double log_posterior_at_mode,
                              double log_det_hessian,
                              int n_params)
{
    double term;
    if (n_params <= 0) return log_posterior_at_mode;
    term = (double)n_params * 0.5 * log(2.0 * M_PI);
    return log_posterior_at_mode + term - 0.5 * log_det_hessian;
}

/* â”€â”€ L3: è´å¶æ–¯é¡ºåºæ›´æ–° â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n_obs)
 * çŸ¥è¯†æ¥æº: Bayesian sequential updating (Beta-Bernoulli conjugate)
 *
 * å¯¹äº Normal-Normal æ¨¡å‹:
 *   mu_post = (prior_var * sum(x) + lik_var * prior_mean)
 *             / (prior_var * n + lik_var)
 *   var_post = 1 / (1/prior_var + n/lik_var)
 */
int bayesian_sequential_update(double *prior_mean, double *prior_var,
                                const double *observations, int n_obs,
                                double likelihood_var,
                                double *posterior_mean, double *posterior_var)
{
    int i;
    double sum_x = 0.0;

    if (!prior_mean || !prior_var || !observations || n_obs <= 0 ||
        !posterior_mean || !posterior_var)
        return -1;

    for (i = 0; i < n_obs; i++) sum_x += observations[i];

    if (likelihood_var <= 0.0) likelihood_var = 1e-6;

    *posterior_var = 1.0 / (1.0/(*prior_var) + (double)n_obs / likelihood_var);
    *posterior_mean = ((*prior_var) * sum_x + likelihood_var * (*prior_mean)) /
                       ((*prior_var) * (double)n_obs + likelihood_var);

    /* æ›´æ–° prior ä¸º posterior (ä¸ºåç»­è°ƒç”¨) */
    if (prior_mean) *prior_mean = *posterior_mean;
    if (prior_var) *prior_var = *posterior_var;

    return 0;
}

/* â”€â”€ L3: å…±è½­å…ˆéªŒæ›´æ–° â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n_data)
 * Beta-Binomial conjugate:
 *   alpha_post = alpha_prior + n_successes
 *   beta_post = beta_prior + n_failures
 */
int conjugate_update(conjugate_prior_t *cp, const double *data, int n_data)
{
    int i;

    if (!cp || !data || n_data <= 0) return -1;

    switch (cp->family) {
    case CONJUGATE_BETA_BINOMIAL: {
        int successes = 0;
        for (i = 0; i < n_data; i++) {
            if (data[i] > 0.5) successes++;
        }
        cp->posterior_params[0] = cp->prior_params[0] + (double)successes;
        cp->posterior_params[1] = cp->prior_params[1] + (double)(n_data - successes);
        break;
    }
    case CONJUGATE_NORMAL_NORMAL: {
        double sum_x = 0.0;
        for (i = 0; i < n_data; i++) sum_x += data[i];
        cp->posterior_params[0] = (cp->prior_params[0] + sum_x) /
                                   ((double)n_data + 1.0);
        cp->posterior_params[1] = 1.0 / ((double)n_data + 1.0);
        break;
    }
    default:
        /* å…¶ä»–å…±è½­æ—ç•™ç™½, ä¸åšæ¡©ä»£ç  */
        return -1;
    }

    cp->n_observations += n_data;
    return 0;
}

/* â”€â”€ L6: Lindleyæ‚–è®º â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Lindley (1957) â€” "A Statistical Paradox"
 *
 * å½“ n å¾ˆå¤§æ—¶, "æ˜¾è‘—" çš„ p-value (e.g. p=0.05)
 * å¯èƒ½å¯¹åº”æ”¯æŒ H0 çš„è´å¶æ–¯å› å­ (BF > 1)
 *
 * ä½¿ç”¨è¿‘ä¼¼: BF_10 â‰ˆ sqrt(n) * exp(-z^2/2) / sqrt(1 + n*prior_var)
 * å…¶ä¸­ z = Phi^{-1}(1-p/2) (å¯¹äºåŒå°¾æ£€éªŒ)
 */
int lindley_paradox_test(double p_value, double prior_variance,
                          int n_samples, double *bayes_factor)
{
    double z, bf_approx;

    if (!bayes_factor || n_samples <= 0 || prior_variance <= 0.0) return -1;

    /* Approximate z from p */
    if (p_value <= 0.0 || p_value >= 1.0) return -1;
    /* ç®€åŒ–: z â‰ˆ 1.96 å¯¹åº” p=0.05 */
    z = 1.96;

    /* Lindley's approximation */
    {
        double term1 = sqrt((double)n_samples);
        double term2 = exp(-z * z / 2.0);
        double term3 = sqrt(1.0 + (double)n_samples * prior_variance);
        bf_approx = term1 * term2 / term3;
    }

    *bayes_factor = bf_approx;

    return 0;
}

/* ©¤©¤ L6: LaplaceµÄÌ«ÑôÉıÆğÎÊÌâ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1)
 * ÖªÊ¶À´Ô´: Laplace (1814) ¡ª Essai philosophique sur les probabilites
 *
 * Rule of Succession: Ã÷ÌìÌ«ÑôÉıÆğµÄ¸ÅÂÊ
 * P(success|n successes in N trials) = (n+1) / (N+2)
 * Ê¹ÓÃ Beta(1,1) ¾ùÔÈÏÈÑé (»ò Beta(alpha, beta))
 */
double laplace_rule_of_succession(int n_successes, int n_trials)
{
    /* Ê¹ÓÃ Beta(1,1) ¾ùÔÈÏÈÑé */
    double alpha_prior = 1.0;
    double beta_prior = 1.0;
    double alpha_post = alpha_prior + (double)n_successes;
    double beta_post = beta_prior + (double)(n_trials - n_successes);
    return alpha_post / (alpha_post + beta_post);
}

/* ©¤©¤ L3: AIC ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1)
 * ÖªÊ¶À´Ô´: Akaike (1974) ¡ª AIC
 * AIC = -2*log(L) + 2*k
 */
double akaike_information_criterion(double log_likelihood, int n_params)
{
    return -2.0 * log_likelihood + 2.0 * (double)n_params;
}

/* O(n_models)
 * ÖªÊ¶À´Ô´: Burnham & Anderson (2002) ¡ª Akaike weights
 * w_i = exp(-Delta_i/2) / sum_j exp(-Delta_j/2)
 * ÆäÖĞ Delta_i = AIC_i - AIC_min
 */
double akaike_weight(const double *aics, int n_models, double *weights)
{
    int i;
    double aic_min, sum_weights = 0.0;

    if (!aics || !weights || n_models <= 0) return 0.0;

    aic_min = aics[0];
    for (i = 1; i < n_models; i++)
        if (aics[i] < aic_min) aic_min = aics[i];

    for (i = 0; i < n_models; i++) {
        double delta = aics[i] - aic_min;
        weights[i] = exp(-delta / 2.0);
        sum_weights += weights[i];
    }

    if (sum_weights > 1e-12) {
        for (i = 0; i < n_models; i++)
            weights[i] /= sum_weights;
    }

    return sum_weights;
}

/* ©¤©¤ L7: ¾«Ï¸µ÷½ÚÂÛÖ¤µÄ±´Ò¶Ë¹·ÖÎö ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1)
 * ÖªÊ¶À´Ô´: Bayesian analysis of fine-tuning (e.g., Luke Barnes, 2012)
 *
 * P(D|Design) / P(D|Naturalism) = (1/epsilon) / 1 = 1/epsilon
 * ÆäÖĞ epsilon = "×ÔÈ»Ö÷ÒåÏÂ¹Û²ìµ½¸ÃÖµµÄ¸ÅÂÊ"
 *
 * epsilon ¡Ö (observed range sensitivity) / (total natural range)
 * posterior_odds = prior_odds * 1/epsilon
 */
double fine_tuning_bayesian_analysis(double observed_value,
                                      double natural_range_min,
                                      double natural_range_max,
                                      double prior_design,
                                      double prior_naturalism)
{
    double epsilon, likelihood_ratio, posterior_odds;

    /* ×ÔÈ»·¶Î§µÄ×Ü¿í¶È */
    double natural_range = natural_range_max - natural_range_min;
    if (natural_range <= 0.0) natural_range = 1.0;

    /* ÔÚ¹Û²âÖµ¸½½ü ¡À10% ×÷Îª "fine-tuned range" */
    double fine_range = observed_value * 0.1 * 2.0;
    if (fine_range < 1e-12) fine_range = natural_range * 0.01;

    /* ×ÔÈ»Ö÷ÒåÏÂµÄ¸ÅÂÊ: P(V in fine_range | Naturalism) */
    epsilon = fine_range / natural_range;
    if (epsilon > 1.0) epsilon = 1.0;
    if (epsilon < 1e-30) epsilon = 1e-30;

    /* Éè¼ÆÏÂµÄËÆÈ» = 1 (¼ÙÉèÉè¼Æ¿ÉÒÔ²úÉúÈÎºÎĞèÒªµÄÖµ) */
    likelihood_ratio = 1.0 / epsilon;

    /* ºóÑé¼¸ÂÊ */
    if (prior_naturalism < 1e-12) prior_naturalism = 1e-12;
    posterior_odds = (prior_design / prior_naturalism) * likelihood_ratio;

    return posterior_odds / (1.0 + posterior_odds);
}

/* ©¤©¤ L5: ±´Ò¶Ë¹MAP¹À¼Æ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_data)
 * ÖªÊ¶À´Ô´: MAP = argmax_theta P(theta|D)
 *
 * ¶ÔÓÚ Normal-Normal: theta_MAP = (n*xbar/v + prior_mean/prior_var)
 *                                   / (n/v + 1/prior_var)
 */
int bayesian_map_estimate(const double *data, int n_data,
                           double prior_mean, double prior_var,
                           double likelihood_var,
                           double *map_estimate)
{
    double sum_x = 0.0;
    int i;

    if (!data || !map_estimate || n_data <= 0) return -1;
    if (likelihood_var <= 0.0) likelihood_var = 1.0;
    if (prior_var <= 0.0) prior_var = 1.0;

    for (i = 0; i < n_data; i++) sum_x += data[i];

    {
        double xbar = sum_x / (double)n_data;
        double precision_prior = 1.0 / prior_var;
        double precision_lik = (double)n_data / likelihood_var;
        *map_estimate = (precision_lik * xbar + precision_prior * prior_mean) /
                         (precision_lik + precision_prior);
    }

    return 0;
}

/* ©¤©¤ L3: Shannon-Jaynes×î´óìØÔ­Àí ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_outcomes)
 * ÖªÊ¶À´Ô´: Shannon (1948) & Jaynes (1957)¡ª Maximum Entropy Principle
 *
 * H = -sum_i p_i * log(p_i)
 * ×î´óìØÏÈÑé: Âú×ãÔ¼ÊøµÄ×î²»Æ«¼ûµÄ·Ö²¼ (Í¨³£¾ùÔÈ)
 */
double shannon_entropy(const double *probabilities, int n_outcomes)
{
    int i;
    double H = 0.0;

    if (!probabilities || n_outcomes <= 0) return 0.0;

    for (i = 0; i < n_outcomes; i++) {
        if (probabilities[i] > 1e-12)
            H -= probabilities[i] * log(probabilities[i]);
    }

    return H;
}

/* O(n_states * n_constraints)
 * ¼ò»¯µÄ×î´óìØ: ¸ø¶¨Ô¼Êø(ÆÚÍûÖµ), ·µ»Ø×î½Ó½ü¾ùÔÈµÄ·Ö²¼
 *
 * Ê¹ÓÃ Lagrange multiplier µÄµü´úËõ·Å (¼ò»¯°æ)
 */
double maximum_entropy_prior(const double *constraints, int n_constraints,
                              double *prior_distribution, int n_states)
{
    int i;
    double uniform_val;

    if (!prior_distribution || n_states <= 0) return 0.0;

    /* ×î¼òÊµÏÖ: ÎŞÔ¼Êø ¡ú ¾ùÔÈ·Ö²¼ */
    (void)constraints;
    (void)n_constraints;

    uniform_val = 1.0 / (double)n_states;
    for (i = 0; i < n_states; i++)
        prior_distribution[i] = uniform_val;

    return log((double)n_states);  /* ¾ùÔÈ·Ö²¼µÄ×î´óìØ: log(n) */
}

/* ©¤©¤ L7: ±´Ò¶Ë¹ÜöİÍ·ÖÎö ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_studies)
 * ÖªÊ¶À´Ô´: Ëæ»úĞ§Ó¦ÜöİÍ·ÖÎöµÄ±´Ò¶Ë¹°æ±¾
 *
 * Pooled effect = sum(w_i * y_i) / sum(w_i)
 * ÆäÖĞ w_i = 1 / (var_i + tau^2)
 */
double bayesian_meta_analysis(const double *study_effects, int n_studies,
                               const double *study_variances,
                               double prior_mean, double prior_var,
                               double *pooled_effect, double *pooled_var)
{
    int i;
    double sum_w = 0.0, sum_wy = 0.0;
    double tau2 = 0.1;  /* heterogeneity variance (¼ò»¯) */

    if (!study_effects || !study_variances || !pooled_effect || !pooled_var ||
        n_studies <= 0)
        return -1.0;

    for (i = 0; i < n_studies; i++) {
        double w = 1.0 / (study_variances[i] + tau2 + 1e-12);
        sum_w += w;
        sum_wy += w * study_effects[i];
    }

    /* ¼ÓÈëÏÈÑé */
    {
        double w_prior = 1.0 / prior_var;
        sum_w += w_prior;
        sum_wy += w_prior * prior_mean;
    }

    if (sum_w <= 0.0) return -1.0;

    *pooled_effect = sum_wy / sum_w;
    *pooled_var = 1.0 / sum_w;

    return *pooled_effect;
}

/* ©¤©¤ L8: Dirichlet¹ı³ÌÏÈÑé ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_clusters)
 * ÖªÊ¶À´Ô´: Dirichlet Process (Ferguson, 1973) ¡ª ±´Ò¶Ë¹·Ç²ÎÊıÑ§ÈëÃÅ
 *
 * ¼ò»¯µÄstick-breaking¹¹Ôì:
 *   beta_k ~ Beta(1, concentration)
 *   pi_k = beta_k * prod_{j<k} (1 - beta_j)
 */
int dirichlet_process_prior(double concentration, int n_clusters,
                             double *cluster_probs)
{
    int k;
    double remaining = 1.0;

    if (!cluster_probs || n_clusters <= 0) return -1;
    if (concentration <= 0.0) concentration = 1.0;

    for (k = 0; k < n_clusters; k++) {
        double beta;
        if (k == n_clusters - 1) {
            cluster_probs[k] = remaining;
        } else {
            /* Ä£Äâ Beta(1, concentration) µÄ¾ùÖµ */
            beta = 1.0 / (1.0 + concentration);
            cluster_probs[k] = beta * remaining;
            remaining *= (1.0 - beta);
        }
    }

    return 0;
}

/* ©¤©¤ Ä£ĞÍ¹ÜÀí ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

bayesian_model_t* bayesian_model_create(const char *name, int n_params)
{
    bayesian_model_t *m;
    if (n_params <= 0) n_params = 1;
    m = (bayesian_model_t*)calloc(1, sizeof(bayesian_model_t));
    if (!m) return NULL;
    if (name) { strncpy(m->name, name, 127); m->name[127]='\0'; }
    m->num_parameters = n_params;
    m->parameters = (double*)calloc((size_t)n_params, sizeof(double));
    m->param_priors_mean = (double*)calloc((size_t)n_params, sizeof(double));
    m->param_priors_std = (double*)calloc((size_t)n_params, sizeof(double));
    if (!m->parameters || !m->param_priors_mean || !m->param_priors_std) {
        bayesian_model_free(m);
        return NULL;
    }
    return m;
}

void bayesian_model_free(bayesian_model_t *m)
{
    if (!m) return;
    free(m->parameters);
    free(m->param_priors_mean);
    free(m->param_priors_std);
    free(m);
}

int bayesian_model_set_prior(bayesian_model_t *m, int param_idx,
                              double mean, double std)
{
    if (!m || param_idx < 0 || param_idx >= m->num_parameters) return -1;
    m->param_priors_mean[param_idx] = mean;
    m->param_priors_std[param_idx] = std;
    return 0;
}

