/**
 * bayesian_confirmation.h — 贝叶斯确认理论
 *
 * 覆盖知识点 (L1-L5):
 *   L1: 贝叶斯模型 / 先验 / 似然 / 后验 / 证据 结构定义
 *   L2: 贝叶斯确认理论核心概念 (条件化, 证据强度)
 *   L3: 概率论数学结构 (Bayes 定理, 共轭先验, Jeffrey 条件化)
 *   L4: 贝叶斯定理作为科学推理的基本定律
 *   L5: 贝叶斯因子计算 / 模型选择算法
 *   L6: 经典案例: Lindley 悖论, 太阳明天升起的概率, 精细调节
 *
 * 参考教材:
 *   - Jaynes, Probability Theory: The Logic of Science (2003)
 *   - Jeffreys, Theory of Probability (1939/1961)
 *   - Howson & Urbach, Scientific Reasoning: The Bayesian Approach (2006)
 *   - MacKay, Information Theory, Inference, and Learning Algorithms (2003)
 *
 * 课程对标:
 *   - Cambridge Part III: Statistical Physics & Bayesian Inference
 *   - CMU 36-705: Intermediate Statistics
 *   - Berkeley STAT 260: Bayesian Statistics
 */

#ifndef BAYESIAN_CONFIRMATION_H
#define BAYESIAN_CONFIRMATION_H

#include <stddef.h>

/* ── 贝叶斯模型结构体 ───────────────────────────────────── */
typedef struct {
    char   name[128];
    int    num_parameters;
    double *parameters;        /* 参数向量 */
    double *param_priors_mean; /* 参数的先验均值 */
    double *param_priors_std;  /* 参数的先验标准差 */
    double log_likelihood;     /* 对数似然 log P(D|M) */
    double log_evidence;       /* 对数边缘似然 log P(D) */
    int    n_data_points;      /* 拟合的数据点数 */
} bayesian_model_t;

/* ── 贝叶斯因子结果 ─────────────────────────────────────── */
typedef struct {
    double BF_10;              /* 贝叶斯因子: P(D|M1)/P(D|M0) */
    double posterior_odds;     /* 后验几率: BF * prior_odds */
    double posterior_prob_H1;  /* P(H1|D) */
    int    interpretation;     /* 0=weak,1=moderate,2=strong,3=decisive */
} bayes_factor_result_t;

/* ── 共轭先验类型 ───────────────────────────────────────── */
typedef enum {
    CONJUGATE_NORMAL_NORMAL,   /* 正太–正太 (均值未知) */
    CONJUGATE_BETA_BINOMIAL,   /* Beta–二项 */
    CONJUGATE_GAMMA_POISSON,   /* Gamma–泊松 */
    CONJUGATE_DIRICHLET_MULTINOMIAL,
    CONJUGATE_NORMAL_INVGAMMA,  /* 正太–逆Gamma (方差未知) */
    CONJUGATE_COUNT
} conjugate_family_t;

/* ── 共轭先验结构体 ─────────────────────────────────────── */
typedef struct {
    conjugate_family_t family;
    double prior_params[4];    /* 超参数 (最多4个) */
    double posterior_params[4]; /* 后验超参数 */
    int    n_observations;
} conjugate_prior_t;

/* ── Jeffrey 条件化 ──────────────────────────────────────── */
typedef struct {
    double prior_probability;
    double jeffrey_shift;      /* 由经验输入引起的概率变化 */
    double rigidity;           /* 刚性: 对证据的抵抗程度 */
    int    shift_type;         /* 0=Jeffrey 1=Bayes 2=Shafer */
} jeffrey_conditional_t;

/* ── API 声明 ────────────────────────────────────────────── */

/* L1/L4: 贝叶斯定理核心 */
double bayes_theorem(double prior, double likelihood, double marginal);
double bayes_theorem_log(double log_prior, double log_likelihood,
                          double log_marginal);

/* L2: 贝叶斯确认度 — 证据 E 对假说 H 的确认程度 */
double bayesian_confirmation_measure(double prior_H, double posterior_H);
/* Carnap 确认度 c(H,E) */
double carnap_confirmation(double prior_H, double likelihood_ratio);

/* L3: 贝叶斯因子计算 (Jeffreys, 1939) */
bayes_factor_result_t compute_bayes_factor(double log_likelihood_H1,
                                            double log_likelihood_H0,
                                            double prior_odds);
const char* bayes_factor_interpretation(double BF);

/* L5: 贝叶斯模型比较 (BIC 近似) */
double bic_approximation(double log_likelihood, int n_params, int n_data);
double bic_model_comparison(double bic1, double bic2);

/* L5: 拉普拉斯近似 (Laplace approximation) 计算边际似然 */
double laplace_approximation(double log_posterior_at_mode,
                              double log_det_hessian,
                              int n_params);

/* L3: 贝叶斯更新 — 顺序吸收新证据 */
int bayesian_sequential_update(double *prior_mean, double *prior_var,
                                const double *observations, int n_obs,
                                double likelihood_var,
                                double *posterior_mean, double *posterior_var);

/* L3: 共轭先验更新 */
int conjugate_update(conjugate_prior_t *cp, const double *data, int n_data);

/* L6: Lindley 悖论 — 大样本下 p值与贝叶斯证据冲突 */
int lindley_paradox_test(double p_value, double prior_variance,
                          int n_samples, double *bayes_factor);

/* L6: Laplace 的太阳升起问题 (Rule of Succession) */
double laplace_rule_of_succession(int n_successes, int n_trials);

/* L3: 贝叶斯信息准则 vs Akaike 信息准则 */
double akaike_information_criterion(double log_likelihood, int n_params);
double akaike_weight(const double *aics, int n_models, double *weights);

/* L7: 精细调节论证的贝叶斯分析 */
double fine_tuning_bayesian_analysis(double observed_value,
                                      double natural_range_min,
                                      double natural_range_max,
                                      double prior_design,
                                      double prior_naturalism);

/* L5: 贝叶斯参数估计 — MAP 估计 */
int bayesian_map_estimate(const double *data, int n_data,
                           double prior_mean, double prior_var,
                           double likelihood_var,
                           double *map_estimate);

/* L3: Shannon-Jaynes 熵与最大熵原理 */
double shannon_entropy(const double *probabilities, int n_outcomes);
double maximum_entropy_prior(const double *constraints, int n_constraints,
                              double *prior_distribution, int n_states);

/* L7: 贝叶斯荟萃分析 (Meta-Analysis) */
double bayesian_meta_analysis(const double *study_effects, int n_studies,
                               const double *study_variances,
                               double prior_mean, double prior_var,
                               double *pooled_effect, double *pooled_var);

/* L8: 贝叶斯非参数 — Dirichlet 过程先验基础 */
int dirichlet_process_prior(double concentration, int n_clusters,
                             double *cluster_probs);

/* 模型管理 */
bayesian_model_t* bayesian_model_create(const char *name, int n_params);
void bayesian_model_free(bayesian_model_t *m);
int bayesian_model_set_prior(bayesian_model_t *m, int param_idx,
                              double mean, double std);

#endif /* BAYESIAN_CONFIRMATION_H */
