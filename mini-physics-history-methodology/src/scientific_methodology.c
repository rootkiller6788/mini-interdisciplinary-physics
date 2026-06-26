/**
 * scientific_methodology.c — 科学方法论形式化实现
 *
 * 知识点实现:
 *   L2: 归纳推理 (从观测到假说)
 *   L2: 演绎预测 (从假说到可检验预言)
 *   L2: 溯因推理 (从结果反推原因, Peirce 1903)
 *   L3: Fisher显著性检验 (p值计算)
 *   L3: Neyman-Pearson似然比检验
 *   L3: Cohen's d 效应量
 *   L4: Popper证伪性检验
 *   L4: Popper逼真度 (verisimilitude)
 *   L4: 奥卡姆剃刀评分
 *   L4: Duhem-Quine整体论检验
 *   L4: 可重复性危机指标
 *   L4: Popper划界标准
 *   L2: 科学共同体共识度 (Kitcher)
 *
 * 算法来源:
 *   - Popper (1934/1959): The Logic of Scientific Discovery
 *   - Fisher (1925): Statistical Methods for Research Workers
 *   - Neyman & Pearson (1933): On the Problem of the Most Efficient Tests
 *   - Cohen (1988): Statistical Power Analysis
 *   - Mayo (1996): Error and the Growth of Experimental Knowledge
 */

#include "../include/scientific_methodology.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ── 统计学工具函数 ──────────────────────────────────────── */
/* 标准正态CDF近似 (Abramowitz & Stegun 26.2.17) O(1) */
static double normal_cdf_approx(double x)
{
    double t, p;
    const double b0 = 0.2316419;
    const double b1 = 0.319381530;
    const double b2 = -0.356563782;
    const double b3 = 1.781477937;
    const double b4 = -1.821255978;
    const double b5 = 1.330274429;

    if (x >= 0.0) {
        t = 1.0 / (1.0 + b0 * x);
        p = 1.0 - (1.0 / sqrt(2.0 * M_PI)) * exp(-x*x/2.0) *
            (b1*t + b2*t*t + b3*t*t*t + b4*t*t*t*t + b5*t*t*t*t*t);
        return p;
    } else {
        return 1.0 - normal_cdf_approx(-x);
    }
}

/* Student's t CDF近似 (Abramowitz & Stegun 26.7.1) O(1) */
static double student_t_cdf_approx(double t, int df)
{
    double x;
    if (df <= 0) return 0.5;
    x = t * (1.0 - 1.0/(4.0*(double)df)) /
        sqrt(1.0 + t*t/(2.0*(double)df));
    return normal_cdf_approx(x);
}

/* ── L2: 归纳推理 ────────────────────────────────────────── */

/* O(n_obs * max_generalizations)
 * 知识来源: Hempel (1966) — 枚举归纳法
 * 从观测数据推导最简单的规律 (线性规律)
 */
hypothesis_t inductive_inference(const double *observations, int n_obs,
                                  int max_generalizations)
{
    hypothesis_t h;
    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    double slope, intercept;
    int i;

    memset(&h, 0, sizeof(h));
    strncpy(h.name, "Inductive Hypothesis", 127);
    h.type = HYPOTHESIS_WORKING;
    h.prior_probability = 0.5;
    h.is_falsifiable = 1;

    if (!observations || n_obs < 2 || max_generalizations < 1) {
        h.prior_probability = 0.1;
        return h;
    }

    /* 简单线性拟合: y ~ x */
    for (i = 0; i < n_obs; i += 2) {
        double x = observations[i];
        double y = (i+1 < n_obs) ? observations[i+1] : 0.0;
        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
    }
    {
        double n = (double)(n_obs / 2);
        double denom = n * sum_xx - sum_x * sum_x;
        if (fabs(denom) > 1e-12) {
            slope = (n * sum_xy - sum_x * sum_y) / denom;
            intercept = (sum_y - slope * sum_x) / n;
        } else {
            slope = 0.0;
            intercept = sum_y / n;
        }
    }

    snprintf(h.statement, 512,
        "Linear generalization: y = %g * x + %g (from %d observations)",
        slope, intercept, n_obs);
    h.num_predictions = max_generalizations;
    h.num_failed_tests = 0;

    return h;
}

/* ── L2: 演绎预测 ────────────────────────────────────────── */

/* O(n_predictions)
 * 知识来源: Popper (1934) — 假说-演绎法的演绎阶段
 * 从假说推导可检验的预测
 */
int deductive_prediction(const hypothesis_t *h,
                          double *prediction, int n_predictions)
{
    int i;
    if (!h || !prediction) return 0;

    /* 朴素实现: 假设假说陈述中包含数值参数,
     * 在现实中这需要自然语言处理。
     * 这里使用所述假说参数的直接传播 */
    for (i = 0; i < n_predictions; i++) {
        /* 预测 = 基于当前假说置信度的预言 */
        prediction[i] = h->prior_probability *
                        (double)(i + 1) / (double)n_predictions;
    }
    return n_predictions;
}

/* ── L2: 溯因推理 (Abduction) ────────────────────────────── */

/* O(n_cand * n_data)
 * 知识来源: Peirce (1903) — 溯因推理 = 最佳解释推理 (IBE)
 * 从数据中选择最能解释它的假说 (最大似然准则)
 */
hypothesis_t abductive_inference(const double *data, int n_data,
                                  const hypothesis_t *candidates, int n_cand)
{
    hypothesis_t best;
    double best_likelihood = -1e100;
    int best_idx = 0;
    int c;

    memset(&best, 0, sizeof(hypothesis_t));
    if (!data || !candidates || n_data == 0 || n_cand == 0) {
        strncpy(best.name, "No valid abduction", 127);
        return best;
    }

    for (c = 0; c < n_cand; c++) {
        /* 简化: 似然 = 假说先验 * 预测准确性 (预测匹配数据的程度) */
        double mean_data = 0.0;
        int i;
        for (i = 0; i < n_data; i++) mean_data += data[i];
        mean_data /= (double)n_data;

        /* 似然: 假说预测 (prior) 与数据均值的匹配度 */
        double pred = candidates[c].prior_probability * mean_data;
        double likelihood = -fabs(pred - mean_data) /
                            (fabs(mean_data) + 1e-12);

        if (likelihood > best_likelihood) {
            best_likelihood = likelihood;
            best_idx = c;
        }
    }

    best = candidates[best_idx];
    best.prior_probability = 1.0 / (1.0 + exp(-best_likelihood));

    return best;
}

/* ── L3: Fisher显著性检验 ────────────────────────────────── */

/* O(1)
 * 知识来源: Fisher (1925) — 显著性检验
 * p-value = P(|T| >= |t_obs| | H0)
 * 使用正态近似: t = (mean - mu0) / (sigma/sqrt(n))
 */
double compute_p_value(double observed_statistic, double null_mean,
                        double null_std, int n_samples, int two_tailed)
{
    double z_stat, p_val;

    if (n_samples <= 0 || null_std <= 0.0) return 1.0;

    /* z = (xbar - mu0) / (sigma / sqrt(n)) */
    z_stat = (observed_statistic - null_mean) /
             (null_std / sqrt((double)n_samples));

    if (two_tailed) {
        /* p = 2 * P(Z > |z| | H0) = 2 * (1 - Phi(|z|)) */
        p_val = 2.0 * (1.0 - normal_cdf_approx(fabs(z_stat)));
    } else {
        /* 单边检验 */
        p_val = 1.0 - normal_cdf_approx(z_stat);
    }

    if (p_val < 0.0) p_val = 0.0;
    if (p_val > 1.0) p_val = 1.0;

    return p_val;
}

/* ── L3: Neyman-Pearson似然比检验 ────────────────────────── */

/* O(n)
 * 知识来源: Neyman & Pearson (1933)
 * Lambda = L(H0|data) / L(H1|data)
 * 对数似然比: sum[(x-mu0)^2 - (x-mu1)^2] / (2*sigma^2)
 */
double neyman_pearson_likelihood_ratio(const double *sample, int n,
                                        double mu0, double mu1, double sigma)
{
    double sum_diff = 0.0;
    int i;

    if (!sample || n <= 0 || sigma <= 0.0) return 1.0;

    for (i = 0; i < n; i++) {
        double diff0 = sample[i] - mu0;
        double diff1 = sample[i] - mu1;
        sum_diff += diff0 * diff0 - diff1 * diff1;
    }

    return exp(-sum_diff / (2.0 * sigma * sigma));
}

/* ── L3: Cohen's d 效应量 ────────────────────────────────── */

/* O(1)
 * 知识来源: Cohen (1988) — 效应量 = 组间差异标准化
 * d = (mean1 - mean2) / pooled_std
 * 解释: small=0.2, medium=0.5, large=0.8
 */
double cohens_d(double mean1, double mean2, double pooled_std)
{
    if (pooled_std <= 0.0) return 0.0;
    return (mean1 - mean2) / pooled_std;
}

/* ── L4: Popper证伪性检验 ────────────────────────────────── */

/* O(1)
 * 知识来源: Popper (1934) — 严格检验 (Severe Test)
 * 判定: 是否可证伪 = 假说是否做出可检验(且失败可能性非零)的预测
 */
int popper_falsifiability_test(const hypothesis_t *h,
                                const experiment_t *e,
                                double significance_level)
{
    if (!h || !e) return 0;

    /* 条件1: 假说必须有可检验的预测 */
    if (h->num_predictions <= 0) return 0;

    /* 条件2: 实验必须足够严格 (p < alpha) */
    if (e->p_value >= significance_level) return 0;

    /* 条件3: 假说必须可被推翻 (is_falsifiable flag) */
    if (!h->is_falsifiable) return 0;

    return 1;
}

/* ── L4: Popper逼真度 (Verisimilitude) ───────────────────── */

/* O(1)
 * 知识来源: Popper (1963) — Conjectures and Refutations
 * Vs(T) = CtT - CtF = (真推论数 - 假推论数) / 总推论数
 * 归一化到 [0,1]: Vs_norm(T) = (真实内容 - 虚假内容) + 0.5
 */
double popper_verisimilitude(int true_consequences, int false_consequences,
                              int total_claims)
{
    double vs;

    if (total_claims <= 0) return 0.5;

    vs = (double)(true_consequences - false_consequences) /
         (double)total_claims;

    /* 映射到 [0, 1] */
    vs = 0.5 + 0.5 * tanh(vs);
    return vs;
}

/* ���� L4: �¿�ķ�굶���� ������������������������������������������������������������������������ */

/* O(1)
 * ֪ʶ��Դ: �¿�ķ������ (14c) + AIC/BICͳ�ƹ�ʽ
 * score = log_likelihood - penalty * num_params
 * ���� penalty = 1 (AIC) �� log(n)/2 (BIC)
 */
double occam_razor_score(const theory_t *t)
{
    if (!t) return 0.0;
    return occam_razor_score_raw(t->num_free_parameters,
                                  log(t->empirical_support + 1e-12),
                                  t->num_explained_phenomena + 10);
}

double occam_razor_score_raw(int num_params, double log_likelihood,
                              int n_data)
{
    double bic_penalty;
    if (n_data <= 0) n_data = 1;
    bic_penalty = (double)num_params * log((double)n_data) / 2.0;
    return log_likelihood - bic_penalty;
}

/* ���� L4: Duhem-Quine�����ۼ��� ���������������������������������������������������������� */

/* O(n_aux)
 * ֪ʶ��Դ: Duhem (1906) & Quine (1951) ��
 *   �����޷���������Ե�����˵; ������������+������˵���屻�졣
 * ��experiment p<0.05ʱ: �����Ǻ������۴�, Ҳ�����Ǹ�����˵����
 * ����: 1=����������������, 0=������˵��������, -1=�޷��ж�
 */
int duhem_quine_holistic_test(const theory_t *theory,
                               const hypothesis_t *aux_hyps, int n_aux,
                               const experiment_t *experiment)
{
    int i;
    double aux_posterior_sum = 0.0;

    if (!theory || !experiment) return -1;

    /* ��ʵ��"����": �����Ǻ������ۻ��Ǹ�����˵���� */
    if (experiment->p_value >= 0.05) return -1;

    /* ������˵�ĺ������֮�� vs ���۵ľ���֧�ֶ� */
    if (aux_hyps) {
        for (i = 0; i < n_aux; i++) {
            aux_posterior_sum += aux_hyps[i].prior_probability;
        }
    }

    /* �򻯵��о�: �����۶���֧�ֶȸ�, �����ܸ�����˵������ */
    if (theory->empirical_support > 0.7 &&
        aux_posterior_sum < theory->empirical_support * (double)n_aux)
        return 0;  /* ������˵������ */

    if (theory->empirical_support < 0.3)
        return 1;  /* �������������� */

    return -1;  /* �޷��ж� */
}

/* ���� L4: ���ظ���Σ��ָ�� �������������������������������������������������������������������� */

/* O(n)
 * ֪ʶ��Դ: ���ظ���Σ������ (Ioannidis 2005, Open Science Collaboration 2015)
 * ����p-curve����ƫ�ȷ���
 */
double reproducibility_crisis_index(const experiment_t *experiments,
                                     int n_experiments)
{
    int i;
    int significant_count = 0;
    int total_count = 0;
    double sum_p = 0.0;

    if (!experiments || n_experiments <= 0) return 0.0;

    for (i = 0; i < n_experiments; i++) {
        if (experiments[i].is_reproduced) {
            significant_count++;
        }
        total_count++;
        sum_p += experiments[i].p_value;
    }

    if (total_count == 0) return 0.0;

    /* ָ��: (���ظ��ı���) * (ƽ��������) */
    {
        double repro_rate = (double)significant_count / (double)total_count;
        double avg_significance = 1.0 - sum_p / (double)total_count;
        /* 1.0 = ��ȫ���ظ�, 0.0 = �޷��ظ� */
        return repro_rate * 0.5 + avg_significance * 0.5;
    }
}

/* ���� L4: Popper�����׼ ������������������������������������������������������������������������ */

/* O(1)
 * ֪ʶ��Դ: Popper (1934/1959) �� ��ѧ��ǿ�ѧ�Ļ���
 *   ��ѧ: ��֤α + �����ɼ����Ԥ��
 *   �ǿ�ѧ: ����֤α (������˼���塢������� �� Popper��Ϊ)
 * ����:
 *   1. ��˵�����֤α
 *   2. ��˵����������1���ɼ���Ԥ��
 *   3. ��˵���뾭����1���ϸ����
 */
int popper_demarcation_criterion(const hypothesis_t *h)
{
    if (!h) return 0;

    if (!h->is_falsifiable) return 0;
    if (h->num_predictions <= 0) return 0;
    /* �������� = ��ʧ�ܵĿ���, ����δʧ�� */
    if (h->num_failed_tests > 0) {
        /* ���ѱ�֤α, ���ǿ�ѧ (��ѧ��˵�ɱ��Ʒ�) */
        /* �������ʧ����δ�޸�, ����� */
    }

    return 1;
}

/* ���� ��ѧ��ͬ�干ʶ�� ���������������������������������������������������������������������������� */

/* O(n)
 * ֪ʶ��Դ: Kitcher (1993) �� ��ѧ��ʶ���γ�
 * ��ʶ = �Զ���������۵ı�׼���
 */
double scientific_consensus_measure(const theory_t *theories,
                                     int n_theories)
{
    int i;
    double mean_occam = 0.0;
    double sum_sq_diff = 0.0;

    if (!theories || n_theories <= 1) return 1.0;

    for (i = 0; i < n_theories; i++) {
        mean_occam += theories[i].occam_score;
    }
    mean_occam /= (double)n_theories;

    for (i = 0; i < n_theories; i++) {
        double diff = theories[i].occam_score - mean_occam;
        sum_sq_diff += diff * diff;
    }

    {
        double std_occam = sqrt(sum_sq_diff / (double)n_theories);
        if (std_occam < 1e-12) return 1.0;
        /* ��ʶ = 1 / (1 + std): ��׼��Խ��, ��ʶԽ�� */
        return 1.0 / (1.0 + std_occam);
    }
}

/* ���� ��ѧ�ﾳ���� ���������������������������������������������������������������������������������� */

void scientific_context_init(scientific_context_t *ctx)
{
    if (!ctx) return;
    ctx->hypotheses = NULL;
    ctx->num_hypotheses = 0;
    ctx->experiments = NULL;
    ctx->num_experiments = 0;
    ctx->theories = NULL;
    ctx->num_theories = 0;
    ctx->evidence_chain = NULL;
    ctx->num_evidence = 0;
}

void scientific_context_free(scientific_context_t *ctx)
{
    if (!ctx) return;
    free(ctx->hypotheses);
    free(ctx->experiments);
    free(ctx->theories);
    free(ctx->evidence_chain);
    scientific_context_init(ctx);
}

