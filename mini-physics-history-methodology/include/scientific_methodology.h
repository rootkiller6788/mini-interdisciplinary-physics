/**
 * scientific_methodology.h — 科学方法论形式化框架
 *
 * 覆盖知识点 (L1-L4):
 *   L1: hypothesis_t, experiment_t, theory_t, evidence_t 结构定义
 *   L2: 归纳法、演绎法、假说-演绎法的形式化
 *   L3: 统计推断 (p-value, 置信区间, 效应量)
 *   L4: 波普尔证伪主义 / 奥卡姆剃刀 / 可重复性准则
 *
 * 参考教材:
 *   - Popper, The Logic of Scientific Discovery (1934/1959)
 *   - Hempel, Philosophy of Natural Science (1966)
 *   - Mayo, Error and the Growth of Experimental Knowledge (1996)
 *   - Pearl, Causality (2000/2009)
 *
 * 课程对标:
 *   - MIT STS.003: The Rise of Modern Science
 *   - Oxford: Philosophy of Physics
 *   - LSE: Philosophy of Science MSc
 *   - Cambridge Part II: Philosophy of Science
 */

#ifndef SCIENTIFIC_METHODOLOGY_H
#define SCIENTIFIC_METHODOLOGY_H

#include <stddef.h>

/* ── 假说类型 ──────────────────────────────────────────── */
typedef enum {
    HYPOTHESIS_NULL,           /* H₀: 无效假说 */
    HYPOTHESIS_ALTERNATIVE,    /* H₁: 备择假说 */
    HYPOTHESIS_WORKING,        /* 工作假说 (未形式化) */
    HYPOTHESIS_AUXILIARY       /* 辅助假说 (Duhem-Quine 论文) */
} hypothesis_type_t;

/* ── 假说结构体 ────────────────────────────────────────── */
typedef struct {
    char name[128];
    char statement[512];       /* 自然语言陈述 */
    hypothesis_type_t type;
    double prior_probability;  /* 先验概率 P(H) */
    int    num_predictions;    /* 做出的可检验预测数 */
    int    num_failed_tests;   /* 失败的检验次数 */
    int    is_falsifiable;     /* 是否可证伪 (Popper 划界准则) */
} hypothesis_t;

/* ── 实验设计类型 ──────────────────────────────────────── */
typedef enum {
    EXPERIMENT_CONTROLLED,     /* 受控实验 */
    EXPERIMENT_NATURAL,        /* 自然实验 */
    EXPERIMENT_OBSERVATIONAL,  /* 观测性研究 */
    EXPERIMENT_THOUGHT         /* 思想实验 (Einstein / Galileo) */
} experiment_type_t;

/* ── 实验结构体 ────────────────────────────────────────── */
typedef struct {
    char name[128];
    char description[512];
    experiment_type_t type;
    int    year;
    double sample_size;        /* 样本量 */
    double p_value;            /* p值 */
    double effect_size;        /* 效应量 (Cohen's d) */
    double confidence_level;   /* 置信水平 [0, 1] */
    int    is_reproduced;      /* 是否被独立重复 */
    int    reproducibility_count; /* 独立重复成功次数 */
} experiment_t;

/* ── 理论结构体 ────────────────────────────────────────── */
typedef struct {
    char name[128];
    char core_equation[256];   /* 核心方程 (LaTeX 语法) */
    int   num_free_parameters;
    int   num_predicted_phenomena;
    int   num_explained_phenomena;
    double occam_score;        /* 奥卡姆得分: 解释力/复杂度 */
    int   is_falsified;        /* 是否已被证伪 */
    double empirical_support;  /* 经验支持度 [0, 1] */
} theory_t;

/* ── 证据结构体 ────────────────────────────────────────── */
typedef struct {
    int    experiment_id;
    int    hypothesis_id;
    double bayes_factor;       /* BF₁₀ = P(D|H₁)/P(D|H₀) */
    double likelihood_ratio;
    int    supports_hypothesis; /* 1=支持, -1=反对, 0=中性 */
    double strength_of_evidence; /* [0, 1] */
} evidence_t;

/* ── 科学推理链 ────────────────────────────────────────── */
typedef struct {
    hypothesis_t *hypotheses;
    int           num_hypotheses;
    experiment_t *experiments;
    int           num_experiments;
    theory_t     *theories;
    int           num_theories;
    evidence_t   *evidence_chain;
    int           num_evidence;
} scientific_context_t;

/* ── API 声明 ────────────────────────────────────────────── */

/* L2: 归纳推理 — 从特例到一般 */
hypothesis_t inductive_inference(const double *observations, int n_obs,
                                  int max_generalizations);

/* L2: 演绎推理 — 从一般到特例 (假说-演绎法的演绎阶段) */
int deductive_prediction(const hypothesis_t *h,
                          double *prediction, int n_predictions);

/* L2: 溯因推理 (Abduction) — 从观察结果反推最可能的解释 (Peirce, 1903) */
hypothesis_t abductive_inference(const double *data, int n_data,
                                  const hypothesis_t *candidates, int n_cand);

/* L3: Fisher 显著性检验 */
double compute_p_value(double observed_statistic, double null_mean,
                        double null_std, int n_samples, int two_tailed);

/* L3: Neyman-Pearson 似然比检验 */
double neyman_pearson_likelihood_ratio(const double *sample, int n,
                                        double mu0, double mu1, double sigma);

/* L3: Cohen's d 效应量计算 */
double cohens_d(double mean1, double mean2, double pooled_std);

/* L4: Popper 证伪性检验 — 严格检验 (severe test) */
int popper_falsifiability_test(const hypothesis_t *h,
                                const experiment_t *e,
                                double significance_level);

/* L4: Popper 逼真度 (verisimilitude) — 理论接近真理的程度 */
double popper_verisimilitude(int true_consequences, int false_consequences,
                              int total_claims);

/* L4: 奥卡姆剃刀评分 — 惩罚复杂度的信息准则 */
double occam_razor_score(const theory_t *t);
double occam_razor_score_raw(int num_params, double log_likelihood,
                              int n_data);

/* L4: Duhem-Quine 论文处理 — 检验是理论整体被检 */
int duhem_quine_holistic_test(const theory_t *theory,
                               const hypothesis_t *aux_hyps, int n_aux,
                               const experiment_t *experiment);

/* L4: 可重复性危机指标 — 基于 p-curve 分析 */
double reproducibility_crisis_index(const experiment_t *experiments,
                                     int n_experiments);

/* L4: 波普尔划界问题 — 区分科学与非科学 */
int popper_demarcation_criterion(const hypothesis_t *h);

/* 辅助: 科学共同体共识度 (Kitcher, 1993) */
double scientific_consensus_measure(const theory_t *theories,
                                     int n_theories);

/* 科学语境的初始化与清理 */
void scientific_context_init(scientific_context_t *ctx);
void scientific_context_free(scientific_context_t *ctx);

#endif /* SCIENTIFIC_METHODOLOGY_H */
