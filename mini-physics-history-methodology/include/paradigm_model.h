/**
 * paradigm_model.h — 库恩范式转换动力学模型
 *
 * 覆盖知识点 (L2-L6):
 *   L2: 库恩科学革命理论的核心概念形式化
 *   L3: 范式转换的数学建模 (差分方程 / logistic 扩散)
 *   L4: 科学革命判定准则
 *   L5: 范式生命周期模拟算法
 *   L6: 哥白尼革命、相对论革命、量子革命的历史模拟
 *
 * 参考教材:
 *   - Kuhn, The Structure of Scientific Revolutions (1962; 1970 postscript)
 *   - Lakatos & Musgrave (eds.), Criticism and the Growth of Knowledge (1970)
 *   - Kitcher, The Advancement of Science (1993)
 *   - Weinberg, To Explain the World (2015)
 *
 * 课程对标:
 *   - Princeton PHY 312: History and Philosophy of 20th Century Science
 *   - Stanford STS 101: Science, Technology, and Society
 *   - Cambridge Part II HPS: Paradigms and Revolutions
 *   - UChicago: Kuhn and the Philosophy of Science
 */

#ifndef PARADIGM_MODEL_H
#define PARADIGM_MODEL_H

#include <stddef.h>
#include "physics_history.h"

/* ── 范式生命周期阶段 ──────────────────────────────────── */
typedef enum {
    PARADIGM_PHASE_PRESCIENCE,     /* 前科学: 无共识, 学派纷争 */
    PARADIGM_PHASE_NORMAL_SCIENCE, /* 常规科学: 解谜活动 */
    PARADIGM_PHASE_ANOMALY_BUILD,  /* 异常积累: 谜题抵抗解法 */
    PARADIGM_PHASE_CRISIS,         /* 危机: 范式核心受质疑 */
    PARADIGM_PHASE_REVOLUTION,     /* 科学革命: 新旧范式竞争 */
    PARADIGM_PHASE_NEW_NORMAL,     /* 新常规科学: 新范式确立 */
    PARADIGM_PHASE_COUNT
} paradigm_phase_t;

/* ── 教科书重写模型 ────────────────────────────────────── */
typedef struct {
    int    paradigm_id;
    int    year_written;
    char   title[128];
    double percent_old_paradigm;   /* 旧范式内容占比 */
    double percent_new_paradigm;   /* 新范式内容占比 */
    int    hides_revolution_flag;  /* Kuhn: 教科书掩盖科学革命 */
} textbook_t;

/* ── 异常结构体 ────────────────────────────────────────── */
typedef struct {
    char   description[256];
    int    year_noticed;
    int    paradigm_id;
    double severity;            /* [0,1] 对范式核心的威胁度 */
    int    resolved;            /* 是否已被解决 */
    int    resolution_year;
    int    respawned_hypotheses; /* 激发的特设假说数量 */
} anomaly_t;

/* ── 范式竞争模型 ──────────────────────────────────────── */
typedef struct {
    paradigm_t old_paradigm;
    paradigm_t new_paradigm;
    double    acceptance_rate;   /* 新范式接受比例 [0,1] */
    double    conversion_speed;  /* 科学家转换速率 */
    int       revolution_year;
    int       generation_gap;    /* 代际差异: 年轻科学家更易接受 */
} paradigm_competition_t;

/* ── 科学生态系统 ──────────────────────────────────────── */
typedef struct {
    paradigm_t    *paradigms;
    int            num_paradigms;
    anomaly_t     *anomalies;
    int            num_anomalies;
    textbook_t    *textbooks;
    int            num_textbooks;
    paradigm_competition_t *competitions;
    int                     num_competitions;
    /* 科学家群体: 每个科学家的范式忠诚度 */
    double        *scientist_allegiances;
    int            num_scientists;
} science_ecosystem_t;

/* ── API 声明 ────────────────────────────────────────────── */

/* L2: 范式阶段判定 */
paradigm_phase_t paradigm_determine_phase(const paradigm_t *p, int current_year);

/* L3: 范式转换 logistic 扩散模型 */
double paradigm_logistic_adoption(double t, double r, double K, double t0);
double paradigm_adoption_at_year(double start_year, double max_adoption,
                                  double growth_rate, double midpoint_year,
                                  int query_year);

/* L4: 库恩科学革命判定准则 */
int kuhn_revolution_criteria(const paradigm_competition_t *comp);
int kuhn_crisis_detection_threshold(const paradigm_t *p);
int kuhn_incommensurability_threshold(double incommensurability_index);

/* L5: 范式生命周期模拟 (前科学 → 常规科学 → 危机 → 革命 → 新常规) */
int paradigm_lifecycle_simulate(paradigm_t *p, int start_year, int end_year,
                                 double anomaly_rate,
                                 paradigm_competition_t *result);

/* L6: 哥白尼革命历史模拟 */
void simulate_copernican_revolution(paradigm_competition_t *result);

/* L6: 相对论革命历史模拟 (Newton→Einstein) */
void simulate_relativity_revolution(paradigm_competition_t *result);

/* L6: 量子力学革命历史模拟 (classical→quantum) */
void simulate_quantum_revolution(paradigm_competition_t *result);

/* L2: 科学家代际转换效应 (Planck 原则: 新科学真理靠老一辈去世而胜利) */
double planck_principle_effect(int scientist_age, int revolution_year,
                                double base_acceptance);

/* L3: 范式竞争多体模型 — 科学家在范式间切换 */
int paradigm_competition_multibody(paradigm_competition_t *comp,
                                    double *allegiances, int n_scientists,
                                    int n_iterations, double temperature);

/* L3: 异常累积动力学 — 指数增长 vs 线性吸收 */
void anomaly_accumulation_dynamics(double discovery_rate,
                                    double resolution_rate,
                                    double initial_anomalies,
                                    double t_max, double dt,
                                    double *trajectory, int *n_points);

/* 工具: 计算科学革命的 "发生年份" 判定 */
int detect_revolution_year(const paradigm_competition_t *comp,
                            double threshold);

science_ecosystem_t* science_ecosystem_create(void);
void science_ecosystem_free(science_ecosystem_t *eco);

/* L7: 教科书历史重写检测 — Kuhn 论教科书如何掩盖革命 */
int textbook_rewrite_analysis(const textbook_t *textbooks, int n_textbooks,
                               int paradigm_birth_year,
                               double *suppression_index);

/* L2: Feyerabend 认识论无政府主义 — "怎么都行" */
double feyerabend_anarchism_index(const paradigm_t *paradigms, int n_par);

/* L4: 不可通约性判断 — 全局对比 */
int are_paradigms_incommensurable(const paradigm_t *p1, const paradigm_t *p2,
                                   double threshold);

#endif /* PARADIGM_MODEL_H */
