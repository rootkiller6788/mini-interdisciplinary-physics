/**
 * physics_history.h — 物理学史数据结构与分析
 *
 * 覆盖知识点 (L1 Definitions + L2 Core Concepts):
 *   - 物理学家 (Physicist) 结构体: 年代/国籍/贡献
 *   - 科学发现 (Discovery) 结构体: 时间线/影响力/范式归属
 *   - 研究纲领 (Research Program) 结构体: Lakatos 硬核/保护带
 *   - 物理学发展阶段的六时期分类 (Epoch)
 *   - 库恩范式 (Paradigm) 与不可通约性
 *   - 学术谱系与影响力网络
 *
 * 参考教材:
 *   - Kuhn, The Structure of Scientific Revolutions (1962)
 *   - Holton & Brush, Physics, the Human Adventure (2001)
 *   - Lakatos, The Methodology of Scientific Research Programmes (1978)
 *   - Cohen, The Newtonian Revolution (1980)
 *
 * 课程对标:
 *   - Cambridge Part II: History and Philosophy of Science
 *   - Stanford PHYSICS 240: History of Physics
 *   - Princeton: History of Science Program
 *   - Harvard: History of Science Department curriculum
 */

#ifndef PHYSICS_HISTORY_H
#define PHYSICS_HISTORY_H

#include <stddef.h>

/* ── 物理学发展阶段 (Epoch) ────────────────────────────── */
typedef enum {
    PHYS_EPOCH_ANCIENT,        /* 古代: 前6c–5c (Aristotle, Archimedes) */
    PHYS_EPOCH_MEDIEVAL,       /* 中世纪: 5c–15c (Alhazen, Buridan)     */
    PHYS_EPOCH_RENAISSANCE,    /* 文艺复兴: 15c–17c (Copernicus, Galilei) */
    PHYS_EPOCH_CLASSICAL,      /* 经典: 17c–19c (Newton, Maxwell)      */
    PHYS_EPOCH_MODERN,         /* 现代: 19c中–20c中 (Planck, Einstein) */
    PHYS_EPOCH_CONTEMPORARY,   /* 当代: 20c中–今 (Feynman, Higgs)      */
    PHYS_EPOCH_COUNT
} physics_epoch_t;

/* ── 物理学分支 (Branch) ────────────────────────────────── */
typedef enum {
    PHYS_BRANCH_MECHANICS,
    PHYS_BRANCH_ELECTROMAGNETISM,
    PHYS_BRANCH_THERMODYNAMICS,
    PHYS_BRANCH_OPTICS,
    PHYS_BRANCH_ACOUSTICS,
    PHYS_BRANCH_QUANTUM_MECHANICS,
    PHYS_BRANCH_RELATIVITY,
    PHYS_BRANCH_NUCLEAR,
    PHYS_BRANCH_PARTICLE,
    PHYS_BRANCH_CONDENSED_MATTER,
    PHYS_BRANCH_ASTROPHYSICS,
    PHYS_BRANCH_COSMOLOGY,
    PHYS_BRANCH_PLASMA,
    PHYS_BRANCH_BIOPHYSICS,
    PHYS_BRANCH_COMPUTATIONAL,
    PHYS_BRANCH_INTERDISCIPLINARY,
    PHYS_BRANCH_COUNT
} physics_branch_t;

/* ── 物理学家结构体 ─────────────────────────────────────── */
typedef struct {
    char  name[128];
    int   birth_year;          /* 负数 = BC */
    int   death_year;          /* 0 = 仍在世 */
    char  nationality[64];
    char  institution[128];
    physics_epoch_t epoch;
    int   num_major_works;
    int   num_doctoral_students;
} physicist_t;

/* ── 科学发现结构体 ─────────────────────────────────────── */
typedef struct {
    char  description[256];
    int   year;
    int   discoverer_id;       /* physicist_t 数组索引, -1=未知 */
    physics_branch_t branch;
    double significance;       /* [0.0, 1.0] 历史重要性 */
    int   citations_century;   /* 随后100年的引次估计 */
    int   prerequisite_ids[8]; /* 前置发现索引, -1终止 */
} discovery_t;

/* ── 库恩范式结构体 ─────────────────────────────────────── */
typedef struct {
    char  name[128];
    int   start_year;
    int   end_year;            /* 0 = 仍在进行 */
    int   key_physicist_ids[16]; /* 核心物理学家, -1终止 */
    char  core_commitments[512];
    int   num_anomalies;
    double crisis_level;       /* [0.0, 1.0] */
} paradigm_t;

/* ── 拉卡托斯研究纲领结构体 ─────────────────────────────── */
typedef struct {
    char  name[128];
    char  hard_core[512];       /* 硬核——不可否证的假设 */
    char  protective_belt[512]; /* 保护带——可调的辅助假设 */
    int   heuristic_type;       /* 0=positive(前进) 1=negative(后退) */
    double progress_rate;
    double degeneration_rate;
    int   start_year;
    int   end_year;             /* 0=ongoing */
} research_program_t;

/* ── 物理学时间线结构体 ─────────────────────────────────── */
typedef struct {
    physicist_t       *physicists;
    int                num_physicists;
    int                cap_physicists;
    discovery_t       *discoveries;
    int                num_discoveries;
    int                cap_discoveries;
    paradigm_t        *paradigms;
    int                num_paradigms;
    int                cap_paradigms;
    research_program_t *programs;
    int                 num_programs;
    int                 cap_programs;
} physics_timeline_t;

/* ── 物理学史知识谱系节点 ────────────────────────────────── */
typedef struct {
    int    physicist_id;
    int    advisor_id;          /* 导师ID, -1=无 */
    double influence_score;     /* 对物理学的影响评分 */
    int    generation;          /* 代际: Newton=0, 学生=1, 学生的学生=2 ... */
} genealogy_node_t;

/* ── API 声明 ────────────────────────────────────────────── */

const char* physics_epoch_to_string(physics_epoch_t epoch);
const char* physics_branch_to_string(physics_branch_t branch);

void physicist_init(physicist_t *p, const char *name, int birth, int death,
                    const char *nationality, const char *institution,
                    physics_epoch_t epoch);

void discovery_init(discovery_t *d, const char *desc, int year,
                    int discoverer_id, physics_branch_t branch,
                    double significance, const int *prereqs, int num_prereqs);

void paradigm_init(paradigm_t *p, const char *name, int start, int end,
                   const int *physicist_ids, int num_ids,
                   const char *core_commitments);

void paradigm_add_anomaly(paradigm_t *p);
void paradigm_update_crisis(paradigm_t *p, int current_year);

void research_program_init(research_program_t *rp, const char *name,
                           const char *hard_core, const char *protective_belt,
                           int start_year);
int  research_program_assess(const research_program_t *rp);

void timeline_init(physics_timeline_t *t);
void timeline_free(physics_timeline_t *t);
int  timeline_add_physicist(physics_timeline_t *t, const physicist_t *p);
int  timeline_add_discovery(physics_timeline_t *t, const discovery_t *d);
int  timeline_add_paradigm(physics_timeline_t *t, const paradigm_t *p);
int  timeline_add_program(physics_timeline_t *t, const research_program_t *rp);
int  timeline_num_discoveries_in_branch(const physics_timeline_t *t,
                                         physics_branch_t branch);
int  timeline_count_epoch(const physics_timeline_t *t, physics_epoch_t epoch);
int  timeline_find_paradigm_for_year(const physics_timeline_t *t, int year);
void timeline_build_default(physics_timeline_t *t);

double compute_kuhnian_exemplar_similarity(const paradigm_t *p1,
                                            const paradigm_t *p2);
double compute_incommensurability_index(double exemplar_similarity);

int  rank_physicists_by_influence(const physics_timeline_t *t,
                                   int *ranked_indices, int max_indices);
double compute_paradigm_shift_likelihood(double crisis_level,
                                          double alternative_quality,
                                          double k, double x0);

/**
 * physics_history_pi_experiment: 验证Pi值的历史测量精度演进
 * 知识来源: Beckmann, A History of Pi (1971)
 * O(1)
 */
double physics_history_pi_precision_for_year(int year);

/**
 * compute_century_discovery_density: 计算某世纪每十年的发现密度
 * 知识来源: de Solla Price, Little Science, Big Science (1963)
 * 公式: discoveries / (有效年数/10)
 * O(n)
 */
double compute_century_discovery_density(const physics_timeline_t *t,
                                          int century_start, int century_end);

/**
 * timeline_find_kuhn_anomaly_trigger: 检测异常是否可能触发危机
 * 知识来源: Kuhn §6 — 当异常威胁到范式的核心承诺时触发危机
 * 返回: 1=触发, 0=未触发
 * O(1)
 */
int timeline_find_kuhn_anomaly_trigger(const paradigm_t *p, int anomaly_count);

#endif /* PHYSICS_HISTORY_H */
