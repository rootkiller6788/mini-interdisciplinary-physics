/**
 * scientometrics.h — 科学计量学 / Science of Science
 *
 * 覆盖知识点 (L1-L7):
 *   L1: paper_t, author_t, citation_network_t 结构定义
 *   L2: 引用网络 / 合作网络 / 科学影响力概念
 *   L3: 图论在科学计量中的数学结构
 *   L4: Lotka 定律 / Bradford 定律 / Zipf 定律
 *   L5: h-index / g-index / 影响因子计算
 *   L6: 物理学引用网络经典分析 (APS数据集模式)
 *   L7: 科研评估 / 资助决策 / 科技政策应用
 *
 * 参考教材:
 *   - de Solla Price, Little Science, Big Science (1963)
 *   - Hirsch, An index to quantify an individual's scientific research output (2005, PNAS)
 *   - Garfield, Citation Indexing (1979)
 *   - Fortunato et al., Science of Science (2018, Science)
 *
 * 课程对标:
 *   - UChicago Knowledge Lab: Metaknowledge
 *   - Indiana Bloomington: Complex Networks & Systems
 *   - Barabasi Lab: Network Science
 */

#ifndef SCIENTOMETRICS_H
#define SCIENTOMETRICS_H

#include <stddef.h>

/* ── 论文结构体 ─────────────────────────────────────────── */
typedef struct {
    char   title[256];
    int    year;
    int    num_authors;
    int    author_ids[64];     /* 作者 ID 列表, -1终止 */
    int    num_citations;      /* 被引用次数 */
    int    num_references;     /* 引用次数 */
    int    reference_ids[128]; /* 参考文献 ID, -1终止 */
    char   journal[128];
    double novelty_score;      /* [0,1] 新颖性评分 */
    int    is_interdisciplinary; /* 跨学科标记 */
} paper_t;

/* ── 作者结构体 ─────────────────────────────────────────── */
typedef struct {
    char   name[128];
    int    num_papers;
    int    paper_ids[256];     /* -1终止 */
    int    total_citations;
    int    h_index;
    int    g_index;
    double i10_index;          /* 被引不少于10次的论文数 */
    int    first_paper_year;
    int    last_paper_year;
    double career_length;
    double productivity;       /* papers/year */
} author_t;

/* ── 引用网络结构体 ─────────────────────────────────────── */
typedef struct {
    paper_t  *papers;
    int       num_papers;
    int       cap_papers;
    author_t *authors;
    int       num_authors;
    int       cap_authors;
    /* 邻接矩阵: citation_matrix[i][j] = c → paper i 引用 paper j */
    int     **citation_matrix;
    int       num_papers_alloc; /* 分配的行/列数 */
} citation_network_t;

/* ── 合作网络边 ─────────────────────────────────────────── */
typedef struct {
    int    author_i;
    int    author_j;
    int    num_co_authored_papers;
    double jaccard_similarity;
} coauthorship_edge_t;

/* ── 合作网络结构体 ─────────────────────────────────────── */
typedef struct {
    int               num_authors;
    coauthorship_edge_t *edges;
    int               num_edges;
    int               cap_edges;
} coauthorship_network_t;

/* ── h-index 计算器 ─────────────────────────────────────── */
typedef struct {
    int   *citation_counts;    /* 排序后的引次数组 */
    int    n_papers;
    int    h_value;
} h_index_result_t;

/* ── API 声明 ────────────────────────────────────────────── */

/* L1: 论文管理 */
paper_t* paper_create(const char *title, int year, int num_auth, const int *ids);
void paper_free(paper_t *p);

/* L1: 作者管理 */
author_t* author_create(const char *name);
void author_free(author_t *a);

/* L2: h-index 计算 (Hirsch, 2005) */
int compute_h_index(const int *citation_counts, int n_papers);
h_index_result_t* compute_h_index_detailed(const int *citations, int n_papers);
void h_index_result_free(h_index_result_t *r);

/* L3: g-index 计算 (Egghe, 2006) — h-index 的泛化 */
int compute_g_index(const int *citation_counts, int n_papers);

/* L3: i10-index 计算 (Google Scholar) */
int compute_i10_index(const int *citation_counts, int n_papers);

/* L4: Lotka 定律 — 生产力分布: f(n) ~ C / n^α */
double lotka_law_productivity(int n_papers, double constant, double alpha);
double lotka_law_alpha_estimate(const int *paper_counts_per_author,
                                 int n_authors);

/* L4: Bradford 定律 — 期刊分散规律 */
int bradford_law_zones(const int *journal_paper_counts, int n_journals,
                        int *zone_boundaries, int n_zones);

/* L4: Zipf 定律 — 词频排名分布 */
double zipf_law(int rank, double constant, double exponent);
double zipf_exponent_estimate(const double *frequencies, int n_ranks);

/* L5: 影响因子计算 (Journal Impact Factor) */
double compute_impact_factor(int citations_to_year_n, int citable_items);

/* L5: 引用网络分析 */
citation_network_t* citation_network_create(void);
void citation_network_free(citation_network_t *cn);
int  citation_network_add_paper(citation_network_t *cn, const paper_t *p);
int  citation_network_add_author(citation_network_t *cn, const author_t *a);
int  citation_network_add_citation(citation_network_t *cn,
                                    int citing_paper, int cited_paper);
int  citation_network_build_adjacency(citation_network_t *cn);

/* L5: PageRank 变体 — 论文重要性排序 */
int compute_pagerank_for_papers(const citation_network_t *cn,
                                 double damping, int n_iterations,
                                 double *pagerank_scores);

/* L6: 引用网络的聚类系数 */
double citation_clustering_coefficient(const citation_network_t *cn);

/* L6: 引用网络的度分布 */
int citation_degree_distribution(const citation_network_t *cn,
                                  int *out_degree_dist, int *in_degree_dist,
                                  int max_degree);

/* L5: 合作网络构建 */
coauthorship_network_t* coauthorship_network_create(void);
void coauthorship_network_free(coauthorship_network_t *net);
int  coauthorship_network_add_edge(coauthorship_network_t *net,
                                    int a_i, int a_j, int num_papers);

/* L6: Erdos 数分析 — 合作距离 */
int compute_erdos_number(const coauthorship_network_t *net,
                          int start_author, int *erdos_numbers);

/* L7: 科学研究影响力综合评分 (Altmetrics 概念) */
double compute_altmetric_score(const paper_t *p, int twitter_mentions,
                                int news_outlets, int blogs, int wiki_refs);

/* L7: 科学合作的学科交叉度 */
double interdisciplinarity_index(const paper_t *papers, int n_papers);

/* L7: 预测科学研究热点 (基于引用增长率) */
int predict_emerging_topics(const citation_network_t *cn,
                             double growth_threshold,
                             int *emerging_paper_ids, int max_ids);

/* L8: 引用网络的社区发现 (Girvan-Newman 算法) */
int girvan_newman_communities(const citation_network_t *cn,
                               int *community_labels, int max_communities);

/* L8: Price 定律 — 科学增长的指数规律 */
double price_law_of_growth(double initial_size, double growth_rate,
                            double t_years);

#endif /* SCIENTOMETRICS_H */
