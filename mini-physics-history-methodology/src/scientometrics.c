/**
 * scientometrics.c â€” ç§‘å­¦è®¡é‡å­¦å®ç°
 *
 * çŸ¥è¯†ç‚¹å®ç°:
 *   L1: paper_t / author_t ç®¡ç†
 *   L2: h-index è®¡ç®— (Hirsch, 2005)
 *   L3: g-index (Egghe, 2006) / i10-index
 *   L4: Lotkaå®šå¾‹ / Bradfordå®šå¾‹ / Zipfå®šå¾‹
 *   L5: å½±å“å› å­ / PageRank for papers / å¼•ç”¨ç½‘ç»œæ„å»º
 *   L6: èšç±»ç³»æ•° / åº¦åˆ†å¸ƒ / Erdosæ•°
 *   L7: Altmetrics / è·¨å­¦ç§‘æŒ‡æ•° / æ–°å…´ä¸»é¢˜é¢„æµ‹
 *   L8: Girvan-Newmanç¤¾åŒºå‘ç° / Priceç§‘å­¦å¢é•¿å®šå¾‹
 *
 * ç®—æ³•æ¥æº:
 *   - Hirsch (2005): h-index
 *   - Egghe (2006): g-index
 *   - Garfield (1979): Citation Indexing
 *   - Newman (2004): Girvan-Newman algorithm
 *   - de Solla Price (1963): Exponential growth of science
 */

#include "../include/scientometrics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* â”€â”€ æ¯”è¾ƒå‡½æ•° (qsort) â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */
static int compare_int_desc(const void *a, const void *b)
{
    return (*(const int*)b - *(const int*)a);
}

/* â”€â”€ L1: è®ºæ–‡/ä½œè€…ç®¡ç† â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

paper_t* paper_create(const char *title, int year, int num_auth, const int *ids)
{
    paper_t *p;
    int i;
    p = (paper_t*)calloc(1, sizeof(paper_t));
    if (!p) return NULL;
    if (title) { strncpy(p->title, title, 255); p->title[255]='\0'; }
    p->year = year;
    p->num_authors = num_auth;
    for (i = 0; i < 64; i++) p->author_ids[i] = -1;
    if (ids && num_auth > 0) {
        int n = num_auth < 64 ? num_auth : 64;
        for (i = 0; i < n; i++) p->author_ids[i] = ids[i];
    }
    p->num_citations = 0;
    p->num_references = 0;
    for (i = 0; i < 128; i++) p->reference_ids[i] = -1;
    strncpy(p->journal, "Unknown", 127);
    p->novelty_score = 0.5;
    p->is_interdisciplinary = 0;
    return p;
}

void paper_free(paper_t *p) { free(p); }

author_t* author_create(const char *name)
{
    author_t *a;
    int i;
    a = (author_t*)calloc(1, sizeof(author_t));
    if (!a) return NULL;
    if (name) { strncpy(a->name, name, 127); a->name[127]='\0'; }
    for (i = 0; i < 256; i++) a->paper_ids[i] = -1;
    a->h_index = 0;
    a->g_index = 0;
    a->i10_index = 0.0;
    a->productivity = 0.0;
    return a;
}

void author_free(author_t *a) { free(a); }

/* â”€â”€ L2: h-index è®¡ç®— â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n log n) â€” éœ€è¦æ’åº
 * çŸ¥è¯†æ¥æº: Hirsch (2005), PNAS 102(46): 16569
 *
 * å®šä¹‰: h = max(k) such that è‡³å°‘æœ‰ k ç¯‡è®ºæ–‡å„æœ‰ â‰¥ k æ¬¡å¼•ç”¨
 */
int compute_h_index(const int *citation_counts, int n_papers)
{
    int *sorted;
    int i, h = 0;
    if (!citation_counts || n_papers <= 0) return 0;

    sorted = (int*)malloc((size_t)n_papers * sizeof(int));
    if (!sorted) return 0;
    memcpy(sorted, citation_counts, (size_t)n_papers * sizeof(int));
    qsort(sorted, (size_t)n_papers, sizeof(int), compare_int_desc);

    for (i = 0; i < n_papers; i++) {
        if (sorted[i] >= i + 1) h = i + 1;
        else break;
    }

    free(sorted);
    return h;
}

h_index_result_t* compute_h_index_detailed(const int *citations, int n_papers)
{
    h_index_result_t *r;
    if (!citations || n_papers <= 0) return NULL;
    r = (h_index_result_t*)calloc(1, sizeof(h_index_result_t));
    if (!r) return NULL;
    r->citation_counts = (int*)malloc((size_t)n_papers * sizeof(int));
    if (!r->citation_counts) { free(r); return NULL; }
    memcpy(r->citation_counts, citations, (size_t)n_papers * sizeof(int));
    r->n_papers = n_papers;
    qsort(r->citation_counts, (size_t)n_papers, sizeof(int), compare_int_desc);
    r->h_value = compute_h_index(citations, n_papers);
    return r;
}

void h_index_result_free(h_index_result_t *r)
{
    if (!r) return;
    free(r->citation_counts);
    free(r);
}

/* â”€â”€ L3: g-index â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n log n)
 * çŸ¥è¯†æ¥æº: Egghe (2006), Scientometrics 69(1): 131-152
 *
 * å®šä¹‰: g = max(k) s.t. sum_{i=1..k} citations_i >= k^2
 */
int compute_g_index(const int *citation_counts, int n_papers)
{
    int *sorted;
    int i, g = 0;
    int cumsum = 0;
    if (!citation_counts || n_papers <= 0) return 0;

    sorted = (int*)malloc((size_t)n_papers * sizeof(int));
    if (!sorted) return 0;
    memcpy(sorted, citation_counts, (size_t)n_papers * sizeof(int));
    qsort(sorted, (size_t)n_papers, sizeof(int), compare_int_desc);

    for (i = 0; i < n_papers; i++) {
        cumsum += sorted[i];
        if (cumsum >= (i + 1) * (i + 1)) g = i + 1;
    }

    free(sorted);
    return g;
}

/* â”€â”€ L3: i10-index â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n)
 * çŸ¥è¯†æ¥æº: Google Scholar â€” i10-index = å¼•ç”¨ â‰¥10 çš„è®ºæ–‡æ•°
 */
int compute_i10_index(const int *citation_counts, int n_papers)
{
    int i, count = 0;
    if (!citation_counts || n_papers <= 0) return 0;
    for (i = 0; i < n_papers; i++) {
        if (citation_counts[i] >= 10) count++;
    }
    return count;
}

/* â”€â”€ L4: Lotkaå®šå¾‹ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * çŸ¥è¯†æ¥æº: Lotka (1926) â€” ä½œè€…ç”Ÿäº§åŠ›åˆ†å¸ƒ
 *
 * f(n) = C / n^alpha
 * å…¶ä¸­ alpha â‰ˆ 2 (ç‰©ç†å­¦æœŸåˆŠ)
 */
double lotka_law_productivity(int n_papers, double constant, double alpha)
{
    if (n_papers <= 0) return 0.0;
    return constant / pow((double)n_papers, alpha);
}

/* O(n_authors)
 * ä»æ•°æ®ä¼°è®¡ Lotka æŒ‡æ•° alpha
 */
double lotka_law_alpha_estimate(const int *paper_counts_per_author,
                                 int n_authors)
{
    int i;
    double sum_log_n = 0.0, sum_log_f = 0.0;
    double mean_log_n, mean_log_f, num = 0.0, den = 0.0;

    if (!paper_counts_per_author || n_authors <= 1) return 2.0;

    for (i = 0; i < n_authors; i++) {
        if (paper_counts_per_author[i] > 0) {
            sum_log_n += log((double)paper_counts_per_author[i]);
            double f = (double)(i + 1);  /* rank */
            sum_log_f += log(f);
        }
    }

    mean_log_n = sum_log_n / (double)n_authors;
    mean_log_f = sum_log_f / (double)n_authors;

    for (i = 0; i < n_authors; i++) {
        if (paper_counts_per_author[i] > 0) {
            double dn = log((double)paper_counts_per_author[i]) - mean_log_n;
            double df = log((double)(i + 1)) - mean_log_f;
            num += dn * df;
            den += dn * dn;
        }
    }

    if (fabs(den) < 1e-12) return 2.0;
    return -num / den;  /* slope of log-log plot */
}

/* â”€â”€ L4: Bradfordå®šå¾‹ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n_journals)
 * çŸ¥è¯†æ¥æº: Bradford (1934) â€” æœŸåˆŠåˆ†æ•£å®šå¾‹
 *
 * æœŸåˆŠæŒ‰è®ºæ–‡æ•°åˆ†ä¸ºä¸‰ä¸ªåŒºåŸŸ, æ¯ä¸ªåŒºåŸŸäº§å‡ºçš„è®ºæ–‡æ•°ç›¸ç­‰
 * åŒºåŸŸ1: æ ¸å¿ƒæœŸåˆŠ (å°‘é‡æœŸåˆŠ);
 * åŒºåŸŸ2: ä¸­ç­‰æœŸåˆŠ;
 * åŒºåŸŸ3: è¾¹ç¼˜æœŸåˆŠ (å¤§é‡æœŸåˆŠ)
 */
int bradford_law_zones(const int *journal_paper_counts, int n_journals,
                        int *zone_boundaries, int n_zones)
{
    int *sorted, total_papers = 0;
    int i, cumsum = 0, zone_idx = 0;
    int papers_per_zone;

    if (!journal_paper_counts || !zone_boundaries || n_journals <= 0 || n_zones <= 0)
        return -1;

    sorted = (int*)malloc((size_t)n_journals * sizeof(int));
    if (!sorted) return -1;
    memcpy(sorted, journal_paper_counts, (size_t)n_journals * sizeof(int));
    qsort(sorted, (size_t)n_journals, sizeof(int), compare_int_desc);

    for (i = 0; i < n_journals; i++) total_papers += sorted[i];
    if (total_papers <= 0) { free(sorted); return -1; }

    papers_per_zone = total_papers / n_zones;

    for (i = 0; i < n_journals && zone_idx < n_zones; i++) {
        cumsum += sorted[i];
        if (cumsum >= (zone_idx + 1) * papers_per_zone && zone_idx < n_zones) {
            zone_boundaries[zone_idx] = i + 1;
            zone_idx++;
        }
    }

    for (i = zone_idx; i < n_zones; i++) zone_boundaries[i] = n_journals;

    free(sorted);
    return 0;
}

/* â”€â”€ L4: Zipfå®šå¾‹ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(1)
 * f(r) = C / r^s  å…¶ä¸­ s â‰ˆ 1
 */
double zipf_law(int rank, double constant, double exponent)
{
    if (rank <= 0) rank = 1;
    return constant / pow((double)rank, exponent);
}

/* O(n_ranks) */
double zipf_exponent_estimate(const double *frequencies, int n_ranks)
{
    int i;
    double sum_log_r = 0.0, sum_log_f = 0.0;
    double mean_r, mean_f, num = 0.0, den = 0.0;

    if (!frequencies || n_ranks <= 0) return 1.0;

    for (i = 0; i < n_ranks; i++) {
        if (frequencies[i] > 1e-12) {
            sum_log_r += log((double)(i + 1));
            sum_log_f += log(frequencies[i]);
        }
    }

    mean_r = sum_log_r / (double)n_ranks;
    mean_f = sum_log_f / (double)n_ranks;

    for (i = 0; i < n_ranks; i++) {
        if (frequencies[i] > 1e-12) {
            double dr = log((double)(i + 1)) - mean_r;
            double df = log(frequencies[i]) - mean_f;
            num += dr * df;
            den += dr * dr;
        }
    }
    if (fabs(den) < 1e-12) return 1.0;
    return -num / den;
}

/* â”€â”€ L5: å½±å“å› å­ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

double compute_impact_factor(int citations_to_year_n, int citable_items)
{
    if (citable_items <= 0) return 0.0;
    return (double)citations_to_year_n / (double)citable_items;
}

/* ©¤©¤ L5: ÒıÓÃÍøÂç¹ÜÀí ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

citation_network_t* citation_network_create(void)
{
    citation_network_t *cn;
    cn = (citation_network_t*)calloc(1, sizeof(citation_network_t));
    return cn;
}

void citation_network_free(citation_network_t *cn)
{
    int i;
    if (!cn) return;
    if (cn->citation_matrix) {
        for (i = 0; i < cn->num_papers_alloc; i++)
            free(cn->citation_matrix[i]);
        free(cn->citation_matrix);
    }
    for (i = 0; i < cn->num_papers; i++) free(cn->papers);
    free(cn->papers);
    for (i = 0; i < cn->num_authors; i++) free(cn->authors);
    free(cn->authors);
    free(cn);
}

int citation_network_add_paper(citation_network_t *cn, const paper_t *p)
{
    paper_t *np;
    int nc;
    if (!cn || !p) return -1;
    if (cn->num_papers >= cn->cap_papers) {
        nc = cn->cap_papers == 0 ? 16 : cn->cap_papers * 2;
        np = realloc(cn->papers, (size_t)nc * sizeof(paper_t));
        if (!np) return -1;
        cn->papers = np;
        cn->cap_papers = nc;
    }
    cn->papers[cn->num_papers] = *p;
    return cn->num_papers++;
}

int citation_network_add_author(citation_network_t *cn, const author_t *a)
{
    author_t *na;
    int nc;
    if (!cn || !a) return -1;
    if (cn->num_authors >= cn->cap_authors) {
        nc = cn->cap_authors == 0 ? 16 : cn->cap_authors * 2;
        na = realloc(cn->authors, (size_t)nc * sizeof(author_t));
        if (!na) return -1;
        cn->authors = na;
        cn->cap_authors = nc;
    }
    cn->authors[cn->num_authors] = *a;
    return cn->num_authors++;
}

int citation_network_add_citation(citation_network_t *cn,
                                   int citing_paper, int cited_paper)
{
    if (!cn || citing_paper < 0 || citing_paper >= cn->num_papers ||
        cited_paper < 0 || cited_paper >= cn->num_papers)
        return -1;
    if (!cn->citation_matrix) return -1;
    cn->citation_matrix[citing_paper][cited_paper] = 1;
    return 0;
}

int citation_network_build_adjacency(citation_network_t *cn)
{
    int i, j;
    if (!cn || cn->num_papers <= 0) return -1;

    /* ÊÍ·Å¾É¾ØÕó */
    if (cn->citation_matrix) {
        for (i = 0; i < cn->num_papers_alloc; i++)
            free(cn->citation_matrix[i]);
        free(cn->citation_matrix);
    }

    cn->num_papers_alloc = cn->num_papers;
    cn->citation_matrix = (int**)calloc((size_t)cn->num_papers, sizeof(int*));
    if (!cn->citation_matrix) return -1;

    for (i = 0; i < cn->num_papers; i++) {
        cn->citation_matrix[i] = (int*)calloc((size_t)cn->num_papers, sizeof(int));
        if (!cn->citation_matrix[i]) return -1;
    }

    /* Ìî³äÁÚ½Ó¾ØÕó (´ÓÂÛÎÄÒıÓÃÁĞ±í) */
    for (i = 0; i < cn->num_papers; i++) {
        const paper_t *p = &cn->papers[i];
        for (j = 0; j < 128 && p->reference_ids[j] >= 0; j++) {
            int ref_id = p->reference_ids[j];
            if (ref_id < cn->num_papers)
                cn->citation_matrix[i][ref_id] = 1;
        }
    }

    return 0;
}

/* ©¤©¤ L5: PageRank for papers ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int compute_pagerank_for_papers(const citation_network_t *cn,
                                 double damping, int n_iterations,
                                 double *pagerank_scores)
{
    int i, j, iter;
    double *new_scores;
    int n;

    if (!cn || !pagerank_scores || cn->num_papers <= 0) return -1;
    if (!cn->citation_matrix) return -1;

    n = cn->num_papers;

    /* ³õÊ¼»¯: ¾ùÔÈ·Ö²¼ */
    for (i = 0; i < n; i++) pagerank_scores[i] = 1.0 / (double)n;

    new_scores = (double*)calloc((size_t)n, sizeof(double));
    if (!new_scores) return -1;

    for (iter = 0; iter < n_iterations; iter++) {
        double sum_out, dangling_sum = 0.0;
        int out_degree;

        for (i = 0; i < n; i++) {
            /* ¼ÆËã³ö¶È */
            out_degree = 0;
            for (j = 0; j < n; j++) out_degree += cn->citation_matrix[i][j];
            if (out_degree == 0) dangling_sum += pagerank_scores[i];
        }

        sum_out = 0.0;
        for (i = 0; i < n; i++) {
            new_scores[i] = (1.0 - damping) / (double)n + damping * dangling_sum / (double)n;

            for (j = 0; j < n; j++) {
                int out_j = 0;
                int k;
                for (k = 0; k < n; k++) out_j += cn->citation_matrix[j][k];
                if (out_j > 0 && cn->citation_matrix[j][i]) {
                    new_scores[i] += damping * pagerank_scores[j] / (double)out_j;
                }
            }
            sum_out += new_scores[i];
        }

        /* ¹éÒ»»¯ */
        if (sum_out > 1e-12) {
            for (i = 0; i < n; i++) new_scores[i] /= sum_out;
        }

        memcpy(pagerank_scores, new_scores, (size_t)n * sizeof(double));
    }

    free(new_scores);
    return 0;
}

/* ©¤©¤ L6: ¾ÛÀàÏµÊı ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

double citation_clustering_coefficient(const citation_network_t *cn)
{
    int n;
    int i, j, k;
    double total_coeff = 0.0;
    int valid_nodes = 0;

    if (!cn || !cn->citation_matrix || cn->num_papers <= 0) return 0.0;

    n = cn->num_papers;

    for (i = 0; i < n; i++) {
        int neighbors[256];
        int deg = 0;
        int triangles = 0;

        /* find neighbors */
        for (j = 0; j < n && deg < 256; j++) {
            if (i != j &&
                (cn->citation_matrix[i][j] || cn->citation_matrix[j][i])) {
                neighbors[deg++] = j;
            }
        }

        if (deg < 2) continue;

        /* count triangles */
        for (j = 0; j < deg; j++) {
            for (k = j + 1; k < deg; k++) {
                int u = neighbors[j], v = neighbors[k];
                if (cn->citation_matrix[u][v] || cn->citation_matrix[v][u])
                    triangles++;
            }
        }

        total_coeff += (double)(2 * triangles) / (double)(deg * (deg - 1));
        valid_nodes++;
    }

    if (valid_nodes == 0) return 0.0;
    return total_coeff / (double)valid_nodes;
}

/* ©¤©¤ L6: ¶È·Ö²¼ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int citation_degree_distribution(const citation_network_t *cn,
                                  int *out_degree_dist, int *in_degree_dist,
                                  int max_degree)
{
    int i, j, n;

    if (!cn || !out_degree_dist || !in_degree_dist) return -1;

    n = cn->num_papers;
    memset(out_degree_dist, 0, (size_t)max_degree * sizeof(int));
    memset(in_degree_dist, 0, (size_t)max_degree * sizeof(int));

    if (!cn->citation_matrix) return -1;

    for (i = 0; i < n; i++) {
        int out_d = 0, in_d = 0;
        for (j = 0; j < n; j++) {
            if (cn->citation_matrix[i][j]) out_d++;
            if (cn->citation_matrix[j][i]) in_d++;
        }
        if (out_d < max_degree) out_degree_dist[out_d]++;
        if (in_d < max_degree) in_degree_dist[in_d]++;
    }

    return 0;
}

/* ©¤©¤ L5/L6: ºÏ×÷ÍøÂç ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

coauthorship_network_t* coauthorship_network_create(void)
{
    return (coauthorship_network_t*)calloc(1, sizeof(coauthorship_network_t));
}

void coauthorship_network_free(coauthorship_network_t *net)
{
    if (!net) return;
    free(net->edges);
    free(net);
}

int coauthorship_network_add_edge(coauthorship_network_t *net,
                                   int a_i, int a_j, int num_papers)
{
    int i, nc;
    if (!net) return -1;

    /* ¼ì²éÊÇ·ñÒÑ´æÔÚ */
    for (i = 0; i < net->num_edges; i++) {
        if ((net->edges[i].author_i == a_i && net->edges[i].author_j == a_j) ||
            (net->edges[i].author_i == a_j && net->edges[i].author_j == a_i)) {
            net->edges[i].num_co_authored_papers += num_papers;
            return i;
        }
    }

    if (net->num_edges >= net->cap_edges) {
        nc = net->cap_edges == 0 ? 32 : net->cap_edges * 2;
        coauthorship_edge_t *ne = realloc(net->edges,
                                           (size_t)nc * sizeof(coauthorship_edge_t));
        if (!ne) return -1;
        net->edges = ne;
        net->cap_edges = nc;
    }

    net->edges[net->num_edges].author_i = a_i;
    net->edges[net->num_edges].author_j = a_j;
    net->edges[net->num_edges].num_co_authored_papers = num_papers;
    net->edges[net->num_edges].jaccard_similarity = 0.0;

    return net->num_edges++;
}

/* ©¤©¤ L6: ErdosÊı ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* BFS on coauthorship network; O(V+E) */
int compute_erdos_number(const coauthorship_network_t *net,
                          int start_author, int *erdos_numbers)
{
    int *queue, front, rear, max_authors;
    int i;

    if (!net || !erdos_numbers) return -1;

    /* ÕÒ³ö×î´ó×÷ÕßID */
    max_authors = 0;
    for (i = 0; i < net->num_edges; i++) {
        if (net->edges[i].author_i > max_authors) max_authors = net->edges[i].author_i;
        if (net->edges[i].author_j > max_authors) max_authors = net->edges[i].author_j;
    }
    max_authors++;

    /* ³õÊ¼»¯ËùÓĞ¾àÀëÎª -1 */
    for (i = 0; i < max_authors; i++) erdos_numbers[i] = -1;

    queue = (int*)malloc((size_t)max_authors * 2 * sizeof(int));
    if (!queue) return -1;

    front = 0; rear = 0;
    queue[rear++] = start_author;
    erdos_numbers[start_author] = 0;

    while (front < rear) {
        int cur = queue[front++];
        for (i = 0; i < net->num_edges; i++) {
            int neighbor = -1;
            if (net->edges[i].author_i == cur) neighbor = net->edges[i].author_j;
            else if (net->edges[i].author_j == cur) neighbor = net->edges[i].author_i;
            if (neighbor >= 0 && erdos_numbers[neighbor] == -1) {
                erdos_numbers[neighbor] = erdos_numbers[cur] + 1;
                queue[rear++] = neighbor;
            }
        }
    }

    free(queue);
    return 0;
}


/* ©¤©¤ L7: Altmetrics ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

double compute_altmetric_score(const paper_t *p, int twitter_mentions,
                                int news_outlets, int blogs, int wiki_refs)
{
    double score;
    if (!p) return 0.0;
    score = (double)p->num_citations * 1.0
          + (double)twitter_mentions * 0.25
          + (double)news_outlets * 8.0
          + (double)blogs * 5.0
          + (double)wiki_refs * 3.0;
    return score;
}

/* ©¤©¤ L7: ¿çÑ§¿ÆÖ¸Êı ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

double interdisciplinarity_index(const paper_t *papers, int n_papers)
{
    int i, inter_count = 0;
    if (!papers || n_papers <= 0) return 0.0;
    for (i = 0; i < n_papers; i++) {
        if (papers[i].is_interdisciplinary) inter_count++;
    }
    return (double)inter_count / (double)n_papers;
}

/* ©¤©¤ L7: ĞÂĞËÖ÷ÌâÔ¤²â ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int predict_emerging_topics(const citation_network_t *cn,
                             double growth_threshold,
                             int *emerging_paper_ids, int max_ids)
{
    int i, count = 0;
    if (!cn || !emerging_paper_ids || max_ids <= 0) return 0;

    for (i = 0; i < cn->num_papers && count < max_ids; i++) {
        const paper_t *p = &cn->papers[i];
        /* ¼ò»¯°æ±¾: ¸ßĞÂÓ±ĞÔ + ½üÆÚ·¢±í */
        if (p->novelty_score > 0.7 && p->year >= 2015) {
            emerging_paper_ids[count++] = i;
        }
    }
    return count;
}

/* ©¤©¤ L8: Girvan-NewmanÉçÇø·¢ÏÖ (¼ò»¯) ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* ¼ò»¯°æ: Ê¹ÓÃbetweennessµÄ½üËÆ ¡ª Êµ¼ÊGNºÜ¸´ÔÓ,
 * ÕâÀï»ùÓÚ¶È·Ö²¼Ìá¹©³õÊ¼»®·Ö */
int girvan_newman_communities(const citation_network_t *cn,
                               int *community_labels, int max_communities)
{
    int i, j, n;
    if (!cn || !community_labels || cn->num_papers <= 0) return -1;

    n = cn->num_papers;

    /* ×î¼ò°æ: Ê¹ÓÃÈë¶È/³ö¶È±È×÷ÎªÉçÇøÌØÕ÷ */
    for (i = 0; i < n; i++) {
        int out_d = 0, in_d = 0;
        if (cn->citation_matrix) {
            for (j = 0; j < n; j++) {
                if (cn->citation_matrix[i][j]) out_d++;
                if (cn->citation_matrix[j][i]) in_d++;
            }
        }
        /* 3¸öÉçÇø: high out, balanced, high in */
        if (out_d > in_d * 2) community_labels[i] = 0;
        else if (in_d > out_d * 2) community_labels[i] = 2;
        else community_labels[i] = 1;
    }

    return (max_communities < 3) ? max_communities : 3;
}

/* ©¤©¤ L8: Price¿ÆÑ§Ôö³¤¶¨ÂÉ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(1)
 * ÖªÊ¶À´Ô´: de Solla Price (1963) ¡ª ¿ÆÑ§ÊÇÎ¨Ò»°´Ö¸ÊıÔö³¤µÄÈËÀà»î¶¯
 * S(t) = S0 * exp(r * t)
 */
double price_law_of_growth(double initial_size, double growth_rate,
                            double t_years)
{
    return initial_size * exp(growth_rate * t_years);
}

