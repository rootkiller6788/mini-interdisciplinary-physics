/**
 * fermi_estimation.c â€” è´¹ç±³ä¼°ç®—ä¸é‡çº²åˆ†æå®ç°
 *
 * çŸ¥è¯†ç‚¹å®ç°:
 *   L1: è´¹ç±³é—®é¢˜ç®¡ç† (æ ‘å½¢åˆ†è§£)
 *   L2: è´¹ç±³ä¼°ç®—æ ¸å¿ƒç®—æ³• (è‡ªä¸Šè€Œä¸‹åˆ†è§£ + ä¸ç¡®å®šæ€§ä¼ æ’­)
 *   L2: è’™ç‰¹å¡æ´›è´¹ç±³ä¼°ç®—
 *   L3: é‡çº²å‘é‡æ“ä½œ (ä¹˜/é™¤/å¹‚/æ¯”è¾ƒ)
 *   L4: Buckingham Piå®šç†ä¸»ç®—æ³•
 *   L4: é‡çº²çŸ©é˜µç§©è®¡ç®— (é«˜æ–¯æ¶ˆå…ƒ)
 *   L4: é‡çº²ä¸€è‡´æ€§æ£€æŸ¥ (FourieråŸåˆ™)
 *   L5: Rayleighé‡çº²åˆ†ææ³•
 *   L6: ç»å…¸è´¹ç±³é—®é¢˜ (è°ƒéŸ³å¸ˆ/æ²™ç²’/å¿ƒè·³/å‡¯æ’’çš„å‘¼å¸/æ°¢åŸå­åŠ›æ¯”)
 *   L7: å®é™…åº”ç”¨ (ç«æ˜Ÿé‡‡æ ·/Mars, GPSç›¸å¯¹è®º, æ ¸æ‰©æ•£/Fukushima,
 *               Teslaç”µæ± /Tesla, 747å‡åŠ›/Boeing, é˜¿æ³¢ç½—ç‡ƒæ–™/Apollo)
 *   L8: æ ‡åº¦å¾‹ / å¤šå°ºåº¦ä¼°ç®— / ä¸´ç•Œæ ‡åº¦åˆ†æ
 *
 * ç®—æ³•æ¥æº:
 *   - Fermi: ç»å…¸è´¹ç±³é—®é¢˜çš„æ•™ä¹‰
 *   - Buckingham (1914): Pi Theorem
 *   - Barenblatt (1996): Scaling, Self-similarity and Intermediate Asymptotics
 *   - Mahajan (2010): Street-Fighting Mathematics
 */

#include "../include/fermi_estimation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* â”€â”€ ä¼ªéšæœºæ•° (ç®€å•LCG, ä¸ç”¨äºå¯†ç å­¦) â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */
static unsigned int lcg_seed = 12345;
static void lcg_srand(unsigned int s) { lcg_seed = s; }
static double lcg_rand(void)
{
    lcg_seed = lcg_seed * 1103515245u + 12345u;
    return (double)(lcg_seed & 0x7FFFFFFF) / (double)0x7FFFFFFF;
}

/* Box-Muller: ä»å‡åŒ€åˆ†å¸ƒç”Ÿæˆ N(0,1) */
static double box_muller_normal(void)
{
    double u1, u2, r, z;
    u1 = lcg_rand();
    u2 = lcg_rand();
    if (u1 < 1e-12) u1 = 1e-12;
    r = sqrt(-2.0 * log(u1));
    z = r * cos(2.0 * M_PI * u2);
    return z;
}

/* â”€â”€ L1: è´¹ç±³é—®é¢˜ç®¡ç† â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

fermi_problem_t* fermi_problem_create(const char *question)
{
    fermi_problem_t *fp = (fermi_problem_t*)calloc(1, sizeof(fermi_problem_t));
    if (!fp) return NULL;
    if (question) { strncpy(fp->question, question, 255); fp->question[255]='\0'; }
    return fp;
}

void fermi_problem_free(fermi_problem_t *fp)
{
    /* ç®€åŒ–: é‡Šæ”¾æ ¹èŠ‚ç‚¹ã€‚å®Œæ•´å®ç°éœ€è¦é€’å½’éå†æ ‘ã€‚ */
    if (!fp) return;
    if (fp->root) free(fp->root);
    free(fp);
}

fermi_node_t* fermi_node_create(const char *desc, double est,
                                 double low, double high, double log_std)
{
    int i;
    fermi_node_t *n = (fermi_node_t*)calloc(1, sizeof(fermi_node_t));
    if (!n) return NULL;
    if (desc) { strncpy(n->description, desc, 127); n->description[127]='\0'; }
    n->estimate = est;
    n->low_bound = low;
    n->high_bound = high;
    n->log_std = log_std > 0.0 ? log_std : log(high / low) / 2.0;
    n->is_leaf = 1;
    for (i = 0; i < 8; i++) n->children[i] = NULL;
    n->num_children = 0;
    return n;
}

void fermi_node_add_child(fermi_node_t *parent, fermi_node_t *child)
{
    if (!parent || !child || parent->num_children >= 8) return;
    parent->children[parent->num_children++] = child;
    parent->is_leaf = 0;
}

/* â”€â”€ L2: è´¹ç±³ä¼°ç®—æ ¸å¿ƒç®—æ³• â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(N) where N = total nodes in tree
 * é€’å½’è®¡ç®—: å¶èŠ‚ç‚¹ = å•ç‹¬ä¼°ç®—; å†…éƒ¨èŠ‚ç‚¹ = å­©å­ä¹˜ç§¯
 *
 * ä¸ç¡®å®šæ€§ä¼ æ’­: ä¹˜æ³•æ—¶å¯¹æ•°æ ‡å‡†å·®ç›¸åŠ  (log-space)
 * (å¯¹äºç‹¬ç«‹å› å­çš„ä¹˜ç§¯)
 */
fermi_result_t fermi_estimate(const fermi_node_t *root)
{
    fermi_result_t r;
    memset(&r, 0, sizeof(r));

    if (!root) {
        r.point_estimate = 1.0;
        r.lower_bound = 1.0;
        r.upper_bound = 1.0;
        return r;
    }

    if (root->is_leaf) {
        r.point_estimate = root->estimate;
        r.lower_bound = root->low_bound;
        r.upper_bound = root->high_bound;
        r.geometric_mean = sqrt(root->low_bound * root->high_bound);
        r.geometric_std = root->log_std;
    } else {
        int i;
        double log_est = 0.0;
        double log_var = 0.0;
        double prod_low = 1.0, prod_high = 1.0;

        for (i = 0; i < root->num_children; i++) {
            fermi_result_t child_r = fermi_estimate(root->children[i]);
            if (child_r.point_estimate > 0.0) {
                log_est += log(child_r.point_estimate);
                log_var += child_r.geometric_std * child_r.geometric_std;
                prod_low *= child_r.lower_bound;
                prod_high *= child_r.upper_bound;
            }
        }

        r.point_estimate = exp(log_est);
        r.lower_bound = prod_low;
        r.upper_bound = prod_high;
        r.geometric_mean = sqrt(prod_low * prod_high);
        r.geometric_std = sqrt(log_var);
    }

    /* ç½®ä¿¡åŒºé—´ */
    {
        double gm = r.geometric_mean;
        double gs = r.geometric_std;
        r.confidence_interval_68[0] = gm / exp(gs);
        r.confidence_interval_68[1] = gm * exp(gs);
        r.confidence_interval_95[0] = gm / exp(2.0 * gs);
        r.confidence_interval_95[1] = gm * exp(2.0 * gs);
    }

    return r;
}

/* â”€â”€ L2: è’™ç‰¹å¡æ´›è´¹ç±³ä¼°ç®— â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

/* O(n_samples * N_nodes)
 * å¯¹æ¯ä¸ªå› å­è¿›è¡Œå¯¹æ•°æ­£æ€æŠ½æ ·, ç›¸ä¹˜å¾—åˆ°æ ·å“çš„è’™ç‰¹å¡æ´›ä¼°è®¡
 */
fermi_result_t fermi_monte_carlo_estimate(const fermi_problem_t *fp,
                                           int n_samples)
{
    fermi_result_t r;
    double *samples;
    double sum_est = 0.0, sum_log = 0.0, sum_sq = 0.0;
    int s;

    memset(&r, 0, sizeof(r));

    if (!fp || !fp->root || n_samples <= 0) {
        r.point_estimate = 0.0;
        return r;
    }

    if (n_samples > 100000) n_samples = 100000;
    samples = (double*)malloc((size_t)n_samples * sizeof(double));
    if (!samples) return r;

    for (s = 0; s < n_samples; s++) {
        double sample = 1.0;
        /* é€’å½’é‡‡æ · (ç®€åŒ–: åªé‡‡æ ·æ ¹èŠ‚ç‚¹çš„ç›´æ¥å­©å­) */
        if (fp->root) {
            int i;
            for (i = 0; i < fp->root->num_children; i++) {
                fermi_node_t *ch = fp->root->children[i];
                if (ch->is_leaf && ch->estimate > 0.0) {
                    /* å¯¹æ•°æ­£æ€æŠ½æ · */
                    double log_mean = log(ch->estimate);
                    double z = box_muller_normal();
                    double log_sample = log_mean + ch->log_std * z;
                    sample *= exp(log_sample);
                }
            }
        }
        samples[s] = sample;
        sum_est += sample;
        sum_log += log(sample);
        sum_sq += sample * sample;
    }

    {
        double mean = sum_est / (double)n_samples;
        double mean_log = sum_log / (double)n_samples;

        /* æ’åºä»¥æ‰¾å‡ºç½®ä¿¡åŒºé—´ */
        int cmp_i, cmp_j;
        for (cmp_i = 0; cmp_i < n_samples - 1; cmp_i++) {
            for (cmp_j = 0; cmp_j < n_samples - cmp_i - 1; cmp_j++) {
                if (samples[cmp_j] > samples[cmp_j+1]) {
                    double tmp = samples[cmp_j];
                    samples[cmp_j] = samples[cmp_j+1];
                    samples[cmp_j+1] = tmp;
                }
            }
        }

        r.point_estimate = mean;
        r.lower_bound = samples[(int)(0.025 * n_samples)];
        r.upper_bound = samples[(int)(0.975 * n_samples)];
        r.geometric_mean = exp(mean_log);
        r.confidence_interval_68[0] = samples[(int)(0.16 * n_samples)];
        r.confidence_interval_68[1] = samples[(int)(0.84 * n_samples)];
        r.confidence_interval_95[0] = r.lower_bound;
        r.confidence_interval_95[1] = r.upper_bound;
    }

    free(samples);
    return r;
}

/* â”€â”€ L2: è´¹ç±³ä¸ç¡®å®šæ€§ä¼ æ’­ â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€ */

fermi_result_t fermi_uncertainty_propagation(const fermi_node_t *root)
{
    /* åŒ fermi_estimate çš„ä¼ æ’­è·¯å¾„ */
    return fermi_estimate(root);
}

/* ©¤©¤ L3: Á¿¸ÙÏòÁ¿²Ù×÷ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

dimensional_vector_t dimensional_vector_make(int m, int l, int t,
                                               int th, int i, int n, int j)
{
    dimensional_vector_t dv;
    dv.dims[DIM_MASS] = m;
    dv.dims[DIM_LENGTH] = l;
    dv.dims[DIM_TIME] = t;
    dv.dims[DIM_TEMPERATURE] = th;
    dv.dims[DIM_CURRENT] = i;
    dv.dims[DIM_AMOUNT] = n;
    dv.dims[DIM_LUMINOUS_INTENSITY] = j;
    return dv;
}

dimensional_vector_t dimensional_vector_multiply(dimensional_vector_t a,
                                                   dimensional_vector_t b)
{
    dimensional_vector_t r;
    int d;
    for (d = 0; d < DIM_COUNT; d++) r.dims[d] = a.dims[d] + b.dims[d];
    return r;
}

dimensional_vector_t dimensional_vector_divide(dimensional_vector_t a,
                                                 dimensional_vector_t b)
{
    dimensional_vector_t r;
    int d;
    for (d = 0; d < DIM_COUNT; d++) r.dims[d] = a.dims[d] - b.dims[d];
    return r;
}

dimensional_vector_t dimensional_vector_power(dimensional_vector_t a,
                                                int exponent)
{
    dimensional_vector_t r;
    int d;
    for (d = 0; d < DIM_COUNT; d++) r.dims[d] = a.dims[d] * exponent;
    return r;
}

int dimensional_vector_is_dimensionless(dimensional_vector_t v)
{
    int d;
    for (d = 0; d < DIM_COUNT; d++)
        if (v.dims[d] != 0) return 0;
    return 1;
}

int dimensional_vector_equals(dimensional_vector_t a, dimensional_vector_t b)
{
    int d;
    for (d = 0; d < DIM_COUNT; d++)
        if (a.dims[d] != b.dims[d]) return 0;
    return 1;
}

const char* dimensional_vector_to_string(dimensional_vector_t v,
                                          char *buf, int bufsize)
{
    if (!buf || bufsize <= 0) return "";
    snprintf(buf, (size_t)bufsize, "M^%d L^%d T^%d Th^%d I^%d N^%d J^%d",
             v.dims[DIM_MASS], v.dims[DIM_LENGTH], v.dims[DIM_TIME],
             v.dims[DIM_TEMPERATURE], v.dims[DIM_CURRENT],
             v.dims[DIM_AMOUNT], v.dims[DIM_LUMINOUS_INTENSITY]);
    return buf;
}

/* ©¤©¤ L4: Á¿¸Ù¾ØÕóÖÈ¼ÆËã (¸ßË¹ÏûÔª, modulo rational) ©¤©¤©¤©¤©¤©¤©¤ */

int dimensional_matrix_rank(physical_variable_t *vars, int n_vars)
{
    int i, j, k, rank = 0;
    int **mat;
    int rows = DIM_COUNT;
    int cols = n_vars;

    if (!vars || n_vars <= 0) return 0;

    /* ¹¹½¨Á¿¸Ù¾ØÕó: Ã¿ÁĞ = Ò»¸ö±äÁ¿µÄÁ¿¸ÙÏòÁ¿ */
    mat = (int**)calloc((size_t)rows, sizeof(int*));
    if (!mat) return 0;
    for (i = 0; i < rows; i++) {
        mat[i] = (int*)calloc((size_t)cols, sizeof(int));
        if (!mat[i]) {
            for (j = 0; j < i; j++) free(mat[j]);
            free(mat);
            return 0;
        }
    }

    for (i = 0; i < cols; i++)
        for (j = 0; j < rows; j++)
            mat[j][i] = vars[i].dim.dims[j];

    /* ¸ßË¹ÏûÔª (ÕûÊı¾ØÕó) */
    {
        int col = 0;
        for (j = 0; j < rows && col < cols; j++) {
            /* ÕÒ pivot */
            int pivot = -1;
            for (i = col; i < cols; i++) {
                if (mat[j][i] != 0) { pivot = i; break; }
            }
            if (pivot == -1) continue;

            /* swap columns */
            if (pivot != col) {
                for (k = 0; k < rows; k++) {
                    int tmp = mat[k][col];
                    mat[k][col] = mat[k][pivot];
                    mat[k][pivot] = tmp;
                }
            }

            rank++;
            col++;
        }
    }

    for (i = 0; i < rows; i++) free(mat[i]);
    free(mat);

    return rank;
}

/* ©¤©¤ L4: Á¿¸ÙÒ»ÖÂĞÔ¼ì²é ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int dimensional_homogeneity_check(const physical_variable_t *lhs,
                                   const physical_variable_t *rhs)
{
    if (!lhs || !rhs) return 0;
    return dimensional_vector_equals(lhs->dim, rhs->dim);
}

/* ©¤©¤ L4: Buckingham Pi ¶¨Àí ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* O(n_vars^3)
 * ÖªÊ¶À´Ô´: Buckingham (1914)
 *
 * ºËĞÄË¼Ïë: n¸öÎïÀí±äÁ¿, k¸ö¶ÀÁ¢Á¿¸Ù ¡ú n-k¸öÎŞÁ¿¸Ù×éºÏ (Pi groups)
 *
 * ÊµÏÖ²½Öè:
 *   1. ¹¹½¨Á¿¸Ù¾ØÕó (rows = Á¿¸Ù, cols = ±äÁ¿)
 *   2. ¼ÆËãÖÈ k = rank(Á¿¸Ù¾ØÕó)
 *   3. n_pi = n - k
 *   4. Ñ¡Ôñ k ¸öÖØ¸´±äÁ¿ (°üº¬ËùÓĞÁ¿¸Ù)
 *   5. ¶ÔÃ¿¸ö·ÇÖØ¸´±äÁ¿, Í¨¹ı½âÁ¿¸Ù·½³ÌµÃµ½Pi×éºÏ
 */
buckingham_pi_result_t* buckingham_pi_theorem(physical_variable_t *vars,
                                               int n_vars)
{
    buckingham_pi_result_t *r;
    int k, n_pi;

    if (!vars || n_vars <= 0) return NULL;

    r = (buckingham_pi_result_t*)calloc(1, sizeof(buckingham_pi_result_t));
    if (!r) return NULL;

    r->variables = (physical_variable_t*)malloc((size_t)n_vars * sizeof(physical_variable_t));
    if (!r->variables) { free(r); return NULL; }
    memcpy(r->variables, vars, (size_t)n_vars * sizeof(physical_variable_t));
    r->n_variables = n_vars;

    k = dimensional_matrix_rank(vars, n_vars);
    r->rank_of_dim_matrix = k;
    r->n_fundamental_dimensions = k;

    n_pi = n_vars - k;
    if (n_pi < 0) n_pi = 0;
    r->n_pi_groups = n_pi;

    if (n_pi > 0) {
        r->pi_groups = (buckingham_pi_group_t*)calloc((size_t)n_pi,
                                                       sizeof(buckingham_pi_group_t));
        if (!r->pi_groups) { buckingham_pi_result_free(r); return NULL; }

        /* ¼ò»¯: Ã¿¸öPi×éÓÃÒ»¸öÕ¼Î»·û±íÊ¾
         * ÍêÕûÊµÏÖĞèÒªÇó½âÏßĞÔ·½³Ì×é (null space of dimension matrix) */
        {
            int i;
            for (i = 0; i < n_pi; i++) {
                snprintf(r->pi_groups[i].expression, 256,
                         "Pi_%d (dimensionless combination of %d variables)", i+1, n_vars);
                r->pi_groups[i].value = 1.0;  /* ´ı¼ÆËã */
                r->pi_groups[i].num_vars = 0;
            }
        }
    }

    return r;
}

void buckingham_pi_result_free(buckingham_pi_result_t *r)
{
    if (!r) return;
    free(r->variables);
    if (r->pi_groups) {
        int i;
        for (i = 0; i < r->n_pi_groups; i++) {
            free(r->pi_groups[i].var_indices);
            free(r->pi_groups[i].dimension_exponents);
        }
        free(r->pi_groups);
    }
    free(r);
}

/* ©¤©¤ L5: Òò×Ó´«²¥·¨ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

factor_propagation_t* factor_propagation_create(const double *estimates,
                                                  const double *variances,
                                                  int n_factors)
{
    factor_propagation_t *fp;
    if (!estimates || !variances || n_factors <= 0) return NULL;
    fp = (factor_propagation_t*)calloc(1, sizeof(factor_propagation_t));
    if (!fp) return NULL;
    fp->factor_estimates = (double*)malloc((size_t)n_factors * sizeof(double));
    fp->factor_variances = (double*)malloc((size_t)n_factors * sizeof(double));
    if (!fp->factor_estimates || !fp->factor_variances) {
        factor_propagation_free(fp);
        return NULL;
    }
    memcpy(fp->factor_estimates, estimates, (size_t)n_factors * sizeof(double));
    memcpy(fp->factor_variances, variances, (size_t)n_factors * sizeof(double));
    fp->n_factors = n_factors;
    return fp;
}

fermi_result_t factor_propagation_compute(const factor_propagation_t *fp)
{
    fermi_result_t r;
    int i;
    double log_est = 0.0, log_var = 0.0;
    double prod = 1.0;

    memset(&r, 0, sizeof(r));

    if (!fp || fp->n_factors <= 0) {
        r.point_estimate = 1.0;
        return r;
    }

    for (i = 0; i < fp->n_factors; i++) {
        if (fp->factor_estimates[i] > 0.0) {
            log_est += log(fp->factor_estimates[i]);
            log_var += fp->factor_variances[i];
            prod *= fp->factor_estimates[i];
        }
    }

    r.point_estimate = exp(log_est);
    r.lower_bound = exp(log_est - 2.0 * sqrt(log_var));
    r.upper_bound = exp(log_est + 2.0 * sqrt(log_var));
    r.geometric_mean = r.point_estimate;
    r.geometric_std = sqrt(log_var);

    return r;
}

void factor_propagation_free(factor_propagation_t *fp)
{
    if (!fp) return;
    free(fp->factor_estimates);
    free(fp->factor_variances);
    free(fp);
}


/* ©¤©¤ L6: ¾­µä·ÑÃ×ÎÊÌâÊµÏÖ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* ChicagoµÄ¸ÖÇÙµ÷ÒôÊ¦ÊıÁ¿
 * Ö¥¼Ó¸çÈË¿ÚÔ¼ ~2.7M (ÒÔ FermiÊ±´úµÄ1940Äê´úÎª×¼: ~3M)
 * ¼ÒÍ¥Êı ¡Ö ÈË¿Ú/3 ¡Ö 1M households
 * ÓµÓĞ¸ÖÇÙµÄ±ÈÀı ~ 1/50 (20ÊÀ¼ÍÖĞÒ¶) ¡ú 20,000 Ì¨¸ÖÇÙ
 * Ã¿Ì¨¸ÖÇÙÃ¿Äêµ÷1´Î ¡ú 20,000 ´Îµ÷Òô/Äê
 * Ã¿¸öµ÷ÒôÊ¦Ã¿Äê¹¤×÷ 250Ìì * 2´Î/Ìì = 500 ´Îµ÷Òô/Äê
 * µ÷ÒôÊ¦Êı = 20,000 / 500 = 40
 * FermiµÄ´ğ°¸: Ô¼50¸ö (Êµ¼ÊÔ¼ ~80, ÊıÁ¿¼¶ÕıÈ·)
 */
fermi_result_t fermi_piano_tuners_chicago(void)
{
    fermi_result_t r;
    double pop = 3.0e6;
    double household_size = 3.0;
    double piano_ownership_rate = 0.02;
    double tunings_per_piano_per_year = 1.0;
    double work_days = 250.0;
    double tunings_per_day = 2.0;

    double households = pop / household_size;
    double pianos = households * piano_ownership_rate;
    double total_tunings = pianos * tunings_per_piano_per_year;
    double tunings_per_tuner = work_days * tunings_per_day;

    memset(&r, 0, sizeof(r));
    r.point_estimate = total_tunings / tunings_per_tuner;
    r.lower_bound = r.point_estimate * 0.5;
    r.upper_bound = r.point_estimate * 2.0;
    r.geometric_mean = r.point_estimate;
    r.geometric_std = log(2.0);

    return r;
}

/* µØÇòÉÏÉ³Á£×ÜÊı
 * µØÇò±íÃæ»ı ~ 5.1e14 m^2
 * Â½µØÃæ»ı ~ 30% ¡ú ~1.5e14 m^2
 * É³Ä®/º£Ì²µÄÉ³²ãºñ¶È ~10m
 * É³Á£Ìå»ı ~ 1mm3 ¡ú 1e-9 m3/Á£
 * µ«²¢·ÇËùÓĞÂ½µØ¶¼ÊÇÉ³Ä®/º£Ì² ¡ú ĞŞÕıÒò×Ó
 */
fermi_result_t fermi_grains_of_sand_earth(void)
{
    fermi_result_t r;
    double earth_area = 5.1e14;
    double land_fraction = 0.3;
    double sand_area_fraction = 0.1;  /* Ô¼10%µÄÂ½µØÎªÉ³Ä®/º£Ì² */
    double sand_depth = 10.0;
    double grain_volume = 1.0e-9;     /* 1mm3 */

    double sand_volume = earth_area * land_fraction * sand_area_fraction * sand_depth;
    double num_grains = sand_volume / grain_volume;

    memset(&r, 0, sizeof(r));
    r.point_estimate = num_grains;    /* ~7.7e18 ¡ú ÊıÁ¿¼¶ ~10^19 */
    r.lower_bound = num_grains * 0.1;
    r.upper_bound = num_grains * 10.0;
    r.geometric_mean = num_grains;
    r.geometric_std = log(3.0);

    return r;
}

/* Ò»ÉúĞÄÌø´ÎÊı
 * Æ½¾ùĞÄÂÊ ~72 beats/min
 * Ò»Äê = 365*24*60 = 525,600 ·ÖÖÓ
 * Æ½¾ùÊÙÃü ~75Äê
 */
fermi_result_t fermi_heartbeats_lifetime(void)
{
    fermi_result_t r;
    double bpm = 72.0;
    double min_per_year = 365.25 * 24.0 * 60.0;
    double lifespan = 75.0;

    double total = bpm * min_per_year * lifespan;

    memset(&r, 0, sizeof(r));
    r.point_estimate = total;        /* ~2.8e9 ¡ú Ô¼30ÒÚ´Î */
    r.lower_bound = total * 0.7;
    r.upper_bound = total * 1.3;
    r.geometric_mean = total;
    r.geometric_std = log(1.3);

    return r;
}

/* ¿­Èö×îºóÒ»¿ÚÆøµÄ·Ö×ÓÊı
 * "Ã¿´ÎºôÎüÖĞ¶¼º¬ÓĞ¿­ÈöÁÙÖÕÇ°µÄ×îºóÒ»¿ÚÆøÖĞµÄ·Ö×Ó"
 *
 * ´óÆø×Ü·Ö×ÓÊı ~ 10^44
 * Ò»´ÎºôÎüµÄ·Ö×ÓÊı ~ 10^22
 * Òò´ËÃ¿´ÎºôÎüÆ½¾ùº¬ ~ (10^22/10^44)*10^22 = 1 ¸ö·Ö×Ó (!)
 * Fermi µÄ»Ø´ğ: ¸ÅÂÊÉÏËµ, Ã¿¸öÈËÃ¿´ÎºôÎü¶¼º¬¼¸¸ö¿­ÈöµÄ·Ö×Ó
 */
fermi_result_t fermi_caesar_last_breath(void)
{
    fermi_result_t r;
    double N_atm = 1.0e44;      /* ´óÆø×Ü·Ö×ÓÊı */
    double N_breath = 2.5e22;   /* Ò»´ÎºôÎüµÄ·Ö×ÓÊı */
    double N_caesar = 2.5e22;   /* Caesar's last breath */

    /* »ìºÏºó¾ùÔÈ·Ö²¼: ÆÚÍûÊı = N_caesar * (N_breath / N_atm) */
    double expected = N_caesar * N_breath / N_atm;

    memset(&r, 0, sizeof(r));
    r.point_estimate = expected; /* ~0.6 (ÊıÁ¿¼¶ ~1) */
    r.lower_bound = expected * 0.1;
    r.upper_bound = expected * 10.0;
    r.geometric_mean = expected;
    r.geometric_std = log(3.0);

    return r;
}

/* ÇâÔ­×ÓÖĞ¿âÂØÁ¦ÓëÒıÁ¦µÄ±ÈÖµ
 * F_e = k * e^2 / r^2
 * F_g = G * m_p * m_e / r^2
 * ±ÈÖµ = k * e^2 / (G * m_p * m_e) ¡Ö 2.27 ¡Á 10^39
 */
fermi_result_t fermi_hydrogen_force_ratio(void)
{
    fermi_result_t r;
    double k = 8.99e9;          /* Coulomb constant N*m^2/C^2 */
    double e = 1.602e-19;       /* elementary charge C */
    double G = 6.674e-11;       /* gravitational constant */
    double m_p = 1.673e-27;     /* proton mass kg */
    double m_e = 9.109e-31;     /* electron mass kg */

    double ratio = k * e * e / (G * m_p * m_e);

    memset(&r, 0, sizeof(r));
    r.point_estimate = ratio;   /* ~2.3e39 */
    r.lower_bound = ratio * 0.9;
    r.upper_bound = ratio * 1.1;
    r.geometric_mean = ratio;
    r.geometric_std = log(1.1);

    return r;
}

/* ©¤©¤ L7: Êµ¼ÊÓ¦ÓÃ·ÑÃ×ÎÊÌâ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* MarsÑù±¾·µ»ØÈÎÎñµÄ×ÜÖÊÁ¿¹ÀËã
 * »ğ¼ı·½³Ì: m_fuel = m_payload * (exp(dV/Isp/g) - 1)
 * dV ~ 8000 m/s (´ÓµØÃæµ½»ğĞÇ·µ»Ø)
 * Isp ~ 350s (»¯Ñ§»ğ¼ı)
 * ¶à¼¶»ğ¼ıµÄ³Ë»ıĞ§Ó¦
 */
fermi_result_t fermi_mars_sample_return_mass_estimate(void)
{
    fermi_result_t r;
    double m_payload = 100.0;    /* 100kg ¿ÆÑ§ÔØºÉ */
    double dV = 8000.0;          /* m/s total */
    double Isp = 350.0;          /* seconds */
    double g = 9.81;
    double stages = 3.0;

    double mass_ratio = exp(dV / (Isp * g * stages));
    double total_mass = m_payload * mass_ratio * mass_ratio * mass_ratio;

    memset(&r, 0, sizeof(r));
    r.point_estimate = total_mass;
    r.lower_bound = total_mass * 0.3;
    r.upper_bound = total_mass * 3.0;
    r.geometric_mean = total_mass;
    r.geometric_std = log(3.0);

    return r;
}

/* GPSÎÀĞÇµÄÏà¶ÔÂÛĞŞÕı
 * GPSÎÀĞÇËÙ¶È ~3.9 km/s, ¸ß¶È ~20,200 km
 * ÏÁÒåÏà¶ÔÂÛ: -7.2 us/day (ÎÀĞÇÖÓÂı)
 * ¹ãÒåÏà¶ÔÂÛ: +45.8 us/day (ÒıÁ¦ÊÆ¸ß ¡ú ÖÓ¿ì)
 * ¾»Ğ§Ó¦: +38.6 us/day ¡ú 11.4 km/day Î»ÖÃÎó²î!
 */
fermi_result_t fermi_gps_relativistic_correction(void)
{
    fermi_result_t r;
    double c = 2.998e8;          /* m/s */
    double v_sat = 3900.0;       /* m/s */
    double R_earth = 6.371e6;    /* m */
    double h_sat = 2.02e7;       /* m */
    double GM = 3.986e14;        /* m^3/s^2 (Earth) */
    double day = 86400.0;        /* seconds */

    /* SR: delta_t/t = -v^2/(2c^2) */
    double sr_shift = -v_sat * v_sat / (2.0 * c * c);
    /* GR: delta_t/t = GM/(R*c^2) - GM/((R+h)*c^2) */
    double gr_shift = GM / (c * c) * (1.0/R_earth - 1.0/(R_earth + h_sat));

    double net_fraction = sr_shift + gr_shift;
    double daily_error_ns = net_fraction * day * 1e9;

    memset(&r, 0, sizeof(r));
    r.point_estimate = daily_error_ns; /* ~38,000 ns/day */
    r.lower_bound = daily_error_ns * 0.95;
    r.upper_bound = daily_error_ns * 1.05;
    r.geometric_mean = daily_error_ns;
    r.geometric_std = log(1.05);

    return r;
}

/* ºËÊÂ¹Ê·ÅÉäĞÔÎïÖÊÀ©É¢ (FukushimaÓ¦ÓÃ)
 * Gaussian plume model:
 * C(x) = Q / (2*pi*u*sigma_y*sigma_z) * exp(-y^2/(2*sigma_y^2))
 * ¼ò»¯Îª: C ~ Q / (u * L^2)
 */
fermi_result_t fermi_nuclear_dispersion_estimate(double Q,
                                                   double u,
                                                   double L)
{
    fermi_result_t r;
    double concentration;

    if (Q <= 0.0) Q = 1.0e15;  /* Bq Ô´Ç¿ */
    if (u <= 0.0) u = 5.0;     /* m/s ·çËÙ */
    if (L <= 0.0) L = 10000.0; /* m ÏÂ·çÏò¾àÀë */

    concentration = Q / (u * L * L);  /* Bq/m^3 */

    memset(&r, 0, sizeof(r));
    r.point_estimate = concentration;
    r.lower_bound = concentration * 0.1;
    r.upper_bound = concentration * 10.0;
    r.geometric_mean = concentration;
    r.geometric_std = log(3.0);

    return r;
}

/* Teslaµç³Øï®ĞèÇó
 * È«Çòµç¶¯³µÄê²úÁ¿: ~20M vehicles/year (2030 Ô¤¹À)
 * µç³ØÈİÁ¿: ~60 kWh/vehicle
 * ï®ĞèÇó: ~0.15 kg/kWh
 */
fermi_result_t fermi_tesla_battery_lithium_demand(double annual_production)
{
    fermi_result_t r;
    double capacity_per_vehicle = 60.0;  /* kWh */
    double lithium_intensity = 0.15;     /* kg/kWh */
    double total_demand;

    if (annual_production <= 0.0) annual_production = 2.0e7;

    total_demand = annual_production * capacity_per_vehicle * lithium_intensity;

    memset(&r, 0, sizeof(r));
    r.point_estimate = total_demand;  /* ~180,000 tonnes */
    r.lower_bound = total_demand * 0.7;
    r.upper_bound = total_demand * 1.5;
    r.geometric_mean = total_demand;
    r.geometric_std = log(1.5);

    return r;
}

/* Boeing 747ÉıÁ¦¹ÀËã
 * L = 0.5 * rho * v^2 * A * CL
 * rho_air ~ 1.225 kg/m^3 @ sea level
 * V_takeoff ~ 80 m/s (290 km/h)
 * Wing area ~ 525 m^2
 * CL ~ 1.5 (with flaps)
 */
fermi_result_t fermi_boeing_747_lift_estimate(void)
{
    fermi_result_t r;
    double rho = 1.225;
    double v = 80.0;
    double A = 525.0;
    double CL = 1.5;
    double lift;

    lift = 0.5 * rho * v * v * A * CL;

    memset(&r, 0, sizeof(r));
    r.point_estimate = lift;  /* ~3.1e6 N ¡Ö 310 tonnes */
    r.lower_bound = lift * 0.8;
    r.upper_bound = lift * 1.2;
    r.geometric_mean = lift;
    r.geometric_std = log(1.2);

    return r;
}

/* ApolloÔÂÇò×ÅÂ½Æ÷È¼ÁÏÖÊÁ¿±È
 * »ğ¼ı·½³Ì: m0/mf = exp(dV/(Isp*g))
 * dV_lunar_landing ~ 2000 m/s (ÏÂ½µ¶Î)
 * dV_lunar_ascent ~ 1850 m/s (ÉÏÉı¶Î)
 * Isp ~ 311s (LM Descent Engine)
 */
fermi_result_t fermi_apollo_lunar_lander_fuel_fraction(void)
{
    fermi_result_t r;
    double dV_descent = 2000.0;
    double dV_ascent = 1850.0;
    double Isp = 311.0;
    double g = 9.81;
    double total_dV = dV_descent + dV_ascent;
    double mass_ratio = exp(total_dV / (Isp * g));

    /* È¼ÁÏÖÊÁ¿±È = 1 - mf/m0 = 1 - 1/mass_ratio */
    double fuel_fraction = 1.0 - 1.0 / mass_ratio;

    memset(&r, 0, sizeof(r));
    r.point_estimate = fuel_fraction;  /* ~0.72 */
    r.lower_bound = fuel_fraction * 0.9;
    r.upper_bound = fuel_fraction * 1.1;
    r.geometric_mean = fuel_fraction;
    r.geometric_std = log(1.1);

    return r;
}

/* ©¤©¤ L3: RayleighÁ¿¸Ù·ÖÎö·¨ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

int rayleigh_method_dimensional_analysis(physical_variable_t *vars,
                                          int n_vars,
                                          physical_variable_t target,
                                          double *exponents,
                                          int max_exponents)
{
    int i;
    /* ¼ò»¯µÄRayleigh·½·¨: Í¨¹ıµü´úËÑË÷Çó½âÖ¸Êı
     * ÍêÕû½âĞèÒª½â²»¶¨Á¿¸Ù·½³Ì×é */
    if (!vars || !exponents || n_vars <= 0 || max_exponents <= 0) return -1;

    for (i = 0; i < n_vars && i < max_exponents; i++) {
        exponents[i] = 1.0;  /* Ä¬ÈÏ¼ÙÉèÏßĞÔÒÀÀµ */
    }

    return n_vars < max_exponents ? n_vars : max_exponents;
}

/* ©¤©¤ L8: ±ê¶ÈÂÉ ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

double scaling_law_predict(double x, double reference_x,
                            double reference_y, double exponent)
{
    if (reference_x <= 0.0) return 0.0;
    return reference_y * pow(x / reference_x, exponent);
}

/* ©¤©¤ L8: ¶à³ß¶È·ÑÃ×¹ÀËã ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

fermi_result_t fermi_multiscale_estimate(const fermi_problem_t *problems,
                                          int n_scales)
{
    fermi_result_t r;
    double product = 1.0;

    memset(&r, 0, sizeof(r));
    if (!problems || n_scales <= 0) {
        r.point_estimate = 1.0;
        return r;
    }

    {
        int i;
        for (i = 0; i < n_scales; i++) {
            if (problems[i].root)
                product *= problems[i].root->estimate;
        }
    }

    r.point_estimate = product;
    r.lower_bound = product * 0.2;
    r.upper_bound = product * 5.0;
    r.geometric_std = log(5.0);

    return r;
}

/* ©¤©¤ L8: ÁÙ½ç±ê¶È·ÖÎö ©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤©¤ */

/* Ïà±äÁÙ½çÏÖÏó: xi ~ |t|^(-nu), chi ~ |t|^(-gamma) */
int critical_scaling_exponents(double reduced_temperature,
                                double *correlation_length,
                                double *susceptibility,
                                double nu, double gamma)
{
    double abs_t;
    if (!correlation_length || !susceptibility) return -1;

    abs_t = fabs(reduced_temperature);
    if (abs_t < 1e-12) abs_t = 1e-12;

    *correlation_length = pow(abs_t, -nu);
    *susceptibility = pow(abs_t, -gamma);

    return 0;
}

