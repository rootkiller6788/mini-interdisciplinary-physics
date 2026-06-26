/**
 * fermi_estimation.h — 费米估算与量纲分析
 *
 * 覆盖知识点 (L1-L6):
 *   L1: fermi_problem_t / dimensional_variable_t / buckingham_pi_t 结构定义
 *   L2: 费米估算方法论 (数量级推算)
 *   L3: Buckingham pi 定理的数学结构
 *   L4: 量纲分析的物理定律基础
 *   L5: 蒙特卡洛费米估算法 / 量纲矩阵算法
 *   L6: 经典费米问题求解
 *
 * 参考教材:
 *   - von Baeyer, The Fermi Solution (1993)
 *   - Mahajan, Street-Fighting Mathematics (2010)
 *   - Barenblatt, Scaling, Self-similarity, and Intermediate Asymptotics (1996)
 *   - Buckingham, On Physically Similar Systems (1914)
 *
 * 课程对标:
 *   - MIT 8.012: Dimensional Analysis & Order-of-Magnitude Physics
 *   - Caltech Ph 1: Freshman Physics — Fermi Problems
 *   - Cambridge Part II: Mathematical Methods — Dimensional Analysis
 */

#ifndef FERMI_ESTIMATION_H
#define FERMI_ESTIMATION_H

#include <stddef.h>

/* ── 费米问题分解树节点 ─────────────────────────────────── */
typedef struct fermi_node {
    char   description[128];
    double estimate;
    double low_bound;
    double high_bound;
    double log_std;
    int    is_leaf;
    struct fermi_node *children[8];
    int    num_children;
} fermi_node_t;

/* ── 费米问题结构体 ─────────────────────────────────────── */
typedef struct {
    char        question[256];
    fermi_node_t *root;
    int          num_nodes;
} fermi_problem_t;

/* ── 费米估算结果 ────────────────────────────────────────── */
typedef struct {
    double point_estimate;
    double lower_bound;
    double upper_bound;
    double geometric_mean;
    double geometric_std;
    double confidence_interval_68[2];
    double confidence_interval_95[2];
} fermi_result_t;

/* ── 量纲类型 ────────────────────────────────────────────── */
typedef enum {
    DIM_MASS,
    DIM_LENGTH,
    DIM_TIME,
    DIM_TEMPERATURE,
    DIM_CURRENT,
    DIM_AMOUNT,
    DIM_LUMINOUS_INTENSITY,
    DIM_COUNT
} base_dimension_t;

/* ── 量纲向量 ────────────────────────────────────────────── */
typedef struct {
    int dims[DIM_COUNT];
} dimensional_vector_t;

/* ── 物理变量 (带量纲) ────────────────────────────────────── */
typedef struct {
    char name[64];
    double value;
    dimensional_vector_t dim;
    int is_dimensionless;
} physical_variable_t;

/* ── Buckingham pi 无量纲组 ───────────────────────────────── */
typedef struct {
    char expression[256];
    double value;
    int  *var_indices;
    int   num_vars;
    int  *dimension_exponents;
} buckingham_pi_group_t;

/* ── Buckingham pi 定理结果 ───────────────────────────────── */
typedef struct {
    physical_variable_t  *variables;
    int                   n_variables;
    int                   n_fundamental_dimensions;
    int                   n_pi_groups;
    buckingham_pi_group_t *pi_groups;
    int                   rank_of_dim_matrix;
} buckingham_pi_result_t;

/* ── 费米估算的因子传播 ─────────────────────────────────── */
typedef struct {
    double *factor_estimates;
    int     n_factors;
    double *factor_variances;
} factor_propagation_t;

/* ── API 声明 ────────────────────────────────────────────── */

fermi_problem_t* fermi_problem_create(const char *question);
void fermi_problem_free(fermi_problem_t *fp);
fermi_node_t*    fermi_node_create(const char *desc, double est,
                                    double low, double high, double log_std);
void fermi_node_add_child(fermi_node_t *parent, fermi_node_t *child);

fermi_result_t fermi_estimate(const fermi_node_t *root);
fermi_result_t fermi_monte_carlo_estimate(const fermi_problem_t *fp,
                                           int n_samples);
fermi_result_t fermi_uncertainty_propagation(const fermi_node_t *root);

dimensional_vector_t dimensional_vector_make(int m, int l, int t,
                                               int th, int i, int n, int j);
dimensional_vector_t dimensional_vector_multiply(dimensional_vector_t a,
                                                   dimensional_vector_t b);
dimensional_vector_t dimensional_vector_divide(dimensional_vector_t a,
                                                 dimensional_vector_t b);
dimensional_vector_t dimensional_vector_power(dimensional_vector_t a,
                                                int exponent);
int dimensional_vector_is_dimensionless(dimensional_vector_t v);
int dimensional_vector_equals(dimensional_vector_t a, dimensional_vector_t b);
const char*         dimensional_vector_to_string(dimensional_vector_t v,
                                                   char *buf, int bufsize);

buckingham_pi_result_t* buckingham_pi_theorem(physical_variable_t *vars,
                                               int n_vars);
void buckingham_pi_result_free(buckingham_pi_result_t *r);

int dimensional_matrix_rank(physical_variable_t *vars, int n_vars);
int dimensional_homogeneity_check(const physical_variable_t *lhs,
                                   const physical_variable_t *rhs);

factor_propagation_t* factor_propagation_create(const double *estimates,
                                                  const double *variances,
                                                  int n_factors);
fermi_result_t factor_propagation_compute(const factor_propagation_t *fp);
void factor_propagation_free(factor_propagation_t *fp);

/* L6: Classic Fermi Problems */
fermi_result_t fermi_piano_tuners_chicago(void);
fermi_result_t fermi_grains_of_sand_earth(void);
fermi_result_t fermi_heartbeats_lifetime(void);
fermi_result_t fermi_caesar_last_breath(void);
fermi_result_t fermi_hydrogen_force_ratio(void);

/* L7: Real-world Applications */
fermi_result_t fermi_mars_sample_return_mass_estimate(void);
fermi_result_t fermi_gps_relativistic_correction(void);
fermi_result_t fermi_nuclear_dispersion_estimate(double source_strength,
                                                   double wind_speed,
                                                   double distance);
fermi_result_t fermi_tesla_battery_lithium_demand(double annual_production);
fermi_result_t fermi_boeing_747_lift_estimate(void);
fermi_result_t fermi_apollo_lunar_lander_fuel_fraction(void);

int rayleigh_method_dimensional_analysis(physical_variable_t *vars,
                                          int n_vars,
                                          physical_variable_t target,
                                          double *exponents,
                                          int max_exponents);

double scaling_law_predict(double x, double reference_x,
                            double reference_y, double exponent);

fermi_result_t fermi_multiscale_estimate(const fermi_problem_t *problems,
                                          int n_scales);

int critical_scaling_exponents(double reduced_temperature,
                                double *correlation_length,
                                double *susceptibility,
                                double nu, double gamma);

#endif /* FERMI_ESTIMATION_H */
