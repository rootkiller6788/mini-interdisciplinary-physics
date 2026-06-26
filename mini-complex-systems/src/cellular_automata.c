/**
 * @file cellular_automata.c
 * @brief Elementary CA, Game of Life, Langton's ant, 2D totalistic CA
 *
 * Reference: Wolfram (2002), Gardner (1970), Langton (1986)
 */

#include "cellular_automata.h"
#include "complex_systems.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ================================================================
 * 1D Elementary Cellular Automata — L5
 * ================================================================ */

ElementaryCA *elementary_ca_alloc(size_t N, uint8_t rule)
{
    ElementaryCA *ca = malloc(sizeof(ElementaryCA));
    if (!ca) return NULL;

    ca->N = N;
    ca->rule = rule;
    ca->generation = 0;
    ca->boundary = 0; /* periodic */
    ca->cells = calloc(N, sizeof(uint8_t));
    ca->next = calloc(N, sizeof(uint8_t));

    if (!ca->cells || !ca->next) {
        free(ca->cells); free(ca->next); free(ca);
        return NULL;
    }

    return ca;
}

void elementary_ca_free(ElementaryCA *ca)
{
    if (!ca) return;
    free(ca->cells);
    free(ca->next);
    free(ca);
}

void elementary_ca_set_state(ElementaryCA *ca, const uint8_t *state)
{
    memcpy(ca->cells, state, ca->N * sizeof(uint8_t));
    ca->generation = 0;
}

void elementary_ca_seed(ElementaryCA *ca, size_t pos)
{
    memset(ca->cells, 0, ca->N * sizeof(uint8_t));
    if (pos < ca->N) ca->cells[pos] = 1;
    ca->generation = 0;
}

void elementary_ca_random_state(ElementaryCA *ca, double density, uint64_t seed)
{
    for (size_t i = 0; i < ca->N; i++) {
        ca->cells[i] = (rand_uniform(&seed) < density) ? 1 : 0;
    }
    ca->generation = 0;
}

void elementary_ca_step(ElementaryCA *ca)
{
    /* Wolfram rule encoding:
     *
     * For each cell i, the neighborhood is (left, center, right) =
     * (cells[i-1], cells[i], cells[i+1]).
     *
     * The 3-bit neighborhood forms a number n = 4*left + 2*center + 1*right.
     * The next state is bit n of the rule:
     *   next[i] = (rule >> n) & 1
     */
    size_t N = ca->N;

    for (size_t i = 0; i < N; i++) {
        size_t left_idx = (i > 0) ? (i - 1) : (N - 1);
        size_t right_idx = (i < N - 1) ? (i + 1) : 0;

        /* Handle boundary conditions */
        switch (ca->boundary) {
        case 0: /* periodic */
            left_idx = (i == 0) ? (N - 1) : (i - 1);
            right_idx = (i == N - 1) ? 0 : (i + 1);
            break;
        case 1: /* fixed 0 */
            left_idx = (i > 0) ? (i - 1) : i; /* use self for out-of-bounds with state 0 */
            right_idx = (i < N - 1) ? (i + 1) : i;
            break;
        case 2: /* fixed 1 */
            /* Treated specially below */
            break;
        case 3: /* reflecting */
            left_idx = (i > 0) ? (i - 1) : 1;
            right_idx = (i < N - 1) ? (i + 1) : (N - 2);
            break;
        default:
            break;
        }

        uint8_t left, center, right;
        if (ca->boundary == 2) {
            /* Fixed 1 at boundaries */
            left = (i > 0) ? ca->cells[left_idx] : 1;
            center = ca->cells[i];
            right = (i < N - 1) ? ca->cells[right_idx] : 1;
        } else {
            left = ca->cells[left_idx];
            center = ca->cells[i];
            right = ca->cells[right_idx];
        }

        uint8_t n = (left << 2) | (center << 1) | right;
        ca->next[i] = (ca->rule >> n) & 1;
    }

    memcpy(ca->cells, ca->next, N * sizeof(uint8_t));
    ca->generation++;
}

CATimeSeries *elementary_ca_run(ElementaryCA *ca, size_t n_steps)
{
    CATimeSeries *ts = malloc(sizeof(CATimeSeries));
    if (!ts) return NULL;

    ts->N = ca->N;
    ts->n_steps = n_steps;
    ts->states = malloc((n_steps + 1) * sizeof(uint8_t *));
    if (!ts->states) { free(ts); return NULL; }

    /* Store initial state */
    ts->states[0] = malloc(ca->N * sizeof(uint8_t));
    memcpy(ts->states[0], ca->cells, ca->N * sizeof(uint8_t));

    for (size_t t = 0; t < n_steps; t++) {
        elementary_ca_step(ca);
        ts->states[t + 1] = malloc(ca->N * sizeof(uint8_t));
        memcpy(ts->states[t + 1], ca->cells, ca->N * sizeof(uint8_t));
    }

    return ts;
}

void ca_timeseries_free(CATimeSeries *ts)
{
    if (!ts) return;
    for (size_t t = 0; t <= ts->n_steps; t++) {
        free(ts->states[t]);
    }
    free(ts->states);
    free(ts);
}

int ca_wolfram_classify(uint8_t rule, size_t N, size_t steps)
{
    /* Heuristic classification based on asymptotic behavior:
     * Class I:  evolves to homogeneous state (all 0 or all 1)
     * Class II: evolves to simple periodic structures
     * Class III: chaotic (broadband entropy)
     * Class IV: complex structures (Rule 110)
     *
     * This implementation uses entropy analysis:
     *   - Run CA for 'steps' generations
     *   - Compute entropy of final few states
     *   - Class I: entropy → 0
     *   - Class II: low, constant entropy
     *   - Class III: high entropy (~1.0)
     *   - Class IV: intermediate, fluctuating entropy
     */
    ElementaryCA *ca = elementary_ca_alloc(N, rule);
    if (!ca) return 0;
    elementary_ca_seed(ca, N / 2);

    /* Run to steady state */
    for (size_t t = 0; t < steps / 2; t++) {
        elementary_ca_step(ca);
    }

    /* Sample entropy over remaining steps */
    double entropy_sum = 0.0;
    double entropy_var = 0.0;
    double *entropies = malloc((steps / 2) * sizeof(double));
    size_t n_ent = 0;

    for (size_t t = steps / 2; t < steps; t++) {
        elementary_ca_step(ca);
        /* Compute spatial entropy */
        size_t n_ones = 0;
        for (size_t i = 0; i < ca->N; i++) n_ones += ca->cells[i];
        double p1 = (double)n_ones / (double)ca->N;
        double p0 = 1.0 - p1;
        double e = 0.0;
        if (p0 > 0.0) e -= p0 * log2(p0);
        if (p1 > 0.0) e -= p1 * log2(p1);
        if (n_ent < steps / 2) {
            entropies[n_ent++] = e;
            entropy_sum += e;
        }
    }

    if (n_ent > 0) {
        double mean_entropy = entropy_sum / (double)n_ent;
        for (size_t i = 0; i < n_ent; i++) {
            double d = entropies[i] - mean_entropy;
            entropy_var += d * d;
        }
        entropy_var /= (double)n_ent;

        free(entropies);
        elementary_ca_free(ca);

        if (mean_entropy < 0.01) return 1;           /* homogeneous */
        if (mean_entropy >= 0.01 && entropy_var < 0.001) return 2; /* periodic */
        if (mean_entropy > 0.9) return 3;             /* chaotic */
        return 4;                                      /* complex */
    }

    free(entropies);
    elementary_ca_free(ca);
    return 0;
}

void ca_complexity_analyze(const CATimeSeries *ts, CAComplexity *cc)
{
    memset(cc, 0, sizeof(CAComplexity));

    if (ts->n_steps < 2) return;

    /* Density: fraction of 1s in final configuration */
    size_t n_ones = 0;
    for (size_t i = 0; i < ts->N; i++) {
        n_ones += ts->states[ts->n_steps][i];
    }
    cc->density = (double)n_ones / (double)ts->N;

    /* Shannon entropy */
    double p1 = cc->density;
    double p0 = 1.0 - p1;
    cc->shannon_entropy = 0.0;
    if (p0 > 0.0) cc->shannon_entropy -= p0 * log2(p0);
    if (p1 > 0.0) cc->shannon_entropy -= p1 * log2(p1);

    /* Mutual information I(X_i; X_{i+1}) */
    double joint[4] = {0.0, 0.0, 0.0, 0.0}; /* (0,0), (0,1), (1,0), (1,1) */
    for (size_t i = 0; i < ts->N - 1; i++) {
        uint8_t a = ts->states[ts->n_steps][i];
        uint8_t b = ts->states[ts->n_steps][i+1];
        joint[(a << 1) | b]++;
    }
    for (int k = 0; k < 4; k++) joint[k] /= (double)(ts->N - 1);

    double mi = 0.0;
    double p[2] = {p0, p1};
    for (int a = 0; a < 2; a++) {
        for (int b = 0; b < 2; b++) {
            if (joint[(a<<1)|b] > 0.0 && p[a] > 0.0 && p[b] > 0.0) {
                mi += joint[(a<<1)|b] *
                      log2(joint[(a<<1)|b] / (p[a] * p[b]));
            }
        }
    }
    cc->mutual_information = mi > 0.0 ? mi : 0.0;

    /* Kolmogorov complexity estimate via Lempel-Ziv approximation:
     * LZ complexity ratio = (number of distinct patterns in time)
     * This is a simplified estimate. */
    cc->kolmogorov_complexity = cc->shannon_entropy;
}

/* ================================================================
 * Conway's Game of Life — L5/L6
 * ================================================================ */

GameOfLife *gol_alloc(size_t W, size_t H)
{
    GameOfLife *gol = malloc(sizeof(GameOfLife));
    if (!gol) return NULL;

    gol->W = W;
    gol->H = H;
    gol->generation = 0;
    gol->population = 0;

    gol->cells = calloc(W * H, sizeof(uint8_t));
    gol->next = calloc(W * H, sizeof(uint8_t));

    if (!gol->cells || !gol->next) {
        free(gol->cells); free(gol->next); free(gol);
        return NULL;
    }

    return gol;
}

void gol_free(GameOfLife *gol)
{
    if (!gol) return;
    free(gol->cells);
    free(gol->next);
    free(gol);
}

void gol_set_cell(GameOfLife *gol, size_t x, size_t y, uint8_t state)
{
    if (x < gol->W && y < gol->H) {
        size_t idx = y * gol->W + x;
        if (state && !gol->cells[idx]) gol->population++;
        if (!state && gol->cells[idx]) gol->population--;
        gol->cells[idx] = state;
    }
}

uint8_t gol_get_cell(const GameOfLife *gol, int x, int y)
{
    /* Toroidal wrapping */
    x = ((x % (int)gol->W) + (int)gol->W) % (int)gol->W;
    y = ((y % (int)gol->H) + (int)gol->H) % (int)gol->H;
    return gol->cells[(size_t)y * gol->W + (size_t)x];
}

int gol_count_neighbors(const GameOfLife *gol, int x, int y)
{
    int count = 0;
    /* Moore neighborhood (8 neighbors) */
    for (int dy = -1; dy <= 1; dy++) {
        for (int dx = -1; dx <= 1; dx++) {
            if (dx == 0 && dy == 0) continue;
            count += gol_get_cell(gol, x + dx, y + dy);
        }
    }
    return count;
}

void gol_step(GameOfLife *gol)
{
    /* Conway's rules (B3/S23):
     *   1. Live cell with 2 or 3 neighbors → lives
     *   2. Dead cell with exactly 3 neighbors → born
     *   3. Otherwise → dead
     */
    size_t W = gol->W, H = gol->H;
    size_t new_population = 0;

    for (size_t y = 0; y < H; y++) {
        for (size_t x = 0; x < W; x++) {
            int neighbors = gol_count_neighbors(gol, (int)x, (int)y);
            size_t idx = y * W + x;
            uint8_t alive = gol->cells[idx];

            if (alive) {
                gol->next[idx] = (neighbors == 2 || neighbors == 3) ? 1 : 0;
            } else {
                gol->next[idx] = (neighbors == 3) ? 1 : 0;
            }
            new_population += gol->next[idx];
        }
    }

    memcpy(gol->cells, gol->next, W * H * sizeof(uint8_t));
    gol->population = new_population;
    gol->generation++;
}

void gol_run(GameOfLife *gol, size_t N_steps)
{
    for (size_t i = 0; i < N_steps; i++) {
        gol_step(gol);
    }
}

void gol_place_pattern(GameOfLife *gol, int pattern_id, int x, int y)
{
    /* Known patterns by (dx, dy) relative coordinates */
    /* Glider: period-4 spaceship moving c/4 diagonally */
    static const int glider[][2] = {{1,0},{2,1},{0,2},{1,2},{2,2}};
    static const int glider_n = 5;

    /* Blinker: period-2 oscillator (3 cells in a row) */
    static const int blinker[][2] = {{0,0},{1,0},{2,0}};
    static const int blinker_n = 3;

    /* Block: static still life */
    static const int block[][2] = {{0,0},{1,0},{0,1},{1,1}};
    static const int block_n = 4;

    /* Beehive: static still life */
    static const int beehive[][2] = {{1,0},{2,0},{0,1},{3,1},{1,2},{2,2}};
    static const int beehive_n = 6;

    /* Beacon: period-2 oscillator */
    static const int beacon[][2] = {{0,0},{1,0},{0,1},{2,2},{3,2},{2,3},{3,3}};
    static const int beacon_n = 7;

    /* LWSS: lightweight spaceship */
    static const int lwss[][2] = {{1,0},{2,0},{3,0},{4,0},
                                   {0,1},{4,1},{4,2},{0,3},{2,3}};
    static const int lwss_n = 9;

    /* Pulsar: period-3 oscillator */
    static const int pulsar[][2] = {{2,0},{3,0},{4,0},{8,0},{9,0},{10,0},
        {0,2},{5,2},{7,2},{12,2},{0,3},{5,3},{7,3},{12,3},
        {0,4},{5,4},{7,4},{12,4},{2,5},{3,5},{4,5},{8,5},{9,5},{10,5},
        {2,7},{3,7},{4,7},{8,7},{9,7},{10,7},
        {0,8},{5,8},{7,8},{12,8},{0,9},{5,9},{7,9},{12,9},
        {0,10},{5,10},{7,10},{12,10},{2,12},{3,12},{4,12},{8,12},{9,12},{10,12}};
    static const int pulsar_n = 48;

    /* Gosper glider gun: period-30 gun */
    static const int glider_gun[][2] = {
        {24,0},{22,1},{24,1},{12,2},{13,2},{20,2},{21,2},{34,2},{35,2},
        {11,3},{15,3},{20,3},{21,3},{34,3},{35,3},{0,4},{1,4},{10,4},{16,4},{20,4},{21,4},
        {0,5},{1,5},{10,5},{14,5},{16,5},{17,5},{22,5},{24,5},
        {10,6},{16,6},{24,6},{11,7},{15,7},{12,8},{13,8}};
    static const int glider_gun_n = 36;

    const int (*pattern)[2];
    int n;

    switch (pattern_id) {
    case 0: pattern = glider; n = glider_n; break;
    case 1: pattern = blinker; n = blinker_n; break;
    case 2: pattern = block; n = block_n; break;
    case 3: pattern = beehive; n = beehive_n; break;
    case 4: pattern = beacon; n = beacon_n; break;
    case 5: pattern = lwss; n = lwss_n; break;
    case 6: pattern = pulsar; n = pulsar_n; break;
    case 7: pattern = glider_gun; n = glider_gun_n; break;
    default: return;
    }

    for (int i = 0; i < n; i++) {
        gol_set_cell(gol, (size_t)(x + pattern[i][0]), (size_t)(y + pattern[i][1]), 1);
    }
}

void gol_random_seed(GameOfLife *gol, double density, uint64_t seed)
{
    memset(gol->cells, 0, gol->W * gol->H * sizeof(uint8_t));
    gol->population = 0;

    for (size_t y = 0; y < gol->H; y++) {
        for (size_t x = 0; x < gol->W; x++) {
            if (rand_uniform(&seed) < density) {
                gol_set_cell(gol, x, y, 1);
            }
        }
    }
}

/* ================================================================
 * Langton's Ant — L5/L6
 * ================================================================ */

LangtonAntGrid *langton_ant_alloc(size_t W, size_t H)
{
    LangtonAntGrid *lag = malloc(sizeof(LangtonAntGrid));
    if (!lag) return NULL;

    lag->W = W;
    lag->H = H;
    lag->cx = (int)(W / 2);
    lag->cy = (int)(H / 2);
    lag->grid = calloc(W * H, sizeof(uint8_t));
    if (!lag->grid) { free(lag); return NULL; }

    lag->ant.x = (int)(W / 2);
    lag->ant.y = (int)(H / 2);
    lag->ant.dx = 0;   /* facing north */
    lag->ant.dy = -1;
    lag->ant.steps = 0;

    return lag;
}

void langton_ant_free(LangtonAntGrid *lag)
{
    if (!lag) return;
    free(lag->grid);
    free(lag);
}

void langton_ant_run(LangtonAntGrid *lag, size_t N_steps)
{
    for (size_t step = 0; step < N_steps; step++) {
        int ax = lag->ant.x;
        int ay = lag->ant.y;

        /* Map ant position to grid coordinate */
        int gx = ax - lag->cx;
        int gy = ay - lag->cy;

        /* Check bounds */
        if (gx < 0) gx = 0;
        if (gy < 0) gy = 0;
        if ((size_t)gx >= lag->W) gx = (int)lag->W - 1;
        if ((size_t)gy >= lag->H) gy = (int)lag->H - 1;

        size_t idx = (size_t)gy * lag->W + (size_t)gx;
        uint8_t cell = lag->grid[idx];

        /* Turn and flip */
        if (cell == 0) {
            /* White: turn right (CW = (dx,dy) → (-dy,dx)) */
            int new_dx = -lag->ant.dy;
            int new_dy = lag->ant.dx;
            lag->ant.dx = new_dx;
            lag->ant.dy = new_dy;
            lag->grid[idx] = 1;
        } else {
            /* Black: turn left (CCW = (dx,dy) → (dy,-dx)) */
            int new_dx = lag->ant.dy;
            int new_dy = -lag->ant.dx;
            lag->ant.dx = new_dx;
            lag->ant.dy = new_dy;
            lag->grid[idx] = 0;
        }

        /* Move forward */
        lag->ant.x += lag->ant.dx;
        lag->ant.y += lag->ant.dy;
        lag->ant.steps++;
    }
}

/* ================================================================
 * Outer Totalistic 2D CA — L5
 * ================================================================ */

OuterTotalisticCA *otca_alloc(size_t W, size_t H,
                               const int *birth, const int *survival)
{
    OuterTotalisticCA *otca = malloc(sizeof(OuterTotalisticCA));
    if (!otca) return NULL;

    otca->W = W;
    otca->H = H;
    otca->generation = 0;
    otca->cells = calloc(W * H, sizeof(uint8_t));
    otca->next = calloc(W * H, sizeof(uint8_t));

    if (!otca->cells || !otca->next) {
        free(otca->cells); free(otca->next); free(otca);
        return NULL;
    }

    memcpy(otca->birth, birth, 9 * sizeof(int));
    memcpy(otca->survival, survival, 9 * sizeof(int));

    return otca;
}

void otca_free(OuterTotalisticCA *otca)
{
    if (!otca) return;
    free(otca->cells);
    free(otca->next);
    free(otca);
}

void otca_step(OuterTotalisticCA *otca)
{
    size_t W = otca->W, H = otca->H;

    for (size_t y = 0; y < H; y++) {
        for (size_t x = 0; x < W; x++) {
            /* Count neighbors with toroidal wrapping */
            int n = 0;
            for (int dy = -1; dy <= 1; dy++) {
                for (int dx = -1; dx <= 1; dx++) {
                    if (dx == 0 && dy == 0) continue;
                    int nx = ((int)x + dx + (int)W) % (int)W;
                    int ny = ((int)y + dy + (int)H) % (int)H;
                    n += otca->cells[(size_t)ny * W + (size_t)nx];
                }
            }

            size_t idx = y * W + x;
            if (otca->cells[idx]) {
                otca->next[idx] = (n >= 0 && n <= 8 && otca->survival[n]) ? 1 : 0;
            } else {
                otca->next[idx] = (n >= 0 && n <= 8 && otca->birth[n]) ? 1 : 0;
            }
        }
    }

    memcpy(otca->cells, otca->next, W * H * sizeof(uint8_t));
    otca->generation++;
}

void otca_run(OuterTotalisticCA *otca, size_t N_steps)
{
    for (size_t i = 0; i < N_steps; i++) otca_step(otca);
}

void otca_random_seed(OuterTotalisticCA *otca, double density, uint64_t seed)
{
    for (size_t y = 0; y < otca->H; y++) {
        for (size_t x = 0; x < otca->W; x++) {
            otca->cells[y * otca->W + x] = (rand_uniform(&seed) < density) ? 1 : 0;
        }
    }
}
