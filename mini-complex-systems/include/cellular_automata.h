/**
 * @file cellular_automata.h
 * @brief Elementary cellular automata, Game of Life, and related models
 *
 * Covers: L1 (ElementaryCA, GameOfLife, LangtonAnt),
 *         L2 (complex behavior from simple rules, edge of chaos,
 *             computational universality),
 *         L3 (discrete dynamical systems on lattices, Wolfram classes),
 *         L4 (Rule 110 is Turing-complete, Conway's Game of Life is
 *             Turing-complete),
 *         L5 (efficient bit-packed CA simulation, Moore/Neumann
 *             neighborhood computations),
 *         L6 (Rule 30, Rule 110, Conway's Game of Life, Langton's ant)
 *
 * Reference: Wolfram "A New Kind of Science" (2002)
 *            Gardner (1970) "The fantastic combinations of John Conway's
 *            new solitaire game 'life'" Scientific American 223:120
 *            Cook (2004) "Universality in Elementary Cellular Automata"
 *            Langton (1986) "Studying artificial life with cellular automata"
 */

#ifndef CELLULAR_AUTOMATA_H
#define CELLULAR_AUTOMATA_H

#include <stddef.h>
#include <stdint.h>

/* ================================================================
 * L1: Core Type Definitions
 * ================================================================ */

/**
 * @brief 1D Elementary Cellular Automaton
 *
 * N cells on a ring (periodic boundary).
 * Each cell has state 0 or 1.
 *
 * The rule number (0-255) encodes the 8 possible neighborhood states.
 * For neighborhood (left, center, right) = (a, b, c):
 *   new_state = bit (4a + 2b + c) of rule_number
 *
 * Wolfram's classification:
 *   Class I:  homogeneous steady state (e.g., Rule 0)
 *   Class II: simple periodic structures (e.g., Rule 1)
 *   Class III: chaotic, aperiodic (e.g., Rule 30)
 *   Class IV: complex, long-lived structures (e.g., Rule 110)
 *
 * Rule 110 is Turing-complete (Cook 2004).
 * Rule 30 is used in Mathematica's PRNG.
 */
typedef struct {
    size_t   N;           /**< number of cells */
    uint8_t  *cells;      /**< current state (0 or 1 per cell) */
    uint8_t  *next;       /**< workspace for next generation */
    uint8_t  rule;        /**< Wolfram rule number (0-255) */
    uint64_t generation;  /**< generation counter */
    uint8_t  boundary;    /**< 0=periodic, 1=fixed(0), 2=fixed(1), 3=reflecting */
} ElementaryCA;

/**
 * @brief 2D Cellular Automaton — Conway's Game of Life
 *
 * Infinite grid approximated by finite W×H with toroidal boundaries.
 *
 * Rules (Moore neighborhood, 8 neighbors):
 *   1. Live cell with 2 or 3 live neighbors → survives
 *   2. Dead cell with exactly 3 live neighbors → born
 *   3. All other cells die or stay dead
 *
 * Known structures: still lifes (block, beehive), oscillators (blinker, beacon),
 * gliders (period 4, speed c/4 diagonally), spaceships, guns, puffers.
 *
 * Proven Turing-complete (Rendell 2002, via register machine simulation).
 */
typedef struct {
    size_t   W;           /**< width */
    size_t   H;           /**< height */
    uint8_t  *cells;      /**< current state (W*H, row-major) */
    uint8_t  *next;       /**< workspace for next generation */
    uint64_t generation;  /**< generation counter */
    size_t   population;  /**< current live cell count */
} GameOfLife;

/**
 * @brief Langton's ant
 *
 * Ant moves on infinite 2D grid. At each step:
 *   - If on white cell: turn right, flip cell to black, move forward
 *   - If on black cell: turn left, flip cell to white, move forward
 *
 * Initially simple patterns, then ~10,000 steps of chaos,
 * followed by "highway" construction (emergent order).
 *
 * Universal: any computation can be encoded (Gajardo et al. 2006).
 */
typedef struct {
    int      x, y;        /**< ant position */
    int      dx, dy;      /**< ant direction (one of 4 unit vectors) */
    uint64_t steps;       /**< step counter */
} LangtonAnt;

/**
 * @brief Langton's ant grid (finite with recording)
 */
typedef struct {
    int      cx, cy;      /**< center offset (world coordinates of grid[0][0]) */
    size_t   W, H;        /**< grid dimensions */
    uint8_t  *grid;       /**< grid cell colors (0=white, 1=black) */
    LangtonAnt ant;       /**< ant state */
} LangtonAntGrid;

/**
 * @brief 1D CA space-time diagram (for visualization/analysis)
 */
typedef struct {
    uint8_t  **states;    /**< states[t][i] = state of cell i at time t */
    size_t    n_steps;    /**< number of time steps stored */
    size_t    N;          /**< number of cells */
} CATimeSeries;

/**
 * @brief Entropy and complexity measures for CA
 *
 * Shannon entropy per cell: H = -p0 log2 p0 - p1 log2 p1
 * Spatial mutual information: I(i, i+1) = H(i) + H(i+1) - H(i, i+1)
 */
typedef struct {
    double  shannon_entropy;           /**< spatial entropy */
    double  mutual_information;        /**< nearest-neighbor MI */
    double  density;                   /**< fraction of 1s */
    double  lyapunov_exponent;         /**< damage spreading Lyapunov exponent */
    double  kolmogorov_complexity;     /**< Lempel-Ziv complexity estimate */
} CAComplexity;

/* ================================================================
 * L5: 1D Elementary Cellular Automata
 * ================================================================ */

/**
 * @brief Allocate 1D CA with given rule
 *
 * Complexity: O(N)
 */
ElementaryCA *elementary_ca_alloc(size_t N, uint8_t rule);

void elementary_ca_free(ElementaryCA *ca);

/**
 * @brief Set initial state
 *
 * @param state  Array of N uint8_t (0 or 1)
 */
void elementary_ca_set_state(ElementaryCA *ca, const uint8_t *state);

/**
 * @brief Set single-cell initial state (all 0 except one 1 for "seed")
 *
 * Complexity: O(N)
 */
void elementary_ca_seed(ElementaryCA *ca, size_t pos);

/**
 * @brief Set random initial state
 *
 * Complexity: O(N)
 */
void elementary_ca_random_state(ElementaryCA *ca, double density, uint64_t seed);

/**
 * @brief Apply rule for one generation
 *
 * For each cell i:
 *   state = rule_bit(4*cells[i-1] + 2*cells[i] + 1*cells[i+1])
 *
 * Complexity: O(N)
 */
void elementary_ca_step(ElementaryCA *ca);

/**
 * @brief Run CA for n_steps, storing each generation
 *
 * Complexity: O(n_steps * N)
 */
CATimeSeries *elementary_ca_run(ElementaryCA *ca, size_t n_steps);

/**
 * @brief Free CA time series
 */
void ca_timeseries_free(CATimeSeries *ts);

/**
 * @brief Compute the Wolfram class of a CA rule
 *
 * Heuristic classification based on entropy and pattern analysis.
 *
 * @return 1-4 (Wolfram class) or 0 if undetermined
 */
int ca_wolfram_classify(uint8_t rule, size_t N, size_t steps);

/**
 * @brief Compute CA complexity measures
 *
 * Damage spreading: run two copies with 1-bit difference,
 * measure Hamming distance growth.
 *
 * Complexity: O(n_steps * N)
 */
void ca_complexity_analyze(const CATimeSeries *ts, CAComplexity *cc);

/* ================================================================
 * L5: Conway's Game of Life
 * ================================================================ */

/**
 * @brief Allocate Game of Life grid
 */
GameOfLife *gol_alloc(size_t W, size_t H);

void gol_free(GameOfLife *gol);

/**
 * @brief Set a single cell state
 */
void gol_set_cell(GameOfLife *gol, size_t x, size_t y, uint8_t state);

/**
 * @brief Get cell state (with toroidal wrapping)
 */
uint8_t gol_get_cell(const GameOfLife *gol, int x, int y);

/**
 * @brief Count live neighbors using Moore neighborhood (8-neighbor)
 *
 * Complexity: O(1)
 */
int gol_count_neighbors(const GameOfLife *gol, int x, int y);

/**
 * @brief Compute one generation (synchronous update)
 *
 * Complexity: O(W * H)
 */
void gol_step(GameOfLife *gol);

/**
 * @brief Run N generations
 *
 * Complexity: O(N * W * H)
 */
void gol_run(GameOfLife *gol, size_t N_steps);

/**
 * @brief Place a known pattern at (x, y)
 *
 * Supported patterns: glider, blinker, block, beehive, beacon,
 *   LWSS (lightweight spaceship), pulsar, pentadecathlon
 *
 * Pattern codes: 0=glider, 1=blinker, 2=block, 3=beehive,
 *               4=beacon, 5=LWSS, 6=pulsar, 7=gosper_glider_gun
 *
 * Complexity: O(pattern_size)
 */
void gol_place_pattern(GameOfLife *gol, int pattern_id, int x, int y);

/**
 * @brief Seed with random cells at given density
 *
 * Complexity: O(W * H)
 */
void gol_random_seed(GameOfLife *gol, double density, uint64_t seed);

/* ================================================================
 * L5: Langton's Ant
 * ================================================================ */

LangtonAntGrid *langton_ant_alloc(size_t W, size_t H);

void langton_ant_free(LangtonAntGrid *lag);

/**
 * @brief Run ant for N steps, growing grid as needed
 *
 * Grid auto-expands when ant reaches boundary.
 *
 * Complexity: O(N) amortized
 */
void langton_ant_run(LangtonAntGrid *lag, size_t N_steps);

/* ================================================================
 * L5: General 2D CA Framework
 * ================================================================ */

/**
 * @brief Generic 2D outer-totalistic CA
 *
 * Rule format: Bxxxx/Syyyy (Birth/Survival)
 * e.g., Game of Life = B3/S23
 *       HighLife = B36/S23
 *       Seeds = B2/S
 *       Day & Night = B3678/S34678
 *
 * Birth: dead cell with n ∈ B becomes alive
 * Survival: live cell with n ∈ S stays alive
 *
 * @param birth    Array of 9 ints: birth[i] = 1 if i in B
 * @param survive  Array of 9 ints: survive[i] = 1 if i in S
 */
typedef struct {
    size_t   W, H;
    uint8_t  *cells;
    uint8_t  *next;
    int      birth[9];
    int      survival[9];
    uint64_t generation;
} OuterTotalisticCA;

OuterTotalisticCA *otca_alloc(size_t W, size_t H,
                               const int *birth, const int *survival);

void otca_free(OuterTotalisticCA *otca);

void otca_step(OuterTotalisticCA *otca);

void otca_run(OuterTotalisticCA *otca, size_t N_steps);

void otca_random_seed(OuterTotalisticCA *otca, double density, uint64_t seed);

#endif /* CELLULAR_AUTOMATA_H */
