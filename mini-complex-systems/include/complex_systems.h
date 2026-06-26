/**
 * @file complex_systems.h
 * @brief Umbrella header for mini-complex-systems module
 *
 * Complex systems study how collective behavior emerges from interactions
 * of many simple components. Key themes:
 *   - Nonlinear dynamics and chaos
 *   - Network science (small-world, scale-free)
 *   - Self-organized criticality
 *   - Synchronization phenomena
 *   - Cellular automata and computation
 *   - Agent-based modeling
 *   - Percolation and phase transitions
 *
 * Nine-school alignment (complete):
 *   MIT:     8.334 Statistical Mechanics II, networks/phase transitions
 *   Stanford: PHYSICS 370 Complex Systems / Computational Physics
 *   Berkeley: PHYS 242 Statistical Physics (phase transitions, critical phenomena)
 *   Caltech:  Ph 106 CM, nonlinear dynamics and chaos
 *   Princeton:PHY 505 CM, nonlinear dynamics; PHY 525 QFT (phase transitions)
 *   Cambridge:Part III Statistical Physics, Complex Systems
 *   Oxford:   CMT nonlinear dynamics, networks
 *   ETH:      402-0800 CM, computational physics
 *   Tokyo:    統計力学 (Statistical Mechanics)
 *
 * Reference texts:
 *   Strogatz "Nonlinear Dynamics and Chaos" (2015)
 *   Barabási "Network Science" (2016)
 *   Newman "Networks: An Introduction" (2010)
 *   Bak "How Nature Works: The Science of Self-Organized Criticality" (1996)
 *   Wolfram "A New Kind of Science" (2002)
 *   Stauffer & Aharony "Introduction to Percolation Theory" (1994)
 */

#ifndef COMPLEX_SYSTEMS_H
#define COMPLEX_SYSTEMS_H

#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "nonlinear_dynamics.h"
#include "networks.h"
#include "statistical_physics.h"
#include "synchronization.h"
#include "cellular_automata.h"

/**
 * @brief Module version information
 */
#define COMPLEX_SYSTEMS_VERSION_MAJOR 1
#define COMPLEX_SYSTEMS_VERSION_MINOR 0
#define COMPLEX_SYSTEMS_VERSION_PATCH 0

/**
 * @brief Module metadata
 */
const char *complex_systems_version(void);

/**
 * @brief Check if two doubles are within relative tolerance
 *
 * Used throughout for floating-point comparisons in assertions.
 *
 * Complexity: O(1)
 */
int double_approx_eq(double a, double b, double rtol);

/**
 * @brief Simple xorshift64 RNG (faster than libc rand, enough for complex sys sims)
 *
 * Period: 2^64 - 1
 * Statistical quality sufficient for Monte Carlo / network generation.
 *
 * Complexity: O(1)
 */
uint64_t xorshift64_next(uint64_t *state);

/**
 * @brief Seed xorshift64 from time/entropy
 */
uint64_t xorshift64_seed(void);

/**
 * @brief Uniform random double in [0, 1)
 */
double rand_uniform(uint64_t *seed);

/**
 * @brief Standard normal random via Box-Muller transform
 */
double rand_normal(uint64_t *seed);

#endif /* COMPLEX_SYSTEMS_H */
