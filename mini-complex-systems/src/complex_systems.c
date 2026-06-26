/**
 * @file complex_systems.c
 * @brief Module utilities: RNG, floating-point utilities, version info
 */

#include "complex_systems.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

const char *complex_systems_version(void)
{
    return "1.0.0";
}

int double_approx_eq(double a, double b, double rtol)
{
    /* Relative tolerance comparison:
     *   |a - b| ≤ rtol * max(|a|, |b|, 1.0)
     *
     * Handles zero and near-zero values gracefully.
     */
    if (a == b) return 1;
    double scale = fabs(a) > fabs(b) ? fabs(a) : fabs(b);
    if (scale < 1.0) scale = 1.0;
    return (fabs(a - b) <= rtol * scale);
}

uint64_t xorshift64_next(uint64_t *state)
{
    /* xorshift64* (Vigna 2016):
     *
     * Period: 2^64 - 1
     * Passes BigCrush (TestU01).
     * Faster than Mersenne Twister for our purposes.
     */
    uint64_t x = *state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    *state = x;
    return x * 0x2545F4914F6CDD1DULL;
}

uint64_t xorshift64_seed(void)
{
    /* Seed from time (coarse) */
    return (uint64_t)time(NULL);
}

double rand_uniform(uint64_t *seed)
{
    /* Uniform [0, 1) double using xorshift64.
     *
     * Generate 53 bits of randomness for full double precision.
     * The upper 52 bits of the significand.
     */
    uint64_t x = xorshift64_next(seed);
    return (double)(x >> 11) * 0x1.0p-53;
}

double rand_normal(uint64_t *seed)
{
    /* Box-Muller transform:
     * z = sqrt(-2 ln u1) * cos(2π u2)
     * where u1, u2 ~ U(0,1)
     *
     * Generates standard normal random variable.
     */
    double u1 = rand_uniform(seed);
    double u2 = rand_uniform(seed);
    /* Avoid log(0) */
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}
