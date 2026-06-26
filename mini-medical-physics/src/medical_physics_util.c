/**
 * medical_physics_util.c — Numerical utility functions
 *
 * Clamping, interpolation, root-finding, integration helpers
 * used throughout the medical physics library.
 *
 * Knowledge Coverage:
 *   L3 Math Structures — Vector/matrix ops replaced by scalar utilities
 *   L5 Algorithms — Newton-Raphson, trapezoidal integration
 */

#include "medical_physics.h"

/* ---- clamp_val: restrict x to [lo, hi] ---- */
double clamp_val(double x, double lo, double hi) {
    return (x < lo) ? lo : (x > hi) ? hi : x;
}

/* ---- feq: floating-point equality with absolute tolerance ---- */
int feq(double a, double b, double tol) {
    double diff = (a > b) ? (a - b) : (b - a);
    return diff <= tol;
}

/* ---- lerp: linear interpolation ---- */
double lerp(double x, double x0, double x1, double y0, double y1) {
    double denom = x1 - x0;
    if (fabs(denom) < 1e-30) return (y0 + y1) * 0.5;
    double t = (x - x0) / denom;
    return y0 + t * (y1 - y0);
}

/* ---- bilinear_interp: interpolation on a 2D rectangle ---- */
double bilinear_interp(double x, double y,
                       double x0, double x1, double y0, double y1,
                       double f00, double f10, double f01, double f11) {
    double tx = (x - x0) / (x1 - x0 + 1e-30);
    double ty = (y - y0) / (y1 - y0 + 1e-30);
    double f0 = f00 + tx * (f10 - f00);
    double f1 = f01 + tx * (f11 - f01);
    return f0 + ty * (f1 - f0);
}

/* ---- newton_raphson: root-finding for f(x) = 0 ---- */
double newton_raphson(double x0, double (*f)(double),
                      double (*fprime)(double),
                      double tol, int max_iter, int *iterations) {
    double x = x0;
    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double fx = f(x);
        double fpx = fprime(x);
        if (fabs(fpx) < 1e-30) break;  /* Avoid division by zero */
        double dx = fx / fpx;
        x = x - dx;
        if (fabs(dx) < tol) {
            *iterations = iter + 1;
            return x;
        }
    }
    *iterations = iter;
    return x;
}

/* ---- trapz_integral: trapezoidal numerical integration ---- */
double trapz_integral(double (*f)(double), double a, double b, int n) {
    if (n < 1) return 0.0;
    double h = (b - a) / (double)n;
    double sum = 0.5 * (f(a) + f(b));
    int i;
    for (i = 1; i < n; i++) {
        sum += f(a + i * h);
    }
    return sum * h;
}

/* ---- gamma function approximation (Lanczos, for dosimetry) ---- */
static double lanczos_gamma(double x) {
    /* Lanczos approximation for Gamma(x), valid for x > 0 */
    double g = 7.0;
    double p[] = {
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7
    };
    if (x < 0.5) {
        return M_PI / (sin(M_PI * x) * lanczos_gamma(1.0 - x));
    }
    x -= 1.0;
    double t = x + g + 0.5;
    double series = p[0];
    int k;
    for (k = 1; k < 9; k++) {
        series += p[k] / (x + (double)k);
    }
    return sqrt(2.0 * M_PI) * pow(t, x + 0.5) * exp(-t) * series;
}

/* ---- factorial for small integers (exact) ---- */
double factorial_int(int n) {
    if (n < 0) return 0.0 / 0.0; /* NaN */
    if (n == 0 || n == 1) return 1.0;
    double result = 1.0;
    int i;
    for (i = 2; i <= n; i++) {
        result *= (double)i;
    }
    return result;
}

/* ---- Gaussian (normal) PDF ---- */
double gaussian_pdf(double x, double mu, double sigma) {
    double z = (x - mu) / sigma;
    return exp(-0.5 * z * z) / (sigma * sqrt(2.0 * M_PI));
}

/* ---- Error function (erf) approximation (Abramowitz & Stegun 7.1.26) ---- */
double erf_approx(double x) {
    double sign = (x >= 0.0) ? 1.0 : -1.0;
    x = fabs(x);
    double t = 1.0 / (1.0 + 0.3275911 * x);
    double poly = t * (0.254829592 +
                 t * (-0.284496736 +
                 t * (1.421413741 +
                 t * (-1.453152027 +
                 t * 1.061405429))));
    return sign * (1.0 - poly * exp(-x * x));
}

/* ---- Poisson probability: P(k | lambda) = λ^k e^{-λ} / k! ---- */
double poisson_prob(int k, double lambda) {
    if (k < 0 || lambda < 0.0) return 0.0;
    if (lambda < 1e-10) return (k == 0) ? 1.0 : 0.0;
    double log_prob = k * log(lambda) - lambda - lgamma((double)(k + 1));
    return exp(log_prob);
}

/* ---- lgamma via Lanczos gamma ---- */
double lgamma_approx(double x) {
    return log(lanczos_gamma(x));
}

/* double lgamma is used as alias for lgamma_approx in this module */
#define lgamma lgamma_approx
