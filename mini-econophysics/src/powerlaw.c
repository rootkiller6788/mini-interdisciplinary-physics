/**
 * powerlaw.c ? Power Law Distributions and Wealth Statistics
 *
 * Implements:
 *   - Pareto distribution (PDF, CDF, quantile)
 *   - Power law exponent estimation (MLE, log-log OLS)
 *   - x_min estimation via KS minimization (Clauset et al. 2009)
 *   - KS goodness-of-fit test
 *   - Gini coefficient and Lorenz curve
 *   - Zipf law data generation
 *
 * Knowledge points:
 *   L1: Pareto distribution, power law PDF/CDF
 *   L2: Scaling laws, Pareto principle (80-20 rule)
 *   L3: Maximum likelihood estimation, KS test theory
 *   L4: Zipf law, Generalized Central Limit Theorem
 *   L5: MLE optimization, log-log regression, KS statistic
 *   L6: Pareto wealth distribution model, Zipf firm size model
 */

#include "econophysics.h"

/* ===========================================================
 *  Pareto Distribution
 * =========================================================== */

/**
 * Pareto PDF:
 *   f(x; x_min, alpha) = (alpha/x_min) * (x/x_min)^{-(alpha+1)}
 *   for x >= x_min > 0, alpha > 0
 *
 * The Pareto distribution (Type I) is the prototypical power law.
 * Named after Vilfredo Pareto, who observed that 80% of Italy's
 * land was owned by 20% of the population.
 *
 * Reference: Pareto, "Cours d'economie politique" (1896)
 */
double eco_pareto_pdf(double x, double x_min, double alpha) {
    if (x < x_min || x_min <= 0.0 || alpha <= 0.0) return 0.0;
    return (alpha / x_min) * pow(x_min / x, alpha + 1.0);
}

/**
 * Pareto CDF:
 *   F(x; x_min, alpha) = 1 - (x_min/x)^alpha
 *   for x >= x_min
 */
double eco_pareto_cdf(double x, double x_min, double alpha) {
    if (x < x_min) return 0.0;
    if (x_min <= 0.0 || alpha <= 0.0) return 0.0;
    double ratio = x_min / x;
    if (ratio <= 0.0) return 1.0;
    return 1.0 - pow(ratio, alpha);
}

/**
 * Pareto quantile (inverse CDF):
 *   x_q = x_min * (1 - q)^{-1/alpha}
 *   for 0 <= q < 1
 */
double eco_pareto_quantile(double q, double x_min, double alpha) {
    if (q < 0.0) q = 0.0;
    if (q >= 1.0) q = 0.999999;
    if (x_min <= 0.0 || alpha <= 0.0) return x_min;
    return x_min * pow(1.0 - q, -1.0 / alpha);
}

/* ===========================================================
 *  Power Law MLE
 * =========================================================== */

/**
 * Maximum Likelihood Estimation of continuous power law exponent.
 *
 * Given n observations x_i >= x_min drawn from a power law:
 *   P(x) = (alpha-1)/x_min * (x/x_min)^{-alpha}
 *
 * The log-likelihood is:
 *   L(alpha) = n*log(alpha-1) - n*log(x_min) - alpha * sum_i log(x_i/x_min)
 *
 * Setting dL/d(alpha) = 0 gives the MLE:
 *   alpha_hat = 1 + n / sum_i log(x_i/x_min)
 *
 * Standard error (asymptotic):
 *   sigma = (alpha_hat - 1) / sqrt(n)
 *
 * Reference: Clauset, Shalizi & Newman, SIAM Review 51(4), 661-703 (2009)
 *   Section 3.1: "Estimating the Scaling Parameter"
 *
 * Complexity: O(n)
 */
double eco_powerlaw_mle(const double *x, int n, double x_min) {
    if (n <= 0 || x_min <= 0.0) return -1.0;

    double sum_log_ratio = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        if (x[i] >= x_min) {
            sum_log_ratio += log(x[i] / x_min);
            count++;
        }
    }

    if (count < 2) return -1.0;  /* Need at least 2 data points */

    /* MLE: alpha = 1 + n / sum_i log(x_i/x_min) */
    double alpha = 1.0 + (double)count / sum_log_ratio;

    return alpha;
}

/**
 * Log-log OLS fit for power law exponent.
 *
 * Method: sort data descending, compute empirical CCDF,
 * then linear regression on log-log data.
 *
 * Fits:  log(P(X > x_{(k)})) = C - (alpha - 1) * log(x_{(k)})
 * where P(X > x_{(k)}) = k/n (empirical survival function)
 *
 * This method is simpler but less accurate than MLE,
 * especially for small sample sizes. It gives biased
 * estimates because of the log transformation.
 *
 * Reference: Goldstein, Morris & Yen, "Problems with Fitting
 *   to the Power-Law Distribution" (2004)
 *
 * Complexity: O(n log n) for sorting
 */
double eco_powerlaw_loglog_fit(const double *x, int n, double x_min) {
    if (n <= 2) return -1.0;

    /* Count points above x_min */
    int count = 0;
    for (int i = 0; i < n; i++) {
        if (x[i] >= x_min) count++;
    }
    if (count < 3) return -1.0;

    /* Allocate arrays for values above x_min */
    double *vals = (double *)malloc(count * sizeof(double));
    if (!vals) return -1.0;

    int idx = 0;
    for (int i = 0; i < n; i++) {
        if (x[i] >= x_min) vals[idx++] = x[i];
    }

    /* Sort ascending in place (simple insertion sort for clarity) */
    for (int i = 1; i < count; i++) {
        double key = vals[i];
        int j = i - 1;
        while (j >= 0 && vals[j] > key) {
            vals[j + 1] = vals[j];
            j--;
        }
        vals[j + 1] = key;
    }

    /* Build log-log data: y = log(1 - i/(count+1)) vs x = log(vals[i]) */
    /* Actually, use empirical CCDF: P(X > x_{(i)}) = 1 - (i+1)/(count+1) */
    /* or simpler: P(X > x_{(i)}) = (count - i) / count */

    double sum_logx = 0.0, sum_logy = 0.0;
    double sum_logx2 = 0.0, sum_logxy = 0.0;
    int n_pts = count - 1;  /* Exclude the last point where CCDF = 0 */

    for (int i = 0; i < n_pts; i++) {
        double ln_x = log(vals[i]);
        double ccdf = (double)(count - i) / (double)count;
        double ln_y = log(ccdf);

        sum_logx += ln_x;
        sum_logy += ln_y;
        sum_logx2 += ln_x * ln_x;
        sum_logxy += ln_x * ln_y;
    }

    free(vals);

    if (n_pts < 2) return -1.0;

    /* Slope b from linear regression: y ~ a + b*x */
    double mean_x = sum_logx / n_pts;
    double mean_y = sum_logy / n_pts;
    double num = sum_logxy - n_pts * mean_x * mean_y;
    double den = sum_logx2 - n_pts * mean_x * mean_x;

    if (fabs(den) < 1e-12) return -1.0;

    double slope = num / den;  /* This equals -(alpha - 1) */

    return 1.0 - slope;  /* alpha = 1 - slope */
}

/**
 * Estimate x_min by minimizing the Kolmogorov-Smirnov distance
 * between the empirical CDF and the fitted power law.
 *
 * Algorithm (Clauset et al. 2009, Section 3.1):
 *   For each candidate x_min in the data (sorted):
 *     1. Fit alpha via MLE for data >= x_min
 *     2. Compute KS statistic D = max|F_emp(x) - F_pl(x)|
 *   Pick the x_min that minimizes D.
 *
 * Complexity: O(n^2) naive, O(n log n) with sorting
 */
double eco_powerlaw_xmin_estimate(const double *x, int n, double *alpha_out) {
    if (n < 5) return -1.0;

    /* Copy and sort data */
    double *sorted = (double *)malloc(n * sizeof(double));
    if (!sorted) return -1.0;
    memcpy(sorted, x, n * sizeof(double));

    /* Insertion sort */
    for (int i = 1; i < n; i++) {
        double key = sorted[i];
        int j = i - 1;
        while (j >= 0 && sorted[j] > key) {
            sorted[j + 1] = sorted[j];
            j--;
        }
        sorted[j + 1] = key;
    }

    double best_xmin = sorted[0];
    double best_D = 1e308;
    double best_alpha = 2.0;

    /* Try each unique value as candidate x_min */
    for (int k = 0; k < n - 2; k++) {
        double xmin_cand = sorted[k];
        int tail_n = n - k;

        if (tail_n < 3) break;

        /* Fit alpha for this x_min */
        double alpha = eco_powerlaw_mle(sorted + k, tail_n, xmin_cand);
        if (alpha <= 1.0) continue;

        /* Compute KS statistic */
        double D = eco_ks_test_powerlaw(sorted + k, tail_n, xmin_cand, alpha);

        if (D < best_D) {
            best_D = D;
            best_xmin = xmin_cand;
            best_alpha = alpha;
        }
    }

    free(sorted);
    *alpha_out = best_alpha;
    return best_xmin;
}

/**
 * One-sample Kolmogorov-Smirnov test statistic for power law.
 *
 * D = max_i |F_emp(x_i) - F_pl(x_i; x_min, alpha)|
 *
 * where F_emp is the empirical CDF (i/n for sorted data) and
 * F_pl is the fitted Pareto CDF.
 *
 * This measures the maximum discrepancy between the empirical
 * distribution and the theoretical power law model.
 *
 * Reference: Massey, J. American Statistical Association (1951)
 *
 * Complexity: O(n)
 */
double eco_ks_test_powerlaw(const double *x, int n, double x_min, double alpha) {
    if (n < 2) return 1.0;

    /* Copy and sort */
    double *sorted = (double *)malloc(n * sizeof(double));
    if (!sorted) return 1.0;
    memcpy(sorted, x, n * sizeof(double));

    for (int i = 1; i < n; i++) {
        double key = sorted[i];
        int j = i - 1;
        while (j >= 0 && sorted[j] > key) {
            sorted[j + 1] = sorted[j];
            j--;
        }
        sorted[j + 1] = key;
    }

    double D = 0.0;
    for (int i = 0; i < n; i++) {
        double F_emp = (double)(i + 1) / (double)n;
        double F_pl = eco_pareto_cdf(sorted[i], x_min, alpha);
        double diff = fabs(F_emp - F_pl);
        if (diff > D) D = diff;
    }

    free(sorted);
    return D;
}

/* ===========================================================
 *  Wealth Distribution Metrics
 * =========================================================== */

/**
 * Gini coefficient for inequality measurement.
 *
 * Definition (discrete, sorted ascending):
 *   G = 1 - (2/(n(n-1)*mean)) * sum_{i=0}^{n-1} (n - i - 0.5) * x_i
 *
 * Alternative formula (sorted ascending):
 *   G = (2*sum_i i*x_i - (n+1)*sum_i x_i) / (n * sum_i x_i)
 *
 * Properties:
 *   - G = 0: perfect equality (all equal)
 *   - G = 1: perfect inequality (one has all)
 *   - Pareto distribution with alpha -> 2+ gives G ~ 0.5
 *   - Pareto distribution with alpha -> 1+ gives G -> 1 (extreme inequality)
 *
 * For a Pareto distribution, G = 1/(2*alpha - 1) for alpha > 1.
 *
 * Reference: Gini, "Variability and Mutability" (1912)
 *   Also: Sen, "On Economic Inequality" (1973)
 *
 * Complexity: O(n)
 */
double eco_gini_coefficient(const double *x_sorted, int n) {
    if (n < 2) return 0.0;

    double sum_x = 0.0;
    for (int i = 0; i < n; i++) {
        sum_x += x_sorted[i];
    }
    if (sum_x <= 0.0) return 0.0;

    double weighted_sum = 0.0;
    for (int i = 0; i < n; i++) {
        /* For sorted ascending data, this computes the Gini efficiently */
        weighted_sum += (2.0 * (i + 1) - n - 1.0) * x_sorted[i];
    }

    double G = weighted_sum / (n * sum_x);
    if (G < 0.0) G = 0.0;
    if (G > 1.0) G = 1.0;
    return G;
}

/**
 * Lorenz curve points.
 *
 * L(p) = cumulative fraction of total wealth held by the
 *        poorest p fraction of the population.
 *
 * The Lorenz curve is a graphical representation of inequality.
 * The diagonal L(p) = p represents perfect equality.
 * The Gini coefficient equals 2 * area between Lorenz curve and diagonal.
 *
 * Reference: Lorenz, "Methods of Measuring Concentration of Wealth" (1905)
 *
 * Complexity: O(n)
 */
void eco_lorenz_curve(const double *x_sorted, int n, double *lorenz, int m) {
    if (n < 2 || m < 2) return;

    double total = 0.0;
    for (int i = 0; i < n; i++) total += x_sorted[i];
    if (total <= 0.0) {
        for (int j = 0; j < m; j++) lorenz[j] = (double)j / (double)(m - 1);
        return;
    }

    for (int j = 0; j < m; j++) {
        double p = (double)j / (double)(m - 1);  /* Fraction of population */
        int k = (int)(p * n);
        if (k >= n) k = n - 1;

        double cum = 0.0;
        for (int i = 0; i <= k; i++) {
            cum += x_sorted[i];
        }

        /* Linear interpolation for the fractional part */
        if (k < n - 1) {
            double frac = p * n - (double)k;
            cum += frac * x_sorted[k + 1];
        }

        lorenz[j] = cum / total;
    }
}

/* ===========================================================
 *  Zipf Law
 * =========================================================== */

/**
 * Generate data following Zipf's law.
 *
 * Zipf's law states that the frequency of an item is inversely
 * proportional to its rank:
 *   f(r) = C / r^s      for rank r = 1, 2, ..., n
 *
 * with s typically close to 1.
 *
 * Applications:
 *   - Word frequencies in natural language (s ~ 1)
 *   - City population sizes (s ~ 1)
 *   - Firm sizes (s ~ 1-1.2)
 *   - Income distribution (connected to Pareto, alpha = 1 + 1/s)
 *
 * Reference: Zipf, "Human Behavior and the Principle of
 *   Least Effort" (1949)
 *
 * Complexity: O(n)
 */
void eco_zipf_generate(EcoRNG *rng, int n, double s, double total,
                       double *data_out) {
    /* Generate proportional sizes following Zipf's law,
     * then add noise to make it stochastic.
     *
     * The deterministic part: size[i] ~ 1/(i+1)^s
     * Normalize to sum to 'total'.
     */

    /* Compute normalized sizes */
    double *weights = (double *)malloc(n * sizeof(double));
    if (!weights) return;

    double sum_weights = 0.0;
    for (int i = 0; i < n; i++) {
        /* rank = i+1, so weight = 1/(i+1)^s */
        weights[i] = 1.0 / pow((double)(i + 1), s);
        sum_weights += weights[i];
    }

    /* Add multiplicative lognormal noise (fat-tailed noise is
     * appropriate for economic data) and scale to total */
    double noise_scale = 0.3;  /* Log-normal noise std */
    double scaled_total = 0.0;

    for (int i = 0; i < n; i++) {
        double noise = exp(noise_scale * eco_rng_gaussian(rng));
        data_out[i] = (total / sum_weights) * weights[i] * noise;
        scaled_total += data_out[i];
    }

    /* Renormalize to exact total */
    for (int i = 0; i < n; i++) {
        data_out[i] *= total / scaled_total;
    }

    free(weights);
}
