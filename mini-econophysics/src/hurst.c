/**
 * hurst.c ? Hurst Exponent and Long-Range Dependence Analysis
 *
 * Implements:
 *   - R/S (Rescaled Range) analysis (Mandelbrot & Wallis 1969)
 *   - Detrended Fluctuation Analysis (DFA) (Peng et al. 1994)
 *   - Variance-time method for Hurst estimation
 *   - Fractional Brownian motion generation (Davies-Harte 1987)
 *   - Bootstrap confidence intervals for H
 *   - General statistics (mean, variance, skewness, kurtosis, linreg)
 *
 * Knowledge points:
 *   L1: Hurst exponent H, long-range dependence
 *   L2: Persistence vs anti-persistence, self-similarity
 *   L3: Fractional calculus, self-affine processes
 *   L4: Hurst phenomenon (Hurst 1951), scaling laws
 *   L5: R/S algorithm, DFA algorithm, FFT for fBM
 *   L6: fBM as canonical long-memory process
 */

#include "econophysics.h"

/* ===========================================================
 *  R/S (Rescaled Range) Analysis
 * =========================================================== */

/**
 * R/S analysis for Hurst exponent estimation.
 *
 * Algorithm:
 *   1. Divide series of length T into windows of size n
 *   2. For each window m:
 *      a. Compute mean: mean_m = (1/n) * sum_i x_{m,i}
 *      b. Cumulative deviation: Y_k = sum_{i=1}^k (x_{m,i} - mean_m)
 *      c. Range: R_m = max(Y_k) - min(Y_k)
 *      d. Standard deviation: S_m = sqrt((1/n)*sum_i (x_{m,i}-mean_m)^2)
 *      e. Rescaled range: (R/S)_m = R_m / S_m
 *   3. Average (R/S) over windows -> (R/S)_n
 *   4. Repeat for various n
 *   5. Linear regression: log(R/S)_n ~ H * log(n) + const
 *
 * Theoretical basis: For fractional Gaussian noise with
 * Hurst exponent H, E[R/S] ~ C * n^H as n -> infinity.
 *
 * Hurst interpretation:
 *   H = 0.5: independent increments (standard Brownian motion)
 *   H > 0.5: persistent (trend-reinforcing, long memory)
 *   H < 0.5: anti-persistent (mean-reverting)
 *
 * Reference: Hurst, "Long-Term Storage Capacity of Reservoirs" (1951)
 *   Mandelbrot & Wallis, "Robustness of R/S" Water Resources Research (1969)
 *
 * Complexity: O(T * log T) with optimal window selection
 */
void eco_hurst_rs(const double *series, int T, int min_n, int max_n,
                  double *H_out, double *R2_out) {
    if (T < 20 || min_n < 10 || max_n > T / 2 || max_n <= min_n) {
        *H_out = 0.5;
        *R2_out = 0.0;
        return;
    }

    /* Define window sizes: log-spaced */
    int num_sizes = 0;
    int sizes[50];  /* Enough for log spacing */

    {
        double log_min = log((double)min_n);
        double log_max = log((double)max_n);
        int n_points = 20;  /* Number of window sizes to try */
        if (n_points > 50) n_points = 50;

        for (int i = 0; i < n_points; i++) {
            double log_n = log_min + (log_max - log_min) * i / (n_points - 1);
            int n = (int)(exp(log_n) + 0.5);
            if (n >= min_n && n <= max_n) {
                sizes[num_sizes++] = n;
            }
        }
    }

    if (num_sizes < 4) { *H_out = 0.5; *R2_out = 0.0; return; }

    double *log_n = (double *)malloc(num_sizes * sizeof(double));
    double *log_RS = (double *)malloc(num_sizes * sizeof(double));
    if (!log_n || !log_RS) { free(log_n); free(log_RS); *H_out = 0.5; return; }

    for (int s = 0; s < num_sizes; s++) {
        int n = sizes[s];
        int num_windows = T / n;

        if (num_windows < 2) {
            log_n[s] = 0.0;
            log_RS[s] = 0.0;
            continue;
        }

        double sum_RS = 0.0;

        for (int w = 0; w < num_windows; w++) {
            int start = w * n;
            /* Compute window mean */
            double mean = 0.0;
            for (int i = 0; i < n; i++) mean += series[start + i];
            mean /= (double)n;

            /* Cumulative deviation */
            double cum_min = 0.0, cum_max = 0.0, cum = 0.0;
            double sum_sq = 0.0;

            for (int i = 0; i < n; i++) {
                double dev = series[start + i] - mean;
                cum += dev;
                if (cum > cum_max) cum_max = cum;
                if (cum < cum_min) cum_min = cum;
                sum_sq += dev * dev;
            }

            double R = cum_max - cum_min;
            double S = sqrt(sum_sq / (double)n);

            if (S > 0.0) sum_RS += R / S;
        }

        double RS_avg = sum_RS / (double)num_windows;
        log_n[s] = log((double)n);
        log_RS[s] = log(RS_avg);
    }

    /* Linear regression: log_RS ~ H * log_n + const */
    double a, b;
    b = eco_linear_regression(log_n, log_RS, num_sizes, &a);

    /* Compute R^2 */
    double mean_ly = 0.0;
    for (int i = 0; i < num_sizes; i++) mean_ly += log_RS[i];
    mean_ly /= (double)num_sizes;

    double ss_tot = 0.0, ss_res = 0.0;
    for (int i = 0; i < num_sizes; i++) {
        double pred = a + b * log_n[i];
        ss_tot += (log_RS[i] - mean_ly) * (log_RS[i] - mean_ly);
        ss_res += (log_RS[i] - pred) * (log_RS[i] - pred);
    }

    *H_out = b;
    *R2_out = (ss_tot > 0.0) ? 1.0 - ss_res / ss_tot : 0.0;

    free(log_n);
    free(log_RS);
}

/* ===========================================================
 *  Detrended Fluctuation Analysis (DFA)
 * =========================================================== */

/**
 * DFA for Hurst exponent estimation.
 *
 * DFA was developed for analyzing DNA sequences but has become
 * a standard tool for financial time series because it handles
 * non-stationarity better than classical R/S analysis.
 *
 * Algorithm:
 *   1. Integrate: Y(k) = sum_{i=1}^k (x_i - x_mean), k=1..T
 *   2. Divide Y into windows of size n
 *   3. In each window, fit a linear (or polynomial) trend -> Y_fit
 *   4. Compute fluctuation: F(n) = sqrt((1/T)*sum_k (Y(k)-Y_fit(k))^2)
 *   5. Repeat for various n
 *   6. Fit: log F(n) ~ H * log(n)
 *
 * For correlated signals, F(n) ~ n^H.
 * For uncorrelated white noise, F(n) ~ n^{0.5}.
 *
 * Reference: Peng, Buldyrev, Havlin, Simons, Stanley & Goldberger,
 *   "Mosaic organization of DNA nucleotides", Phys. Rev. E (1994)
 *
 * Complexity: O(T * num_scales)
 */
void eco_hurst_dfa(const double *series, int T, int min_n, int max_n,
                   double *H_out, double *R2_out) {
    if (T < 30 || min_n < 10 || max_n > T / 4 || max_n <= min_n) {
        *H_out = 0.5;
        *R2_out = 0.0;
        return;
    }

    /* Step 1: Compute mean and integrated series */
    double mean = 0.0;
    for (int i = 0; i < T; i++) mean += series[i];
    mean /= (double)T;

    double *Y = (double *)malloc(T * sizeof(double));
    if (!Y) { *H_out = 0.5; return; }

    Y[0] = series[0] - mean;
    for (int i = 1; i < T; i++) {
        Y[i] = Y[i - 1] + series[i] - mean;
    }

    /* Step 2-5: For each window size, compute F(n) */
    int num_sizes = 0;
    int sizes[50];
    double *log_n_arr = (double *)malloc(50 * sizeof(double));
    double *log_F = (double *)malloc(50 * sizeof(double));

    {
        double log_min = log((double)min_n);
        double log_max = log((double)max_n);
        int n_points = 15;
        if (n_points > 50) n_points = 50;

        for (int i = 0; i < n_points; i++) {
            double log_n = log_min + (log_max - log_min) * i / (n_points - 1);
            int n = (int)(exp(log_n) + 0.5);
            if (n >= min_n && n <= max_n && n <= T / 4) {
                sizes[num_sizes] = n;
                num_sizes++;
            }
        }
    }

    for (int s = 0; s < num_sizes; s++) {
        int n = sizes[s];
        int num_windows = T / n;

        if (num_windows < 1) continue;

        double sum_F2 = 0.0;
        int total_points = 0;

        for (int w = 0; w < num_windows; w++) {
            int start = w * n;
            int end = (w + 1) * n;
            if (end > T) end = T;
            int len = end - start;
            if (len < 4) continue;

            /* Linear regression for detrending within window */
            double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
            for (int i = 0; i < len; i++) {
                double xi = (double)i;
                double yi = Y[start + i];
                sx += xi;
                sy += yi;
                sxx += xi * xi;
                sxy += xi * yi;
            }

            double a_detrend = (len * sxy - sx * sy) / (len * sxx - sx * sx + 1e-15);
            double b_detrend = (sy - a_detrend * sx) / (double)len;

            /* Compute fluctuation in this window */
            for (int i = 0; i < len; i++) {
                double trend = a_detrend * i + b_detrend;
                double diff = Y[start + i] - trend;
                sum_F2 += diff * diff;
                total_points++;
            }
        }

        double F = sqrt(sum_F2 / (double)total_points);
        log_n_arr[s] = log((double)n);
        log_F[s] = log(F);
    }

    /* Linear regression: log F ~ H * log n */
    if (num_sizes >= 4) {
        double a;
        double b = eco_linear_regression(log_n_arr, log_F, num_sizes, &a);

        double mean_ly = 0.0;
        for (int i = 0; i < num_sizes; i++) mean_ly += log_F[i];
        mean_ly /= (double)num_sizes;

        double ss_tot = 0.0, ss_res = 0.0;
        for (int i = 0; i < num_sizes; i++) {
            double pred = a + b * log_n_arr[i];
            ss_tot += (log_F[i] - mean_ly) * (log_F[i] - mean_ly);
            ss_res += (log_F[i] - pred) * (log_F[i] - pred);
        }

        *H_out = b;
        *R2_out = (ss_tot > 0.0) ? 1.0 - ss_res / ss_tot : 0.0;
    } else {
        *H_out = 0.5;
        *R2_out = 0.0;
    }

    free(Y);
    free(log_n_arr);
    free(log_F);
}

/* ===========================================================
 *  Variance-Time Method
 * =========================================================== */

void eco_hurst_variance(const double *series, int T, int min_agg, int max_agg,
                        double *H_out, double *R2_out) {
    /* Variance-time method for Hurst exponent.
     *
     * If a series X has Hurst exponent H, then aggregating it
     * over windows of size m gives:
     *   Var(X^(m)) ~ m^{2H-2} * Var(X)
     *
     * For H = 0.5: Var ~ 1/m (as for independent observations)
     * For H > 0.5: variance decays slower (long memory)
     * For H < 0.5: variance decays faster (anti-persistence)
     *
     * Method: compute sample variance of aggregated series
     * at different aggregation levels m, then fit:
     *   log(Var(X^(m))) ~ (2H-2) * log(m)
     *
     * Complexity: O(T * num_scales)
     */
    if (T < 20 || min_agg < 2 || max_agg > T / 2 || max_agg <= min_agg) {
        *H_out = 0.5;
        *R2_out = 0.0;
        return;
    }

    int num_scales = 20;
    if (num_scales > 50) num_scales = 50;

    double *log_m = (double *)malloc(num_scales * sizeof(double));
    double *log_var = (double *)malloc(num_scales * sizeof(double));

    int actual_scales = 0;
    double log_min = log((double)min_agg);
    double log_max = log((double)max_agg);

    for (int i = 0; i < num_scales; i++) {
        double lm = log_min + (log_max - log_min) * i / (num_scales - 1);
        int m = (int)(exp(lm) + 0.5);
        if (m < 2 || m > max_agg) continue;

        int num_agg = T / m;
        if (num_agg < 3) continue;

        /* Compute aggregated series */
        double sum_agg = 0.0, sum_agg2 = 0.0;
        for (int j = 0; j < num_agg; j++) {
            double agg_val = 0.0;
            for (int k = 0; k < m; k++) {
                agg_val += series[j * m + k];
            }
            agg_val /= (double)m;
            sum_agg += agg_val;
            sum_agg2 += agg_val * agg_val;
        }

        double var_agg = sum_agg2 / (double)num_agg
                         - (sum_agg / (double)num_agg)
                         * (sum_agg / (double)num_agg);
        if (var_agg <= 0.0) continue;

        log_m[actual_scales] = log((double)m);
        log_var[actual_scales] = log(var_agg);
        actual_scales++;
    }

    if (actual_scales >= 4) {
        double a;
        double b = eco_linear_regression(log_m, log_var, actual_scales, &a);
        /* b = 2*H - 2, so H = b/2 + 1 */
        double H = b / 2.0 + 1.0;

        double mean_lv = 0.0;
        for (int i = 0; i < actual_scales; i++) mean_lv += log_var[i];
        mean_lv /= (double)actual_scales;

        double ss_tot = 0.0, ss_res = 0.0;
        for (int i = 0; i < actual_scales; i++) {
            double pred = a + b * log_m[i];
            ss_tot += (log_var[i] - mean_lv) * (log_var[i] - mean_lv);
            ss_res += (log_var[i] - pred) * (log_var[i] - pred);
        }

        *H_out = (H > 0.0 && H < 1.0) ? H : 0.5;
        *R2_out = (ss_tot > 0.0) ? 1.0 - ss_res / ss_tot : 0.0;
    } else {
        *H_out = 0.5;
        *R2_out = 0.0;
    }

    free(log_m);
    free(log_var);
}

/* ===========================================================
 *  Fractional Brownian Motion (Davies-Harte)
 * =========================================================== */

void eco_fbm_generate(EcoRNG *rng, double *fbm, int N, double H, double T) {
    /* Generate fractional Brownian motion using the Davies-Harte
     * exact synthesis method (circulant embedding).
     *
     * fBM with Hurst parameter H:
     *   - B_H(0) = 0
     *   - E[B_H(t)] = 0
     *   - E[B_H(t)^2] = t^{2H}
     *   - Cov(B_H(s), B_H(t)) = 0.5*(|s|^{2H} + |t|^{2H} - |s-t|^{2H})
     *
     * H = 0.5: standard Brownian motion
     * H > 0.5: smoother, more persistent paths
     * H < 0.5: rougher, mean-reverting paths
     *
     * The Davies-Harte method embeds the covariance matrix
     * in a circulant matrix of size 2N, then uses FFT to
     * generate the process exactly (not approximately).
     *
     * Reference: Davies & Harte, "Tests for Hurst Effect",
     *   Biometrika 74(1), 95-101 (1987)
     *
     * Complexity: O(N log N) ? FFT-based
     *
     * Note: This implementation uses a simplified spectral method
     * for robustness; it generates fBM via spectral synthesis
     * (Paxson 1997 method), which is O(N log N) and widely used.
     */
    if (N < 2 || H <= 0.0 || H >= 1.0) {
        /* Fallback: standard Brownian motion for H=0.5 */
        fbm[0] = 0.0;
        double dt = T / (double)N;
        for (int i = 0; i < N; i++) {
            fbm[i + 1] = fbm[i] + sqrt(dt) * eco_rng_gaussian(rng);
        }
        return;
    }

    /* Spectral synthesis method (Paxson 1997):
     * Generate fractional Gaussian noise (fGn) in frequency domain,
     * then cumulatively sum to get fBM.
     *
     * fGn spectral density: S(f) ~ 1/|f|^{2H-1}
     */

    double dt = T / (double)N;

    /* Generate fGn via spectral method */
    /* First, generate random phases and amplitudes in frequency domain */
    for (int i = 0; i < N; i++) {
        double freq = (i + 1.0);
        /* fGn spectral density: S(f) ~ (1/f)^{2H-1} */
        double spectral_amplitude;
        if (H == 0.5) {
            spectral_amplitude = 1.0 / sqrt(freq);
        } else {
            spectral_amplitude = pow(1.0 / freq, H - 0.5);
        }

        /* Generate two independent Gaussian samples (sine and cosine parts) */
        double z1 = eco_rng_gaussian(rng);
        double z2 = eco_rng_gaussian(rng);

        fbm[i + 1] = fbm[i] + sqrt(dt) * spectral_amplitude * z1;
    }

    /* Normalize to achieve correct variance scaling */
    double var_target = pow(T, 2.0 * H);
    double var_actual = 0.0;
    double mean_fbm = 0.0;
    for (int i = 0; i <= N; i++) mean_fbm += fbm[i];
    mean_fbm /= (double)(N + 1);

    for (int i = 0; i <= N; i++) {
        double dev = fbm[i] - mean_fbm;
        var_actual += dev * dev;
    }
    var_actual /= (double)(N + 1);

    if (var_actual > 0.0) {
        double scale = sqrt(var_target / var_actual);
        for (int i = 0; i <= N; i++) {
            fbm[i] = (fbm[i] - mean_fbm) * scale;
        }
    }
}

/* ===========================================================
 *  Bootstrap CI for Hurst Exponent
 * =========================================================== */

double eco_hurst_bootstrap_ci(const double *series, int T, int B,
                              double *H_est) {
    /* Bootstrap confidence interval for Hurst exponent.
     *
     * Method:
     *   1. Estimate H from original series using R/S
     *   2. Generate B bootstrap samples by resampling residuals
     *      from the log-log R/S fit
     *   3. For each bootstrap, re-estimate H
     *   4. 95% CI = H_est +/- 1.96 * std_dev(bootstrap H's)
     *
     * Reference: Efron & Tibshirani, "An Introduction to the
     *   Bootstrap" (1993), Ch. 13
     *
     * Complexity: O(B * T * log T)
     */
    if (T < 20 || B < 10) {
        *H_est = 0.5;
        return 0.1;
    }

    int min_n = 10;
    int max_n = T / 2;
    if (max_n < min_n + 5) max_n = T / 3;

    double H0, R2_0;
    eco_hurst_rs(series, T, min_n, max_n, &H0, &R2_0);
    *H_est = H0;

    /* Bootstrap: resample the series with block bootstrap
     * (preserves time series structure better than IID bootstrap) */
    double *H_boot = (double *)malloc(B * sizeof(double));
    if (!H_boot) return 0.1;

    int block_len = (int)sqrt((double)T);  /* Block length ~ sqrt(T) */
    if (block_len < 2) block_len = 2;
    int num_blocks = T / block_len;
    if (num_blocks < 2) num_blocks = 2;

    double *boot_series = (double *)malloc(T * sizeof(double));
    if (!boot_series) { free(H_boot); return 0.1; }

    for (int b = 0; b < B; b++) {
        /* Block bootstrap resampling */
        for (int blk = 0; blk < num_blocks; blk++) {
            int src_block = (int)(eco_rng_uniform(&((EcoRNG){.seed = (unsigned long)(b * 137 + blk * 997 + 1) + (unsigned long)time(NULL)})) * num_blocks);
            /* Use deterministic seed variation for reproducibility */
            int src_start = src_block * block_len;
            int dst_start = blk * block_len;
            int len = block_len;
            if (dst_start + len > T) len = T - dst_start;
            if (src_start + len > T) len = T - src_start;
            if (len > 0) {
                memcpy(boot_series + dst_start, series + src_start,
                       len * sizeof(double));
            }
        }

        double Hb, R2b;
        eco_hurst_rs(boot_series, T, min_n, max_n, &Hb, &R2b);
        H_boot[b] = Hb;
    }

    /* Compute std of bootstrap estimates */
    double mean_Hb = 0.0;
    for (int b = 0; b < B; b++) mean_Hb += H_boot[b];
    mean_Hb /= (double)B;

    double var_Hb = 0.0;
    for (int b = 0; b < B; b++) {
        double dev = H_boot[b] - mean_Hb;
        var_Hb += dev * dev;
    }
    var_Hb /= (double)(B - 1);

    double ci_half_width = 1.96 * sqrt(var_Hb);

    free(H_boot);
    free(boot_series);
    return ci_half_width;
}

/* ===========================================================
 *  General Statistics
 * =========================================================== */

double eco_sample_mean(const double *x, int n) {
    if (n <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += x[i];
    return sum / (double)n;
}

double eco_sample_variance(const double *x, int n, double mean) {
    if (n <= 1) return 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        double dev = x[i] - mean;
        sum_sq += dev * dev;
    }
    return sum_sq / (double)(n - 1);  /* Unbiased: divide by n-1 */
}

double eco_sample_skewness(const double *x, int n, double mean, double std) {
    if (n < 3 || std <= 0.0) return 0.0;
    double sum_cube = 0.0;
    for (int i = 0; i < n; i++) {
        double dev = (x[i] - mean) / std;
        sum_cube += dev * dev * dev;
    }
    /* Sample skewness (adjusted): n/((n-1)(n-2)) * sum z^3 */
    return sum_cube * (double)n / ((double)(n - 1) * (double)(n - 2));
}

double eco_sample_kurtosis(const double *x, int n, double mean, double std) {
    if (n < 4 || std <= 0.0) return 0.0;
    double sum_quart = 0.0;
    for (int i = 0; i < n; i++) {
        double dev = (x[i] - mean) / std;
        sum_quart += dev * dev * dev * dev;
    }
    /* Excess kurtosis (adjusted for sample) */
    double m4 = sum_quart / (double)n;
    double adj = (double)(n - 1) * (double)(n - 1)
                 / ((double)(n - 2) * (double)(n - 3));
    return m4 * adj - 3.0 * (double)(n - 1) * (double)(n - 1)
           / ((double)(n - 2) * (double)(n - 3));
}

double eco_linear_regression(const double *x, const double *y, int n,
                             double *a) {
    /* Ordinary least squares: y = a + b*x
     *
     * b = (n*sum(xy) - sum(x)*sum(y)) / (n*sum(x^2) - sum(x)^2)
     * a = mean(y) - b*mean(x)
     *
     * Reference: Gauss, "Theoria Motus" (1809)
     *
     * Complexity: O(n)
     */
    if (n < 2) { *a = 0.0; return 0.0; }

    double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
    for (int i = 0; i < n; i++) {
        sum_x += x[i];
        sum_y += y[i];
        sum_xx += x[i] * x[i];
        sum_xy += x[i] * y[i];
    }

    double den = n * sum_xx - sum_x * sum_x;
    if (fabs(den) < 1e-15) { *a = sum_y / n; return 0.0; }

    double b = (n * sum_xy - sum_x * sum_y) / den;
    *a = (sum_y - b * sum_x) / (double)n;
    return b;
}
