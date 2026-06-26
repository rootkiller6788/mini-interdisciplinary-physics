/**
 * rmt.c ? Random Matrix Theory for Financial Correlation Matrices
 *
 * Implements:
 *   - Wishart matrix generation: W = (1/T)*R*R^T
 *   - Marcenko-Pastur eigenvalue density and bounds
 *   - Wigner semicircle density (GOE)
 *   - Jacobi eigenvalue decomposition for symmetric matrices
 *   - RMT-based correlation matrix cleaning (Laloux et al. 1999)
 *   - Inverse Participation Ratio (IPR) for eigenvector localization
 *   - Level spacing distribution analysis
 *
 * Knowledge points:
 *   L1: Wishart matrix, correlation matrix, MP distribution
 *   L2: Noise dressing, eigenvalue filtering, universality
 *   L3: Wigner semicircle, MP law, eigenvalue repulsion
 *   L4: Marcenko-Pastur theorem (limit law for Wishart eigenvalues)
 *   L5: Jacobi eigenvalue algorithm, RMT filtering
 *   L6: Random matrix null hypothesis for financial correlations
 */

#include "econophysics.h"

/* ===========================================================
 *  Wishart Matrix Generation
 * =========================================================== */

void eco_wishart_generate(EcoRNG *rng, double *W, int N, int T) {
    /* Generate N x N Wishart matrix: W = (1/T) * R * R^T
     *
     * where R is an N x T matrix of i.i.d. N(0,1) entries.
     *
     * The Wishart distribution W_N(Sigma, T) is the distribution
     * of the sample covariance matrix from T multivariate normal
     * observations with covariance Sigma. Here Sigma = I.
     *
     * As N,T -> infinity with q = N/T fixed, the eigenvalue
     * distribution converges to the Marcenko-Pastur law.
     *
     * Applications:
     *   - Null model for financial correlation matrices
     *   - Testing whether observed correlations exceed noise
     *
     * Reference: Wishart, Biometrika (1928)
     *   Marcenko & Pastur, Math. USSR Sbornik (1967)
     *
     * Complexity: O(N^2 * T)
     */
    if (N <= 0 || T <= 1 || !W) return;

    /* Allocate temporary R matrix [N x T] */
    double *R = (double *)malloc(N * T * sizeof(double));
    if (!R) return;

    /* Fill R with i.i.d. N(0,1) */
    for (int i = 0; i < N * T; i++) {
        R[i] = eco_rng_gaussian(rng);
    }

    /* Compute W = (1/T) * R * R^T
     * W_{ij} = (1/T) * sum_{k=0}^{T-1} R_{ik} * R_{jk}
     */
    double invT = 1.0 / (double)T;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double sum = 0.0;
            for (int k = 0; k < T; k++) {
                sum += R[i * T + k] * R[j * T + k];
            }
            W[i * N + j] = sum * invT;
        }
    }

    free(R);
}

/* ===========================================================
 *  Marcenko-Pastur Distribution
 * =========================================================== */

double eco_marcenko_pastur_density(double lambda, double q, double sigma) {
    /* Marcenko-Pastur eigenvalue density for Wishart matrices.
     *
     * Let W = (1/T)*X*X^T where X is N x T with i.i.d. entries
     * of variance sigma^2. As N,T -> infinity with q = N/T fixed:
     *
     *   rho(lambda) = (q / (2*pi*sigma^2*lambda)) *
     *                 sqrt((lambda_+ - lambda)*(lambda - lambda_-))
     *
     * for lambda in [lambda_-, lambda_+], 0 otherwise.
     *
     * where:
     *   lambda_+/- = sigma^2 * (1 +/- sqrt(q))^2
     *
     * Properties:
     *   - For q < 1, the density has a gap near zero
     *   - For q = 1, lambda_- = 0 (density diverges at origin)
     *   - For q > 1, there are N-T zero eigenvalues (rank deficiency)
     *
     * This is the "null" distribution for eigenvalues of a random
     * correlation matrix. Eigenvalues outside [lambda_-, lambda_+]
     * are statistically significant deviations from pure noise.
     *
     * Reference: Marcenko & Pastur, "Distribution of eigenvalues
     *   for some sets of random matrices" (1967)
     *
     * Complexity: O(1)
     */
    if (lambda <= 0.0 || q <= 0.0 || sigma <= 0.0) return 0.0;

    double sqrt_q = sqrt(q);
    double sigma2 = sigma * sigma;
    double lm = sigma2 * (1.0 - sqrt_q) * (1.0 - sqrt_q);  /* lambda_minus */
    double lp = sigma2 * (1.0 + sqrt_q) * (1.0 + sqrt_q);  /* lambda_plus */

    if (lambda < lm || lambda > lp) return 0.0;

    /* Prevent division by zero or negative sqrt argument */
    double discriminant = (lp - lambda) * (lambda - lm);
    if (discriminant <= 0.0) return 0.0;

    return (q / (2.0 * ECO_PI * sigma2 * lambda)) * sqrt(discriminant);
}

void eco_marcenko_pastur_bounds(double q, double sigma,
                                double *lambda_minus, double *lambda_plus) {
    /* Return Marcenko-Pastur eigenvalue bounds.
     *
     * For financial correlation matrices (sigma=1, elements ~ 1/sqrt(T)):
     *   lambda_+ = (1 + sqrt(N/T))^2
     *   lambda_- = (1 - sqrt(N/T))^2
     *
     * Complexity: O(1)
     */
    if (q <= 0.0 || sigma <= 0.0) {
        *lambda_minus = 0.0;
        *lambda_plus = 0.0;
        return;
    }

    double sqrt_q = sqrt(q);
    double sigma2 = sigma * sigma;

    if (q <= 1.0) {
        *lambda_minus = sigma2 * (1.0 - sqrt_q) * (1.0 - sqrt_q);
    } else {
        *lambda_minus = 0.0;  /* q > 1: zero eigenvalues appear */
    }
    *lambda_plus = sigma2 * (1.0 + sqrt_q) * (1.0 + sqrt_q);
}

/* ===========================================================
 *  Wigner Semicircle Law
 * =========================================================== */

double eco_wigner_semicircle_density(double lambda, double sigma) {
    /* Wigner semicircle law for GOE (Gaussian Orthogonal Ensemble).
     *
     * For an N x N GOE matrix (symmetric, entries N(0, sigma^2/N)
     * off-diagonal, N(0, 2*sigma^2/N) diagonal), the eigenvalue
     * density converges to the semicircle:
     *
     *   rho(lambda) = (1 / (2*pi*sigma^2)) * sqrt(4*sigma^2 - lambda^2)
     *
     * for |lambda| <= 2*sigma, 0 otherwise.
     *
     * This is a universal result: many random matrix ensembles
     * with independent entries converge to the semicircle law.
     *
     * Reference: Wigner, "Characteristic Vectors of Bordered
     *   Matrices with Infinite Dimensions" (1955)
     *
     * Complexity: O(1)
     */
    if (sigma <= 0.0) return 0.0;
    if (fabs(lambda) >= 2.0 * sigma) return 0.0;

    double sigma2 = sigma * sigma;
    double disc = 4.0 * sigma2 - lambda * lambda;
    if (disc <= 0.0) return 0.0;

    return sqrt(disc) / (2.0 * ECO_PI * sigma2);
}

/* ===========================================================
 *  Jacobi Eigenvalue Algorithm (Symmetric)
 * =========================================================== */

void eco_jacobi_eigen(double *A, int N, double *eigvals, double *eigvecs,
                      int max_iter) {
    /* Jacobi eigenvalue algorithm for real symmetric matrices.
     *
     * Method: iteratively apply Givens rotations to eliminate
     * off-diagonal elements. Each rotation zeros out the largest
     * off-diagonal element.
     *
     * For each pair (p,q) with p < q and |A_{pq}| > eps:
     *   Compute rotation angle theta such that the (p,q) element
     *   becomes zero after the similarity transformation:
     *     A' = J(p,q,theta)^T * A * J(p,q,theta)
     *
     * Eigenvectors are accumulated: V' = V * J(p,q,theta)
     *
     * This method is numerically stable and preserves symmetry
     * exactly (unlike QR algorithm). It converges quadratically
     * once off-diagonal elements become small.
     *
     * Reference: Golub & Van Loan, "Matrix Computations" (1996)
     *   Section 8.4: "The Jacobi Method"
     *
     * Complexity: O(N^3) per sweep, O(N^3 * sweeps) total
     */
    if (N <= 0) return;
    if (max_iter <= 0) max_iter = 100;

    /* Initialize eigenvectors to identity */
    if (eigvecs) {
        for (int i = 0; i < N * N; i++) eigvecs[i] = 0.0;
        for (int i = 0; i < N; i++) eigvecs[i * N + i] = 1.0;
    }

    double *work = (double *)malloc(N * N * sizeof(double));
    if (!work) return;
    memcpy(work, A, N * N * sizeof(double));

    for (int sweep = 0; sweep < max_iter; sweep++) {
        /* Find largest off-diagonal element */
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                double abs_val = fabs(work[i * N + j]);
                if (abs_val > max_off) {
                    max_off = abs_val;
                    p = i;
                    q = j;
                }
            }
        }

        if (max_off < ECO_TOL) break;

        /* Compute rotation parameters */
        double app = work[p * N + p];
        double aqq = work[q * N + q];
        double apq = work[p * N + q];

        double theta;
        if (fabs(app - aqq) < ECO_TOL) {
            theta = ECO_PI / 4.0;  /* 45 degrees if diagonal elements equal */
        } else {
            theta = 0.5 * atan2(2.0 * apq, app - aqq);
        }

        double c = cos(theta);
        double s = sin(theta);

        /* Apply rotation: A' = J^T * A * J */
        /* Update rows and columns p, q */
        for (int i = 0; i < N; i++) {
            if (i != p && i != q) {
                double aip = work[i * N + p];
                double aiq = work[i * N + q];
                work[i * N + p] = c * aip - s * aiq;
                work[p * N + i] = work[i * N + p];  /* Symmetry */
                work[i * N + q] = s * aip + c * aiq;
                work[q * N + i] = work[i * N + q];  /* Symmetry */
            }
        }

        /* Update diagonal and (p,q) */
        work[p * N + p] = c * c * app + s * s * aqq - 2.0 * s * c * apq;
        work[q * N + q] = s * s * app + c * c * aqq + 2.0 * s * c * apq;
        work[p * N + q] = 0.0;
        work[q * N + p] = 0.0;

        /* Accumulate eigenvectors */
        if (eigvecs) {
            for (int i = 0; i < N; i++) {
                double vip = eigvecs[i * N + p];
                double viq = eigvecs[i * N + q];
                eigvecs[i * N + p] = c * vip - s * viq;
                eigvecs[i * N + q] = s * vip + c * viq;
            }
        }
    }

    /* Extract eigenvalues */
    for (int i = 0; i < N; i++) {
        eigvals[i] = work[i * N + i];
    }

    free(work);

    /* Simple bubble sort: sort eigenvalues descending with eigenvectors */
    if (eigvecs) {
        for (int i = 0; i < N - 1; i++) {
            for (int j = i + 1; j < N; j++) {
                if (eigvals[j] > eigvals[i]) {
                    /* Swap eigenvalues */
                    double tmp = eigvals[i];
                    eigvals[i] = eigvals[j];
                    eigvals[j] = tmp;
                    /* Swap eigenvectors */
                    for (int k = 0; k < N; k++) {
                        double tv = eigvecs[k * N + i];
                        eigvecs[k * N + i] = eigvecs[k * N + j];
                        eigvecs[k * N + j] = tv;
                    }
                }
            }
        }
    }
}

/* ===========================================================
 *  RMT-Based Correlation Matrix Cleaning
 * =========================================================== */

void eco_rmt_clean_correlation(const double *C_raw, double *C_clean,
                               int N, int T) {
    /* Clean a financial correlation matrix using RMT filtering
     * (Laloux et al. 1999).
     *
     * Procedure:
     *   1. Diagonalize C = V * Lambda * V^T
     *   2. Compute MP bounds for q = N/T
     *   3. Replace noisy eigenvalues (in MP range) with their mean
     *   4. Keep informative eigenvalues (outside MP range) unchanged
     *   5. Optionally keep the largest eigenvalue (market mode)
     *   6. Reconstruct: C_clean = V * Lambda_clean * V^T
     *   7. Renormalize diagonal to 1 (correlation matrix property)
     *
     * The insight: empirical correlation matrices contain both
     * genuine correlations (large eigenvalues outside MP range)
     * and statistical noise (eigenvalues within MP range).
     * RMT filtering removes the noise component.
     *
     * Reference: Laloux, Cizeau, Bouchaud & Potters,
     *   "Noise Dressing of Financial Correlation Matrices"
     *   Phys. Rev. Lett. 83, 1467 (1999)
     *
     * Complexity: O(N^3) for eigendecomposition
     */
    if (N <= 1 || T <= N) return;

    /* Copy raw matrix for diagonalization */
    double *C_work = (double *)malloc(N * N * sizeof(double));
    double *eigvals = (double *)malloc(N * sizeof(double));
    double *eigvecs = (double *)malloc(N * N * sizeof(double));

    if (!C_work || !eigvals || !eigvecs) {
        free(C_work); free(eigvals); free(eigvecs);
        return;
    }

    memcpy(C_work, C_raw, N * N * sizeof(double));

    /* Diagonalize */
    eco_jacobi_eigen(C_work, N, eigvals, eigvecs, 100);

    /* Compute MP bounds */
    double q = (double)N / (double)T;
    double lambda_minus, lambda_plus;
    eco_marcenko_pastur_bounds(q, 1.0, &lambda_minus, &lambda_plus);

    /* Identify noisy eigenvalues and compute mean noisy eigenvalue */
    double sum_noise = 0.0;
    int count_noise = 0;
    int *is_noise = (int *)malloc(N * sizeof(int));

    for (int i = 0; i < N; i++) {
        /* Eigenvalue i is noisy if within MP bounds
         * but NOT the largest one (which is the "market mode") */
        if (eigvals[i] >= lambda_minus && eigvals[i] <= lambda_plus && i > 0) {
            is_noise[i] = 1;
            sum_noise += eigvals[i];
            count_noise++;
        } else {
            is_noise[i] = 0;
        }
    }

    double mean_noise = (count_noise > 0) ? sum_noise / (double)count_noise : 0.0;

    /* Reconstruct cleaned matrix: C_clean = V * Lambda_clean * V^T */
    /* Lambda_clean = diag(lambda_clean_i) */
    double *C_temp = (double *)malloc(N * N * sizeof(double));
    if (!C_temp) { free(is_noise); free(C_work); free(eigvals); free(eigvecs); return; }

    memset(C_temp, 0, N * N * sizeof(double));

    /* C_temp = V * Lambda_clean */
    for (int i = 0; i < N; i++) {
        double lam = is_noise[i] ? mean_noise : eigvals[i];
        if (lam < 0.0) lam = 0.0;
        for (int k = 0; k < N; k++) {
            C_temp[k * N + i] = eigvecs[k * N + i] * lam;
        }
    }

    /* C_clean = C_temp * V^T = (V * Lambda_clean) * V^T */
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double sum = 0.0;
            for (int k = 0; k < N; k++) {
                sum += C_temp[i * N + k] * eigvecs[j * N + k];  /* V^T[k,j] = V[j,k] */
            }
            C_clean[i * N + j] = sum;
        }
    }

    /* Renormalize diagonal to 1 */
    for (int i = 0; i < N; i++) {
        double diag = C_clean[i * N + i];
        if (diag <= 0.0) diag = 1.0;
        double scale = 1.0 / sqrt(diag);
        for (int j = 0; j < N; j++) {
            C_clean[i * N + j] *= scale;
            C_clean[j * N + i] *= scale;
        }
        C_clean[i * N + i] = 1.0;  /* Force exact 1 on diagonal */
    }

    free(is_noise);
    free(C_temp);
    free(C_work);
    free(eigvals);
    free(eigvecs);
}

/* ===========================================================
 *  Inverse Participation Ratio (IPR)
 * =========================================================== */

double eco_inverse_participation_ratio(const double *eigvec, int N, int k) {
    /* Inverse Participation Ratio for the k-th eigenvector.
     *
     * IPR_k = sum_{i=0}^{N-1} (u_i^{(k)})^4
     *
     * where u^{(k)} is the k-th eigenvector (normalized to unit norm).
     *
     * Interpretation:
     *   IPR = 1/N: eigenvector is completely delocalized (random matrix)
     *   IPR = 1:   eigenvector is completely localized to one component
     *
     * In financial correlation matrices, eigenvectors with large
     * IPR correspond to a few dominant assets driving the mode.
     *
     * The "market mode" (largest eigenvalue) typically has IPR ~ 1/N
     * (all assets contribute equally to the market-wide movement).
     * Small eigenvalues sometimes show higher IPR, indicating
     * sector-specific correlations.
     *
     * Reference: Plerou, Gopikrishnan, Rosenow, Amaral & Stanley,
     *   "Universal and Nonuniversal Properties of Cross-Correlations
     *    in Financial Time Series", Phys. Rev. E (1999)
     *
     * Complexity: O(N)
     */
    double sum_sq = 0.0;
    for (int i = 0; i < N; i++) {
        double v = eigvec[i * N + k];
        sum_sq += v * v;
    }

    if (sum_sq <= 0.0) return 0.0;

    double ipr = 0.0;
    for (int i = 0; i < N; i++) {
        double v = eigvec[i * N + k] / sqrt(sum_sq);  /* Normalize */
        ipr += v * v * v * v;
    }

    return ipr;
}

/* ===========================================================
 *  Level Spacing Distribution
 * =========================================================== */

void eco_level_spacings(const double *eigvals, int N, double *spacings) {
    /* Compute nearest-neighbor level spacings for unfolded eigenvalues.
     *
     * For unfolded eigenvalues (expected spacing = 1 uniformly),
     * the level spacing s_i = lambda_{i+1} - lambda_i.
     *
     * Theoretical distributions:
     *   - Poisson: P(s) = exp(-s)  (uncorrelated eigenvalues)
     *   - Wigner (GOE): P(s) = (pi*s/2)*exp(-pi*s^2/4)  (correlated)
     *
     * Financial correlation matrix eigenvalues typically show
     * Poisson-like spacing for "noise" eigenvalues and GOE-like
     * repulsion for "signal" eigenvalues.
     *
     * Reference: Guhr, Muller-Groeling & Weidenmuller,
     *   "Random Matrix Theories in Quantum Physics:
     *    Common Concepts", Phys. Rep. 299, 189-425 (1998)
     *
     * Complexity: O(N) after unfolding
     */
    if (N < 2) return;

    /* Simple unfolding: cubic spline fit to cumulative density,
     * then compute spacings of unfolded eigenvalues.
     *
     * Simplified approach: just compute raw spacings and
     * divide by mean spacing to normalize.
     */

    /* Compute raw spacings */
    double sum_spacing = 0.0;
    for (int i = 0; i < N - 1; i++) {
        spacings[i] = eigvals[i + 1] - eigvals[i];
        sum_spacing += spacings[i];
    }

    double mean_spacing = sum_spacing / (double)(N - 1);
    if (mean_spacing <= 0.0) return;

    /* Normalize to unit mean */
    for (int i = 0; i < N - 1; i++) {
        spacings[i] /= mean_spacing;
    }
}
