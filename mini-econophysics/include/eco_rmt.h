#ifndef ECO_RMT_H
#define ECO_RMT_H

/**
 * eco_rmt.h ? Random Matrix Theory for Econophysics
 *
 * L1: Wishart matrix, correlation matrix, Marcenko-Pastur distribution
 * L2: Noise dressing, eigenvalue spectrum filtering, universality
 * L3: Wigner semicircle, MP law, eigenvalue repulsion, IPR
 * L4: Marcenko-Pastur theorem, Wigner surmise, free probability
 * Ref: Laloux et al. (1999), Plerou et al. (1999), Mehta (2004)
 */

#ifdef __cplusplus
extern "C" {
#endif

/* --------------------- Wishart Matrix --------------------- */

/** Generate Wishart matrix W = (1/T)*R*R^T from N x T Gaussian data */
void eco_wishart_generate(EcoRNG *rng, double *W, int N, int T);

/* --------------------- Marcenko-Pastur Distribution --------------------- */

/** MP density: rho(lambda) = (1/(2*pi*q*lambda))*sqrt((lambda_+-lambda)(lambda-lambda_-)) */
double eco_marcenko_pastur_density(double lambda, double q, double sigma);

/** MP bounds: lambda_+/- = sigma^2*(1 +/- sqrt(q))^2 */
void eco_marcenko_pastur_bounds(double q, double sigma,
                                double *lambda_minus, double *lambda_plus);

/* --------------------- Wigner Semicircle --------------------- */

/** Wigner semicircle: rho(lambda) = (1/(2*pi*sigma^2))*sqrt(4*sigma^2-lambda^2) */
double eco_wigner_semicircle_density(double lambda, double sigma);

/* --------------------- Eigenvalue Decomposition --------------------- */

/** Jacobi eigenvalue algorithm for real symmetric matrices. O(N^3) */
void eco_jacobi_eigen(double *A, int N, double *eigvals, double *eigvecs,
                      int max_iter);

/* --------------------- RMT-based Correlation Cleaning --------------------- */

/**
 * Clean financial correlation matrix using RMT filtering (Laloux et al. 1999).
 * Replaces eigenvalues in MP noise band with their mean.
 */
void eco_rmt_clean_correlation(const double *C_raw, double *C_clean,
                               int N, int T);

/* --------------------- Spectral Analysis --------------------- */

/** Inverse Participation Ratio: IPR_k = sum_i (v_i^(k))^4 */
double eco_inverse_participation_ratio(const double *eigvec, int N, int k);

/** Level spacing distribution for unfolded eigenvalues */
void eco_level_spacings(const double *eigvals, int N, double *spacings);

#ifdef __cplusplus
}
#endif

#endif /* ECO_RMT_H */

