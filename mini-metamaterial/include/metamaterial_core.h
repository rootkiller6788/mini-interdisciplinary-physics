/*
 * metamaterial_core.h — Core Definitions for Metamaterial Physics
 *
 * Reference: Veselago (1968), Pendry et al. (1996, 1999, 2000, 2006),
 *            Engheta & Ziolkowski "Metamaterials: Physics and Engineering Explorations" (2006)
 *
 * Knowledge Levels: L1 (Definitions), L2 (Core Concepts), L4 (Fundamental Laws)
 *
 * This header defines the fundamental data structures for metamaterial theory:
 *   - Complex-valued electromagnetic material tensors
 *   - Effective medium parameters (permittivity ε, permeability μ)
 *   - Frequency-domain field representations
 *   - Metamaterial classification enums
 */

#ifndef METAMATERIAL_CORE_H
#define METAMATERIAL_CORE_H

#include <stddef.h>
#include <complex.h>
#include <math.h>
#include <stdbool.h>

/* ==========================================================================
 * L1: Complex-valued material parameters
 * ========================================================================== */

/** Complex scalar in Cartesian form: z = a + bi
 *  For representing complex permittivity ε = ε' + iε" and permeability μ */
typedef struct {
    double re;  /**< Real part (e.g., ε', μ') */
    double im;  /**< Imaginary part (e.g., ε", μ" — loss/gain) */
} complex_scalar_t;

/** Anisotropic permittivity tensor (3×3 complex matrix)
 *  Used for biaxial/anisotropic metamaterials.
 *  ε = [[ε_xx, ε_xy, ε_xz], [ε_yx, ε_yy, ε_yz], [ε_zx, ε_zy, ε_zz]] */
typedef struct {
    complex_scalar_t xx, xy, xz;
    complex_scalar_t yx, yy, yz;
    complex_scalar_t zx, zy, zz;
} tensor33_t;

/** Scalar effective medium parameters (ε_eff, μ_eff) at a given frequency */
typedef struct {
    complex_scalar_t eps;   /**< Effective permittivity */
    complex_scalar_t mu;    /**< Effective permeability */
} effective_params_t;

/** Refractive index: n = n' + i n" where n" > 0 means loss.
 *  For left-handed materials, n' < 0. */
typedef struct {
    double n_real;   /**< Real part of refractive index */
    double n_imag;   /**< Imaginary part (extinction coefficient κ) */
} refractive_index_t;

/** Wave impedance: Z = sqrt(μ/ε) */
typedef struct {
    complex_scalar_t impedance;
} wave_impedance_t;

/* ==========================================================================
 * L1: Metamaterial classification
 * ========================================================================== */

/** Classification based on signs of ε and μ (Veselago 1968, Pendry 2000) */
typedef enum {
    METAMAT_DPS     = 0,  /**< Double Positive: ε>0, μ>0 — conventional materials */
    METAMAT_ENG     = 1,  /**< Epsilon-Negative: ε<0, μ>0 — plasma-like */
    METAMAT_MNG     = 2,  /**< Mu-Negative: ε>0, μ<0 — magnetic plasma */
    METAMAT_DNG     = 3,  /**< Double Negative: ε<0, μ<0 — left-handed / backward wave */
    METAMAT_ENZ     = 4,  /**< Epsilon-Near-Zero: ε≈0 */
    METAMAT_MNZ     = 5,  /**< Mu-Near-Zero: μ≈0 */
    METAMAT_EPSILON_NEGATIVE = 1,  /**< Alias for ENG */
    METAMAT_MU_NEGATIVE      = 2,  /**< Alias for MNG */
    METAMAT_DOUBLE_NEGATIVE  = 3,  /**< Alias for DNG */
    METAMAT_RIGHT_HANDED     = 0,  /**< Alias for DPS */
    METAMAT_LEFT_HANDED      = 3   /**< Alias for DNG */
} metamaterial_class_t;

/** Hyperbolic dispersion type classification */
typedef enum {
    HYPERBOLIC_TYPE_I  = 0,  /**< ε_∥ > 0, ε_⊥ < 0 (dielectric-type) */
    HYPERBOLIC_TYPE_II = 1   /**< ε_∥ < 0, ε_⊥ > 0 (metallic-type) */
} hyperbolic_type_t;

/** Metamaterial structural topology */
typedef enum {
    TOPO_SPLIT_RING    = 0,  /**< Split-ring resonator based */
    TOPO_FISHNET       = 1,  /**< Metal-dielectric-metal fishnet */
    TOPO_WIRE_MEDIUM   = 2,  /**< Wire medium / rod array */
    TOPO_HELIX         = 3,  /**< Helical chiral structure */
    TOPO_MULTILAYER    = 4,  /**< Planar multilayered */
    TOPO_GRADIENT      = 5,  /**< Gradient index */
    TOPO_HUYGENS       = 6,  /**< Huygens' metasurface */
    TOPO_ABSORBER      = 7   /**< Perfect absorber / Salisbury screen */
} metamaterial_topology_t;

/* ==========================================================================
 * L1: Frequency-domain electromagnetic field structures
 * ========================================================================== */

/** Frequency-domain electric field: E(ω) = |E| e^{iφ_E} */
typedef struct {
    complex_scalar_t Ex;
    complex_scalar_t Ey;
    complex_scalar_t Ez;
} electric_field_fd_t;

/** Frequency-domain magnetic field: H(ω) = |H| e^{iφ_H} */
typedef struct {
    complex_scalar_t Hx;
    complex_scalar_t Hy;
    complex_scalar_t Hz;
} magnetic_field_fd_t;

/** Material dispersion model parameters (Drude-Lorentz) */
typedef struct {
    double eps_inf;      /**< High-frequency permittivity limit ε_∞ */
    double omega_p;      /**< Plasma frequency ω_p [rad/s] */
    double gamma_e;      /**< Electric damping coefficient γ_e [rad/s] */
    double omega_0e;     /**< Electric resonance frequency ω_0e [rad/s] */
    double omega_pm;     /**< Magnetic plasma frequency ω_pm [rad/s] */
    double gamma_m;      /**< Magnetic damping coefficient γ_m [rad/s] */
    double omega_0m;     /**< Magnetic resonance frequency ω_0m [rad/s] */
} drude_lorentz_params_t;

/* ==========================================================================
 * L1: Sub-wavelength structural parameters
 * ========================================================================== */

/** Split-ring resonator (SRR) geometric parameters (Pendry 1999) */
typedef struct {
    double r;            /**< Mean radius of SRR [m] */
    double a;            /**< Wire radius / thickness [m] */
    double d;            /**< Gap spacing [m] */
    double w;            /**< Ring width [m] */
    double period;       /**< Array periodicity / lattice constant [m] */
} srr_params_t;

/** Wire medium parameters (Pendry 1996) */
typedef struct {
    double r_wire;       /**< Wire radius [m] */
    double a_lattice;    /**< Square lattice constant [m] */
    double length;       /**< Wire length [m] */
} wire_medium_params_t;

/** Fishnet structure parameters (Zhang et al. 2005, Dolling et al. 2006) */
typedef struct {
    double w_x;          /**< Hole width in x [m] */
    double w_y;          /**< Hole width in y [m] */
    double period_x;     /**< Lattice period in x [m] */
    double period_y;     /**< Lattice period in y [m] */
    double t_metal;      /**< Metal layer thickness [m] */
    double t_dielectric; /**< Dielectric spacer thickness [m] */
} fishnet_params_t;

/** Metasurface unit cell parameters */
typedef struct {
    double length;       /**< Resonator length [m] */
    double width;        /**< Resonator width [m] */
    double period;       /**< Unit cell period [m] */
    double gap;          /**< Gap between adjacent elements [m] */
    double rotation;     /**< Rotation angle for Pancharatnam-Berry phase [rad] */
} metasurface_cell_t;

/* ==========================================================================
 * L1: S-parameter definitions
 * ========================================================================== */

/** 2-port scattering parameters for a metamaterial slab */
typedef struct {
    complex_scalar_t S11;  /**< Reflection coefficient at port 1 */
    complex_scalar_t S12;  /**< Reverse transmission coefficient */
    complex_scalar_t S21;  /**< Forward transmission coefficient */
    complex_scalar_t S22;  /**< Reflection coefficient at port 2 */
} s_params_2port_t;

/** Retrieved effective parameters from S-parameter inversion */
typedef struct {
    effective_params_t em_params;
    refractive_index_t n;
    wave_impedance_t Z;
    double thickness;       /**< Sample thickness [m] */
    double frequency;       /**< Frequency of retrieval [Hz] */
    bool physically_valid;  /**< Passes passivity/causality checks */
} retrieved_params_t;

/* ==========================================================================
 * L1: Cloaking transformation parameters
 * ========================================================================== */

/** Cylindrical cloak geometry (Pendry, Schurig, Smith 2006) */
typedef struct {
    double R1;           /**< Inner radius of cloak [m] */
    double R2;           /**< Outer radius of cloak [m] */
    double height;       /**< Cloak height [m] */
} cloak_cylindrical_t;

/** Spherical cloak geometry */
typedef struct {
    double R1;           /**< Inner radius [m] */
    double R2;           /**< Outer radius [m] */
} cloak_spherical_t;

/** Carpet cloak geometry (Li & Pendry 2008) */
typedef struct {
    double H;            /**< Bump height [m] */
    double L;            /**< Bump half-width [m] */
    double h;            /**< Cloak layer thickness [m] */
} cloak_carpet_t;

/* ==========================================================================
 * L1: Chirality parameters
 * ========================================================================== */

/** Chiral medium parameters (Lindell et al. 1994)
 *  Constitutive relations: D = εE + iκH,  B = μH - iκE
 *  where κ is the chirality parameter */
typedef struct {
    double kappa;        /**< Chirality parameter κ [dimensionless] */
    complex_scalar_t eps; /**< Background permittivity */
    complex_scalar_t mu;  /**< Background permeability */
} chiral_params_t;

/** Bianisotropic medium parameters */
typedef struct {
    tensor33_t eps;      /**< Permittivity tensor */
    tensor33_t mu;       /**< Permeability tensor */
    tensor33_t xi;       /**< Magnetoelectric coupling tensor (electric→magnetic) */
    tensor33_t zeta;     /**< Magnetoelectric coupling tensor (magnetic→electric) */
} bianisotropic_params_t;

/* ==========================================================================
 * L1: Gradient index / GRIN parameters
 * ========================================================================== */

/** Gradient-index lens profile */
typedef struct {
    double radius;       /**< Lens radius [m] */
    double n_center;     /**< Refractive index at center */
    double n_edge;       /**< Refractive index at edge */
    double (*profile_fn)(double r, double R, double n0, double ne);
                         /**< Custom radial profile function n(r) */
} grin_lens_t;

/* ==========================================================================
 * L1: Nonlinearity parameters
 * ========================================================================== */

/** Kerr nonlinearity parameters for metamaterials (L8) */
typedef struct {
    double n2;           /**< Nonlinear Kerr index n₂ [m²/W] */
    double chi3_real;    /**< Real part of χ⁽³⁾ [m²/V²] */
    double chi3_imag;    /**< Imaginary part of χ⁽³⁾ (two-photon absorption) */
    double saturation_I; /**< Saturation intensity [W/m²] */
} kerr_nonlinearity_t;

/* ==========================================================================
 * L1: Metamaterial absorber parameters
 * ========================================================================== */

/** Perfect absorber design parameters (Landy et al. 2008) */
typedef struct {
    double f_target;     /**< Target absorption frequency [Hz] */
    double bandwidth;    /**< FWHM bandwidth [Hz] */
    double R_target;     /**< Target minimum reflectance */
    double T_target;     /**< Target maximum transmittance */
    double *layer_thicknesses;  /**< Array of layer thicknesses [m] */
    complex_scalar_t *eps_layers; /**< Layer permittivities */
    complex_scalar_t *mu_layers;  /**< Layer permeabilities */
    int n_layers;        /**< Number of layers */
} absorber_design_t;

/* ==========================================================================
 * Core constants
 * ========================================================================== */

/** Speed of light in vacuum [m/s] */
#define C_LIGHT 299792458.0

/** Vacuum permittivity ε₀ [F/m] */
#define EPS0 8.8541878128e-12

/** Vacuum permeability μ₀ [H/m] */
#define MU0 (1.25663706212e-6)

/** Vacuum impedance Z₀ = sqrt(μ₀/ε₀) ≈ 376.73 Ω */
#define Z0_VACUUM 376.730313668

/** Pi (for platforms where M_PI is not defined in math.h) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * Complex number utility function declarations
 * ========================================================================== */

complex_scalar_t complex_add(complex_scalar_t a, complex_scalar_t b);
complex_scalar_t complex_sub(complex_scalar_t a, complex_scalar_t b);
complex_scalar_t complex_mul(complex_scalar_t a, complex_scalar_t b);
complex_scalar_t complex_div(complex_scalar_t a, complex_scalar_t b);
complex_scalar_t complex_exp_i(double theta);
complex_scalar_t complex_conj(complex_scalar_t a);
double complex_abs_squared(complex_scalar_t a);
double complex_abs_val(complex_scalar_t a);
double complex_arg(complex_scalar_t a);
complex_scalar_t complex_sqrt(complex_scalar_t a);

complex_scalar_t make_complex_scalar(double re, double im);
refractive_index_t make_refractive_index(double n_real, double n_imag);
effective_params_t make_effective_params(complex_scalar_t eps, complex_scalar_t mu);
wave_impedance_t make_wave_impedance(complex_scalar_t Z);

metamaterial_class_t classify_metamaterial_signs(double eps_re, double eps_im,
                                                  double mu_re, double mu_im);
const char *metamaterial_class_name(metamaterial_class_t cls);

srr_params_t make_srr_params(double radius, double wire_radius,
                              double gap, double width, double period);
int validate_srr_params(const srr_params_t *srr);

fishnet_params_t make_fishnet_params(double wx, double wy,
                                      double px, double py,
                                      double tm, double td);

cloak_cylindrical_t make_cloak_cylindrical(double R1, double R2, double height);
cloak_spherical_t make_cloak_spherical(double R1, double R2);
cloak_carpet_t make_cloak_carpet(double H, double L, double h);

drude_lorentz_params_t make_drude_lorentz_params(
    double eps_inf, double omega_p, double gamma_e, double omega_0e,
    double omega_pm, double gamma_m, double omega_0m);

metasurface_cell_t make_metasurface_cell(double length, double width,
                                          double period, double gap,
                                          double rotation);

bool tensor33_is_diagonal(const tensor33_t *T, double tolerance);
bool tensor33_is_isotropic(const tensor33_t *T, double tolerance);

double free_space_wavenumber(double omega);
double free_space_wavelength(double omega);
double angular_frequency_from_wavelength(double lambda);

double absorption_coefficient_alpha(double n_imag, double omega);
double skin_depth(double n_imag, double omega);

double material_quality_factor(double eps_re, double eps_im, double mu_re, double mu_im);

void print_s_params(const s_params_2port_t *sp);
void print_retrieved_params(const retrieved_params_t *rp);

/* ==========================================================================
 * Complex number utility macros
 * ========================================================================== */

/** Create a complex scalar from real and imaginary parts */
#define COMPLEX_MAKE(re_val, im_val) ((complex_scalar_t){.re = (re_val), .im = (im_val)})

/** Complex magnitude squared: |z|² = a² + b² */
#define COMPLEX_ABS2(z) ((z).re * (z).re + (z).im * (z).im)

/** Complex magnitude: |z| = sqrt(a² + b²) */
#define COMPLEX_ABS(z) sqrt(COMPLEX_ABS2(z))

/** Complex phase angle: arg(z) = atan2(b, a) */
#define COMPLEX_ARG(z) atan2((z).im, (z).re)

/** Complex conjugate: z* = a - bi */
#define COMPLEX_CONJ(z) ((complex_scalar_t){.re = (z).re, .im = -(z).im})

/** Complex addition: z₁ + z₂ */
#define COMPLEX_ADD(a, b) ((complex_scalar_t){.re = (a).re + (b).re, .im = (a).im + (b).im})

/** Complex subtraction: z₁ - z₂ */
#define COMPLEX_SUB(a, b) ((complex_scalar_t){.re = (a).re - (b).re, .im = (a).im - (b).im})

/** Complex multiplication: z₁ × z₂ */
#define COMPLEX_MUL(a, b) ((complex_scalar_t){ \
    .re = (a).re * (b).re - (a).im * (b).im,   \
    .im = (a).re * (b).im + (a).im * (b).re})

/** Complex division: z₁ / z₂. Division by zero returns {NaN, NaN}. */
#define COMPLEX_DIV(a, b) ({ \
    double _den = COMPLEX_ABS2(b); \
    (_den == 0.0) ? COMPLEX_MAKE(NAN, NAN) : COMPLEX_MAKE( \
        ((a).re * (b).re + (a).im * (b).im) / _den, \
        ((a).im * (b).re - (a).re * (b).im) / _den); \
})

/** Complex exponential: e^{iθ} */
#define COMPLEX_EXP_I(theta) COMPLEX_MAKE(cos(theta), sin(theta))

/** Complex negative: -z */
#define COMPLEX_NEG(z) COMPLEX_MAKE(-(z).re, -(z).im)

/** Create tensor from 9 complex components */
#define TENSOR33_MAKE(xx, xy, xz, yx, yy, yz, zx, zy, zz) \
    ((tensor33_t){.xx = (xx), .xy = (xy), .xz = (xz), \
                  .yx = (yx), .yy = (yy), .yz = (yz), \
                  .zx = (zx), .zy = (zy), .zz = (zz)})

#endif /* METAMATERIAL_CORE_H */
