/**
 * @file multiphysics_engineering.h
 * @brief Multiphysics coupling: electro-thermal, FSI, thermoelectric, piezoelectric
 *
 * L7 Applications: Engineering multiphysics solvers bridging pure-physics modules.
 * Covers electro-thermal Joule heating, Picard/Newton coupling framework,
 * thermoelectric Seebeck-Peltier, and piezoelectric constitutive models.
 *
 * Ref: COMSOL Multiphysics Theory Manual
 *      Zienkiewicz & Taylor, The Finite Element Method, Vol.1-3 (2000)
 *      Nye, Physical Properties of Crystals (1985)
 */

#ifndef MULTIPHYSICS_ENGINEERING_H
#define MULTIPHYSICS_ENGINEERING_H

#include <stddef.h>

/* ---------- electro-thermal coupling ---------- */

/** 1D electro-thermal coupled state (Joule heating + conduction) */
typedef struct {
    double length;           /* domain length [m] */
    size_t n_nodes;          /* number of spatial nodes */
    double *temperature;     /* T(x) [K] */
    double *voltage;         /* V(x) [V] */
    double *current_density; /* J(x) [A/m^2] */
    double electrical_conductivity; /* sigma [S/m] */
    double thermal_conductivity;    /* k [W/(m*K)] */
    double convection_coeff;        /* h [W/(m^2*K)] for BC */
    double ambient_temp;            /* T_inf [K] */
} ElectroThermal1D;

/** Solve 1D electro-thermal steady state (Joule heating + conduction + convection).
 *  Returns number of Picard iterations, -1 on error. */
int electro_thermal_steady_1d(ElectroThermal1D *et);

/** Transient electro-thermal step (Crank-Nicolson). dt in seconds. */
int electro_thermal_transient_step(ElectroThermal1D *et, double dt);

/** Fuse melting time estimate: integral I^2*t until melt temperature. */
double fuse_melting_time(double current, double resistance,
                         double mass, double cp, double tmelt, double tamb);

/* ---------- thermoelectric (Seebeck/Peltier) ---------- */

typedef struct {
    double seebeck_coeff;   /* alpha [V/K] */
    double resistivity;      /* rho [ohm*m] */
    double thermal_conductivity; /* k [W/(m*K)] */
    double length;           /* leg length [m] */
    double area;             /* cross-section [m^2] */
} TELeg;

typedef struct {
    TELeg p_leg;
    TELeg n_leg;
    double hot_temp;         /* Th [K] */
    double cold_temp;        /* Tc [K] */
    double load_resistance;  /* R_load [ohm] */
} TEModule;

/** Figure of merit ZT for a single TE leg. */
double te_figure_of_merit_zt(const TELeg *leg, double T);

/** Module-level efficiency (eta = P_out / Q_in). */
double te_module_efficiency(const TEModule *mod);

/** Seebeck open-circuit voltage. */
double te_seebeck_voltage(const TEModule *mod);

/** Peltier cooling power at cold junction. */
double te_peltier_cooling_power(const TEModule *mod, double current);

/* ---------- piezoelectric ---------- */

typedef struct {
    double d33;              /* piezoelectric constant [m/V] or [C/N] */
    double epsilon_T;        /* permittivity at constant stress [F/m] */
    double s_E;              /* compliance at constant field [m^2/N] */
    double density;          /* [kg/m^3] */
} PiezoMaterial;

/** Resonance frequency of piezoelectric bar (length mode). */
double piezo_resonance_frequency(const PiezoMaterial *mat, double length);

/** Electromechanical coupling coefficient k33^2. */
double piezo_coupling_coefficient_k33(const PiezoMaterial *mat);

/** Strain from applied field: S = d33 * E. */
double piezo_strain_from_field(const PiezoMaterial *mat, double electric_field);

/* ---------- multiphysics coupling framework ---------- */

typedef enum { COUPLING_PICARD, COUPLING_NEWTON } CouplingMethod;

typedef struct {
    CouplingMethod method;
    int max_iterations;
    double tolerance;        /* relative change norm */
    int converged;
    int iterations_taken;
    double final_residual;
} CouplingSolver;

/** Generic Picard iteration between two coupled physics fields.
 *  update_A, update_B: callback functions that solve each physics given the other.
 *  Returns 0 on convergence, -1 if diverged. */
typedef int (*PhysicsUpdate)(const double *field_other, double *field_self, size_t n);
int multiphysics_picard_solver(const double *init_A, const double *init_B,
                               size_t n, PhysicsUpdate update_A, PhysicsUpdate update_B,
                               CouplingSolver *solver, double *result_A, double *result_B);

/** Newton-Raphson for coupled system [F_A(A,B)=0; F_B(A,B)=0].
 *  jacobian: computes 2x2 block Jacobian and RHS at current iterate. */
typedef void (*CoupledResidual)(const double *A, const double *B,
                                double *res_A, double *res_B, size_t n);
typedef void (*CoupledJacobian)(const double *A, const double *B,
                                double *J_AA, double *J_AB,
                                double *J_BA, double *J_BB, size_t n);
int multiphysics_newton_solver(const double *init_A, const double *init_B, size_t n,
                               CoupledResidual residual, CoupledJacobian jacobian,
                               CouplingSolver *solver, double *result_A, double *result_B);

#endif
