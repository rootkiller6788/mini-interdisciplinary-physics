/**
 * @file multiphysics_engineering.c
 * @brief Electro-thermal, thermoelectric, piezoelectric, and coupling solvers.
 * L7 Applications: Engineering multiphysics bridging pure-physics modules.
 * Ref: COMSOL Theory Manual (2023), Nye Physical Properties of Crystals (1985)
 */
#include "multiphysics_engineering.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int electro_thermal_steady_1d(ElectroThermal1D *et) {
    if (!et || et->n_nodes < 3 || et->length <= 0.0) return -1;
    size_t n = et->n_nodes;
    double dx = et->length / (double)(n - 1);
    double sigma = et->electrical_conductivity;
    double k = et->thermal_conductivity;
    double h = et->convection_coeff;
    double Tinf = et->ambient_temp;
    for (size_t i = 0; i < n; i++) {
        et->voltage[i] = et->voltage[0] * (1.0 - (double)i/(double)(n-1));
        et->temperature[i] = Tinf;
    }
    for (int iter = 0; iter < 100; iter++) {
        for (size_t i = 0; i < n; i++) {
            double T = et->temperature[i];
            double sT = sigma / (1.0 + 0.0039 * (T - 293.0));
            et->current_density[i] = sT * (et->voltage[0] - et->voltage[n-1]) / et->length;
        }
        double *Tn = malloc(n * sizeof(double));
        if (!Tn) return -1;
        memcpy(Tn, et->temperature, n * sizeof(double));
        double max_change = 0.0;
        for (int sw = 0; sw < 10; sw++) {
            for (size_t i = 1; i < n-1; i++) {
                double J = et->current_density[i];
                double sT = sigma / (1.0 + 0.0039 * (Tn[i] - 293.0));
                double qJ = J * J / sT;
                double Tnew = (k*(Tn[i+1]+Tn[i-1])/(dx*dx) + qJ + h*Tinf)
                              / (2.0*k/(dx*dx) + h);
                double ch = fabs(Tnew - Tn[i]);
                if (ch > max_change) max_change = ch;
                Tn[i] = Tnew;
            }
            Tn[0] = (k*Tn[1]/dx + h*Tinf) / (k/dx + h);
            Tn[n-1] = (k*Tn[n-2]/dx + h*Tinf) / (k/dx + h);
        }
        memcpy(et->temperature, Tn, n * sizeof(double));
        free(Tn);
        if (max_change < 1e-6) return iter + 1;
    }
    return 100;
}

int electro_thermal_transient_step(ElectroThermal1D *et, double dt) {
    if (!et || et->n_nodes < 3 || dt <= 0.0) return -1;
    size_t n = et->n_nodes;
    double dx = et->length / (double)(n-1);
    double k = et->thermal_conductivity, h = et->convection_coeff;
    double Tinf = et->ambient_temp, sigma = et->electrical_conductivity;
    double rho_cp = 3.45e6, r = k*dt/(rho_cp*dx*dx);
    double *To = malloc(n * sizeof(double));
    if (!To) return -1;
    memcpy(To, et->temperature, n * sizeof(double));
    for (size_t i = 1; i < n-1; i++) {
        double J = et->current_density[i];
        double sT = sigma / (1.0 + 0.0039 * (To[i] - 293.0));
        double qJ = J * J / sT;
        et->temperature[i] = To[i] + r*(To[i+1]-2.0*To[i]+To[i-1])
            + qJ*dt/rho_cp - h*dt/(rho_cp*dx)*(To[i]-Tinf);
    }
    et->temperature[0] = To[0] + 2.0*r*(To[1]-To[0])
        - 2.0*h*dt/(rho_cp*dx)*(To[0]-Tinf);
    et->temperature[n-1] = To[n-1] + 2.0*r*(To[n-2]-To[n-1])
        - 2.0*h*dt/(rho_cp*dx)*(To[n-1]-Tinf);
    free(To);
    return 0;
}

double fuse_melting_time(double I, double R, double m, double cp,
                         double Tmelt, double Tamb) {
    if (I <= 0.0 || R <= 0.0 || m <= 0.0) return -1.0;
    return m * cp * (Tmelt - Tamb) / (I * I * R);
}

double te_figure_of_merit_zt(const TELeg *leg, double T) {
    if (!leg || T <= 0.0) return 0.0;
    double a = leg->seebeck_coeff;
    return (a * a * T) / (leg->resistivity * leg->thermal_conductivity);
}

double te_seebeck_voltage(const TEModule *mod) {
    if (!mod) return 0.0;
    double dT = mod->hot_temp - mod->cold_temp;
    return (mod->p_leg.seebeck_coeff - mod->n_leg.seebeck_coeff) * dT;
}

double te_peltier_cooling_power(const TEModule *mod, double I) {
    if (!mod) return 0.0;
    double alpha = mod->p_leg.seebeck_coeff - mod->n_leg.seebeck_coeff;
    double R = mod->p_leg.resistivity*mod->p_leg.length/mod->p_leg.area
             + mod->n_leg.resistivity*mod->n_leg.length/mod->n_leg.area;
    double K = mod->p_leg.thermal_conductivity*mod->p_leg.area/mod->p_leg.length
             + mod->n_leg.thermal_conductivity*mod->n_leg.area/mod->n_leg.length;
    double dT = mod->hot_temp - mod->cold_temp;
    return alpha*I*mod->cold_temp - 0.5*I*I*R - K*dT;
}

double te_module_efficiency(const TEModule *mod) {
    if (!mod) return 0.0;
    double alpha = mod->p_leg.seebeck_coeff - mod->n_leg.seebeck_coeff;
    double R = mod->p_leg.resistivity*mod->p_leg.length/mod->p_leg.area
             + mod->n_leg.resistivity*mod->n_leg.length/mod->n_leg.area;
    double dT = mod->hot_temp - mod->cold_temp;
    double ZT = te_figure_of_merit_zt(&mod->p_leg, mod->hot_temp);
    double I_opt = alpha*dT/(R*(sqrt(1.0+ZT)-1.0));
    if (I_opt <= 0.0) return 0.0;
    double K = mod->p_leg.thermal_conductivity*mod->p_leg.area/mod->p_leg.length
             + mod->n_leg.thermal_conductivity*mod->n_leg.area/mod->n_leg.length;
    double Q_in = alpha*I_opt*mod->hot_temp - 0.5*I_opt*I_opt*R + K*dT;
    return Q_in > 0.0 ? I_opt*I_opt*mod->load_resistance/Q_in : 0.0;
}

double piezo_resonance_frequency(const PiezoMaterial *mat, double L) {
    if (!mat || L <= 0.0) return 0.0;
    return 1.0 / (2.0 * L * sqrt(mat->s_E * mat->density));
}

double piezo_coupling_coefficient_k33(const PiezoMaterial *mat) {
    if (!mat) return 0.0;
    return mat->d33 * mat->d33 / (mat->epsilon_T * mat->s_E);
}

double piezo_strain_from_field(const PiezoMaterial *mat, double E) {
    if (!mat) return 0.0;
    return mat->d33 * E;
}

int multiphysics_picard_solver(const double *init_A, const double *init_B,
    size_t n, PhysicsUpdate update_A, PhysicsUpdate update_B,
    CouplingSolver *s, double *rA, double *rB)
{
    if (!init_A||!init_B||!update_A||!update_B||!s||n==0) return -1;
    double *Ao=malloc(n*sizeof(double)),*An=malloc(n*sizeof(double));
    double *Bo=malloc(n*sizeof(double)),*Bn=malloc(n*sizeof(double));
    if (!Ao||!An||!Bo||!Bn) { free(Ao);free(An);free(Bo);free(Bn); return -1; }
    memcpy(Ao,init_A,n*sizeof(double)); memcpy(Bo,init_B,n*sizeof(double));
    s->converged=0;
    for (int it=0; it<s->max_iterations; it++) {
        if (update_A(Bo,An,n) || update_B(An,Bn,n)) {
            free(Ao);free(An);free(Bo);free(Bn); return -1;
        }
        double dA=0,dB=0,nA=0,nB=0;
        for (size_t i=0;i<n;i++) {
            dA+=(An[i]-Ao[i])*(An[i]-Ao[i]);
            dB+=(Bn[i]-Bo[i])*(Bn[i]-Bo[i]);
            nA+=An[i]*An[i]; nB+=Bn[i]*Bn[i];
        }
        double rel=sqrt(dA+dB)/(sqrt(nA+nB)+1e-12);
        s->final_residual=rel; s->iterations_taken=it+1;
        if (rel<s->tolerance) {
            s->converged=1;
            memcpy(rA,An,n*sizeof(double)); memcpy(rB,Bn,n*sizeof(double));
            free(Ao);free(An);free(Bo);free(Bn); return 0;
        }
        double w=0.7;
        for (size_t i=0;i<n;i++) {
            Ao[i]=w*An[i]+(1.0-w)*Ao[i];
            Bo[i]=w*Bn[i]+(1.0-w)*Bo[i];
        }
    }
    memcpy(rA,An,n*sizeof(double)); memcpy(rB,Bn,n*sizeof(double));
    free(Ao);free(An);free(Bo);free(Bn); return -1;
}

int multiphysics_newton_solver(const double *init_A, const double *init_B,
    size_t n, CoupledResidual res, CoupledJacobian jac,
    CouplingSolver *s, double *rA, double *rB)
{
    if (!init_A||!init_B||!res||!jac||!s||n==0) return -1;
    size_t N=2*n;
    double *x=malloc(N*sizeof(double)),*rs=malloc(N*sizeof(double));
    double *J=malloc(N*N*sizeof(double)),*dx=malloc(N*sizeof(double));
    if (!x||!rs||!J||!dx) { free(x);free(rs);free(J);free(dx); return -1; }
    for (size_t i=0;i<n;i++) { x[i]=init_A[i]; x[n+i]=init_B[i]; }
    s->converged=0;
    for (int it=0; it<s->max_iterations; it++) {
        double *A=x,*B=x+n,*rA_=rs,*rB_=rs+n;
        res(A,B,rA_,rB_,n); jac(A,B,J,J+n*N,J+N*n,J+N*n+n,n);
        for (size_t i=0;i<n;i++) {
            double d=J[i*N+i]; dx[i]=-rA_[i]/(fabs(d)>1e-15?d:1.0);
        }
        for (size_t i=0;i<n;i++) {
            double sum=0;
            for (size_t j=0;j<n;j++) sum+=J[(N+i)*N+j]*dx[j];
            rB_[i]+=sum;
        }
        for (size_t i=0;i<n;i++) {
            double d=J[(N+i)*N+(n+i)]; dx[n+i]=-rB_[i]/(fabs(d)>1e-15?d:1.0);
        }
        double maxd=0,nx=0;
        for (size_t i=0;i<N;i++) {
            x[i]+=dx[i];
            if (fabs(dx[i])>maxd) maxd=fabs(dx[i]);
            nx+=x[i]*x[i];
        }
        s->iterations_taken=it+1;
        s->final_residual=maxd/(sqrt(nx)+1e-12);
        if (s->final_residual<s->tolerance) {
            s->converged=1;
            memcpy(rA,x,n*sizeof(double)); memcpy(rB,x+n,n*sizeof(double));
            free(x);free(rs);free(J);free(dx); return 0;
        }
    }
    memcpy(rA,x,n*sizeof(double)); memcpy(rB,x+n,n*sizeof(double));
    free(x);free(rs);free(J);free(dx); return -1;
}