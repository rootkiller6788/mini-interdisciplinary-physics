#include "climate_physics.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

#define NEAR(a,b,tol) (fabs((a)-(b)) < (tol))
static int tr=0, tp=0;
#define TST(n) do{tr++;printf("  %s... ",n);}while(0)
#define OK() do{tp++;printf("OK\n");}while(0)

int main(void) {
  printf("=== mini-climate-physics Tests ===\n\n");

  printf("Energy Balance:\n");
  TST("effective_temperature"); { double Te=effective_temperature(1361,0.3,1,0); assert(NEAR(Te,255,3)); OK(); }
  TST("greenhouse_effect"); { double G=greenhouse_effect(288,255); assert(NEAR(G,33,3)); OK(); }
  TST("radiative_forcing_co2"); { double rf=radiative_forcing_co2(560,280); assert(NEAR(rf,4.35,0.2)); OK(); }
  TST("climate_sensitivity"); { double ecs=climate_sensitivity_equilibrium(3.7,1.2); assert(NEAR(ecs,3.08,0.1)); OK(); }
  TST("transient_climate_response"); { double tcr=transient_climate_response(3.7,1.2,0.7); assert(NEAR(tcr,1.95,0.1)); OK(); }
  TST("toa_energy_imbalance"); { double N=toa_energy_imbalance(3.7,1.2,3.7/1.2); assert(NEAR(N,0,0.01)); OK(); }
  TST("planetary_albedo_warm"); { double a=planetary_albedo_parameterization(300,263); assert(a<0.35); OK(); }
  TST("planetary_albedo_cold"); { double a=planetary_albedo_parameterization(250,263); assert(a>0.40); OK(); }
  TST("heat_capacity_oml"); { double C=heat_capacity_ocean_mixed_layer(100); assert(NEAR(C,4.184e8,1e6)); OK(); }
  TST("outgoing_longwave_linear"); { double olr=outgoing_longwave_linear(288,200,2); assert(olr>200); OK(); }

  printf("Radiation:\n");
  TST("stefan_boltzmann_flux"); { double F=stefan_boltzmann_flux(288,1); assert(NEAR(F,390,5)); OK(); }
  TST("wien_peak_288K"); { double lam=wien_peak_wavelength(288); assert(NEAR(lam,1.006e-5,1e-7)); OK(); }
  TST("wien_peak_5778K"); { double lam=wien_peak_wavelength(5778); assert(NEAR(lam,5.01e-7,1e-8)); OK(); }
  TST("beer_lambert"); { double I=beer_lambert_transmission(100,1); assert(NEAR(I,36.788,0.01)); OK(); }
  TST("optical_depth_uniform"); { double tau=optical_depth_uniform(0.01,1.2,1000); assert(NEAR(tau,12,0.01)); OK(); }
  TST("opt_depth_pressure"); { double tau=optical_depth_pressure_scaling(1.0,50000,101325,2); assert(NEAR(tau,0.25,0.01)); OK(); }
  TST("schwarzschild"); { double u,d; schwarzschild_grey_solution(1,4,288,240,&u,&d); assert(u>0&&d>0); OK(); }
  TST("planck_lambda_288K"); { double B=planck_function_lambda(10e-6,288); assert(B>0); OK(); }
  TST("planck_nu_288K"); { double B=planck_function_nu(3e13,288); assert(B>0); OK(); }
  TST("daily_mean_insolation"); { double Q=daily_mean_insolation(0.7,0.4); assert(Q>100); OK(); }

  printf("Thermodynamics:\n");
  TST("dry_adiabatic_lapse"); { double Gd=dry_adiabatic_lapse_rate(9.81,1004); assert(NEAR(Gd,0.00977,1e-4)); OK(); }
  TST("potential_temperature"); { double th=potential_temperature(288,101325,1e5); assert(NEAR(th,287,2)); OK(); }
  TST("virtual_temperature"); { double Tv=virtual_temperature(300,0.02); assert(NEAR(Tv,303.66,0.1)); OK(); }
  TST("sat_vapor_pressure_0C"); { double es=saturation_vapor_pressure(273.15); assert(NEAR(es,611,5)); OK(); }
  TST("sat_vapor_pressure_tetens"); { double es=saturation_vapor_pressure_tetens(273.15); assert(es>600&&es<620); OK(); }
  TST("relative_humidity"); { double rh=relative_humidity(1500,2000); assert(NEAR(rh,75,0.1)); OK(); }
  TST("specific_humidity"); { double q=specific_humidity(1500,101325); assert(NEAR(q,0.0093,1e-3)); OK(); }
  TST("mixing_ratio"); { double r=mixing_ratio(1500,101325); assert(NEAR(r,0.00935,1e-3)); OK(); }
  TST("dew_point"); { double Td=dew_point_temperature(298,60); assert(Td<298&&Td>280); OK(); }
  TST("moist_static_energy"); { double mse=moist_static_energy(300,0,0.015); assert(mse>0); OK(); }
  TST("brunt_vaisala_stable"); { double N2=brunt_vaisala_frequency_sq(285,280,290,295,500); assert(N2>0); OK(); }
  TST("brunt_vaisala_unstable"); { double N2=brunt_vaisala_frequency_sq(285,295,290,285,500); assert(N2<0); OK(); }
  TST("moist_adiabatic_lapse"); { double Gm=moist_adiabatic_lapse_rate(300,1e5,1004,2.5e6); assert(Gm>0&&Gm<0.01); OK(); }

  printf("Fluid Dynamics:\n");
  TST("coriolis_equator"); { double f=coriolis_parameter(0); assert(NEAR(f,0,1e-12)); OK(); }
  TST("coriolis_45N"); { double f=coriolis_parameter(M_PI/4); assert(NEAR(f,1.031e-4,1e-6)); OK(); }
  TST("beta_45N"); { double b=beta_parameter(M_PI/4); assert(NEAR(b,1.62e-11,1e-12)); OK(); }
  TST("geostrophic_u"); { double u=geostrophic_wind_u(-5e-4,1.2,1e-4); assert(NEAR(u,4.17,0.5)); OK(); }
  TST("rossby_number"); { double Ro=rossby_number(30,1e-4,1e6); assert(NEAR(Ro,0.3,0.01)); OK(); }
  TST("richardson_number"); { double Ri=richardson_number(1e-4,0.01); assert(NEAR(Ri,1,0.01)); OK(); }
  TST("ekman_depth"); { double De=ekman_depth(5,1e-4); assert(NEAR(De,993,50)); OK(); }
  TST("ekman_spiral"); { double u,v; ekman_spiral(500,10,1000,&u,&v); assert(u>0&&v>0); OK(); }
  TST("hadley_cell"); { double phi=hadley_cell_width(30,15000,300); double deg=phi*180/M_PI; assert(deg>15&&deg<40); OK(); }
  TST("rossby_radius"); { double LR=rossby_radius_deformation(0.01,10000,1e-4); assert(NEAR(LR,1e6,1e3)); OK(); }
  TST("potential_vorticity"); { double pv=potential_vorticity_shallow_water(0,1e-4,10000); assert(NEAR(pv,1e-8,1e-10)); OK(); }
  TST("kelvin_wave"); { double c=kelvin_wave_speed(9.81,100); assert(NEAR(c,31.3,0.5)); OK(); }

  printf("Carbon Cycle:\n");
  TST("co2_mass"); { double m=co2_mass_atmosphere(420); assert(NEAR(m,890.4,1)); OK(); }
  TST("airborne_fraction"); { double af=airborne_fraction(150,300,40); assert(NEAR(af,0.441,0.01)); OK(); }
  TST("bern_impulse"); { double R=bern_carbon_impulse_response(100); assert(R>0.3&&R<0.5); OK(); }
  TST("methane_lifetime"); { double tau=methane_lifetime(1900,730,9.1); assert(tau>6&&tau<10); OK(); }
  TST("henry_co2"); { double K0=henry_co2_solubility(400,298,35); assert(K0>0.02&&K0<0.04); OK(); }
  TST("revelle_factor"); { double R=revelle_factor(2000,2300,298,35); assert(R>=8&&R<=16); OK(); }
  TST("ocean_ph"); { double ph=ocean_ph_from_carbonate(2000,2300,298,35); assert(ph>7.5&&ph<8.5); OK(); }

  printf("Paleoclimate:\n");
  TST("eccentricity"); { double e=milankovitch_eccentricity(0); assert(e>0.0&&e<0.07); OK(); }
  TST("obliquity"); { double obl=milankovitch_obliquity(0); double deg=obl*180/M_PI; assert(deg>22&&deg<25); OK(); }
  TST("precession"); { double p=milankovitch_precession_index(0); assert(fabs(p)<0.06); OK(); }
  TST("insolation_65N"); { double S=insolation_65N_summer(0); assert(S>400&&S<550); OK(); }
  TST("delta18O"); { double T=delta18O_to_temperature(3,0); assert(NEAR(T,4.7,1)); OK(); }

  printf("Climate Impacts:\n");
  TST("tcre"); { double tcr_val=tcre(1.8,4400); assert(NEAR(tcr_val,0.000409,1e-6)); OK(); }
  TST("carbon_budget"); { double cb=remaining_carbon_budget(1.5,1.1,0.00045,0.1); assert(NEAR(cb,667,50)); OK(); }
  TST("extreme_precip"); { double P=extreme_precipitation_scaling(2,50); assert(NEAR(P,57.5,1)); OK(); }
  TST("sea_level_thermal"); { double sl=sea_level_rise_thermal(1e24,3.618e14); assert(sl>0); OK(); }

  printf("Utility:\n");
  TST("vert_profile_alloc"); { VerticalProfile*v=vertical_profile_alloc(10); assert(v&&v->nlev==10); vertical_profile_free(v); OK(); }
  TST("vert_profile_init"); { VerticalProfile*v=vertical_profile_alloc(20); vertical_profile_init_pressure(v,101325,100); assert(v->p[0]==101325); vertical_profile_free(v); OK(); }
  TST("flux_profile"); { RadiativeFluxProfile*r=radiative_flux_profile_alloc(15); assert(r&&r->nlev==15); radiative_flux_profile_free(r); OK(); }
  TST("zonal_mean"); { ZonalMeanState*z=zonal_mean_alloc(18,10); assert(z&&z->nlat==18); zonal_mean_free(z); OK(); }

  printf("\n=== %d/%d tests passed ===\n", tp, tr);
  return (tp==tr)?0:1;
}
