# 气候物理

> IPCC / Pierrehumbert / Hartmann

```python

SIGMA_SB = 5.670374419e-8; S0 = 1361.0; G = 9.81

def effective_temperature(S0=S0, A=0.3, sigma=SIGMA_SB):
    """T_eff = (S0*(1-A)/(4*sigma))^(1/4) ~ 255 K"""
    return (S0*(1.0-A)/(4.0*sigma))**0.25

def greenhouse_effect(T_surface, T_eff):
    """Delta_T = T_surface - T_eff ~ 33 K for Earth"""
    return T_surface - T_eff

def radiative_forcing_CO2(C, C0=280.0, alpha=5.35):
    """Delta_F = alpha*ln(C/C0) [W/m2]"""
    return alpha*np.log(C/C0)

def climate_sensitivity(Delta_F, lam=0.8):
    """Delta_T = lam*Delta_F"""
    return lam*Delta_F

def adiabatic_lapse_rate_dry(g=G, cp=1004.0):
    """Gamma_d = g/cp ~ 9.8 K/km"""
    return g/cp

def potential_temperature(T, P, P0=100000.0, R=287.0, cp=1004.0):
    """theta = T*(P0/P)^(R/cp)"""
    return T*(P0/P)**(R/cp)

def coriolis_parameter(lat, Omega=7.292115e-5):
    """f = 2*Omega*sin(lat)"""
    return 2.0*Omega*np.sin(lat)

def hadley_cell_width(Delta_theta=30.0, H=15e3, theta0=300.0):
    """Approx Hadley cell extent."""
    Omega=7.292e-5; a=6371e3
    return np.sqrt(G*H*Delta_theta/(Omega**2*a**2*theta0))

def solar_constant_variation(eccentricity, S0=S0):
    """Milankovitch cycles modulation."""
    return S0/(1.0-eccentricity**2)**0.5

```
