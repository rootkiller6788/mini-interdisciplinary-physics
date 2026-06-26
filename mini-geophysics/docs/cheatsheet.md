# 地球物理

> MIT / Turcotte & Schubert / Stacey

```python

G_N = 6.67430e-11; R_E = 6371e3; M_E = 5.972e24

def bouguer_anomaly(Delta_rho, h, G=G_N):
    """Delta_g = 2*pi*G*Delta_rho*h"""
    return 2.0*np.pi*G*Delta_rho*h

def seismic_velocities(K, mu, rho):
    """V_P = sqrt((K+4*mu/3)/rho), V_S = sqrt(mu/rho)"""
    return np.sqrt((K+4.0*mu/3.0)/rho), np.sqrt(mu/rho)

def heat_flow_fourier(k, dT_dz):
    """q = -k*dT/dz"""
    return -k*dT_dz

def isostasy_airy_root(H, rho_c=2800.0, rho_m=3300.0):
    """h_root = rho_c*H/(rho_m-rho_c)"""
    return rho_c*H/(rho_m-rho_c)

def gutenberg_richter(M, a=4.0, b=1.0):
    """log10(N) = a - b*M"""
    return a - b*M

def moment_magnitude(M0, mu=3e10):
    """M_w = (2/3)*log10(M0) - 6.07"""
    return 2.0/3.0*np.log10(M0) - 6.07

def plate_spreading_rate(L, t_years):
    """v = L/(2*t) for symmetric spreading"""
    return L/(2.0*t_years*365.25*24*3600)

def geothermal_gradient(q, k=2.5):
    """dT/dz = q/k"""
    return q/k

def geomagnetic_dipole(B0=3e-5, r=R_E, theta=0.0):
    """B_r = -2*B0*(R_E/r)^3*cos(theta)"""
    return -2.0*B0*(R_E/r)**3*np.cos(theta)

```
