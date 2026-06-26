# 超材料物理

> MIT / Pendry / Engheta & Ziolkowski

```python

C_LIGHT = 299792458.0

def negative_index(eps, mu):
    """n = -sqrt(|eps*mu|) if eps<0 and mu<0"""
    if eps < 0 and mu < 0: return -np.sqrt(abs(eps*mu))
    return np.sqrt(eps*mu)

def split_ring_resonance(L, C):
    """omega_0 = 1/sqrt(L*C)"""
    return 1.0/np.sqrt(L*C)

def perfect_lens_condition(eps=-1.0, mu=-1.0):
    """Veselago-Pendry perfect lens."""
    return eps == -1.0 and mu == -1.0

def transformation_optics_cloak(r, R1, R2):
    """Radial coordinate transformation for cylindrical cloak."""
    return R1 + r*(R2-R1)/R2

def generalized_snell(n_i, theta_i, dphi_dx, k0):
    """n_t*sin(theta_t) = n_i*sin(theta_i) + dphi_dx/k0"""
    return None

def maxwell_garnett_eps(eps_h, eps_i, f):
    """Effective medium: (eps_eff-eps_h)/(eps_eff+2*eps_h)=f*(eps_i-eps_h)/(eps_i+2*eps_h)"""
    num = 1.0 + 2.0*f*(eps_i-eps_h)/(eps_i+2.0*eps_h)
    den = 1.0 - f*(eps_i-eps_h)/(eps_i+2.0*eps_h)
    return eps_h*num/den

def chiral_rotation(kappa, d, lambda_wl):
    """theta = pi*kappa*d/lambda"""
    return np.pi*kappa*d/lambda_wl

def metasurface_phase_profile(phi, x, lambda_wl, f):
    """phi(x) = -2*pi/lambda*(sqrt(x^2+f^2)-f) for focusing"""
    return -2.0*np.pi/lambda_wl*(np.sqrt(x**2+f**2)-f)

def hyperbolic_dispersion_type_I(eps_par, eps_perp):
    """Type I: eps_par > 0, eps_perp < 0"""
    return eps_par > 0 and eps_perp < 0

```
