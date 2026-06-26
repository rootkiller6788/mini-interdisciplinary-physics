# 医学物理

> AAPM / Cherry / Bushberg

```python

def xray_attenuation(I0, mu, x):
    """I = I0*exp(-mu*x)"""
    return I0*np.exp(-mu*x)

def half_value_layer(mu):
    """HVL = ln(2)/mu"""
    return np.log(2.0)/mu

def larmor_frequency(gamma_bar=42.58e6, B0=1.5):
    """omega0 = gamma_bar*B0 [Hz/T for H]"""
    return gamma_bar*B0

def hounsfield_unit(mu, mu_water=0.183):
    """HU = 1000*(mu - mu_water)/mu_water"""
    return 1000.0*(mu - mu_water)/mu_water

def absorbed_dose(E, m):
    """D = E/m [Gy]"""
    return E/m

def bragg_peak_depth(E_MeV, rho=1.0):
    """R ~ a*E^p cm (a=0.0022, p=1.77)"""
    return 0.0022*E_MeV**1.77/rho

def ultrasound_axial_resolution(c, tau):
    """delta_z = c*tau/2"""
    return c*tau/2.0

def radiation_LET_to_quality(LET):
    """Q(LET) conversion for radiation protection"""
    if LET < 10: return 1.0
    return 0.32*LET - 2.2

def mri_slice_selection_thickness(Delta_omega, G_z, gamma_bar=42.58e6):
    """Delta_z = Delta_omega/(gamma_bar*G_z)"""
    return Delta_omega/(gamma_bar*G_z)

```
