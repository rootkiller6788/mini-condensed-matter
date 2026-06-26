# 二维材料

> MIT 8.511 / Geim & Novoselov / Katsnelson

```python

HBAR = 1.054571817e-34; M_E = 9.1093837e-31; E_CHARGE = 1.602176634e-19

def graphene_dirac_dispersion(kx, ky, v_F=1e6, hbar=HBAR):
    """E = +-hbar*v_F*sqrt(kx^2+ky^2) (massless Dirac)"""
    return hbar*v_F*np.sqrt(kx**2+ky**2)

def graphene_density_of_states(E, v_F=1e6, hbar=HBAR):
    """g(E) = 2*|E|/(pi*(hbar*v_F)^2)"""
    return 2.0*abs(E)/(np.pi*(hbar*v_F)**2)

def bilayer_graphene_gap(Delta, U):
    """Electric-field tunable band gap in bilayer."""
    return Delta

def transition_metal_dichalcogenide_gap(MoS2_Eg=1.8):
    """MoS2 monolayer band gap ~ 1.8 eV"""
    return MoS2_Eg

def hexagonal_boron_nitride_gap(hBN_Eg=5.9):
    """hBN band gap ~ 5.9 eV"""
    return hBN_Eg

def moire_superlattice_theta(theta, a=2.46e-10):
    """Moire wavelength: lambda_m = a/(2*sin(theta/2))"""
    return a/(2.0*np.sin(theta/2.0))

def magic_angle_tBG(theta_magic=1.1):
    """Magic angle ~ 1.1 degree for flat bands in twisted bilayer graphene"""
    return theta_magic

def valley_polarization_valleytronics(tau_z=1.0):
    """Valley index tau = +-1 for K/K'"""
    return tau_z

```
