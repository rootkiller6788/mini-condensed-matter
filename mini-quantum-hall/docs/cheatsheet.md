# 量子霍尔效应

> MIT 8.511 / Prange & Girvin / Jain

```python

E_CHARGE = 1.602176634e-19; H_PLANCK = 6.62607015e-34

def quantum_hall_conductance(nu, e=E_CHARGE, h=H_PLANCK):
    """sigma_xy = nu*e^2/h"""
    return nu*e**2/h

def von_klitzing_constant(e=E_CHARGE, h=H_PLANCK):
    """R_K = h/e^2 = 25812.807 Ohm"""
    return h/e**2

def landau_level_energy(n, B, m=9.109e-31, e=E_CHARGE, hbar=1.054571817e-34):
    """E_n = hbar*omega_c*(n+1/2) + g*mu_B*B*s_z"""
    return hbar*e*B/m*(n+0.5)

def filling_factor(n_2D, B, e=E_CHARGE, h=H_PLANCK):
    """nu = n_2D*h/(e*B)"""
    return n_2D*h/(e*B)

def laughlin_wavefunction(z_i, m=3):
    """psi_m = prod_{i<j}(z_i-z_j)^m*exp(-sum|z_i|^2/(4*l_B^2))"""
    return None

def composite_fermion_CF(nu, p):
    """nu = p/(2p+1) -> nu_CF = p (Jain sequence)"""
    return p/(2.0*p+1.0)

def fractional_charge_quasiparticle(e_star, nu=1.0/3.0):
    """e* = nu*e for Laughlin states"""
    return nu*E_CHARGE

def edge_state_chirality(n_edge, direction='downstream'):
    """Chiral Luttinger liquid at QH edge."""
    return n_edge

def chern_simons_effective_action(k, a, da):
    """S_CS = (k/(4*pi))*integral(a^da)"""
    return None

```
