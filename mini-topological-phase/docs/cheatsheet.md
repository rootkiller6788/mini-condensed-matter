# 拓扑相

> MIT 8.511 / Bernevig / Hasan & Kane

```python

def chern_number_2band(d_k_vec):
    """C = (1/(2*pi))*integral(F_xy d^2k)"""
    return None

def Z2_topological_invariant(delta_k):
    """nu = 0 trivial, nu = 1 topological (time-reversal invariant)"""
    return 1

def edge_state_spectrum_HgTe(H_eff, k_y):
    """Massless Dirac edge states in quantum spin Hall."""
    return None

def majorana_bound_state_zero_mode(gamma, Delta, mu):
    """Zero energy Majorana at topological superconductor ends."""
    return abs(mu) < 2.0*abs(gamma)

def berry_phase_discrete(phi_1, phi_2):
    """gamma = -Im(ln(<psi(k_1)|psi(k_2)>))"""
    return -np.angle(np.dot(np.conj(phi_1), phi_2))

def axion_insulator_theta(Theta, E, B):
    """L_theta = (Theta*e^2/(2*pi*h))*E·B"""
    return Theta

def topological_band_theory_symmetry_indicator(SI):
    """Symmetry indicators for topological crystalline insulators."""
    return SI

def weyl_semimetal_fermi_arcs(k_z, k_x, v_F=1.0):
    """Fermi arc surface states connecting Weyl points."""
    return None

```
