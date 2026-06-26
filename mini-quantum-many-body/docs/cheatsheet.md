# 量子多体理论

> MIT 8.511 / Mahan / Fetter & Walecka

```python

HBAR = 1.054571817e-34

def green_function_retarded(G_R, omega, H):
    """G_R(omega) = 1/(omega - H + i*eta)"""
    return 1.0/(omega - H + 1j*1e-3)

def dyson_equation(G, G0, Sigma):
    """G = G0 + G0*Sigma*G -> G^{-1} = G0^{-1} - Sigma"""
    return 1.0/(1.0/G0 - Sigma)

def self_energy_GW(Sigma, G, W):
    """Sigma = i*G*W (GW approximation)"""
    return 1j*G*W

def random_phase_approximation(chi, chi0, v):
    """chi = chi0/(1 - v*chi0) (RPA)"""
    return chi0/(1.0 - v*chi0)

def lindhard_function_dielectric(epsilon_q, omega, v_q, chi0):
    """epsilon(q,omega) = 1 - v(q)*chi0(q,omega)"""
    return 1.0 - v_q*chi0

def matsubara_frequency(omega_n, n, beta):
    """omega_n = (2*n)*pi/beta (bosonic), (2*n+1)*pi/beta (fermionic)"""
    return (2.0*n+1.0)*np.pi/beta

def wick_theorem_many_body(T_contraction):
    """T(A*B) = :AB: + contraction(A,B)"""
    return None

def hartree_fock_equations(F, C, S, epsilon):
    """F*C = epsilon*S*C"""
    return None

```
