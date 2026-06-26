# 强关联电子

> MIT 8.511 / Anderson / Imada

```python

def hubbard_model_hamiltonian(t, U, n_hop=1):
    """H = -t*sum(c_i_dag*c_j + h.c.) + U*sum(n_i_up*n_i_down)"""
    return {'hopping': t, 'interaction': U}

def mott_insulator_criterion(U, W):
    """Mott transition when U/W > 1 (U > bandwidth)"""
    return U/W

def heisenberg_model(J, S_i, S_j):
    """H = J*sum(S_i·S_j) (t-J model from Hubbard at large U)"""
    return J*np.dot(S_i, S_j)

def t_J_model_hamiltonian(t, J, P_G):
    """H = -t*sum(P_G*c_i_dag*c_j*P_G) + J*sum(S_i·S_j - n_i*n_j/4)"""
    return {'t':t, 'J':J}

def rvb_state_wavefunction(psi_bonds):
    """Resonating valence bond state (Anderson 1987)"""
    return None

def dmft_self_consistency(G_loc, G_imp):
    """Dynamical Mean Field Theory: G_loc = G_imp"""
    return abs(G_loc - G_imp) < 1e-6

def heavy_fermion_coherence_temperature(T_coh, T_K):
    """T_coh ~ T_K (Kondo temperature)"""
    return T_K

def luttinger_liquid_parameter(K, g):
    """K < 1 attractive, K > 1 repulsive"""
    return K

def charge_density_wave_order_parameter(Delta_CDW, rho):
    """rho(x) = rho_0 + Delta*cos(Q*x+phi)"""
    return None

```
