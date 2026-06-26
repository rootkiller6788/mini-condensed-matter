# 软物质物理

> MIT 8.511 / de Gennes / Jones

```python

K_B = 1.380649e-23

def flory_huggins_free_energy(phi, N, chi, k_B=K_B, T=300.0):
    """F/(k_B*T) = (phi/N)*ln(phi) + ((1-phi)/N)*ln(1-phi) + chi*phi*(1-phi)"""
    return phi*np.log(phi)/N + (1.0-phi)*np.log(1.0-phi)/N + chi*phi*(1.0-phi)

def persistence_length_polymer(L_p, l_b, k_B=K_B, T=300.0):
    """L_p = kappa/(k_B*T) where kappa = bending rigidity"""
    return L_p

def radius_of_gyration(N, a, nu=0.588):
    """R_g = a*N^nu (nu=1/2 ideal, nu=0.588 self-avoiding)"""
    return a*N**nu

def osmotic_pressure_polymer(Pi, phi, N, chi, k_B=K_B, T=300.0):
    """Pi = (k_B*T/v)*(phi/N + phi^2*(1/2-chi) + phi^3/3)"""
    return k_B*T*(phi/N + phi**2*(0.5-chi) + phi**3/3.0)

def worm_like_chain_end_to_end(L, L_p):
    """<R^2> = 2*L_p*L*(1 - L_p/L*(1-exp(-L/L_p)))"""
    return 2.0*L_p*L*(1.0 - L_p/L*(1.0-np.exp(-L/L_p)))

def lcst_temperature(chi, theta):
    """T_theta at chi=1/2 for polymer-solvent"""
    return theta

def depletion_interaction(P, V_overlap, Pi, k_B=K_B, T=300.0):
    """W_dep = Pi*V_overlap (Asakura-Oosawa)"""
    return P*V_overlap

def nematic_order_parameter_S(theta):
    """S = <(3*cos^2(theta)-1)/2>"""
    return 0.5*(3.0*np.mean(np.cos(np.asarray(theta))**2) - 1.0)

```
