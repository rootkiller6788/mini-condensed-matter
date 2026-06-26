# 自旋电子学

> MIT 8.511 / Zutic / Chappert

```python

MU_B = 9.274009994e-24; E_CHARGE = 1.602176634e-19

def spin_torque_LLG_equation(dm_dt, m, H_eff, alpha, tau_STT):
    """dm/dt = -gamma*m×H_eff + alpha*m×dm/dt + tau_STT"""
    return None

def spin_transfer_torque(tau_STT, J, P, m_fixed, m_free):
    """tau_STT ~ (h_bar*P*J/(2*e*M_s*t))*m×(m×m_fixed)"""
    return None

def giant_magnetoresistance_R(R_P, R_AP):
    """GMR = (R_AP - R_P)/R_P"""
    return (R_AP-R_P)/R_P

def tunnel_magnetoresistance_TMR(P1, P2):
    """TMR = 2*P1*P2/(1-P1*P2) (Julliere model)"""
    return 2.0*P1*P2/(1.0-P1*P2)

def spin_hall_angle(theta_SH, sigma_SH, sigma):
    """theta_SH = sigma_SH/sigma"""
    return sigma_SH/sigma

def rashba_spin_orbit_coupling(alpha_R, k, sigma):
    """H_R = alpha_R*(sigma×k)·z_hat"""
    return alpha_R*(sigma[0]*k[1] - sigma[1]*k[0])

def dzyaloshinskii_moriya_interaction(D, S1, S2):
    """H_DM = D·(S1×S2)"""
    return np.dot(D, np.cross(S1, S2))

def magnetic_skyrmion_size(A_ex, DMI, K_u):
    """Skyrmion radius for given exchange, DMI, anisotropy"""
    return np.sqrt(A_ex/K_u)

```
