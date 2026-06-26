# 量子计算硬件

> MIT 8.511 / Devoret & Schoelkopf / DiVincenzo

```python

HBAR = 1.054571817e-34; E_CHARGE = 1.602176634e-19; K_B = 1.380649e-23

def transmon_qubit_anharmonicity(E_J, E_C):
    """alpha = -E_C (anharmonicity for transmon)"""
    return -E_C

def josephson_energy(E_J, I_c, Phi_0=2.067833848e-15):
    """E_J = Phi_0*I_c/(2*pi)"""
    return Phi_0*I_c/(2.0*np.pi)

def cooper_pair_box_charging_energy(E_C, e=E_CHARGE, C=1e-15):
    """E_C = (2*e)^2/(2*C)"""
    return (2.0*e)**2/(2.0*C)

def qubit_relaxation_time_T1(Q, omega_01):
    """T1 = Q/omega_01"""
    return Q/omega_01

def qubit_dephasing_time_T2(T1, T_phi):
    """1/T2 = 1/(2*T1) + 1/T_phi"""
    return 1.0/(1.0/(2.0*T1) + 1.0/T_phi)

def di_vincenzo_criteria():
    """5+2 criteria for quantum computing: scalable,initialize,long coherence,
    universal gates, readout, and 2 for communication"""
    return 7

def surface_code_threshold(p_th=0.01):
    """Fault-tolerant threshold ~ 1% for surface code"""
    return p_th

def rabi_frequency(Omega_R, d, E_field, hbar=HBAR):
    """Omega_R = d*E/hbar"""
    return d*E_field/hbar

def cavity_qed_coupling(g, d, E_vac, hbar=HBAR):
    """g = d*E_vac/hbar (vacuum Rabi coupling)"""
    return d*E_vac/hbar

```
