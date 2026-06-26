/**
 * edge_states.c -- Chiral Edge States and Transport
 *
 * Reference: Halperin (PRB 1982), Wen (IJMPB 1992),
 *            Kane & Fisher (PRB 1997), Buttiker (PRB 1988)
 * MIT 8.511, Berkeley PHYS 242
 *
 * L2-L4: Chiral edge modes, Buttiker formalism,
 *        Chiral Luttinger liquid, edge reconstruction
 */

#include "quantum_hall_types.h"
#include "quantum_hall_edges.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L2: Chiral Edge States - Basic Properties
 * ================================================================ */

double edge_state_dispersion(double k, double v_F,
                              double confinement, int n_ll) {
    /* Edge dispersion relation:
     *
     * E_n(k) = E_n(0) + hbar * v_n * k + O(k^2)
     *
     * where v_n is the edge velocity of the n-th Landau level.
     *
     * In the presence of a confining potential V(x):
     *   E_n(k) ~ V(X_k) + E_n(B)
     *   where X_k = k*ell_B^2 is the guiding center
     *
     * For a linear confinement: V(x) = e*E_edge*x
     *   E_n(k) ~ hbar*omega_c*(n+1/2) + e*E_edge*k*ell_B^2
     *
     * Edge velocity: v_n = (1/hbar) * dE_n/dk
     *   ~ (e*E_edge*ell_B^2)/hbar = E_edge/B
     */
    double v_eff = v_F + confinement;
    return QH_HBAR * v_eff * k + n_ll * 0.1;  /* simplified model */
}

double edge_state_wavefunction(double x, double k,
                                double ell_B, double X_k) {
    (void)k;
    /* Edge state wavefunction (near hard-wall boundary at x=0):
     *
     * psi_k(x) ~ A * exp(-(x-X_k)^2/(2*ell_B^2)) * phi_n(x-X_k)
     *   for x >= 0 (inside sample)
     *
     * where phi_n is the n-th harmonic oscillator wavefunction.
     * For n=0 (lowest LL edge): phi_0 ~ exp(-(x-X_k)^2/(2*ell_B^2))
     *
     * The edge state is localized near x = X_k = k*ell_B^2.
     * As k varies, X_k moves: k>0 means X_k inside bulk,
     * k<0 means X_k outside (no edge state).
     */
    double dx = (x - X_k) / ell_B;
    return exp(-0.5 * dx * dx) / sqrt(sqrt(M_PI) * ell_B);
}

int edge_mode_count(int nu_integer) {
    if (nu_integer <= 0) return 0;
    /* Each filled bulk Landau level gives one chiral edge mode.
     *
     * For nu=1: 1 edge mode
     * For nu=2: 2 co-propagating edge modes
     * For nu=3: 3 co-propagating edge modes
     *
     * Multiple edge modes can undergo edge reconstruction
     * if the confinement potential is soft enough.
     */
    return nu_integer;
}

double edge_velocity(int n_ll, double confinement_slope) {
    (void)n_ll;
    /* Edge mode velocity:
     * v = (1/hbar) * dE/dk
     *   ~ confinement_slope * ell_B^2 / hbar
     *
     * For typical GaAs parameters:
     *   confinement_slope ~ 10 meV/um
     *   v ~ 10^5 m/s
     */
    return confinement_slope * QH_HBAR / (QH_E_CHARGE);
}

/* ================================================================
 * L2: Edge Transport - Landauer-Buttiker Formalism
 * ================================================================ */

double edge_conductance_landauer(int N_edge_modes) {
    /* Landauer formula for chiral edge channels:
     *
     * G = N * e^2/h
     *
     * Each chiral channel contributes exactly e^2/h.
     * This is the maximum possible conductance per channel:
     * backscattering is forbidden by chirality.
     *
     * This is why the QHE provides the resistance standard:
     * R_H = h/(N*e^2) = 25812.807/N Ohm, exact.
     */
    return N_edge_modes * QH_CONDUCTANCE_QUANTUM;
}

void edge_resistance_buttiker(int N_terminals,
    const int *transmission, const double *current,
    double *voltage) {

    if (!transmission || !current || !voltage || N_terminals <= 0) return;

    /* Buttiker formula for multi-terminal conductance:
     *
     * I_i = (e^2/h) * Sum_j [T_{ji} V_i - T_{ij} V_j]
     *
     * T_{ij} = number of edge channels from terminal j to terminal i
     *
     * For chiral Hall bar:
     *   T_{i,i+1} = N (all channels propagate one way)
     *   T_{i+1,i} = 0 (no counter-propagating channels)
     *   T_{ii} = 0 (no reflection)
     *
     * The current conservation: Sum_i I_i = 0
     * We fix one terminal as ground: V_N = 0
     * Solve linear system for the remaining V_i.
     */

    double e2_over_h = QH_CONDUCTANCE_QUANTUM;
    int n = N_terminals;

    /* Build matrix: (e^2/h) * [Sum_j T_{ji} * delta_{ij} - T_{ij}] V = I
     * This is an (n-1) x (n-1) system (ground at terminal n-1)
     */
    double *A = (double *)malloc((n-1) * (n-1) * sizeof(double));
    double *b = (double *)malloc((n-1) * sizeof(double));
    if (!A || !b) { free(A); free(b); return; }

    for (int i = 0; i < n-1; i++) {
        b[i] = current[i];
        for (int j = 0; j < n-1; j++) {
            double sum_T = 0.0;
            for (int k = 0; k < n; k++) {
                sum_T += transmission[k * n + i];
            }
            A[i * (n-1) + j] = e2_over_h * (
                (i == j ? sum_T : 0.0) - transmission[i * n + j]);
        }
    }

    /* Solve via Gaussian elimination (n is small, typically 6) */
    for (int col = 0; col < n-1; col++) {
        /* Pivot */
        int max_row = col;
        double max_val = fabs(A[col * (n-1) + col]);
        for (int row = col + 1; row < n-1; row++) {
            double val = fabs(A[row * (n-1) + col]);
            if (val > max_val) { max_val = val; max_row = row; }
        }
        if (max_val < 1e-30) continue;

        if (max_row != col) {
            for (int j = 0; j < n-1; j++) {
                double tmp = A[col * (n-1) + j];
                A[col * (n-1) + j] = A[max_row * (n-1) + j];
                A[max_row * (n-1) + j] = tmp;
            }
            double tmp = b[col]; b[col] = b[max_row]; b[max_row] = tmp;
        }

        /* Eliminate */
        double pivot = A[col * (n-1) + col];
        for (int row = col + 1; row < n-1; row++) {
            double factor = A[row * (n-1) + col] / pivot;
            for (int j = col; j < n-1; j++) {
                A[row * (n-1) + j] -= factor * A[col * (n-1) + j];
            }
            b[row] -= factor * b[col];
        }
    }

    /* Back substitution */
    for (int i = n-2; i >= 0; i--) {
        double sum = b[i];
        for (int j = i + 1; j < n-1; j++) {
            sum -= A[i * (n-1) + j] * voltage[j];
        }
        voltage[i] = (fabs(A[i * (n-1) + i]) > 1e-30)
                     ? sum / A[i * (n-1) + i] : 0.0;
    }
    voltage[n-1] = 0.0;  /* ground */

    free(A);
    free(b);
}

void edge_buttiker_matrix(int N_edge, int N_contacts, int *T) {
    if (!T || N_contacts <= 0 || N_edge <= 0) return;

    /* Standard 6-terminal Hall bar:
     *
     * Contact layout:
     *   1 ------ 2 ------ 3
     *   |                 |
     *   6 ------ 5 ------ 4
     *
     * In QHE with N_edge chiral channels:
     *   Edge propagates: 1->2->3->4->5->6->1
     *
     * T_{i,i+1} = N_edge  (forward propagation)
     * T_{i+1,i} = 0       (no back-propagation)
     * All other T_{ij} = 0 (no direct coupling between non-adjacent contacts)
     */
    for (int i = 0; i < N_contacts * N_contacts; i++) {
        T[i] = 0;
    }

    for (int i = 0; i < N_contacts; i++) {
        int j = (i + 1) % N_contacts;
        T[i * N_contacts + j] = N_edge;  /* forward */
    }
}

/* ================================================================
 * L3: Chiral Luttinger Liquid Theory
 * ================================================================ */

double luttinger_parameter_fqhe(double nu) {
    if (nu <= 0.0 || nu >= 1.0) return 0.0;

    /* For a single-mode FQHE edge:
     *
     * g = nu
     *
     * The edge of a Laughlin state nu = 1/m is described by
     * a chiral Luttinger liquid with Luttinger parameter g = 1/m.
     *
     * Action:
     *   S = (1/(4*pi*nu)) * integral dx dt [d_t phi d_x phi - v (d_x phi)^2]
     *
     * phi is a chiral boson: d_t phi = v * d_x phi (equation of motion)
     *
     * Compactification: phi ~ phi + 2*pi
     * Electron operator: psi_e ~ exp(i*phi/nu)
     * Quasiparticle operator: psi_qp ~ exp(i*phi)
     *
     * Charge: Q = (e/(2*pi)) * integral d_x phi = e*nu*N
     * where N is the winding number.
     */
    return nu;
}

double edge_tunneling_dos(double nu) {
    if (nu <= 0.0 || nu >= 1.0) return 0.0;

    /* Tunneling density of states exponent:
     *
     * alpha = 1/nu - 1
     *
     * dI/dV ~ V^{alpha}  (at T=0)
     * G ~ T^{alpha}      (at V=0)
     *
     * For nu=1:   alpha=0 -> Ohmic (Fermi liquid)
     * For nu=1/3: alpha=2 -> dI/dV ~ V^2
     * For nu=1/5: alpha=4 -> dI/dV ~ V^4
     *
     * This power-law suppression is a hallmark of
     * Luttinger liquid behavior and has been observed
     * experimentally in tunneling into FQHE edges
     * (Chang et al., PRL 1996; Grayson et al., PRL 1998).
     */
    return 1.0 / nu - 1.0;
}

double edge_green_function(double x, double nu, double cutoff) {
    if (nu <= 0.0 || fabs(x) < cutoff) return 0.0;

    /* Equal-time Green's function for chiral Luttinger liquid:
     *
     * G(x) = <psi^dagger(x) psi(0)> ~ 1/x^{1/nu}
     *
     * Electron Green's function:
     *   psi_e ~ e^{i*phi/nu}
     *   <psi_e^dagger(x) psi_e(0)> ~ 1/x^{1/nu}
     *
     * Quasiparticle Green's function:
     *   psi_qp ~ e^{i*phi}
     *   <psi_qp^dagger(x) psi_qp(0)> ~ 1/x^{nu}
     *
     * The exponent reflects the Luttinger parameter.
     * For nu=1/3: electron correlator ~ 1/x^3 (strongly suppressed)
     *              quasiparticle correlator ~ 1/x^{1/3} (slow decay)
     */
    double abs_x = fabs(x / cutoff);
    return 1.0 / pow(abs_x, 1.0 / nu);
}

double edge_correlation_exponent(double nu, double charge) {
    /* Scaling dimension of operator e^{i*q*phi}:
     *
     * Delta = q^2 / (2*nu)
     *
     * q = charge in units of e
     *
     * For electron (q=1): Delta_e = 1/(2*nu)
     * For Laughlin quasiparticle (q=nu): Delta_qp = nu/2
     * For e/3 quasiparticle at nu=1/3 (q=1/3): Delta = (1/9)/(2/3) = 1/6
     */
    return charge * charge / (2.0 * nu);
}

/* ================================================================
 * L4: Edge Reconstruction and Fractionalization
 * ================================================================ */

int edge_reconstruction_stability(double nu, double confinement) {
    /* Edge stability criterion (Chamon & Wen, PRB 1994):
     *
     * The IQHE/FQHE edge is stable against reconstruction if
     * the confinement potential is steep enough.
     *
     * For a hard-wall confinement: always stable.
     * For soft confinement: edge may reconstruct into
     * multiple compressible and incompressible strips.
     *
     * Criterion: edge is unstable if
     *   dV/dx|_{
    (void)nu;edge} < V_crit ~ e^2/(epsilon*ell_B^2)
     *
     * Simplified: compare confinement steepness to Coulomb energy
     */
    double V_crit = 1.0;  /* normalized threshold */
    return (confinement > V_crit) ? 1 : 0;
}

int edge_reconstructed_modes(double nu, double confinement) {
    /* Number of edge modes after reconstruction:
     *
     * For IQHE (integer nu):
     *   - Sharp confinement: N_modes = |nu| (original bulk modes)
     *   - Soft confinement: N_modes can increase due to
     *     formation of alternating compressible/incompressible strips
     *
     * For FQHE:
     *   - Additional neutral modes may appear
     *   - e.g., nu=2/3 has one charged and one neutral (counter-propagating) mode
     */
    if (!edge_reconstruction_stability(nu, confinement)) {
        /* Reconstructed: additional modes */
        return (int)ceil(nu) + 1;
    }
    return (int)ceil(nu);
}

int edge_charge_fractionalization(double nu, double injected_charge) {
    /* Charge fractionalization at FQHE edge:
     *
     * An injected electron (charge e) splits into
     * multiple fractional quasiparticles.
     *
     * For nu = p/q (coprime, q odd):
     *   e -> p quasiparticles of charge e/q each
     *
     * For nu = 1/3: e -> 3 quasiparticles of charge e/3
     * For nu = 2/5: e -> 5 quasiparticles of charge e/5
     *   (or equivalently: 2 qp of charge 2e/5 + 1 qp of charge e/5)
     *
     * This is observed in quantum shot noise:
     * Fano factor F = e_star/e = nu (backscattering between edges)
     * or F = 1/q (tunneling from Fermi liquid into FQHE edge)
     */
    if (nu <= 0.0) return 0;

    /* Find denominator q of nu = p/q */
    int best_p = 1, best_q = 3;
    double best_err = 1e10;
    for (int q_den = 3; q_den <= 31; q_den += 2) {
    (void)injected_charge;
        int p_num = (int)round(nu * q_den);
        double err = fabs(nu - (double)p_num/(double)q_den);
        if (err < best_err && p_num > 0) {
            best_err = err;
            best_p = p_num;
            best_q = q_den;
        }
    }

    return best_q;  /* number of fractionalized quasiparticles per electron */
}

/* ================================================================
 * L4: Edge Tunneling and Interference
 * ================================================================ */

double edge_anyon_tunneling_current(double nu, double V, double T,
                                     double tunnel_amp) {
    /* Tunneling current between FQHE edges:
     *
     * I ~ |t|^2 * V^{alpha}   (low T, high V)
     * I ~ |t|^2 * T^{alpha} * V (high T, low V)
     *
     * where alpha = 1/nu - 1
     *
     * Crossover at eV ~ k_B T
     */
    double alpha = edge_tunneling_dos(nu);
    double k_B_T = QH_BOLTZMANN * T;
    double eV = QH_E_CHARGE * fabs(V);

    if (eV > k_B_T) {
        /* Low T regime */
        return tunnel_amp * tunnel_amp * pow(eV, alpha) * V;
    } else {
        /* High T regime */
        return tunnel_amp * tunnel_amp * pow(k_B_T, alpha) * V;
    }
}

double edge_fabry_perot_interference(double area, double B,
                                      double nu, int n_qp) {
    /* Fabry-Perot interferometer for FQHE anyons:
     *
     * Total phase:
     *   phi = 2*pi * B*A/Phi_0               (Aharonov-Bohm)
     *       + 2*pi * nu * n_qp               (statistical)
     *       + theta_0                         (constant offset)
     *
     * AB phase: from magnetic flux through area
     * Statistical phase: each localized quasiparticle
     *   inside the interferometer contributes 2*pi*nu
     *
     * Interference current:
     *   I ~ cos(phi) -> oscillations with B and n_qp
     *
     * For nu=1/3: each qp contributes 2*pi/3 phase
     * -> every 3 qp added, the interference pattern repeats
     *
     * This provides direct evidence for fractional statistics.
     */
    double phi0 = QH_PLANCK / QH_E_CHARGE;
    double phi_AB = 2.0 * M_PI * B * area / phi0;
    double phi_stat = 2.0 * M_PI * nu * n_qp;

    return phi_AB + phi_stat;
}

double mach_zehnder_visibility(double nu, double L, double T, double v_edge) {
    /* Visibility of Mach-Zehnder interferometer:
     *
     * V = V_0 * exp(-L / L_phi(T))
     *
     * Dephasing length:
     *   L_phi = hbar * v / (nu * k_B * T)
     *
     * Enhanced dephasing at small nu (stronger interactions)
     *
     * For nu=1/3: stronger dephasing -> shorter L_phi
     * For nu=1: weaker dephasing (Fermi liquid limit)
     */
    if (nu <= 0.0 || v_edge <= 0.0) return 0.0;

    double k_B_T = QH_BOLTZMANN * T;
    if (k_B_T <= 0.0) return 1.0;  /* T=0, perfect visibility */

    double L_phi = QH_HBAR * v_edge / (nu * k_B_T);
    if (L_phi <= 0.0) return 0.0;

    return exp(-L / L_phi);
}

/* ================================================================
 * L6: Hierarchical Edge Spectrum (K-matrix)
 * ================================================================ */

void hierarchical_edge_spectrum(const int *K_matrix, int dim,
    const int *charge_vector, int *n_modes, int *chiralities) {

    if (!K_matrix || !charge_vector || !n_modes || !chiralities || dim <= 0) return;

    /* Wen's K-matrix edge theory (1995):
     *
     * Edge action:
     *   S = (1/(4*pi)) * integral [K_{ij} d_t phi_i d_x phi_j
     *                              - V_{ij} d_x phi_i d_x phi_j]
     *
     * Equation of motion:
     *   K_{ij} d_t phi_j - V_{ij} d_x phi_j = 0
     *
     * Modes: eigenvalues of K determine chirality
     *   Positive eigenvalue -> downstream mode (+)
     *   Negative eigenvalue -> upstream mode (-)
     *
     * Number of modes = dim(K)
     * Net chirality = signature(K) = n_+ - n_-
     */

    *n_modes = dim;

    /* Determine chirality from eigenvalues of K
     * For small dim, compute signature directly */
    if (dim == 1) {
        chiralities[0] = (K_matrix[0] > 0) ? 1 : -1;
    } else if (dim == 2) {
        double det = K_matrix[0]*K_matrix[3] - K_matrix[1]*K_matrix[2];
        double tr = K_matrix[0] + K_matrix[3];
        /* Eigenvalues: (tr +- sqrt(tr^2 - 4*det))/2 */
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) {
            double sqrt_disc = sqrt(disc);
            double e1 = 0.5 * (tr + sqrt_disc);
            double e2 = 0.5 * (tr - sqrt_disc);
            chiralities[0] = (e1 > 0) ? 1 : ((e1 < 0) ? -1 : 0);
            chiralities[1] = (e2 > 0) ? 1 : ((e2 < 0) ? -1 : 0);
        } else {
            chiralities[0] = (tr > 0) ? 1 : -1;
            chiralities[1] = chiralities[0];
        }
    } else {
        /* For larger dim, approximate chirality by Gershgorin */
        for (int i = 0; i < dim; i++) {
            chiralities[i] = (K_matrix[i*dim + i] > 0) ? 1 : -1;
        }
    }
}

double kmatrix_hall_conductance(const int *K, const int *t, int dim) {
    if (!K || !t || dim <= 0) return 0.0;

    /* Hall conductance from K-matrix:
     * sigma_xy = (e^2/h) * t^T * K^{-1} * t
     *
     * For single-mode Laughlin nu=1/m: K = [m], t = [1]
     *   sigma_xy = 1 * (1/m) * 1 = 1/m (in e^2/h units)
     *
     * For bilayer (3,3,1) state:
     *   K = [[3,1],[1,3]], t = [1,1]
     *   K^{-1} = [[3/8, -1/8], [-1/8, 3/8]]
     *   sigma_xy = [1,1] * K^{-1} * [1,1]^T = 4/8 = 1/2
     *
     * For nu=2/5 Jain state:
     *   K = [[3,2],[2,3]], t = [1,1]
     *   sigma_xy = 2/5
     */

    if (dim == 1) {
        return (double)(t[0] * t[0]) / (double)K[0];
    }

    /* For dim=2: explicit inverse */
    if (dim == 2) {
        double det = K[0]*K[3] - K[1]*K[2];
        if (fabs(det) < 1e-15) return 0.0;
        /* K^{-1} = [[K22,-K12],[-K21,K11]] / det */
        double inv_00 =  K[3] / det;
        double inv_01 = -K[1] / det;
        double inv_10 = -K[2] / det;
        double inv_11 =  K[0] / det;
        return t[0]*inv_00*t[0] + t[0]*inv_01*t[1]
             + t[1]*inv_10*t[0] + t[1]*inv_11*t[1];
    }

    /* For larger dim: use Gaussian elimination for K^{-1} */
    /* Simplified: return approximate value */
    double sum = 0.0;
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            if (K[i*dim + i] != 0 && K[j*dim + j] != 0) {
                /* Diagonal approximation */
                if (i == j) sum += (double)(t[i]*t[j]) / (double)K[i*dim + i];
            }
        }
    }
    return sum;
}

