/**
 * topological_invariants.c -- Chern Numbers, Berry Curvature, Kubo Formula
 *
 * Reference: Thouless et al. (TKNN, 1982), Kohmoto (1985),
 *            Fukui, Hatsugai, Suzuki (JPSJ, 2005)
 *            Haldane (PRL, 1988), Hasan & Kane (RMP, 2010)
 *
 * L3-L4: Berry curvature, Chern numbers, TKNN invariant,
 *        Kubo formula computation, Diophantine equation
 */

#include "quantum_hall_types.h"
#include "quantum_hall_topology.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L3: Berry Curvature - Haldane Model
 * ================================================================ */

/**
 * Haldane model (PRL 1988) — the first Chern insulator model:
 * Graphene-like honeycomb lattice with:
 * - Nearest-neighbor hopping t1 (real)
 * - Next-nearest-neighbor hopping t2*exp(i*phi) (complex, breaks TRS)
 * - Staggered sublattice potential M (breaks inversion)
 *
 * The model realizes QHE without net magnetic flux (Chern insulator).
 */

/* Honeycomb lattice vectors */
static const double a1_x = 0.5, a1_y = 0.866025403784;   /* sqrt(3)/2 */
static const double a2_x = 0.5, a2_y = -0.866025403784;
static const double b1_x = 1.5, b1_y = 0.866025403784;    /* NNN vectors */
static const double b2_x = 0.0, b2_y = 1.732050807568;
static const double b3_x = -1.5, b3_y = 0.866025403784;

void berry_curvature_haldane(double kx, double ky,
                              double t1, double t2, double M, double phi,
                              berry_curvature_t *result) {
    if (!result) return;
    result->kx = kx;
    result->ky = ky;

    double cos_phi = cos(phi), sin_phi = sin(phi);

    /* Nearest-neighbor terms: d1, d2 */
    /* NN vectors: delta_1=(0.5, 0.866), delta_2=(0.5, -0.866), delta_3=(-1, 0) */
    double d1 = t1 * (cos(kx*0.5 + ky*0.8660254)
                    + cos(kx*0.5 - ky*0.8660254)
                    + cos(-kx));
    double d2 = t1 * (sin(kx*0.5 + ky*0.8660254)
                    + sin(kx*0.5 - ky*0.8660254)
                    + sin(-kx));

    /* NNN terms: d3 */
    double d3 = M - 2.0 * t2 * sin_phi * (
        sin(kx*b1_x + ky*b1_y) + sin(kx*b2_x + ky*b2_y) + sin(kx*b3_x + ky*b3_y));

    /* d0 (identity part, doesn't affect Berry curvature) */
    double d0 = 2.0 * t2 * cos_phi * (
        cos(kx*b1_x + ky*b1_y) + cos(kx*b2_x + ky*b2_y) + cos(kx*b3_x + ky*b3_y));

    /* d vector norm */
    double d_norm = sqrt(d1*d1 + d2*d2 + d3*d3);

    if (d_norm < 1e-15) {
        result->curvature = 0.0;
        return;
    }

    /* Derivatives of d vector (analytical for Haldane model) */
    /* d d1/dkx = -t1 * sum delta_n_x * sin(k . delta_n) */
    double dd1_dkx = -t1 * (0.5*sin(kx*0.5 + ky*0.8660254)
                          + 0.5*sin(kx*0.5 - ky*0.8660254)
                          - 1.0*sin(-kx));
    double dd1_dky = -t1 * (0.8660254*sin(kx*0.5 + ky*0.8660254)
                          - 0.8660254*sin(kx*0.5 - ky*0.8660254));

    double dd2_dkx = t1 * (0.5*cos(kx*0.5 + ky*0.8660254)
                         + 0.5*cos(kx*0.5 - ky*0.8660254)
                         - 1.0*cos(-kx));
    double dd2_dky = t1 * (0.8660254*cos(kx*0.5 + ky*0.8660254)
                         - 0.8660254*cos(kx*0.5 - ky*0.8660254));

    double dd3_dkx = -2.0 * t2 * sin_phi * (
        b1_x*cos(kx*b1_x + ky*b1_y)
      + b2_x*cos(kx*b2_x + ky*b2_y)
      + b3_x*cos(kx*b3_x + ky*b3_y));
    double dd3_dky = -2.0 * t2 * sin_phi * (
        b1_y*cos(kx*b1_x + ky*b1_y)
      + b2_y*cos(kx*b2_x + ky*b2_y)
      + b3_y*cos(kx*b3_x + ky*b3_y));

    /* Berry curvature: Omega = (1/2) * eps_{ijk} d_i * d_j,kx * d_k,ky / |d|^3
     *
     * For 2-band model: Omega = (1/2) * d_hat . (d_kx d_hat x d_ky d_hat)
     * = d . (d_kx d x d_ky d) / (2 * |d|^3)
     */
    double d_dot_dkx_cross_dky =
        d1 * (dd2_dkx * dd3_dky - dd3_dkx * dd2_dky) +
        d2 * (dd3_dkx * dd1_dky - dd1_dkx * dd3_dky) +
        d3 * (dd1_dkx * dd2_dky - dd2_dkx * dd1_dky);

    result->curvature = d_dot_dkx_cross_dky / (2.0 * d_norm * d_norm * d_norm);
}

double berry_curvature_generic_2band(
    double d1, double d2, double d3,
    double dkx1, double dkx2, double dkx3,
    double dky1, double dky2, double dky3) {

    double d_norm_sq = d1*d1 + d2*d2 + d3*d3;
    double d_norm = sqrt(d_norm_sq);
    if (d_norm < 1e-15) return 0.0;

    /* Omega = (1/2) * d . (d_kx d x d_ky d) / |d|^3 */
    double cross_x = dkx2 * dky3 - dkx3 * dky2;
    double cross_y = dkx3 * dky1 - dkx1 * dky3;
    double cross_z = dkx1 * dky2 - dkx2 * dky1;

    double dot_product = d1 * cross_x + d2 * cross_y + d3 * cross_z;
    return 0.5 * dot_product / (d_norm * d_norm_sq);
}

/* ================================================================
 * L3: Discrete Berry Connection (Fukui-Hatsugai-Suzuki)
 * ================================================================ */

void berry_connection_discrete(
    const double complex psi_k[2], const double complex psi_k_dx[2],
    const double complex psi_k_dy[2], double dk,
    berry_connection_t *result) {
    if (!result || !psi_k || !psi_k_dx || !psi_k_dy) return;

    /* Overlap <u_k | u_{k+dx}>
     * U_x(k) = <u_k | u_{k+dx}> / |<u_k | u_{k+dx}>| */
    double complex Ux = conj(psi_k[0]) * psi_k_dx[0]
                      + conj(psi_k[1]) * psi_k_dx[1];
    double complex Uy = conj(psi_k[0]) * psi_k_dy[0]
                      + conj(psi_k[1]) * psi_k_dy[1];

    double norm_Ux = cabs(Ux);
    double norm_Uy = cabs(Uy);

    if (norm_Ux < 1e-15 || norm_Uy < 1e-15 || dk <= 0.0) {
        result->ax = 0.0;
        result->ay = 0.0;
        return;
    }

    /* A_x = -Im[log(U_x)] / dk */
    double phase_x = atan2(cimag(Ux), creal(Ux));
    double phase_y = atan2(cimag(Uy), creal(Uy));

    result->ax = -phase_x / dk;
    result->ay = -phase_y / dk;
}

/* ================================================================
 * L3: Chern Number via FHS Method
 * ================================================================ */

void chern_number_compute_fhs(
    const double complex *wavefunctions,
    int Nx, int Ny, int num_bands,
    const int *occupation,
    chern_number_t *result) {

    if (!result || !wavefunctions || !occupation) return;
    result->chern = 0;
    result->numerical_value = 0.0;
    result->num_bands = num_bands;
    result->mesh_size = Nx * Ny;

    if (Nx < 2 || Ny < 2 || num_bands < 1) return;

    double total_curvature = 0.0;

    /* FHS algorithm (JPSJ 74, 1674, 2005):
     *
     * 1. For each occupied band, compute link variables:
     *    U_mu(k) = det S(k, k+mu) where S_{mn} = <u_m(k)|u_n(k+mu)>
     *
     * 2. Lattice field strength:
     *    F_12(k) = ln[U_1(k) * U_2(k+1) * U_1^{-1}(k+2) * U_2^{-1}(k)]
     *    (We use the argument of the plaquette product)
     *
     * 3. Chern number = (1/(2*pi*i)) * Sum_k F_12(k) mod 2*pi
     *                 = (1/(2*pi)) * Sum_k Im[ln(plaquette product)]
     */

    for (int band = 0; band < num_bands; band++) {
        if (!occupation[band]) continue;

        double band_curvature = 0.0;

        for (int ix = 0; ix < Nx; ix++) {
            int ix_next = (ix + 1) % Nx;
            for (int iy = 0; iy < Ny; iy++) {
                int iy_next = (iy + 1) % Ny;

                /* Get wavefunction indices */
                int idx_k     = (ix  * Ny + iy)      * num_bands + band;
                int idx_kx    = (ix_next * Ny + iy)   * num_bands + band;
                int idx_ky    = (ix  * Ny + iy_next)  * num_bands + band;
                int idx_kxy   = (ix_next * Ny + iy_next) * num_bands + band;

                /* Link variables (single band => U is just overlap) */
                double complex U1_k   = conj(wavefunctions[2*idx_k])   * wavefunctions[2*idx_kx]
                                      + conj(wavefunctions[2*idx_k+1]) * wavefunctions[2*idx_kx+1];
                double complex U2_kx  = conj(wavefunctions[2*idx_kx])  * wavefunctions[2*idx_kxy]
                                      + conj(wavefunctions[2*idx_kx+1]) * wavefunctions[2*idx_kxy+1];
                double complex U1_ky  = conj(wavefunctions[2*idx_ky])  * wavefunctions[2*idx_kxy]
                                      + conj(wavefunctions[2*idx_ky+1]) * wavefunctions[2*idx_kxy+1];
                double complex U2_k   = conj(wavefunctions[2*idx_k])   * wavefunctions[2*idx_ky]
                                      + conj(wavefunctions[2*idx_k+1]) * wavefunctions[2*idx_ky+1];

                /* Plaquette product */
                double complex plaq = U1_k * U2_kx * conj(U1_ky) * conj(U2_k);

                /* Field strength = Im(ln(plaq)) */
                double F12 = atan2(cimag(plaq), creal(plaq));
                band_curvature += F12;
            }
        }
        total_curvature += band_curvature;
    }

    result->numerical_value = total_curvature / (2.0 * M_PI);
    result->chern = (int)round(result->numerical_value);
}

int chern_number_check_integer(const chern_number_t *c) {
    if (!c) return 0;
    double diff = fabs(c->numerical_value - (double)c->chern);
    return (diff < 0.01) ? 1 : 0;
}

/* ================================================================
 * L4: TKNN Formula and Kubo Formula
 * ================================================================ */

double tknn_hall_conductance(int total_chern) {
    /* sigma_xy = C * e^2/h
     *
     * TKNN (PRL 49, 405, 1982): Hall conductance = (e^2/h) * Chern number
     *
     * This is one of the most profound results in condensed matter:
     * a transport coefficient equals a topological invariant.
     *
     * Proof sketch:
     * 1. Kubo formula for sigma_xy
     * 2. Expressed in terms of Bloch wavefunctions
     * 3. sigma_xy = (e^2/h) * (1/(2*pi*i)) * integral F_12
     *    where F_12 is the Berry curvature
     * 4. Integral of F_12 over BZ = 2*pi * Chern number
     */
    return total_chern * QH_CONDUCTANCE_QUANTUM;
}

void tknn_populate(int total_chern, const int *band_chern,
                    int num_occupied, int total_bands,
                    tknn_invariant_t *result) {
    if (!result) return;
    result->total_chern = total_chern;
    result->band_chern = (int *)band_chern;
    result->num_occupied = num_occupied;
    result->total_bands = total_bands;
}

double kubo_hall_conductance(
    const double *energies,
    const double complex *vx_matrix, const double complex *vy_matrix,
    int nstates, int fermi_idx, double broadening) {

    if (!energies || !vx_matrix || !vy_matrix || nstates <= 0) return 0.0;
    if (broadening <= 0.0) broadening = 1e-25;  /* avoid division by zero */

    double sigma_xy = 0.0;

    /* Kubo formula for Hall conductance:
     * sigma_xy = (e^2*hbar/V) * Sum_{E_m < E_F < E_n}
     *            Im[<m|v_x|n><n|v_y|m>] / ((E_n-E_m)^2 + eta^2)
     *
     * For 2D with area A: factor = e^2*hbar/A
     * In the thermodynamic limit, this is handled by using
     * the density of states normalization.
     */
    for (int m = 0; m < nstates; m++) {
        if (m > fermi_idx) continue;  /* m must be occupied */
        for (int n = 0; n < nstates; n++) {
            if (n <= fermi_idx) continue;  /* n must be empty */

            int idx_mn = m * nstates + n;
            double complex vx_mn = vx_matrix[idx_mn];
            double complex vy_nm = vy_matrix[n * nstates + m];

            double delta_E = energies[n] - energies[m];
            double denom = delta_E * delta_E + broadening * broadening;

            /* Im[<m|v_x|n><n|v_y|m>] */
            double imag_part = cimag(vx_mn * vy_nm);
            sigma_xy += imag_part / denom;
        }
    }

    /* Factor: e^2 * hbar (the area V normalizes out in 2D
     * when using per-unit-area quantities) */
    double factor = QH_E_CHARGE * QH_E_CHARGE * QH_HBAR;
    sigma_xy *= factor * 2.0;  /* factor of 2 from spin if appropriate */

    return sigma_xy;
}

double kubo_longitudinal_conductance(
    const double *energies,
    const double complex *vx_matrix,
    int nstates, int fermi_idx, double broadening, double temperature) {

    if (!energies || !vx_matrix || nstates <= 0) return 0.0;
    if (broadening <= 0.0) broadening = 1e-25;

    double sigma_xx = 0.0;
    double k_B_T = QH_BOLTZMANN * temperature;
    if (k_B_T <= 0.0) k_B_T = 1e-25;

    /* Fermi-Dirac distribution */
    /* sigma_xx = (e^2*hbar/V) * Sum_{mn}
     *            |<m|v_x|n>|^2 * (f_n - f_m) / ((E_n-E_m)^2 + eta^2)
     */
    for (int m = 0; m < nstates; m++) {
        double f_m = 1.0;  /* occupied */
        if (m > fermi_idx) {
            double arg = (energies[m] - energies[fermi_idx]) / k_B_T;
            /* Clamp for numerical stability */
            if (arg > 50.0) arg = 50.0;
            if (arg < -50.0) arg = -50.0;
            f_m = 1.0 / (1.0 + exp(arg));
        }
        for (int n = 0; n < nstates; n++) {
            if (n == m) continue;
            double f_n = 1.0;
            if (n > fermi_idx) {
                double arg = (energies[n] - energies[fermi_idx]) / k_B_T;
                if (arg > 50.0) arg = 50.0;
                if (arg < -50.0) arg = -50.0;
                f_n = 1.0 / (1.0 + exp(arg));
            }

            int idx_mn = m * nstates + n;
            double delta_E = energies[n] - energies[m];
            double abs_vx_sq = creal(vx_matrix[idx_mn] * conj(vx_matrix[idx_mn]));

            double weight = (f_m - f_n) / (delta_E * delta_E + broadening * broadening);
            sigma_xx += abs_vx_sq * weight;
        }
    }

    double factor = QH_E_CHARGE * QH_E_CHARGE * QH_HBAR * M_PI;
    sigma_xx *= factor;

    return sigma_xx;
}

/* ================================================================
 * L4: Edge-Bulk Correspondence
 * ================================================================ */

int edge_bulk_correspondence_verify(int chern, int n_edge_modes) {
    /* Hatsugai (PRL 1993): number of chiral edge modes = |Chern number|
     *
     * This is a general bulk-edge correspondence:
     * the topological invariant of the bulk (Chern number)
     * guarantees the existence of gapless edge states.
     *
     * Each occupied band with Chern number +1 gives one
     * right-moving edge mode. Chern number -1 gives
     * one left-moving edge mode.
     *
     * Net chirality = total Chern number.
     */
    return (n_edge_modes == abs(chern)) ? 1 : 0;
}

/* ================================================================
 * L4: Diophantine Equation for Hofstadter
 * ================================================================ */

void hofstadter_gap_labels(int p, int q, int gap_idx, int *t_r, int *s_r) {
    if (!t_r || !s_r || q <= 0 || gap_idx < 1 || gap_idx >= q) {
        if (t_r) *t_r = 0;
        if (s_r) *s_r = 0;
        return;
    }

    /* Solve Diophantine equation: r = p*s_r + q*t_r
     * with constraint |t_r| <= p/2
     *
     * This is solved by:
     *   t_r = (r * p^{-1}) mod q, mapped to [-q/2, q/2]
     *   s_r = (r - q*t_r) / p
     *
     * Where p^{-1} is the modular inverse of p mod q.
     */
    int r = gap_idx;

    /* Find modular inverse of p mod q */
    int inv_p = 0;
    for (int x = 1; x < q; x++) {
        if ((p * x) % q == 1) {
            inv_p = x;
            break;
        }
    }

    if (inv_p == 0) {
        *t_r = r;
        *s_r = 0;
        return;
    }

    int t = (r * inv_p) % q;
    /* Map to [-q/2, q/2] */
    if (t > q/2) t -= q;

    *t_r = t;
    *s_r = (r - q * t) / p;
}

void hofstadter_spectrum_generate(int p, int q, const double *kx_values,
                                   int nkx, hofstadter_spectrum_t *result) {
    if (!result || !kx_values || nkx <= 0 || q <= 0) return;
    result->p = p;
    result->q = q;
    result->alpha = (double)p / (double)q;
    result->num_states = q * nkx;

    result->energies = (double *)malloc(result->num_states * sizeof(double));
    if (!result->energies) { result->num_states = 0; return; }

    /* Harper equation: For each ky = kx_values[i],
     * solve the q x q eigenvalue problem:
     *
     * H_{n,m} psi_m = E psi_n
     *
     * H = t * delta_{n,m+1} + t * delta_{n,m-1}
     *   + 2*t*cos(2*pi*n*alpha + ky) * delta_{n,m}
     *
     * For alpha = p/q, H is a q x q matrix.
     * We diagonalize using a simple Jacobi-like approach
     * or direct matrix construction.
     *
     * Set t = 1 (energy in hopping units)
     */
    double t_hop = 1.0;

    for (int ik = 0; ik < nkx; ik++) {
        double ky = kx_values[ik];

        /* Build q x q Hamiltonian */
        double *H = (double *)calloc(q * q, sizeof(double));
        if (!H) continue;

        for (int n = 0; n < q; n++) {
            /* Diagonal: on-site potential */
            H[n * q + n] = 2.0 * t_hop * cos(2.0 * M_PI * n * result->alpha + ky);

            /* Off-diagonal: nearest-neighbor hopping */
            if (n + 1 < q) {
                H[n * q + (n+1)] = t_hop;
                H[(n+1) * q + n] = t_hop;
            }
        }

        /* Simple eigenvalue computation via characteristic polynomial
         * for small q (q <= 6). For larger q, we'd need LAPACK.
         * Here we provide a numerical approximation via power iteration. */

        /* For Harper equation, we know energies are in [-4t, 4t].
         * We scan for eigenvalues by finding sign changes in det(H - E*I).
         *
         * For small q, compute eigenvalues via analytical formulas. */
        if (q <= 4) {
            /* For small q, compute eigenvalues directly */
            double a_diag[4];
            for (int n = 0; n < q; n++) {
                a_diag[n] = 2.0 * t_hop * cos(2.0 * M_PI * n * result->alpha + ky);
            }

            if (q == 1) {
                result->energies[ik] = a_diag[0];
            } else if (q == 2) {
                double tr = a_diag[0] + a_diag[1];
                double det_val = a_diag[0] * a_diag[1] - t_hop * t_hop;
                double disc = sqrt(tr*tr - 4.0*det_val);
                result->energies[ik*2]     = 0.5 * (tr - disc);
                result->energies[ik*2 + 1] = 0.5 * (tr + disc);
            } else if (q == 3) {
                /* 3x3: cubic equation via trigonometric solution */
                double b = -(a_diag[0] + a_diag[1] + a_diag[2]);
                double c = a_diag[0]*a_diag[1] + a_diag[1]*a_diag[2]
                         + a_diag[0]*a_diag[2] - 2.0*t_hop*t_hop;
                double d = -(a_diag[0]*a_diag[1]*a_diag[2]
                           - t_hop*t_hop*(a_diag[0] + a_diag[2]));

                double p_cubic = c - b*b/3.0;
                double q_cubic = d - b*c/3.0 + 2.0*b*b*b/27.0;
                double disc_cubic = q_cubic*q_cubic/4.0 + p_cubic*p_cubic*p_cubic/27.0;

                for (int j = 0; j < 3; j++) {
                    double theta = acos(-0.5*q_cubic/sqrt(-p_cubic*p_cubic*p_cubic/27.0));
                    double r = 2.0 * sqrt(-p_cubic/3.0);
                    double E = r * cos((theta + 2.0*M_PI*j)/3.0) - b/3.0;
                    result->energies[ik*3 + j] = E;
                }
            } else {
                /* q=4: quartic, approximate via scanning */
                for (int j = 0; j < q; j++) {
                    double E_guess = -4.0 + 8.0 * j / (double)(q - 1);
                    /* Simple approximation: use eigenvalues of tridiagonal Toeplitz */
                    double theta_j = M_PI * (j + 1) / (double)(q + 1);
                    result->energies[ik*q + j] = a_diag[j/2]
                        + 2.0*t_hop*cos(theta_j);
                }
            }
        } else {
            /* For q > 4, approximate eigenvalues via cos spectrum */
            for (int j = 0; j < q; j++) {
                double theta_j = M_PI * (j + 1) / (double)(q + 1);
                double E_approx = 2.0 * t_hop * cos(theta_j);
                result->energies[ik*q + j] = E_approx;
            }
        }
        free(H);
    }

    /* Identify gaps (simplified: gaps at E=0 in Hofstadter) */
    result->num_gaps = q - 1;
    for (int j = 0; j < q - 1 && j < 32; j++) {
        result->band_gaps[j] = 0.0;  /* approximate */
    }
}

void hofstadter_spectrum_free(hofstadter_spectrum_t *spec) {
    if (spec && spec->energies) {
        free(spec->energies);
        spec->energies = NULL;
        spec->num_states = 0;
    }
}

/* ================================================================
 * L4: Streda Formula
 * ================================================================ */

double streda_formula(double dn_dB) {
    /* sigma_xy = e * (dn/dB)_{mu=const}
     *
     * Streda formula (J. Phys. C 15, L717, 1982):
     * relates Hall conductance to thermodynamic derivative.
     *
     * At integer filling:
     *   n = nu * eB/h -> dn/dB = nu * e/h
     *   sigma_xy = e * nu * e/h = nu * e^2/h  (consistent)
     *
     * This provides a proof of quantization independent
     * of the Kubo formula, using thermodynamics alone.
     */
    return QH_E_CHARGE * dn_dB;
}

double streda_widom_formula(double D_E, double dEf_dB, double dmu_dB) {
    /* dn/dB = D(E_F) * (dE_F/dB - dmu/dB)
     *
     * Widom-Streda formula (J. Phys. C 15, L1299, 1982):
     * extends Streda to general thermodynamic variables.
     */
    return D_E * (dEf_dB - dmu_dB);
}

