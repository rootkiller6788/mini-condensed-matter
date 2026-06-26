/**
 * @file hamiltonians.c
 * @brief Model Hamiltonians: Hubbard, BCS, electron gas, Heisenberg
 *
 * Knowledge points:
 *   L4: Hubbard model (canonical model of correlated electrons)
 *   L6: BCS gap equation and critical temperature
 *   L6: Electron gas correlation energy (Wigner interpolation)
 *   L4: Heisenberg chain (Bethe ansatz ground state)
 *   L8: Anderson impurity model (Kondo physics)
 */

#include "hamiltonians.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L4: Hubbard model
 * ================================================================ */

double hubbard_dispersion_1d(double k, double t, double a) {
    /* eps_k = -2*t*cos(k*a) */
    return -2.0 * t * cos(k * a);
}

double hubbard_dispersion_2d(double kx, double ky, double t, double a) {
    /* eps_k = -2*t*(cos(kx*a) + cos(ky*a)) */
    return -2.0 * t * (cos(kx * a) + cos(ky * a));
}

double hubbard_mott_critical_U(double t, int z) {
    /* U_c ? W = 2 * z * t
     * For half-filled Hubbard model, Mott transition at U_c ? bandwidth.
     * DMFT gives U_c ? 1.2 * W for 2D square lattice.
     */
    if (t <= 0.0 || z <= 0) return 0.0;
    double W = 2.0 * (double)z * t;
    return W; /* 1.0 * W as simplest estimate */
}

/* ================================================================
 * L6: BCS theory
 * ================================================================ */

double bcs_gap_equation(double N0, double V, double omegaD, double T,
                         double Delta_init, double tol, int max_iter) {
    /* Solve the BCS gap equation self-consistently:
     *
     * 1 = |V| * N(0) * int_{-omegaD}^{omegaD} d eps  tanh(E/2kT) / (2E)
     *
     * where E = sqrt(eps^2 + Delta^2).
     *
     * Iterative scheme:
     *   Delta_{new} = |V| * N(0) * Delta * int tanh(E/2kT) / E  deps
     */
    if (N0 <= 0.0 || V >= 0.0 || omegaD <= 0.0 || T < 0.0) return 0.0;

    double V_abs = fabs(V);
    double Delta = (Delta_init > 0.0) ? Delta_init : omegaD;

    /* Discretize energy integral */
    const int N_int = 200;
    double deps = 2.0 * omegaD / (double)(N_int - 1);

    for (int iter = 0; iter < max_iter; iter++) {
        double integral = 0.0;
        for (int i = 0; i < N_int; i++) {
            double eps = -omegaD + (double)i * deps;
            double E = sqrt(eps * eps + Delta * Delta);
            double tanh_arg;
            if (T > 0.0) {
                tanh_arg = tanh(E / (2.0 * T));
            } else {
                tanh_arg = 1.0; /* T=0 limit: tanh(infinity) = 1 */
            }
            integral += tanh_arg / E;
        }
        integral *= deps;

        double Delta_new = V_abs * N0 * Delta * integral;

        /* Check for self-consistency: 1 = V_abs * N0 * integral */
        double rhs = V_abs * N0 * integral;
        if (fabs(rhs - 1.0) < tol) {
            return Delta; /* converged */
        }

        if (Delta_new <= 0.0) {
            /* No solution at this temperature */
            return 0.0;
        }

        /* Update with damping */
        Delta = 0.5 * Delta + 0.5 * Delta_new;
    }

    /* Check if the converged result satisfies the gap equation */
    double integral = 0.0;
    for (int i = 0; i < N_int; i++) {
        double eps = -omegaD + (double)i * deps;
        double E = sqrt(eps * eps + Delta * Delta);
        double tanh_arg = (T > 0.0) ? tanh(E / (2.0 * T)) : 1.0;
        integral += tanh_arg / E;
    }
    integral *= deps;
    double rhs = V_abs * N0 * integral;

    if (fabs(rhs - 1.0) < 10.0 * tol && Delta > 0.0) {
        return Delta;
    }
    return 0.0;
}

double bcs_critical_temperature(double N0, double V, double omegaD) {
    /* BCS Tc: k_B * T_c ? 1.13 * hbar * omega_D * exp(-1/(|V|*N0))
     *
     * Using kB = hbar = 1 for simplicity.
     */
    if (N0 <= 0.0 || V >= 0.0 || omegaD <= 0.0) return 0.0;
    double V_abs = fabs(V);
    double lambda = V_abs * N0; /* dimensionless coupling */
    if (lambda <= 0.0) return 0.0;
    return 1.13 * omegaD * exp(-1.0 / lambda);
}

double bcs_gap_zero_temperature(double N0, double V, double omegaD) {
    /* Delta(T=0) = 2 * omegaD * exp(-1/(|V|*N0)) */
    if (N0 <= 0.0 || V >= 0.0 || omegaD <= 0.0) return 0.0;
    double V_abs = fabs(V);
    double lambda = V_abs * N0;
    if (lambda <= 0.0) return 0.0;
    return 2.0 * omegaD * exp(-1.0 / lambda);
}

double bcs_condensation_energy(double N0, double Delta0) {
    /* E_cond = -(1/2) * N(0) * Delta(0)^2 */
    return -0.5 * N0 * Delta0 * Delta0;
}

/* ================================================================
 * L6: Electron gas correlation energy
 * ================================================================ */

double electron_gas_correlation_energy(double rs) {
    /* Correlation energy per particle for 3D electron gas.
     *
     * Perdew-Zunger parametrization of Ceperley-Alder QMC data:
     *
     * If rs < 1: epsilon_c = A*ln(rs) + B + C*rs*ln(rs) + D*rs (RPA limit)
     * If rs >= 1: epsilon_c = gamma / (1 + beta1*sqrt(rs) + beta2*rs)
     *
     * Reference: Perdew & Zunger (1981), PRB 23, 5048.
     */
    if (rs <= 0.0) return 0.0;

    if (rs < 1.0) {
        /* High-density limit (RPA) */
        double A = 0.031091;
        double B = -0.046644;
        double C = 0.00419;
        double D = -0.00983;
        return A * log(rs) + B + C * rs * log(rs) + D * rs;
    } else {
        /* Low-density limit */
        double gamma = -0.1423;
        double beta1 = 1.0529;
        double beta2 = 0.3334;
        double denom = 1.0 + beta1 * sqrt(rs) + beta2 * rs;
        return gamma / denom;
    }
}

/* ================================================================
 * L8: Anderson impurity model
 * ================================================================ */

double anderson_hybridization_flat(double omega, double Gamma, double D) {
    /* Delta(omega) = Gamma * Theta(D - |omega|) */
    if (fabs(omega) < D) return Gamma;
    return 0.0;
}

double kondo_temperature_anderson(double U, double Gamma, double D) {
    /* Kondo temperature from Schrieffer-Wolff transformation:
     *
     * T_K ? D * sqrt(2*Gamma*U/pi) * exp(-pi*U/(8*Gamma))
     *
     * Valid in the Kondo regime: Gamma << |epsilon_d|, |epsilon_d + U|.
     * Reference: Haldane (1978), PRL 40, 416.
     */
    if (U <= 0.0 || Gamma <= 0.0 || D <= 0.0) return 0.0;

    double exponent = -M_PI * U / (8.0 * Gamma);
    /* Prevent underflow */
    if (exponent < -50.0) return 0.0;

    double prefactor = sqrt(2.0 * Gamma * U / M_PI);
    return D * prefactor * exp(exponent);
}

/* ================================================================
 * L4: Heisenberg chain
 * ================================================================ */

double heisenberg_chain_ground_state_energy(size_t N, double J) {
    /* Ground state energy per site for S=1/2 AFM Heisenberg chain
     * from Bethe ansatz (Bethe, 1931):
     *
     * E0/N = J * (1/4 - ln 2) ? -0.443147 * J
     *
     * For ferromagnetic (J < 0): E0/N = J/4 (all spins aligned).
     */
    if (N == 0) return 0.0;

    double e0_per_site;
    if (J > 0.0) {
        /* Antiferromagnetic */
        e0_per_site = J * (0.25 - log(2.0));
    } else {
        /* Ferromagnetic: ground state is fully polarized */
        e0_per_site = J * (-0.25); /* each bond contributes -J/4 */
    }

    return e0_per_site * (double)N;
}

/* ================================================================
 * L4: Hubbard Hamiltonian ? sparse matrix construction
 * ================================================================ */

int hubbard_hamiltonian_sparse(const hubbard_params_t* p,
    size_t* N_basis, int** H_row, int** H_col, double** H_val, size_t* n_nz) {
    /* Construct the sparse Hubbard Hamiltonian for ED.
     *
     * For N_sites sites with spin-1/2, the basis size is 4^{N_sites}
     * (each site: empty, up, down, double).
     *
     * For small systems (N_sites <= 4), we build the full matrix.
     * For larger systems, this is infeasible and we return an error.
     */
    if (!p || !N_basis || !H_row || !H_col || !H_val || !n_nz) return -1;
    if (p->N_sites > 6) return -1; /* basis too large */

    /* Compute basis size: 4^{N_sites} */
    size_t dim = 1;
    for (size_t i = 0; i < p->N_sites; i++) {
        dim *= 4;
    }
    *N_basis = dim;

    /* Estimate non-zeros: each state connects to itself + N_sites*2 hoppings */
    size_t est_nnz = dim * (1 + p->N_sites * 2 * p->N_spins);
    if (est_nnz > 10000000) return -1; /* too large */

    int* row = calloc(est_nnz, sizeof(int));
    int* col = calloc(est_nnz, sizeof(int));
    double* val = calloc(est_nnz, sizeof(double));
    if (!row || !col || !val) {
        free(row); free(col); free(val);
        return -1;
    }

    size_t nnz = 0;

    /* Iterate over all basis states */
    for (size_t si = 0; si < dim; si++) {
        /* Decode state si: each site has 2 bits */
        /* Diagonal: U * n_{i,up} * n_{i,down} - mu * n_i */
        double diag = 0.0;
        for (size_t site = 0; site < p->N_sites; site++) {
            int occ = (int)((si >> (2 * site)) & 0x3);
            int n_up = occ & 1;
            int n_dn = (occ >> 1) & 1;
            diag += p->U * n_up * n_dn;
            diag -= p->mu * (n_up + n_dn);
        }
        row[nnz] = (int)si;
        col[nnz] = (int)si;
        val[nnz] = diag;
        nnz++;

        /* Hopping terms: -t * c^?_{i,sigma} c_{j,sigma}
         * 1D chain with nearest-neighbor hopping */
        for (size_t site = 0; site < p->N_sites; site++) {
            size_t next = (site + 1) % p->N_sites;
            if (!p->periodic && next == 0) continue;

            for (int spin = 0; spin < (int)p->N_spins; spin++) {
                int bit_shift = spin; /* 0 for up, 1 for down */
                int mask_i = 1 << bit_shift;
                int mask_j = mask_i;

                int occ_me = (int)((si >> (2 * site)) & 0x3);
                int occ_nb = (int)((si >> (2 * next)) & 0x3);
                int n_i = (occ_me >> bit_shift) & 1;
                int n_j = (occ_nb >> bit_shift) & 1;

                if (n_i == 1 && n_j == 0) {
                    /* Hop from i to j */
                    size_t sj = si;
                    sj &= ~((size_t)mask_i << (2 * site));
                    sj |= ((size_t)mask_j << (2 * next));
                    /* Compute fermion sign */
                    int nsgn = 0;
                    for (size_t s = 0; s < site; s++) {
                        nsgn += __builtin_popcount((int)((si >> (2*s)) & 0x3));
                    }
                    if (spin == 1) nsgn += (occ_me & 1); /* up already counted */
                    double sign = (nsgn % 2 == 0) ? 1.0 : -1.0;

                    if (nnz < est_nnz) {
                        row[nnz] = (int)sj;
                        col[nnz] = (int)si;
                        val[nnz] = -p->t * sign;
                        nnz++;
                    }
                }
                if (n_i == 0 && n_j == 1) {
                    /* Hop from j to i (hermitian conjugate) */
                    size_t sj = si;
                    sj |= ((size_t)mask_i << (2 * site));
                    sj &= ~((size_t)mask_j << (2 * next));
                    int nsgn = 0;
                    for (size_t s = 0; s < site; s++) {
                        nsgn += __builtin_popcount((int)((si >> (2*s)) & 0x3));
                    }
                    if (spin == 1) nsgn += (occ_me & 1);
                    double sign = (nsgn % 2 == 0) ? 1.0 : -1.0;

                    if (nnz < est_nnz) {
                        row[nnz] = (int)sj;
                        col[nnz] = (int)si;
                        val[nnz] = -p->t * sign;
                        nnz++;
                    }
                }
            }
        }
    }

    *H_row = row;
    *H_col = col;
    *H_val = val;
    *n_nz = nnz;
    return 0;
}

void hubbard_sparse_free(int* H_row, int* H_col, double* H_val) {
    free(H_row);
    free(H_col);
    free(H_val);
}
