/**
 * @example hubbard_model_ed.c
 * @brief End-to-end: Exact diagonalization of the 1D Hubbard model for
 *        small chains (N_sites ? 6), computing the ground state energy,
 *        double occupancy, and spin correlations.
 *
 * This example demonstrates:
 *   - Building the sparse Hubbard Hamiltonian
 *   - Lanczos diagonalization for ground state
 *   - Computing observables: double occupancy, spin-spin correlation
 *   - Mott transition signature via double occupancy vs U/t
 *
 * Reference: Hubbard (1963), Dagotto (1994)
 *
 * Usage: ./hubbard_model_ed
 */
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/hamiltonians.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "../include/exact_diagonalization.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Matrix-vector product for Hubbard Hamiltonian: y = H * x */
static void hubbard_matvec(const double* x, double* y, void* ctx) {
    sparse_matrix_t* H = (sparse_matrix_t*)ctx;
    memset(y, 0, H->N * sizeof(double));
    for (size_t k = 0; k < H->nnz; k++) {
        int r = H->row[k];
        int c = H->col[k];
        y[r] += H->val[k] * x[c];
    }
}

int main(void) {
    printf("========================================\n");
    printf(" 1D Hubbard Model ? Exact Diagonalization\n");
    printf("========================================\n\n");

    /* Parameters: 4-site chain at half-filling */
    hubbard_params_t p;
    p.N_sites = 4;
    p.N_spins = 2;
    p.t = 1.0;
    p.mu = 0.0;     /* half-filling */
    p.periodic = true;

    /* Scan U/t from weak to strong coupling */
    double U_vals[] = {0.0, 1.0, 2.0, 4.0, 8.0, 16.0};
    int n_U = sizeof(U_vals) / sizeof(U_vals[0]);

    printf("N_sites = %zu, half-filling\n", p.N_sites);
    printf("U/t    E0/N_sites    Double Occupancy    S(?)\n");
    printf("--------------------------------------------\n");

    for (int iu = 0; iu < n_U; iu++) {
        p.U = U_vals[iu];

        /* Build sparse Hamiltonian */
        size_t N_basis;
        int *H_row = NULL, *H_col = NULL;
        double *H_val = NULL;
        size_t nnz;

        int ret = hubbard_hamiltonian_sparse(&p, &N_basis, &H_row, &H_col, &H_val, &nnz);
        if (ret != 0) {
            printf("U/t=%.1f: Hamiltonian too large for ED (N_basis=%zu)\n",
                   p.U/p.t, N_basis);
            continue;
        }

        /* Create sparse matrix structure */
        sparse_matrix_t* H = sparse_matrix_alloc(N_basis, nnz);
        if (!H) { hubbard_sparse_free(H_row, H_col, H_val); continue; }
        for (size_t k = 0; k < nnz; k++) {
            H->row[k] = H_row[k];
            H->col[k] = H_col[k];
            H->val[k] = H_val[k];
        }
        hubbard_sparse_free(H_row, H_col, H_val);

        /* Lanczos: 50 Krylov vectors */
        size_t n_krylov = (N_basis < 50) ? N_basis : 50;
        krylov_basis_t* kb = krylov_basis_alloc(N_basis, n_krylov);
        if (!kb) { sparse_matrix_free(H); continue; }

        ret = lanczos_iteration(hubbard_matvec, H, N_basis, n_krylov, NULL, kb);
        if (ret != 0) { krylov_basis_free(kb); sparse_matrix_free(H); continue; }

        double* psi0 = calloc(N_basis, sizeof(double));
        double E0;
        ret = lanczos_ground_state(kb, &E0, psi0);
        if (ret != 0) {
            free(psi0); krylov_basis_free(kb); sparse_matrix_free(H); continue;
        }

        /* Compute observables: double occupancy d = <n_{i,up} n_{i,down}> */
        double double_occ = 0.0;
        for (size_t si = 0; si < N_basis; si++) {
            double prob = psi0[si] * psi0[si];
            /* Decode the state */
            int occ_site0 = (int)(si & 0x3); /* first site */
            int n_up = occ_site0 & 1;
            int n_dn = (occ_site0 >> 1) & 1;
            double_occ += prob * n_up * n_dn;
        }

        /* Spin structure factor at q=?: S(?) = (1/N) ?_{ij} (-1)^{i-j} <S_i^z S_j^z> */
        /* Simplified: S(?) ? <total staggered magnetization>^2 */
        double S_pi = 0.0;
        for (size_t si = 0; si < N_basis; si++) {
            double prob = psi0[si] * psi0[si];
            double sz_stag = 0.0;
            for (size_t site = 0; site < p.N_sites; site++) {
                int occ = (int)((si >> (2*site)) & 0x3);
                int n_up = occ & 1;
                int n_dn = (occ >> 1) & 1;
                double sz = 0.5 * (n_up - n_dn);
                sz_stag += (site % 2 == 0 ? 1.0 : -1.0) * sz;
            }
            S_pi += prob * sz_stag * sz_stag / p.N_sites;
        }

        printf("%.1f    %.6f      %.6f          %.6f\n",
               p.U/p.t, E0 / p.N_sites, double_occ, S_pi);

        free(psi0);
        krylov_basis_free(kb);
        sparse_matrix_free(H);
    }

    /* Bandwidth for reference */
    double W = fabs(hubbard_dispersion_1d(0.0, p.t, 1.0) - hubbard_dispersion_1d(M_PI, p.t, 1.0));
    double Uc = hubbard_mott_critical_U(p.t, 2);
    printf("\nBandwidth W = %.1f, Uc ? %.1f\n", W, Uc);
    printf("For U < W: metallic; U > W: Mott insulator.\n");

    printf("\nDone.\n");
    return 0;
}
