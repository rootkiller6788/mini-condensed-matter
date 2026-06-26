/**
 * @file bench_diagonalization.c
 * @brief Performance benchmark: Lanczos diagonalization scaling with Hilbert space size
 *
 * Measures:
 *   - Matrix-vector product throughput
 *   - Lanczos iteration time vs Krylov dimension
 *   - Green's function continued-fraction evaluation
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
#include <time.h>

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

static void bench_matvec(const double* x, double* y, void* ctx) {
    sparse_matrix_t* H = (sparse_matrix_t*)ctx;
    memset(y, 0, H->N * sizeof(double));
    for (size_t k = 0; k < H->nnz; k++) {
        y[H->row[k]] += H->val[k] * x[H->col[k]];
    }
}

static double get_time_sec(void) {
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Lanczos Diagonalization Benchmarks ===\n\n");

    hubbard_params_t p;
    p.N_sites = 4;  /* max feasible for ED bench */
    p.N_spins = 2;
    p.t = 1.0;
    p.mu = 0.0;
    p.periodic = true;

    /* Benchmark over scanning U */
    double U_vals[] = {0.0, 2.0, 8.0};
    int n_U = sizeof(U_vals) / sizeof(U_vals[0]);

    for (int iu = 0; iu < n_U; iu++) {
        p.U = U_vals[iu];
        size_t N_basis;
        int *H_row = NULL, *H_col = NULL;
        double *H_val = NULL;
        size_t nnz;

        int ret = hubbard_hamiltonian_sparse(&p, &N_basis, &H_row, &H_col, &H_val, &nnz);
        if (ret != 0) continue;

        sparse_matrix_t* H = sparse_matrix_alloc(N_basis, nnz);
        for (size_t k = 0; k < nnz; k++) {
            H->row[k] = H_row[k]; H->col[k] = H_col[k]; H->val[k] = H_val[k];
        }
        hubbard_sparse_free(H_row, H_col, H_val);

        /* Matvec benchmark */
        double* x = calloc(N_basis, sizeof(double));
        double* y = calloc(N_basis, sizeof(double));
        for (size_t i = 0; i < N_basis; i++) x[i] = 1.0;

        double t0 = get_time_sec();
        for (int iter = 0; iter < 1000; iter++) {
            bench_matvec(x, y, H);
        }
        double matvec_us = (get_time_sec() - t0) * 1e6 / 1000.0;
        printf("U=%.1f, N=%zu, nnz=%zu: matvec = %.2f ?s\n",
               p.U, N_basis, nnz, matvec_us);

        /* Lanczos benchmark */
        size_t n_krylov = N_basis < 100 ? N_basis : 100;
        krylov_basis_t* kb = krylov_basis_alloc(N_basis, n_krylov);
        t0 = get_time_sec();
        lanczos_iteration(bench_matvec, H, N_basis, n_krylov, NULL, kb);
        double lanczos_ms = (get_time_sec() - t0) * 1e3;
        printf("  Lanczos(%zu vectors): %.3f ms\n", n_krylov, lanczos_ms);

        /* Green's function evaluation bench */
        double* alpha = kb->alpha;
        double* beta2 = calloc(n_krylov - 1, sizeof(double));
        for (size_t j = 0; j < n_krylov - 1; j++) {
            beta2[j] = kb->beta[j] * kb->beta[j];
        }

        t0 = get_time_sec();
        for (int i = 0; i < 10000; i++) {
            double omega = -5.0 + 10.0 * i / 10000.0;
            continued_fraction_green(alpha, beta2, n_krylov, omega + 0.01 * I);
        }
        double gf_us = (get_time_sec() - t0) * 1e6 / 10000.0;
        printf("  Green function eval: %.2f ?s/call\n\n", gf_us);

        free(beta2);
        free(x); free(y);
        krylov_basis_free(kb);
        sparse_matrix_free(H);
    }

    printf("Bench complete.\n");
    return 0;
}
