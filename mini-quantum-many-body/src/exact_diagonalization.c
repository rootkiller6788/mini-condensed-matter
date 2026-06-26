/**
 * @file exact_diagonalization.c
 * @brief Exact diagonalization and Lanczos for quantum many-body systems
 *
 * Knowledge points:
 *   L5: Lanczos algorithm for extreme eigenvalues of sparse matrices
 *   L5: Tridiagonal eigenvalue problem (QL algorithm)
 *   L5: Continued-fraction Green's function from Lanczos coefficients
 *   L5: Full dense diagonalization (Householder + QL)
 *   L5: Green's function from Lehmann representation (full diag)
 *   L6: Hubbard model ground state via ED
 */

#include "exact_diagonalization.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L5: Lanczos iteration
 * ================================================================ */

/* Reorthogonalization against previous Lanczos vectors (partial) */
static void reorthogonalize(double* w, const krylov_basis_t* kb,
                             int current_j) {
    /* w = w - sum_{i=0}^{current_j} <v_i|w> * v_i */
    for (int i = 0; i <= current_j; i++) {
        double* vi = &kb->V[i * kb->N];
        double dot = 0.0;
        for (size_t k = 0; k < kb->N; k++) {
            dot += vi[k] * w[k];
        }
        for (size_t k = 0; k < kb->N; k++) {
            w[k] -= dot * vi[k];
        }
    }
}

int lanczos_iteration(void (*H_matvec)(const double*, double*, void*),
                      void* ctx, size_t N, size_t n_krylov,
                      const double* v0_opt, krylov_basis_t* kb) {
    /* Lanczos algorithm:
     *   beta_0 = 0, v_{-1} = 0
     *   v_0 = random normalized vector (or user-provided)
     *   for j = 0..m-1:
     *     w_j = H * v_j - beta_j * v_{j-1}
     *     alpha_j = v_j^T * w_j
     *     w_j -= alpha_j * v_j
     *     beta_{j+1} = ||w_j||
     *     if beta_{j+1} == 0: stop
     *     v_{j+1} = w_j / beta_{j+1}
     */
    if (!H_matvec || !kb || N == 0 || n_krylov == 0) return -1;
    if (kb->N != N || kb->n_krylov < n_krylov) return -1;

    /* Initialize v0 */
    double* v0 = calloc(N, sizeof(double));
    double* v_prev = calloc(N, sizeof(double)); /* v_{j-1} */
    double* w = calloc(N, sizeof(double));
    if (!v0 || !v_prev || !w) {
        free(v0); free(v_prev); free(w);
        return -1;
    }

    if (v0_opt) {
        memcpy(v0, v0_opt, N * sizeof(double));
    } else {
        /* Random initialization */
        for (size_t i = 0; i < N; i++) {
            v0[i] = (double)rand() / RAND_MAX - 0.5;
        }
    }

    /* Normalize v0 */
    double norm = 0.0;
    for (size_t i = 0; i < N; i++) norm += v0[i] * v0[i];
    if (norm < 1e-15) {
        free(v0); free(v_prev); free(w);
        return -1;
    }
    norm = sqrt(norm);
    for (size_t i = 0; i < N; i++) v0[i] /= norm;

    /* Store v0 in basis */
    memcpy(&kb->V[0], v0, N * sizeof(double));

    double beta = 0.0;

    for (size_t j = 0; j < n_krylov; j++) {
        double* vj = &kb->V[j * N];

        /* w = H * vj */
        H_matvec(vj, w, ctx);

        /* w = w - beta * v_{j-1} */
        if (j > 0) {
            for (size_t i = 0; i < N; i++) {
                w[i] -= kb->beta[j-1] * v_prev[i];
            }
        }

        /* alpha_j = vj^T * w */
        double alpha = 0.0;
        for (size_t i = 0; i < N; i++) alpha += vj[i] * w[i];
        kb->alpha[j] = alpha;

        /* w = w - alpha * vj */
        for (size_t i = 0; i < N; i++) w[i] -= alpha * vj[i];

        /* Reorthogonalization (selective ? every 10 steps) */
        if (j % 10 == 0 && j > 0) {
            reorthogonalize(w, kb, (int)j - 1);
        }

        /* beta_{j+1} = ||w|| */
        beta = 0.0;
        for (size_t i = 0; i < N; i++) beta += w[i] * w[i];
        beta = sqrt(beta);

        if (beta < 1e-14 || j == n_krylov - 1) {
            /* Convergence or max iterations reached */
            if (j < n_krylov - 1) kb->beta[j] = 0.0;
            break;
        }

        kb->beta[j] = beta;

        /* v_{j+1} = w / beta */
        double* v_next = (j + 1 < n_krylov) ? &kb->V[(j+1) * N] : NULL;
        if (v_next) {
            for (size_t i = 0; i < N; i++) v_next[i] = w[i] / beta;
        }

        /* Save vj as v_prev for next iteration */
        memcpy(v_prev, vj, N * sizeof(double));
    }

    free(v0); free(v_prev); free(w);
    return 0;
}

/* ================================================================
 * L5: Tridiagonal eigenvalue problem (QL algorithm)
 * ================================================================ */

static void ql_implicit_shift(double* d, double* e, int n, double* z, int ld_z) {
    /* QL algorithm with implicit shifts for symmetric tridiagonal.
     * Reference: Wilkinson & Reinsch (1971), Handbook vol. II.
     *
     * d[0..n-1]: diagonal (output: eigenvalues)
     * e[0..n-2]: sub-diagonal (destroyed)
     * z[0..n*n-1]: on input, identity; on output, eigenvectors (column-major)
     */
    int i, m, l, iter;
    double f, g, p, r, c, s;

    /* Initialize eigenvectors to identity (column-major) */
    for (i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) z[i + j * ld_z] = 0.0;
        z[i + i * ld_z] = 1.0;
    }

    /* Shift sub-diagonal elements for 1-based indexing */
    for (i = 1; i < n; i++) e[i-1] = e[i];
    e[n-1] = 0.0;

    for (l = 0; l < n; l++) {
        iter = 0;
        do {
            /* Look for small sub-diagonal element */
            for (m = l; m < n - 1; m++) {
                double dd = fabs(d[m]) + fabs(d[m+1]);
                if (fabs(e[m]) + dd == dd) break;
            }

            if (m != l && iter < 30) {
                iter++;
                /* Form shift */
                g = (d[l+1] - d[l]) / (2.0 * e[l]);
                r = sqrt(g * g + 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0 ? fabs(r) : -fabs(r)));
                s = 1.0; c = 1.0; p = 0.0;

                for (i = m - 1; i >= l; i--) {
                    f = s * e[i];
                    double b = c * e[i];
                    if (fabs(f) >= fabs(g)) {
                        c = g / f;
                        r = sqrt(c * c + 1.0);
                        e[i+1] = f * r;
                        s = 1.0 / r;
                        c *= s;
                    } else {
                        s = f / g;
                        r = sqrt(s * s + 1.0);
                        e[i+1] = g * r;
                        c = 1.0 / r;
                        s *= c;
                    }
                    g = d[i+1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i+1] = g + p;
                    g = c * r - b;

                    /* Update eigenvectors */
                    for (int k = 0; k < n; k++) {
                        f = z[k + (i+1) * ld_z];
                        z[k + (i+1) * ld_z] = s * z[k + i * ld_z] + c * f;
                        z[k + i * ld_z] = c * z[k + i * ld_z] - s * f;
                    }
                }
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l && iter < 30);
    }
}

/* Sort eigenvalues and eigenvectors */
static void sort_eigen(double* d, double* z, int n, int ld_z) {
    int i, j, k;
    double p;

    for (i = 0; i < n - 1; i++) {
        k = i;
        p = d[i];
        for (j = i + 1; j < n; j++) {
            if (d[j] < p) { k = j; p = d[j]; }
        }
        if (k != i) {
            d[k] = d[i]; d[i] = p;
            for (j = 0; j < n; j++) {
                p = z[j + i * ld_z];
                z[j + i * ld_z] = z[j + k * ld_z];
                z[k + j * ld_z] = p;
            }
        }
    }
}

int tridiagonal_eigensolve(const double* alpha, const double* beta,
                           size_t n, double* evals, double* evecs) {
    if (!alpha || !beta || n == 0 || !evals || !evecs) return -1;
    if (n == 1) { evals[0] = alpha[0]; evecs[0] = 1.0; return 0; }

    /* Copy diagonal and sub-diagonal */
    double* d = calloc(n, sizeof(double));
    double* e = calloc(n, sizeof(double));
    if (!d || !e) { free(d); free(e); return -1; }

    for (size_t i = 0; i < n; i++) d[i] = alpha[i];
    for (size_t i = 0; i < n - 1; i++) e[i] = beta[i];

    /* QL algorithm */
    ql_implicit_shift(d, e, (int)n, evecs, (int)n);

    /* Sort by eigenvalue */
    sort_eigen(d, evecs, (int)n, (int)n);

    for (size_t i = 0; i < n; i++) evals[i] = d[i];

    free(d); free(e);
    return 0;
}

int lanczos_ground_state(const krylov_basis_t* kb, double* E0, double* psi0) {
    if (!kb || !E0 || !psi0) return -1;

    size_t n = kb->n_krylov;
    /* Find actual Krylov dimension (stop if beta[j] ? 0) */
    size_t m = n;
    for (size_t j = 0; j < n - 1; j++) {
        if (kb->beta[j] < 1e-14) { m = j + 1; break; }
    }

    /* Diagonalize tridiagonal T_m */
    double* evals_t = calloc(m, sizeof(double));
    double* evecs_t = calloc(m * m, sizeof(double));
    if (!evals_t || !evecs_t) {
        free(evals_t); free(evecs_t);
        return -1;
    }

    /* Sub-diagonal array for QL */
    double* beta_sub = calloc(m > 1 ? m - 1 : 1, sizeof(double));
    if (!beta_sub && m > 1) { free(evals_t); free(evecs_t); return -1; }
    for (size_t j = 0; j < m - 1; j++) beta_sub[j] = kb->beta[j];

    tridiagonal_eigensolve(kb->alpha, beta_sub, m, evals_t, evecs_t);
    free(beta_sub);

    /* Ground state = smallest eigenvalue ? first eigenvector z0 */
    *E0 = evals_t[0];

    /* psi0 = V_m * z0 */
    for (size_t i = 0; i < kb->N; i++) {
        double sum = 0.0;
        for (size_t j = 0; j < m; j++) {
            sum += kb->V[j * kb->N + i] * evecs_t[j * m + 0]; /* first column */
        }
        psi0[i] = sum;
    }

    /* Normalize */
    double norm = 0.0;
    for (size_t i = 0; i < kb->N; i++) norm += psi0[i] * psi0[i];
    if (norm > 1e-15) {
        norm = sqrt(norm);
        for (size_t i = 0; i < kb->N; i++) psi0[i] /= norm;
    }

    free(evals_t); free(evecs_t);
    return 0;
}

/* ================================================================
 * L5: Continued-fraction Green's function
 * ================================================================ */

double complex continued_fraction_green(const double* alpha,
    const double* beta2, size_t n_krylov, double complex z) {
    /* G(z) = 1 / (z - a_0 - b_1^2 / (z - a_1 - b_2^2 / (...)))
     *
     * Evaluated by backward recurrence.
     */
    if (!alpha || !beta2 || n_krylov == 0) return 0.0 + 0.0 * I;

    double complex f = 0.0; /* f_{n+1} = 0 */

    for (ssize_t j = (ssize_t)n_krylov - 1; j >= 0; j--) {
        double complex denom = z - alpha[j] - f;
        if (cabs(denom) < 1e-15) {
            f = (j > 0) ? beta2[j-1] / 1e-15 : 0.0 + 0.0 * I;
        } else {
            f = (j > 0) ? beta2[j-1] / denom : 1.0 / denom;
        }
    }

    return f;
}

double lanczos_spectral_function(const double* alpha, const double* beta2,
                                  size_t n_krylov, double omega, double eta) {
    /* A(omega) = -(1/pi) * Im[G(omega + i*eta)] */
    if (eta <= 0.0) eta = 0.01;
    double complex z = omega + I * eta;
    double complex G = continued_fraction_green(alpha, beta2, n_krylov, z);
    return -(1.0 / M_PI) * cimag(G);
}

/* ================================================================
 * L5: Full dense diagonalization (Householder + QL)
 * ================================================================ */

static void householder_tridiagonal(double* A, int n, double* d, double* e) {
    /* Householder reduction of symmetric A to tridiagonal.
     * A is row-major, destroyed on output (holds transformation).
     */
    int i, j, k;
    double scale, h, f, g;

    for (i = n - 1; i >= 1; i--) {
        int l = i - 1;
        h = 0.0; scale = 0.0;

        if (l > 0) {
            for (k = 0; k <= l; k++) scale += fabs(A[i * n + k]);
            if (scale == 0.0) {
                e[i] = A[i * n + l];
            } else {
                for (k = 0; k <= l; k++) {
                    A[i * n + k] /= scale;
                    h += A[i * n + k] * A[i * n + k];
                }
                f = A[i * n + l];
                g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                A[i * n + l] = f - g;
                f = 0.0;

                for (j = 0; j <= l; j++) {
                    A[j * n + i] = A[i * n + j] / h;
                    g = 0.0;
                    for (k = 0; k <= j; k++) g += A[j * n + k] * A[i * n + k];
                    for (k = j + 1; k <= l; k++) g += A[k * n + j] * A[i * n + k];
                    e[j] = g / h;
                    f += e[j] * A[i * n + j];
                }
                double hh = f / (h + h);
                for (j = 0; j <= l; j++) {
                    f = A[i * n + j];
                    e[j] = g = e[j] - hh * f;
                    for (k = 0; k <= j; k++)
                        A[j * n + k] -= (f * e[k] + g * A[i * n + k]);
                }
            }
        } else {
            e[i] = A[i * n + l];
        }
        d[i] = h;
    }

    d[0] = 0.0; e[0] = 0.0;

    /* Accumulate transformations */
    for (i = 0; i < n; i++) {
        int l = i - 1;
        if (d[i] != 0.0) {
            for (j = 0; j <= l; j++) {
                g = 0.0;
                for (k = 0; k <= l; k++) g += A[i * n + k] * A[k * n + j];
                for (k = 0; k <= l; k++) A[k * n + j] -= g * A[k * n + i];
            }
        }
        d[i] = A[i * n + i];
        A[i * n + i] = 1.0;
        for (j = 0; j <= l; j++) A[i * n + j] = A[j * n + i] = 0.0;
    }
}

int dense_symmetric_eigensolve(double* A, size_t N, double* evals) {
    if (!A || N == 0 || !evals) return -1;

    int n = (int)N;
    double* d = calloc(n, sizeof(double));
    double* e = calloc(n, sizeof(double));
    if (!d || !e) { free(d); free(e); return -1; }

    /* Householder tridiagonalization */
    householder_tridiagonal(A, n, d, e);

    /* QL algorithm on tridiagonal (A now contains eigenvectors) */
    ql_implicit_shift(d, e, n, A, n);

    /* Sort */
    sort_eigen(d, A, n, n);

    for (size_t i = 0; i < N; i++) evals[i] = d[i];

    free(d); free(e);
    return 0;
}

int exact_diagonalization_gnd(const sparse_matrix_t* H, double* E0,
                               double* psi0) {
    /* Dense diagonalization for small systems */
    if (!H || !E0 || !psi0) return -1;
    size_t N = H->N;

    /* Build dense matrix from sparse */
    double* dense = calloc(N * N, sizeof(double));
    if (!dense) return -1;

    for (size_t k = 0; k < H->nnz; k++) {
        int r = H->row[k];
        int c = H->col[k];
        if (r >= 0 && r < (int)N && c >= 0 && c < (int)N) {
            dense[r * N + c] = H->val[k];
        }
    }

    double* evals = calloc(N, sizeof(double));
    if (!evals) { free(dense); return -1; }

    int ret = dense_symmetric_eigensolve(dense, N, evals);
    if (ret != 0) { free(dense); free(evals); return -1; }

    *E0 = evals[0]; /* ground state = lowest eigenvalue */

    /* Ground state eigenvector = first column of dense (= A after eigensolve) */
    for (size_t i = 0; i < N; i++) {
        psi0[i] = dense[i * N + 0]; /* first column, row-major to column-major */
    }

    free(evals);
    free(dense);
    return 0;
}

void green_function_from_eigensystem(const diag_result_t* result,
    double omega, double eta, double complex* G_ij) {
    /* G_{ij}(omega) = sum_n <i|n> <n|j> / (omega - E_n + i*eta) */
    if (!result || !G_ij || eta <= 0.0) return;

    size_t N = result->N;
    size_t neig = result->n_eig;

    for (size_t i = 0; i < N; i++) {
        for (size_t j = 0; j < N; j++) {
            double complex g = 0.0 + 0.0 * I;
            for (size_t n = 0; n < neig; n++) {
                double psi_i = result->eigenvectors[n * N + i];
                double psi_j = result->eigenvectors[n * N + j];
                double denom = omega - result->eigenvalues[n];
                double denom_sq = denom * denom + eta * eta;
                g += (psi_i * psi_j) * (denom - eta * I) / denom_sq;
            }
            G_ij[i * N + j] = g;
        }
    }
}

/* ================================================================
 * Memory management
 * ================================================================ */

krylov_basis_t* krylov_basis_alloc(size_t N, size_t n_krylov) {
    krylov_basis_t* kb = calloc(1, sizeof(krylov_basis_t));
    if (!kb) return NULL;
    kb->N = N;
    kb->n_krylov = n_krylov;
    kb->V = calloc(n_krylov * N, sizeof(double));
    kb->alpha = calloc(n_krylov, sizeof(double));
    kb->beta = calloc(n_krylov, sizeof(double));
    if (!kb->V || !kb->alpha || !kb->beta) {
        krylov_basis_free(kb); return NULL;
    }
    return kb;
}

void krylov_basis_free(krylov_basis_t* kb) {
    if (!kb) return;
    free(kb->V);
    free(kb->alpha);
    free(kb->beta);
    free(kb);
}

diag_result_t* diag_result_alloc(size_t N, size_t n_eig) {
    diag_result_t* dr = calloc(1, sizeof(diag_result_t));
    if (!dr) return NULL;
    dr->N = N;
    dr->n_eig = n_eig;
    dr->eigenvalues = calloc(n_eig, sizeof(double));
    dr->eigenvectors = calloc(n_eig * N, sizeof(double));
    if (!dr->eigenvalues || !dr->eigenvectors) {
        diag_result_free(dr); return NULL;
    }
    return dr;
}

void diag_result_free(diag_result_t* dr) {
    if (!dr) return;
    if (dr->eigenvectors && dr->n_eig > 0) {
        free(dr->eigenvectors); /* contiguous block */
    }
    free(dr->eigenvalues);
    free(dr->eigenvectors);
    free(dr);
}

sparse_matrix_t* sparse_matrix_alloc(size_t N, size_t nnz) {
    sparse_matrix_t* H = calloc(1, sizeof(sparse_matrix_t));
    if (!H) return NULL;
    H->N = N;
    H->nnz = nnz;
    H->row = calloc(nnz, sizeof(int));
    H->col = calloc(nnz, sizeof(int));
    H->val = calloc(nnz, sizeof(double));
    if (!H->row || !H->col || !H->val) {
        sparse_matrix_free(H); return NULL;
    }
    return H;
}

void sparse_matrix_free(sparse_matrix_t* H) {
    if (!H) return;
    free(H->row);
    free(H->col);
    free(H->val);
    free(H);
}
