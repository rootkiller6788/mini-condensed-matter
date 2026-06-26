/**
 * @file exact_diagonalization.h
 * @brief Exact diagonalization and Lanczos for quantum many-body systems
 *
 * Reference: E. Dagotto, Rev. Mod. Phys. 66, 763 (1994)
 *            C. Lanczos (1950), J. Res. Nat. Bur. Stand. 45, 255
 *            MIT 8.511, Stanford PHYSICS 370, ETH 402-0800
 *
 * Knowledge Level Map:
 *   L1: Matrix/Hilbert space typedefs
 *   L3: Krylov subspace structure
 *   L5: Lanczos algorithm (iterative eigensolver)
 *   L5: Full diagonalization (LAPACK-style)
 *   L5: Continued-fraction Green's function from Lanczos
 *   L6: Hubbard model ground state via ED
 */

#ifndef EXACT_DIAGONALIZATION_H
#define EXACT_DIAGONALIZATION_H

#include <complex.h>
#include <stddef.h>
#include <stdbool.h>

/* L1: Sparse matrix in coordinate list (COO) format */
typedef struct {
    int* row;               /**< Row indices [nnz] */
    int* col;               /**< Column indices [nnz] */
    double* val;            /**< Values [nnz] (real symmetric assumed) */
    size_t N;               /**< Matrix dimension */
    size_t nnz;             /**< Number of non-zeros */
} sparse_matrix_t;

/* L3: Krylov subspace basis for Lanczos */
typedef struct {
    double* V;              /**< Lanczos basis vectors [n_krylov * N] (flat row-major) */
    double* alpha;          /**< Diagonal of tridiagonal [n_krylov] */
    double* beta;           /**< Sub-diagonal [n_krylov-1] */
    size_t N;               /**< Hilbert space dimension */
    size_t n_krylov;        /**< Krylov subspace dimension */
} krylov_basis_t;

/** Result of diagonalization */
typedef struct {
    double* eigenvalues;    /**< Eigenvalues [n_eig] */
    double* eigenvectors;   /**< Eigenvectors [n_eig * N] (flat row-major) */
    size_t N;               /**< Matrix dimension */
    size_t n_eig;           /**< Number of converged eigenvalues */
    size_t n_iter;          /**< Number of iterations performed */
} diag_result_t;

/* ================================================================
 * L5: Lanczos algorithm
 * ================================================================ */

/**
 * Lanczos iteration for finding extreme eigenvalues of a large sparse
 * real symmetric matrix H.
 *
 * Builds the tridiagonal matrix T_m such that V_m^T * H * V_m = T_m,
 * where V_m is an orthonormal basis of the Krylov subspace
 * K_m(H, v_0) = span{v_0, H*v_0, H^2*v_0, ..., H^{m-1}*v_0}.
 *
 * The extreme eigenvalues of T_m converge rapidly to those of H.
 *
 * Algorithm:
 *   beta_0 = 0, v_{-1} = 0
 *   v_0 = random normalized vector
 *   for j = 0, 1, ..., m-1:
 *     w_j = H * v_j - beta_j * v_{j-1}
 *     alpha_j = v_j^T * w_j
 *     w_j = w_j - alpha_j * v_j
 *     beta_{j+1} = ||w_j||
 *     v_{j+1} = w_j / beta_{j+1}
 *
 * @param H_matvec   Function to compute y = H * x (matrix-vector product)
 * @param ctx        Context pointer for H_matvec
 * @param N          Hilbert space dimension
 * @param n_krylov   Krylov subspace size (typically 100-500)
 * @param v0         Initial vector [N] (or NULL for random init)
 * @param kb         Output: Krylov basis with tridiagonal T (caller
 *                   must call krylov_basis_free)
 * @return           0 on success, -1 on failure
 *
 * Reference: C. Lanczos (1950), J. Res. Nat. Bur. Stand. 45, 255.
 *
 * Complexity: O(n_krylov * (N + cost of H_matvec)) = O(n_krylov * nnz)
 */
int lanczos_iteration(void (*H_matvec)(const double*, double*, void*),
                      void* ctx, size_t N, size_t n_krylov,
                      const double* v0, krylov_basis_t* kb);

/**
 * Solve the small tridiagonal eigenvalue problem T * z = lambda * z
 * using the QL algorithm with implicit shifts.
 *
 * @param alpha      Diagonal elements [n]
 * @param beta       Sub-diagonal elements [n-1]
 * @param n          Size of tridiagonal matrix
 * @param evals      Output: eigenvalues [n] (sorted ascending)
 * @param evecs      Output: eigenvectors [n * n] (row-major, column k = eigenvector k)
 * @return           0 on success
 *
 * Complexity: O(n^2)
 */
int tridiagonal_eigensolve(const double* alpha, const double* beta,
                           size_t n, double* evals, double* evecs);

/**
 * Extract ground state energy and wavefunction from Lanczos run.
 *
 * Diagonalizes T_m to get its lowest eigenpair (lambda_0, z_0),
 * then constructs the Ritz vector: psi_0 = V_m * z_0.
 *
 * @param kb          Krylov basis from lanczos_iteration
 * @param E0          Output: ground state energy estimate
 * @param psi0        Output: approximate ground state [N] (caller allocates)
 * @return            0 on success
 *
 * Complexity: O(n_krylov^2 + N * n_krylov)
 */
int lanczos_ground_state(const krylov_basis_t* kb, double* E0, double* psi0);

/**
 * Compute the continued-fraction representation of the Green's function
 * from Lanczos coefficients.
 *
 * G(z) = <psi_0| (z - H)^{-1} |psi_0>
 *      = 1 / (z - alpha_0 - beta_1^2 / (z - alpha_1 - beta_2^2 / (...)))
 *
 * @param alpha       Diagonal elements [n_krylov]
 * @param beta2       Squared sub-diagonal elements [n_krylov-1]
 * @param n_krylov    Krylov dimension
 * @param z           Complex frequency
 * @return            G(z)
 *
 * Reference: Dagotto (1994), Rev. Mod. Phys. 66, 763.
 *
 * Complexity: O(n_krylov)
 */
double complex continued_fraction_green(const double* alpha,
    const double* beta2, size_t n_krylov, double complex z);

/**
 * Spectral function from Lanczos continued fraction:
 *
 * A(omega) = -(1/pi) * lim_{eta->0+} Im[G(omega + i*eta)]
 *
 * @param alpha       Diagonal [n_krylov]
 * @param beta2       Squared sub-diagonal [n_krylov-1]
 * @param n_krylov    Krylov dimension
 * @param omega       Real frequency
 * @param eta         Broadening
 * @return            A(omega)
 *
 * Complexity: O(n_krylov)
 */
double lanczos_spectral_function(const double* alpha, const double* beta2,
                                  size_t n_krylov, double omega, double eta);

/* ================================================================
 * L5: Full exact diagonalization
 * ================================================================ */

/**
 * Full dense diagonalization of a real symmetric matrix using
 * Householder tridiagonalization + QL algorithm.
 *
 * This is a self-contained implementation (no external LAPACK dependency).
 *
 * @param A           Real symmetric matrix [N * N] (row-major),
 *                    destroyed on output (replaced by eigenvectors)
 * @param N           Matrix dimension
 * @param evals       Output: eigenvalues [N] in ascending order
 * @return            0 on success, -1 on failure
 *
 * Complexity: O(N^3)
 */
int dense_symmetric_eigensolve(double* A, size_t N, double* evals);

/**
 * Compute ground state of a sparse Hamiltonian via full diagonalization
 * of the dense matrix (small systems only, N <~ 10^4).
 *
 * @param H           Sparse Hamiltonian
 * @param E0          Output: ground state energy
 * @param psi0        Output: ground state wavefunction [H->N] (caller allocates)
 * @return            0 on success
 *
 * Complexity: O(N^3) memory and time
 */
int exact_diagonalization_gnd(const sparse_matrix_t* H, double* E0,
                               double* psi0);

/**
 * Compute the full Green's function matrix using the Lehmann representation:
 *
 * G_{ij}(omega) = sum_n <i|n> <n|j> / (omega - E_n + i*eta)
 *
 * Requires full diagonalization result.
 *
 * @param result     Diagonalization result (all eigenvalues + eigenvectors)
 * @param omega      Frequency
 * @param eta        Broadening
 * @param G_ij       Output: G_{ij}(omega) [N * N] (caller allocates)
 *
 * Complexity: O(N^2 * n_eig)
 */
void green_function_from_eigensystem(const diag_result_t* result,
    double omega, double eta, double complex* G_ij);

/* Memory */
krylov_basis_t* krylov_basis_alloc(size_t N, size_t n_krylov);
void krylov_basis_free(krylov_basis_t* kb);
diag_result_t* diag_result_alloc(size_t N, size_t n_eig);
void diag_result_free(diag_result_t* dr);
sparse_matrix_t* sparse_matrix_alloc(size_t N, size_t nnz);
void sparse_matrix_free(sparse_matrix_t* H);

#endif /* EXACT_DIAGONALIZATION_H */
