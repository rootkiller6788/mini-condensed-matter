/**
 * topological_phase.c — Core topological phase utilities
 *
 * Implements basic data structure operations: BZ mesh creation, Pauli
 * vector algebra, 2x2 and 4x4 Hermitian matrix operations, and phase
 * diagram construction.
 *
 * Knowledge coverage:
 *   L1: Pauli matrices, Hermitian matrix, Bloch sphere representation
 *   L3: U(1) Berry connection geometry
 *   L5: BZ discretization, eigenvalue solvers
 */

#include "topological_phase.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* =========================================================================
 * Pauli Matrices (L1: Definitions)
 *
 * sigma_0 = I     = [[1,0],[0,1]]
 * sigma_1 = sigma_x = [[0,1],[1,0]]
 * sigma_2 = sigma_y = [[0,-i],[i,0]]
 * sigma_3 = sigma_z = [[1,0],[0,-1]]
 *
 * These form a basis for all 2x2 Hermitian matrices:
 * Any H = H_dagger can be written as H = d0*sigma_0 + d.sigma
 * ========================================================================= */

/* Pauli matrices as d-vector constants (for reference):
 *   SIGMA0 = {1,0,0,0}  SIGMA1 = {0,1,0,0}
 *   SIGMA2 = {0,0,1,0}  SIGMA3 = {0,0,0,1}
 * These are embedded in tp_pauli_to_hamiltonian() logic. */

/* =========================================================================
 * BZ Mesh Constructors/Destructors (L5: Computational Methods)
 * ========================================================================= */

/**
 * tp_bz_mesh_1d_alloc — allocate and initialize 1D BZ mesh.
 *
 * Creates N equally-spaced k-points covering [-pi, pi):
 *   k[i] = -pi + i * (2*pi/N),  i = 0..N-1
 *
 * The mesh is periodic: k[N] ≡ k[0] (mod 2*pi).
 * Number of points N should be >= 10 for reliable topological invariants,
 * and even to ensure TRIM points (k=0, k=pi) are included.
 */
tp_bz_mesh_1d *tp_bz_mesh_1d_alloc(size_t N)
{
    if (N < 2) return NULL;

    tp_bz_mesh_1d *mesh = malloc(sizeof(tp_bz_mesh_1d));
    if (!mesh) return NULL;

    mesh->N = N;
    mesh->dk = TP_2PI / (double)N;
    mesh->k = malloc(N * sizeof(double));
    if (!mesh->k) {
        free(mesh);
        return NULL;
    }

    for (size_t i = 0; i < N; i++) {
        mesh->k[i] = -TP_PI + (double)i * mesh->dk;
    }

    return mesh;
}

void tp_bz_mesh_1d_free(tp_bz_mesh_1d *mesh)
{
    if (mesh) {
        free(mesh->k);
        free(mesh);
    }
}

/**
 * tp_bz_mesh_2d_alloc — allocate and initialize 2D BZ mesh.
 *
 * Creates a uniform Nx x Ny grid on the torus [-pi,pi) x [-pi,pi).
 * The mesh is used for computing Chern numbers and Berry curvature
 * maps in 2D topological insulators.
 *
 * For reliable Chern number calculation, Nx and Ny should be >= 20.
 * The Fukui-Hatsugai-Suzuki method guarantees integer results for
 * any Nx,Ny as long as the gap remains open.
 */
tp_bz_mesh_2d *tp_bz_mesh_2d_alloc(size_t Nx, size_t Ny)
{
    if (Nx < 2 || Ny < 2) return NULL;

    tp_bz_mesh_2d *mesh = malloc(sizeof(tp_bz_mesh_2d));
    if (!mesh) return NULL;

    mesh->Nx = Nx;
    mesh->Ny = Ny;
    mesh->dkx = TP_2PI / (double)Nx;
    mesh->dky = TP_2PI / (double)Ny;

    mesh->kx = malloc(Nx * sizeof(double));
    mesh->ky = malloc(Ny * sizeof(double));
    if (!mesh->kx || !mesh->ky) {
        free(mesh->kx);
        free(mesh->ky);
        free(mesh);
        return NULL;
    }

    for (size_t i = 0; i < Nx; i++) {
        mesh->kx[i] = -TP_PI + (double)i * mesh->dkx;
    }
    for (size_t j = 0; j < Ny; j++) {
        mesh->ky[j] = -TP_PI + (double)j * mesh->dky;
    }

    return mesh;
}

void tp_bz_mesh_2d_free(tp_bz_mesh_2d *mesh)
{
    if (mesh) {
        free(mesh->kx);
        free(mesh->ky);
        free(mesh);
    }
}

/* =========================================================================
 * Pauli Vector Operations (L1: Definitions)
 *
 * The Pauli vector d = (d0, d1, d2, d3) encodes a 2-band Bloch
 * Hamiltonian as H(k) = d0*I + d1*sigma_x + d2*sigma_y + d3*sigma_z.
 *
 * Key properties:
 *   - Eigenvalues: E_+/- = d0 +/- sqrt(d1^2 + d2^2 + d3^2)
 *   - Gap: Delta = 2*sqrt(d1^2 + d2^2 + d3^2)
 *   - d_vec = (d1,d2,d3) is the "g-vector" or "pseudospin field"
 *   - d_hat = d_vec/|d_vec| maps BZ -> S^2, degree = Chern number
 * ========================================================================= */

tp_pauli_vector tp_pauli_zero(void)
{
    tp_pauli_vector d = {0.0, 0.0, 0.0, 0.0};
    return d;
}

/**
 * tp_pauli_norm — magnitude of the d-vector.
 *
 * |d| = sqrt(d1^2 + d2^2 + d3^2)
 *
 * The energy gap is 2|d|. The gap closes only when |d| = 0,
 * i.e., when all three spatial components vanish simultaneously.
 * Such gap closings signal topological phase transitions.
 */
double tp_pauli_norm(const tp_pauli_vector *d)
{
    double n2 = d->d1 * d->d1 + d->d2 * d->d2 + d->d3 * d->d3;
    return sqrt(n2);
}

/**
 * tp_pauli_normalize — normalize the spatial part of d-vector.
 *
 * Returns d_hat = (d0, d1/|d|, d2/|d|, d3/|d|) for |d| > 0.
 * If |d| = 0, returns d unchanged (gap-closing point).
 *
 * The unit vector d_hat(k) parametrizes a point on the Bloch sphere S^2.
 * The winding of this map determines the topological invariant.
 */
tp_pauli_vector tp_pauli_normalize(const tp_pauli_vector *d)
{
    double norm = tp_pauli_norm(d);
    tp_pauli_vector result = *d;
    if (norm > 1e-15) {
        result.d1 /= norm;
        result.d2 /= norm;
        result.d3 /= norm;
    }
    return result;
}

/**
 * tp_pauli_to_hamiltonian — convert d-vector to 2x2 Hermitian matrix.
 *
 * H = d0*I + d1*sigma_x + d2*sigma_y + d3*sigma_z
 *   = [ d0 + d3,    d1 - i*d2 ]
 *     [ d1 + i*d2,  d0 - d3   ]
 *
 * The eigenvalues are E_+/- = d0 +/- sqrt(d1^2 + d2^2 + d3^2).
 * The eigenvectors form the Bloch sphere basis at each k-point.
 */
tp_herm_2x2 tp_pauli_to_hamiltonian(const tp_pauli_vector *d)
{
    tp_herm_2x2 H;
    H.h00 = d->d0 + d->d3;
    H.h01 = d->d1 - I * d->d2;
    H.h10 = d->d1 + I * d->d2;
    H.h11 = d->d0 - d->d3;
    return H;
}

/* =========================================================================
 * 2x2 Hermitian Matrix Operations (L3: Mathematical Structures)
 *
 * The set of 2x2 Hermitian matrices forms a 4-dimensional real vector
 * space. Each matrix can be expanded in the Pauli basis {sigma_0, sigma_x,
 * sigma_y, sigma_z} with real coefficients.
 *
 * The space of 2x2 Hermitian matrices is isomorphic to R^4 via the
 * Pauli expansion. The subset of traceless Hermitian matrices (d0=0)
 * is isomorphic to R^3.
 * ========================================================================= */

tp_herm_2x2 tp_herm_2x2_zero(void)
{
    tp_herm_2x2 H;
    H.h00 = 0.0;
    H.h01 = 0.0;
    H.h10 = 0.0;
    H.h11 = 0.0;
    return H;
}

tp_herm_2x2 tp_herm_2x2_identity(void)
{
    tp_herm_2x2 H;
    H.h00 = 1.0;
    H.h01 = 0.0;
    H.h10 = 0.0;
    H.h11 = 1.0;
    return H;
}

tp_herm_2x2 tp_herm_2x2_add(const tp_herm_2x2 *A, const tp_herm_2x2 *B)
{
    tp_herm_2x2 R;
    R.h00 = A->h00 + B->h00;
    R.h01 = A->h01 + B->h01;
    R.h10 = A->h10 + B->h10;
    R.h11 = A->h11 + B->h11;
    return R;
}

tp_herm_2x2 tp_herm_2x2_scale(double alpha, const tp_herm_2x2 *A)
{
    tp_herm_2x2 R;
    R.h00 = alpha * A->h00;
    R.h01 = alpha * A->h01;
    R.h10 = alpha * A->h10;
    R.h11 = alpha * A->h11;
    return R;
}

/**
 * tp_herm_2x2_eigensystem — compute eigenvalues and eigenvectors.
 *
 * For a 2x2 Hermitian matrix H = [a, b; conj(b), d] with a,d real,
 * the eigenvalues are:
 *   E_+/- = (a+d)/2 +/- sqrt(((a-d)/2)^2 + |b|^2)
 *
 * The eigenvectors (un-normalized) are:
 *   |E_-> = [ b, E_- - a ]^T
 *   |E+>  = [ E+ - d, conj(b) ]^T
 *
 * This is analytically exact. No iterative diagonalization needed.
 *
 * @param eval0, eval1  output eigenvalues (eval0 <= eval1)
 * @param evec0, evec1  output eigenvectors (normalized)
 */
void tp_herm_2x2_eigensystem(const tp_herm_2x2 *H,
                              double *eval0, double *eval1,
                              tp_complex_2vec *evec0,
                              tp_complex_2vec *evec1)
{
    double a = creal(H->h00);
    double d_val = creal(H->h11);
    double b_re = creal(H->h01);
    double b_im = cimag(H->h01);
    double b_abs2 = b_re * b_re + b_im * b_im;

    double trace_half = 0.5 * (a + d_val);
    double diff_half  = 0.5 * (a - d_val);
    double discriminant = sqrt(diff_half * diff_half + b_abs2);

    double E_minus = trace_half - discriminant;
    double E_plus  = trace_half + discriminant;

    if (eval0) *eval0 = E_minus;
    if (eval1) *eval1 = E_plus;

    /* Eigenvector for lower band |E_-> */
    if (evec0) {
        if (b_abs2 < 1e-30) {
            /* Diagonal matrix: choose basis aligned with sigma_z */
            if (a < d_val) {
                evec0->c0 = 1.0;  evec0->c1 = 0.0;
            } else {
                evec0->c0 = 0.0;  evec0->c1 = 1.0;
            }
        } else {
            /* |E_-> = [b, E_- - a] (un-normalized) */
            double complex v0 = H->h01;
            double complex v1 = (E_minus - a);
            double norm = sqrt(creal(v0 * conj(v0) + v1 * conj(v1)));
            evec0->c0 = v0 / norm;
            evec0->c1 = v1 / norm;
        }
    }

    /* Eigenvector for upper band |E+> */
    if (evec1) {
        if (b_abs2 < 1e-30) {
            if (a < d_val) {
                evec1->c0 = 0.0;  evec1->c1 = 1.0;
            } else {
                evec1->c0 = 1.0;  evec1->c1 = 0.0;
            }
        } else {
            double complex v0 = E_plus - d_val;
            double complex v1 = conj(H->h01);
            double norm = sqrt(creal(v0 * conj(v0) + v1 * conj(v1)));
            evec1->c0 = v0 / norm;
            evec1->c1 = v1 / norm;
        }
    }
}

/**
 * tp_herm_2x2_to_pauli — extract d-vector from 2x2 Hermitian matrix.
 *
 * Given H = [a, b; conj(b), d], the Pauli coefficients are:
 *   d0 = (a + d) / 2
 *   d1 = Re(b)
 *   d2 = -Im(b)
 *   d3 = (a - d) / 2
 *
 * This is the inverse of tp_pauli_to_hamiltonian.
 */
tp_pauli_vector tp_herm_2x2_to_pauli(const tp_herm_2x2 *H)
{
    tp_pauli_vector d;
    d.d0 = 0.5 * (creal(H->h00) + creal(H->h11));
    d.d1 = creal(H->h01);
    d.d2 = -cimag(H->h01);
    d.d3 = 0.5 * (creal(H->h00) - creal(H->h11));
    return d;
}

/* =========================================================================
 * 4x4 Hermitian Matrix Operations (L3: Mathematical Structures)
 *
 * 4x4 Hermitian matrices are required for models with spin and
 * sublattice/orbital degrees of freedom (Kane-Mele, BHZ).
 *
 * Diagonalization uses the Jacobi eigenvalue algorithm, which is
 * robust for small matrices and preserves Hermiticity.
 * ========================================================================= */

tp_herm_4x4 tp_herm_4x4_zero(void)
{
    tp_herm_4x4 H;
    for (int i = 0; i < 16; i++) H.m[i] = 0.0;
    return H;
}

/**
 * tp_herm_4x4_eigensystem — Jacobi diagonalization for 4x4 Hermitian.
 *
 * The Jacobi method iteratively applies Givens rotations to eliminate
 * off-diagonal elements. For a 4x4 matrix, convergence is rapid (~20-30
 * sweeps for machine precision).
 *
 * This is preferred over LAPACK dependency for a self-contained module.
 * The algorithm:
 *   1. Find the largest off-diagonal element |H[p][q]|
 *   2. Compute rotation angle to zero it
 *   3. Apply rotation: H' = R^T H R
 *   4. Accumulate eigenvectors: V' = V R
 *   5. Repeat until max off-diagonal < tolerance
 *
 * Complexity: O(N^3) per sweep, O(N^2) storage. For N=4, negligible.
 *
 * @param evals  output eigenvalues, sorted ascending
 * @param evecs  output eigenvectors as columns (4 vectors)
 */
void tp_herm_4x4_eigensystem(const tp_herm_4x4 *H,
                              double *evals,
                              tp_complex_4vec *evecs)
{
    /* Copy H to working matrix A (real symmetric 4x4 in expanded form) */
    /* For Hermitian H, separate real and imag parts: A is 8x8 real symmetric */
    double A[4][4] = {{0}};
    double B[4][4] = {{0}}; /* imaginary part: H = A + iB, B is skew-symmetric */
    double V[4][4] = {{0}}; /* eigenvectors */

    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            A[i][j] = creal(H->m[i * 4 + j]);
            B[i][j] = cimag(H->m[i * 4 + j]);
        }
        V[i][i] = 1.0;
    }

    /* Jacobi iteration for the real+imag parts simultaneously.
     * For complex Hermitian, we use the method by minimizing
     * the sum of squares of off-diagonal elements. */
    const int max_sweeps = 50;
    const double tol = 1e-14;

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        /* Find largest off-diagonal element */
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < 4; i++) {
            for (int j = i + 1; j < 4; j++) {
                double val = A[i][j] * A[i][j] + B[i][j] * B[i][j];
                if (val > max_off) {
                    max_off = val;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < tol * tol) break;

        /* Compute rotation angle to zero (p,q) element */
        double theta;
        if (fabs(A[p][p] - A[q][q]) < 1e-15) {
            theta = TP_PI / 4.0;
        } else {
            theta = 0.5 * atan2(2.0 * A[p][q], A[p][p] - A[q][q]);
        }

        double c = cos(theta);
        double s = sin(theta);

        /* Rotate rows and columns of A and B */
        for (int i = 0; i < 4; i++) {
            if (i != p && i != q) {
                double a_ip = A[i][p], a_iq = A[i][q];
                double b_ip = B[i][p], b_iq = B[i][q];
                A[i][p] = c * a_ip - s * a_iq;
                A[p][i] = A[i][p];
                A[i][q] = s * a_ip + c * a_iq;
                A[q][i] = A[i][q];
                B[i][p] = c * b_ip - s * b_iq;
                B[p][i] = -B[i][p]; /* skew-symmetric: B^T = -B */
                B[i][q] = s * b_ip + c * b_iq;
                B[q][i] = -B[i][q];
            }
        }

        /* Update (p,p), (q,q), (p,q) */
        double a_pp = A[p][p], a_qq = A[q][q], a_pq = A[p][q];
        A[p][p] = c * c * a_pp + s * s * a_qq - 2.0 * c * s * a_pq;
        A[q][q] = s * s * a_pp + c * c * a_qq + 2.0 * c * s * a_pq;
        A[p][q] = 0.0;
        A[q][p] = 0.0;
        B[p][q] = 0.0;
        B[q][p] = 0.0;

        /* Accumulate eigenvectors */
        for (int i = 0; i < 4; i++) {
            double v_ip = V[i][p], v_iq = V[i][q];
            V[i][p] = c * v_ip - s * v_iq;
            V[i][q] = s * v_ip + c * v_iq;
        }
    }

    /* Extract eigenvalues (diagonal of A) and sort */
    double ev[4];
    int idx[4];
    for (int i = 0; i < 4; i++) {
        ev[i] = A[i][i];
        idx[i] = i;
    }
    /* Simple insertion sort */
    for (int i = 1; i < 4; i++) {
        double key_e = ev[i];
        int key_idx = idx[i];
        int j = i - 1;
        while (j >= 0 && ev[j] > key_e) {
            ev[j + 1] = ev[j];
            idx[j + 1] = idx[j];
            j--;
        }
        ev[j + 1] = key_e;
        idx[j + 1] = key_idx;
    }

    for (int i = 0; i < 4; i++) {
        if (evals) evals[i] = ev[i];
        if (evecs) {
            int col = idx[i];
            double complex *out = (double complex *)&evecs[i];
            out[0] = V[0][col];
            out[1] = V[1][col];
            out[2] = V[2][col];
            out[3] = V[3][col];
        }
    }
}

/* =========================================================================
 * Phase Diagram (L2: Core Concepts)
 *
 * Topological phase transitions occur when the bulk gap closes,
 * enabling a change in the topological invariant. The phase diagram
 * maps the invariant as a function of tuning parameters.
 * ========================================================================= */

tp_phase_diagram_1d *tp_phase_diagram_1d_alloc(size_t N, double lambda_min,
                                                double lambda_max)
{
    if (N < 2) return NULL;
    tp_phase_diagram_1d *pd = malloc(sizeof(tp_phase_diagram_1d));
    if (!pd) return NULL;

    pd->N = N;
    pd->n_transitions = 0;
    pd->lambda = malloc(N * sizeof(double));
    pd->invariant = malloc(N * sizeof(int));
    pd->gap = malloc(N * sizeof(double));
    pd->crit_lambda = malloc(N * sizeof(double)); /* max N critical points */

    if (!pd->lambda || !pd->invariant || !pd->gap || !pd->crit_lambda) {
        free(pd->lambda);
        free(pd->invariant);
        free(pd->gap);
        free(pd->crit_lambda);
        free(pd);
        return NULL;
    }

    double dlambda = (lambda_max - lambda_min) / (double)(N - 1);
    for (size_t i = 0; i < N; i++) {
        pd->lambda[i] = lambda_min + (double)i * dlambda;
        pd->invariant[i] = 0;
        pd->gap[i] = 0.0;
    }

    return pd;
}

void tp_phase_diagram_1d_free(tp_phase_diagram_1d *pd)
{
    if (pd) {
        free(pd->lambda);
        free(pd->invariant);
        free(pd->gap);
        free(pd->crit_lambda);
        free(pd);
    }
}

/**
 * tp_phase_diagram_1d_find_transitions — locate gap closings.
 *
 * Scans through the phase diagram to detect points where the
 * topological invariant changes. A transition is identified when
 * the invariant differs between adjacent parameter values.
 *
 * The critical parameter values are stored in pd->crit_lambda
 * and the count in pd->n_transitions.
 */
void tp_phase_diagram_1d_find_transitions(tp_phase_diagram_1d *pd)
{
    if (!pd || pd->N < 2) return;

    pd->n_transitions = 0;
    for (size_t i = 1; i < pd->N; i++) {
        if (pd->invariant[i] != pd->invariant[i - 1]) {
            /* Linear interpolation for critical point */
            double frac = 0.0;
            if (pd->gap[i] < 1e-10 && pd->gap[i-1] > 1e-10) {
                frac = 0.0; /* gap closes at i */
            } else if (pd->gap[i-1] < 1e-10 && pd->gap[i] > 1e-10) {
                frac = 1.0; /* gap closes at i-1 */
            } else {
                frac = 0.5;
            }
            if (pd->n_transitions < pd->N) {
                pd->crit_lambda[pd->n_transitions] =
                    pd->lambda[i-1] + frac * (pd->lambda[i] - pd->lambda[i-1]);
                pd->n_transitions++;
            }
        }
    }
}
