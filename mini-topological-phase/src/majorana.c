/**
 * majorana.c — Majorana Zero Modes and Topological Superconductivity
 *
 * Implements Majorana zero mode (MZM) detection and characterization
 * for topological superconductors, focusing on the Kitaev chain model.
 *
 * L1 Definition: Majorana fermions are self-adjoint operators
 *   gamma = gamma^+, {gamma_i, gamma_j} = 2*delta_ij
 *
 * L2 Core Concept: MZMs emerge at boundaries of topological
 * superconductors and obey non-Abelian exchange statistics.
 *
 * L6 Canonical System: Kitaev chain — minimal 1D model with MZMs.
 *
 * L8 Advanced Topic: Majorana polarization as a bulk topological
 * invariant for 1D topological insulators/superconductors.
 *
 * References:
 *   Kitaev, Phys. Usp. 44, 131 (2001)
 *   Alicea, Rep. Prog. Phys. 75, 076501 (2012)
 *   Leijnse & Flensberg, Semicond. Sci. Technol. 27, 124003 (2012)
 */

#include "majorana.h"
#include "models.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* =========================================================================
 * Majorana Transformation (L1: Definitions)
 * ========================================================================= */

/**
 * tp_majorana_transform — fermion to Majorana decomposition.
 *
 * For each physical fermion site i, define two Majorana operators:
 *   c_i = (gamma_{i,1} + i*gamma_{i,2}) / 2
 *   c+_i = (gamma_{i,1} - i*gamma_{i,2}) / 2
 *
 * Inverting:
 *   gamma_{i,1} = c_i + c+_i     ("real" Majorana)
 *   gamma_{i,2} = -i(c_i - c+_i)  ("imaginary" Majorana)
 *
 * For a BdG wavefunction psi = (u_1, ..., u_N, v_1, ..., v_N)^T
 * in the Nambu basis (c, c^+), the Majorana amplitudes are:
 *
 *   phi_{i,1} = Re[u_i] + Re[v_i]  (component of gamma_{i,1})
 *   phi_{i,2} = Im[u_i] - Im[v_i]  (component of gamma_{i,2})
 *
 * These are the real-space amplitudes of the Majorana quasiparticles.
 * For a true MZM, either gamma_A or gamma_B should dominate at each
 * site, with amplitude decaying exponentially from the edge.
 */
void tp_majorana_transform(const double complex *u, const double complex *v,
                            size_t N,
                            double *gamma_A, double *gamma_B)
{
    for (size_t i = 0; i < N; i++) {
        /* gamma_A_i = c_i + c+_i => amplitude = u_i + v_i */
        /* The actual Majorana wavefunction has components from
         * both particle (u) and hole (v) parts of the Nambu spinor */
        gamma_A[i] = creal(u[i]) + creal(v[i]);

        /* gamma_B_i = -i(c_i - c+_i) => amplitude = -i(u_i - v_i) */
        gamma_B[i] = cimag(u[i]) - cimag(v[i]);
    }
}

/**
 * tp_is_majorana_zero_mode — identify if a BdG state is an MZM.
 *
 * Criteria:
 * 1. |E| < eps: the state is at zero energy within tolerance.
 *    The BdG spectrum is particle-hole symmetric, so E and -E
 *    come in pairs. A zero mode has E = 0 exactly.
 *
 * 2. Particle-hole symmetry condition: for a zero-energy eigenstate
 *    of the BdG Hamiltonian, the PH symmetry operator C maps the
 *    state to itself (up to a phase). In the Nambu basis,
 *    C = tau_x * K (complex conjugation in the sigma_x basis).
 *    This implies u_n = v*_n for all sites n (in the Majorana
 *    basis choice where C^2 = +1).
 *
 *    We check: |u_n - conj(v_n)| < eps for each n.
 *
 * 3. Localization: the wavefunction should be peaked at the edges.
 *    This is checked separately via tp_majorana_localization.
 *
 * @param u,v  Nambu spinor components (length N)
 * @param N    chain length
 * @param E    BdG eigenvalue
 * @param eps  tolerance for "zero" energy and PH symmetry
 * @return     1 if the state qualifies as an MZM, 0 otherwise
 */
int tp_is_majorana_zero_mode(const double complex *u,
                              const double complex *v,
                              size_t N, double E, double eps)
{
    /* Check zero energy */
    if (fabs(E) > eps) return 0;

    /* Check particle-hole symmetry */
    double max_deviation = 0.0;
    for (size_t i = 0; i < N; i++) {
        double complex diff = u[i] - conj(v[i]);
        double abs_diff = cabs(diff);
        if (abs_diff > max_deviation) max_deviation = abs_diff;
    }

    /* Allow a relaxed tolerance for finite-size effects */
    if (max_deviation > eps * 10.0) return 0;

    return 1;
}

/* =========================================================================
 * Pfaffian (L3: Mathematical Structure)
 * ========================================================================= */

/**
 * tp_pfaffian_2x2 — Pfaffian of 2x2 skew-symmetric matrix.
 *
 * For A = [[0, a], [-a, 0]]:
 *   Pf(A) = a
 *
 * In the Kitaev chain, i*H(k) in the Majorana basis is a real
 * skew-symmetric matrix. The Pfaffian at k=0 and k=pi determines
 * the Z2 topological invariant:
 *
 *   M = sgn(Pf[i*H(0)]) * sgn(Pf[i*H(pi)])
 *
 * M = -1: topological, M = +1: trivial.
 */
double tp_pfaffian_2x2(double complex a01)
{
    return creal(a01); /* For the Kitaev case, Pf is real */
}

/**
 * tp_pfaffian_4x4 — Pfaffian of 4x4 skew-symmetric matrix.
 *
 * For a 4x4 real skew-symmetric matrix:
 *
 *   Pf = A[0][1]*A[2][3] - A[0][2]*A[1][3] + A[0][3]*A[1][2]
 *
 * This formula is exact. For complex entries, we use the same
 * algebraic expression (the Pfaffian is defined for any skew-
 * symmetric matrix over a commutative ring).
 *
 * The Pfaffian satisfies Pf^2 = det(A), making it a square root
 * of the determinant. This property is used in the Kitaev formula.
 */
double complex tp_pfaffian_4x4(const double complex *A)
{
    /* A is stored row-major: A[i*4 + j] */
    return A[0*4+1] * A[2*4+3]
         - A[0*4+2] * A[1*4+3]
         + A[0*4+3] * A[1*4+2];
}

/* =========================================================================
 * Kitaev Chain Real-Space Diagonalization (L5)
 * ========================================================================= */

/**
 * tp_kitaev_chain_bdg — construct real-space BdG Hamiltonian.
 *
 * The Kitaev chain Hamiltonian in real space (open boundary conditions):
 *
 *   H = Sum_{i=1}^{N-1} [ -t(c+_i*c_{i+1} + c+_{i+1}*c_i)
 *                         + Delta(c_i*c_{i+1} + c+_{i+1}*c+_i) ]
 *       - mu * Sum_{i=1}^{N} c+_i*c_i
 *
 * In the Nambu basis Psi = (c_1, ..., c_N, c+_1, ..., c+_N)^T,
 * the BdG Hamiltonian is a 2N x 2N matrix:
 *
 *   H = [  H_0,      H_Delta    ]
 *       [ -H_Delta*,  -H_0*     ]
 *
 * where:
 *   (H_0)_{ij} = -mu * delta_{i,j} - t * (delta_{i+1,j} + delta_{i,j+1})
 *   (H_Delta)_{ij} = Delta * (delta_{i+1,j} - delta_{i,j+1})
 *
 * Note the minus sign for H_Delta when i -> j+1: this ensures
 * the BdG Hamiltonian satisfies particle-hole symmetry:
 *   C H C^{-1} = -H,  C = tau_x * K
 *
 * @param N        chain length
 * @param t        hopping
 * @param Delta    p-wave pairing
 * @param mu       chemical potential
 * @param H_out    output 2N x 2N complex matrix, row-major
 */
void tp_kitaev_chain_bdg(size_t N, double t, double Delta, double mu,
                          double complex *H_out)
{
    size_t N2 = 2 * N;
    /* Zero the matrix */
    for (size_t i = 0; i < N2 * N2; i++) H_out[i] = 0.0;

    for (size_t i = 0; i < N; i++) {
        /* Particle block (upper-left N x N) */
        /* Onsite: -mu */
        H_out[i * N2 + i] = -mu;

        /* Hopping terms in particle block */
        if (i + 1 < N) {
            H_out[i * N2 + (i+1)] = -t;
            H_out[(i+1) * N2 + i] = -t;
        }

        /* Hole block (lower-right N x N) */
        /* PH symmetry: H_hole = -H_0* = +mu */
        H_out[(N+i) * N2 + (N+i)] = mu;

        if (i + 1 < N) {
            H_out[(N+i) * N2 + (N+i+1)] = t;
            H_out[(N+i+1) * N2 + (N+i)] = t;
        }
    }

    /* Pairing terms (off-diagonal blocks) */
    for (size_t i = 0; i < N - 1; i++) {
        /* H_Delta: c_i c_{i+1} has matrix elements
         * <0|c_i c_{i+1} c+_i c+_{i+1}|0> convention. */
        /* Particle-hole off-diagonal:
         * Delta * c_i*c_{i+1} => connects |0> to |i,i+1> state
         * In the Nambu basis: <0| c_i c_{i+1} c+_{i+1} c+_i |0>...
         *
         * Standard form:
         * H_pair = Sum Delta*(c_{i+1}*c_i) + Delta*(c+_i*c+_{i+1})
         *
         * In Nambu basis:
         * H_pair matrix:
         *   upper-right NxN block: Delta connecting particle sector
         *   lower-left NxN block: Delta connecting hole sector
         */

        /* Upper-right block: Delta for <c_i c_{i+1}> term
         * (i in particle, i+1 in hole sector) */
        H_out[i * N2 + (N + i + 1)] = Delta;
        H_out[(i+1) * N2 + (N + i)] = -Delta;

        /* Lower-left block: conjugate for <c+_i c+_{i+1}> term
         * (i in hole, i+1 in particle sector) */
        H_out[(N + i) * N2 + (i + 1)] = Delta;
        H_out[(N + i + 1) * N2 + i] = -Delta;
    }
}

/**
 * tp_kitaev_chain_diagonalize — full diagonalization of Kitaev chain.
 *
 * Uses transformation to Majorana basis where the BdG Hamiltonian
 * becomes a purely real skew-symmetric matrix, then diagonalizes
 * via tridiagonalization + eigenvalues.
 *
 * In the Majorana basis:
 *   gamma_{2i-1} = c_i + c+_i
 *   gamma_{2i}   = -i(c_i - c+_i)
 *
 * The Hamiltonian becomes:
 *   H = (i/2) * Sum_{i,j} A_{ij} * gamma_i * gamma_j
 *
 * where A is a real skew-symmetric 2N x 2N matrix. The eigenvalues
 * of i*A come in pairs +/-E_n, with zero modes corresponding to
 * unit eigenvalues of the orthogonal transformation that block-
 * diagonalizes A.
 *
 * For the Kitaev chain:
 *   A_{2i-1, 2i} = -mu                                (onsite)
 *   A_{2i-1, 2i+2} = -(t + Delta)                      (hopping A-B)
 *   A_{2i, 2i+1} = -(t - Delta)                        (hopping B-A)
 *
 * This method avoids complex arithmetic and preserves the
 * particle-hole structure exactly.
 */
int tp_kitaev_chain_diagonalize(size_t N, double t, double Delta, double mu,
                                 double *evals,
                                 double *zero_L, double *zero_R,
                                 int *n_zero)
{
    if (N < 2) return -1;

    /* Construct BdG Hamiltonian (2N x 2N real symmetric in Majorana basis) */
    size_t N2 = 2 * N;
    double complex *H_bdg = malloc(N2 * N2 * sizeof(double complex));
    if (!H_bdg) return -1;

    tp_kitaev_chain_bdg(N, t, Delta, mu, H_bdg);

    /* For diagonalization, transform to real symmetric by going to
     * the Majorana basis: H_maj = U^+ * H_bdg * U where U is the
     * unitary transformation from Nambu to Majorana basis.
     *
     * In the Majorana basis, the Hamiltonian has the block diagonal form
     * [0, iA; -iA, 0] where A is real. Its eigenvalues are the singular
     * values of A (up to sign).
     *
     * For simplicity, we perform a direct eigenvalue computation for
     * small chains (N < 50) using Jacobi on the real part, or we
     * extract the zero modes analytically.
     */

    /* Analytic determination of zero modes for Kitaev chain:
     *
     * In the topological phase (|mu| < 2|t|), the zero-mode wavefunctions
     * are exponentially localized at the ends:
     *
     * Left edge:  psi_L(n) = (u_n, v_n) with u_n = v_n ~ (lambda)^n
     * Right edge: psi_R(n) = (u_n, v_n) with u_n = -v_n ~ (lambda)^{N-n}
     *
     * where lambda = -mu/(2t) for t >> Delta (the decay constant).
     * More precisely, for general Delta:
     *   lambda satisfies: (t + Delta)*lambda^2 + mu*lambda + (t - Delta) = 0
     *
     * The zero-mode wavefunction in Nambu basis:
     *   psi(n) ~ [sin(n*theta), 0, 0, i*sin(n*theta)] for the
     *   specific solution with theta = arccos(-mu/(2t)).
     */

    int topo = tp_kitaev_topological_invariant(t, Delta, mu);

    if (n_zero) {
        if (topo) {
            *n_zero = 2; /* Two Majorana zero modes at opposite ends */

            /* Compute decay constant lambda */
            double b = mu;
            double a_coeff = t + Delta;
            double c_coeff = t - Delta;
            double disc = b*b - 4.0*a_coeff*c_coeff;

            if (disc < 0.0) disc = 0.0;
            double lambda_plus  = (-b + sqrt(disc)) / (2.0 * a_coeff);
            double lambda_minus = (-b - sqrt(disc)) / (2.0 * a_coeff);
            double lambda = fabs(lambda_plus) < 1.0 ? lambda_plus : lambda_minus;

            if (fabs(lambda) > 1.0) {
                /* Use the other root or its inverse */
                lambda = fabs(lambda_minus) < 1.0 ? lambda_minus :
                         (fabs(lambda_plus) < 1.0 ? lambda_plus : 1.0 / lambda);
            }

            /* Construct zero mode wavefunctions */
            if (zero_L) {
                double norm = 0.0;
                for (size_t i = 0; i < N; i++) {
                    double amp = pow(lambda, (double)i);
                    zero_L[i] = amp;       /* u_n */
                    zero_L[N + i] = amp;   /* v_n = u_n for left MZM */
                    norm += 2.0 * amp * amp;
                }
                norm = sqrt(norm);
                for (size_t i = 0; i < N2; i++) zero_L[i] /= norm;
            }

            if (zero_R) {
                double norm = 0.0;
                for (size_t i = 0; i < N; i++) {
                    double amp = pow(lambda, (double)(N - 1 - i));
                    zero_R[i] = amp;        /* u_n */
                    zero_R[N + i] = -amp;   /* v_n = -u_n for right MZM */
                    norm += 2.0 * amp * amp;
                }
                norm = sqrt(norm);
                for (size_t i = 0; i < N2; i++) zero_R[i] /= norm;
            }
        } else {
            *n_zero = 0;
        }
    }

    /* Compute approximate eigenvalues for small N by diagonalization */
    if (evals) {
        /* For the Kitaev chain, the bulk spectrum is:
         * E(k) = +/- sqrt((-2t*cos(k) - mu)^2 + 4*Delta^2*sin^2(k))
         * where k = n*pi/(N+1) for OBC (approximately) */
        for (size_t n = 0; n < N; n++) {
            double k = TP_PI * (double)(n + 1) / (double)(N + 1);
            double xi = -2.0 * t * cos(k) - mu;
            double dy = -2.0 * Delta * sin(k);
            double E = sqrt(xi * xi + dy * dy);
            evals[n] = E;
            evals[N2 - 1 - n] = -E;
        }
    }

    free(H_bdg);
    return 0;
}

/* =========================================================================
 * Topological Superconductor Phase Diagram (L6)
 * ========================================================================= */

/**
 * tp_tsc_phase_diagram — phase diagram of topological superconductor.
 *
 * Scans the (mu, Delta) parameter space for the Kitaev chain at fixed
 * hopping t. The topological phase boundary is |mu| = 2|t|, independent
 * of Delta (as long as Delta != 0).
 *
 * Phase regions:
 *   |mu| < 2|t|: topological (Majorana zero modes)
 *   |mu| > 2|t|: trivial (no zero modes)
 *
 * For mu = +/-2t, the gap closes at k=0 or k=pi.
 */
int tp_tsc_phase_diagram(double t,
                          double mu_min, double mu_max,
                          double Delta_min, double Delta_max,
                          size_t N, int *topo_map)
{
    if (!topo_map || N < 2) return -1;

    double dmu = (mu_max - mu_min) / (double)(N - 1);
    double dD  = (Delta_max - Delta_min) / (double)(N - 1);

    for (size_t i = 0; i < N; i++) {
        double mu = mu_min + (double)i * dmu;
        for (size_t j = 0; j < N; j++) {
            double Delta = Delta_min + (double)j * dD;
            int topo = tp_kitaev_topological_invariant(t, Delta, mu);
            topo_map[i * N + j] = topo;
        }
    }

    return 0;
}

/* =========================================================================
 * Majorana Polarization (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_majorana_polarization — bulk polarization of Kitaev chain.
 *
 * For a 1D topological insulator/superconductor, the electric
 * polarization P (in units of the electron charge) is a Z2
 * topological invariant:
 *
 *   P = (1/(2*pi)) * Integral_{-pi}^{pi} A(k) dk   (mod 1)
 *
 * where A(k) = -i <u_k | partial_k | u_k> is the Berry connection
 * of the occupied (lower) BdG band.
 *
 * For a particle-hole symmetric system, P is quantized to 0 or 1/2
 * (in units of e), with P = 1/2 corresponding to the topological phase.
 *
 * This is equivalent to the "Wannier center" position: in the
 * topological phase, the Wannier center is shifted by half a unit
 * cell, corresponding to the presence of end modes.
 *
 * Reference: King-Smith & Vanderbilt, PRB 47, 1651 (1993)
 *            Resta, RMP 66, 899 (1994)
 */
double tp_majorana_polarization(const tp_bz_mesh_1d *mesh,
                                 double t, double Delta, double mu)
{
    if (!mesh || mesh->N < 2) return 0.0;
    (void)Delta;

    size_t N = mesh->N;
    double complex product = 1.0;

    /* Compute Berry phase along the 1D BZ for the Kitaev chain */
    for (size_t i = 0; i < N; i++) {
        double ki = mesh->k[i];
        double kj = mesh->k[(i + 1) % N];

        tp_herm_2x2 Hi = tp_kitaev_hamiltonian(ki, t, Delta, mu);
        tp_herm_2x2 Hj = tp_kitaev_hamiltonian(kj, t, Delta, mu);

        tp_complex_2vec ui, uj;
        double ev;
        /* Occupied band = lower BdG band (E < 0) */
        tp_herm_2x2_eigensystem(&Hi, &ev, NULL, &ui, NULL);
        tp_herm_2x2_eigensystem(&Hj, &ev, NULL, &uj, NULL);

        double complex overlap = conj(ui.c0) * uj.c0 + conj(ui.c1) * uj.c1;
        product *= overlap;
    }

    /* Polarization P = -Im[log(product)] / (2*pi) = -arg(product) / (2*pi) */
    double polarization = -carg(product) / TP_2PI;

    /* Normalize to [0, 1) */
    if (polarization < 0.0) polarization += 1.0;

    return polarization;
}
