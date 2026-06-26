/**
 * majorana.h — Majorana Zero Modes and Topological Superconductivity
 *
 * L1 Definition: A Majorana fermion is a particle that is its own
 * antiparticle, satisfying gamma_dagger = gamma. In condensed matter,
 * Majorana zero modes (MZMs) emerge as zero-energy bound states at
 * defects or boundaries of topological superconductors.
 *
 * L2 Core Concept: MZMs obey non-Abelian braiding statistics, making them
 * promising for topological quantum computation.
 *
 * L6 Canonical System: Kitaev chain is the minimal 1D model hosting MZMs.
 *
 * Key references:
 *   Kitaev, Phys. Usp. 44, 131 (2001)
 *   Alicea, Rep. Prog. Phys. 75, 076501 (2012)
 *   Beenakker, Annu. Rev. Condens. Matter Phys. 4, 113 (2013)
 */

#ifndef MAJORANA_H
#define MAJORANA_H

#include "topological_phase.h"

/* =========================================================================
 * Majorana Representation (L1: Definitions)
 * ========================================================================= */

/**
 * tp_majorana_transform — Bogoliubov transformation to Majorana basis.
 *
 * For a spinless fermion on site i, we define two Majorana operators:
 *   gamma_{i,A} = c_i + c+_i
 *   gamma_{i,B} = -i (c_i - c+_i)
 *
 * These are Hermitian, square to 1, and anticommute:
 *   {gamma_a, gamma_b} = 2*delta_ab
 *
 * In the Kitaev chain, the Hamiltonian in Majorana basis reveals the
 * topological nature: unpaired Majorana operators at chain ends.
 *
 * This function transforms the Nambu spinor (u, v) of a BdG eigenstate
 * into the Majorana amplitudes (gamma_A, gamma_B) on each site.
 *
 * @param u        particle component, length N
 * @param v        hole component, length N
 * @param N        number of sites
 * @param gamma_A  output Majorana A amplitudes (real part), length N
 * @param gamma_B  output Majorana B amplitudes (imag part), length N
 */
void tp_majorana_transform(const double complex *u, const double complex *v,
                            size_t N,
                            double *gamma_A, double *gamma_B);

/**
 * tp_is_majorana_zero_mode — test whether a BdG eigenstate is an MZM.
 *
 * An MZM satisfies:
 *   1. Energy E ≈ 0 (within tolerance eps)
 *   2. Particle-hole symmetry: u_n ≈ v*_n (up to phase)
 *   3. Exponential localization at an edge
 *
 * This function checks conditions 1 and 2.
 *
 * @param u     particle component, length N
 * @param v     hole component, length N
 * @param N     number of sites
 * @param E     eigenvalue
 * @param eps   energy tolerance
 * @return      1 if MZM, 0 otherwise
 */
int tp_is_majorana_zero_mode(const double complex *u,
                              const double complex *v,
                              size_t N, double E, double eps);

/* =========================================================================
 * Pfaffian Invariant (L3: Mathematical Structure)
 * ========================================================================= */

/**
 * tp_pfaffian_2x2 — Pfaffian of a 2x2 skew-symmetric matrix.
 *
 * For A = [[0, a], [-a, 0]], Pf(A) = a.
 *
 * The Pfaffian is central to Kitaev's Z2 invariant: the topological
 * index is related to sgn(Pf[H(k=0)]) * sgn(Pf[H(k=pi)]).
 *
 * @param a01  upper-right element of skew-symmetric matrix
 * @return     Pfaffian
 */
double tp_pfaffian_2x2(double complex a01);

/**
 * tp_pfaffian_4x4 — Pfaffian of a 4x4 skew-symmetric matrix.
 *
 * For A = -A^T of even dimension 2n:
 *   Pf(A) = (1 / (2^n n!)) Sum_{sigma in S_2n} sgn(sigma) Prod A_{sigma(2i-1),sigma(2i)}
 *
 * For 4x4: Pf = A[0][1]*A[2][3] - A[0][2]*A[1][3] + A[0][3]*A[1][2]
 *
 * @param A  skew-symmetric 4x4 matrix (flattened, row-major)
 * @return   Pfaffian (complex)
 */
double complex tp_pfaffian_4x4(const double complex *A);

/* =========================================================================
 * Kitaev Chain Real-Space Diagonalization (L5: Computational Methods)
 * ========================================================================= */

/**
 * tp_kitaev_chain_bdg — construct Kitaev chain BdG Hamiltonian in real space.
 *
 * The real-space BdG Hamiltonian for an N-site Kitaev chain:
 *   H = Sum_{i=1}^{N} [ -mu c+_i c_i - t(c+_{i+1}c_i + h.c.)
 *                       + Delta(c_{i+1}c_i + h.c.) ]
 *     + (1/2) Sum_i mu
 *
 * In Nambu basis psi = (c_1, ..., c_N, c+_1, ..., c+_N)^T, H is 2N x 2N.
 * The upper-left NxN block is the particle Hamiltonian; the lower-right
 * is the hole Hamiltonian = -particle* (due to PH symmetry).
 *
 * @param N       number of sites
 * @param t       hopping amplitude
 * @param Delta   pairing amplitude
 * @param mu      chemical potential
 * @param H_out   output matrix 2N x 2N, row-major (caller allocates 4*N*N)
 */
void tp_kitaev_chain_bdg(size_t N, double t, double Delta, double mu,
                          double complex *H_out);

/**
 * tp_kitaev_chain_diagonalize — full diagonalization of Kitaev chain.
 *
 * Solves H psi_n = E_n psi_n for the 2N x 2N BdG matrix.
 * Returns all eigenvalues and the zero-mode wavefunctions (if any).
 *
 * Uses LAPACK-style tridiagonalization + QR, implemented directly
 * for the real symmetric matrix obtained by transforming to Majorana
 * basis where H is purely real.
 *
 * @param N        number of sites
 * @param t, Delta, mu  model parameters
 * @param evals    output eigenvalues (length 2N), sorted ascending
 * @param zero_L   output left MZM wavefunction (u_N, v_N, length 2N)
 * @param zero_R   output right MZM wavefunction
 * @param n_zero   output: number of zero modes found (0, 1, or 2)
 * @return         0 on success
 */
int tp_kitaev_chain_diagonalize(size_t N, double t, double Delta, double mu,
                                 double *evals,
                                 double *zero_L, double *zero_R,
                                 int *n_zero);

/* =========================================================================
 * Topological Superconductor Phase Diagram (L6: Canonical Problem)
 * ========================================================================= */

/**
 * tp_tsc_phase_diagram — phase diagram of a topological superconductor.
 *
 * Scans the (mu, Delta) or (mu, t) parameter space to map out the
 * topological and trivial phases.
 *
 * @param t            hopping (fixed parameter)
 * @param mu_min       minimum chemical potential
 * @param mu_max       maximum chemical potential
 * @param Delta_min    minimum pairing
 * @param Delta_max    maximum pairing
 * @param N            resolution of scan grid
 * @param topo_map     output: 1=topological, 0=trivial (N x N)
 * @return             0 on success
 */
int tp_tsc_phase_diagram(double t,
                          double mu_min, double mu_max,
                          double Delta_min, double Delta_max,
                          size_t N, int *topo_map);

/* =========================================================================
 * Majorana Polarization (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_majorana_polarization — bulk polarization of Kitaev chain.
 *
 * The Berry-phase polarization P = (1/2pi) Integral A(k) dk mod 1
 * distinguishes topological (P = 1/2) from trivial (P = 0) phases
 * in 1D topological superconductors (and insulators).
 *
 * This is the 1D analog of the Chern number and is related to
 * the position of Wannier centers relative to the unit cell.
 *
 * @param mesh   1D BZ mesh
 * @param t, Delta, mu  Kitaev chain parameters
 * @return       polarization in units of electron charge
 */
double tp_majorana_polarization(const tp_bz_mesh_1d *mesh,
                                 double t, double Delta, double mu);

#endif /* MAJORANA_H */
