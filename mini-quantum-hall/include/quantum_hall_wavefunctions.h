/**
 * quantum_hall_wavefunctions.h -- Trial Wavefunctions for QHE
 *
 * Reference: Laughlin (PRL 1983), Moore & Read (NPB 1991),
 *            Jain "Composite Fermions" (2007), Read & Rezayi (PRB 1999)
 * MIT 8.511, Princeton PHY 525, Cambridge Part III
 *
 * L3-L6: Laughlin, Moore-Read, Jain-CF wavefunctions,
 *        plasma analogy, conformal field theory approach
 */

#ifndef QUANTUM_HALL_WAVEFUNCTIONS_H
#define QUANTUM_HALL_WAVEFUNCTIONS_H

#include "quantum_hall_types.h"
#include <complex.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L3: One-Particle Wavefunctions in Landau Gauge
 * ================================================================ */

/**
 * landau_wavefunction_symmetric: Landau gauge wavefunction
 * @n:    Landau level index
 * @x, y: Position coordinates (in units of ell_B)
 * @B:    Magnetic field (T)
 *
 * Returns: psi_n(x,y) (complex)
 *
 * Symmetric gauge A = (B/2)(-y, x):
 *   psi_{n,m}(r,theta) ~ r^{|m|} e^{-r^2/4} L_n^{|m|}(r^2/2) e^{i*m*theta}
 *   E_n = hbar*omega_c*(n + |m|/2 + m/2 + 1/2)
 *
 * Where L_n^{|m|} are associated Laguerre polynomials.
 * The lowest Landau level (LLL, n=0) wavefunctions are:
 *   psi_m(z) ~ z^m * exp(-|z|^2/4),  z = x + i*y
 */
double complex landau_wavefunction_symmetric(int n, int m,
                                               double x, double y, double B);

/**
 * landau_wavefunction_landau_gauge: Landau gauge wavefunction
 * @n:    Landau level index
 * @X:    Guiding center coordinate
 * @x, y: Position (in units of ell_B)
 * @B:    Magnetic field (T)
 *
 * Landau gauge A = (0, Bx, 0):
 *   psi_{n,X}(x,y) ~ H_n(x - X) * exp(-(x-X)^2/2) * exp(i*X*y)
 *
 * where H_n are Hermite polynomials.
 */
double complex landau_wavefunction_landau_gauge(int n, double X,
                                                  double x, double y, double B);

/**
 * landau_wavefunction_lowest: LLL single-particle wavefunction
 * @m:    Angular momentum quantum number
 * @z:    Complex coordinate z = x + i*y (in ell_B units)
 *
 * Returns: psi_m(z) = (1/sqrt(2*pi * 2^m * m!)) * z^m * exp(-|z|^2/4)
 *
 * The LLL basis is spanned by {z^m * exp(-|z|^2/4)} for m = 0,1,2,...
 */
double complex landau_wavefunction_lowest(int m, double complex z);

/* ================================================================
 * L6: Laughlin Wavefunction
 * ================================================================ */

/**
 * laughlin_wavefunction_value: Evaluate Laughlin wavefunction at N positions
 * @N:           Number of electrons
 * @z:           Complex coordinates z_j = x_j + i*y_j (length N)
 * @m:           Laughlin exponent (odd integer: 3,5,7,...)
 * @ell_B:       Magnetic length (m)
 *
 * Returns: Psi_L(z_1,...,z_N) = Prod_{j<k} (z_j - z_k)^m * exp(-Sum |z_j|^2/4)
 *
 * Laughlin wavefunction (PRL 1983):
 *   nu = 1/m for m odd
 *
 * Properties:
 *   1. Vanishes as (z_j - z_k)^m when two particles approach
 *      -> Jastrow factor encodes strong correlations
 *   2. All particles are in LLL (analytic function times Gaussian)
 *   3. Exact ground state of model Hamiltonian:
 *      H = Sum_i [p_i^2/(2m)] + V_0 * Sum_{j<k} delta^{(2)}(z_j-z_k)
 *      + 3-body interactions for m>1
 *   4. Quasihole at position w:
 *      Psi_w = Prod_j (z_j - w) * Psi_L
 *   5. Quasihole charge = e/m
 *
 * Complexity: O(N^2) for evaluation
 */
double complex laughlin_wavefunction_value(int N, const double complex *z,
                                             int m, double ell_B);

/**
 * laughlin_probability_density: |Psi_L|^2
 * @N, @z, @m, @ell_B: Same as above
 *
 * Returns: |Psi_L|^2 (dimensionless, unnormalized)
 */
double laughlin_probability_density(int N, const double complex *z,
                                      int m, double ell_B);

/**
 * laughlin_norm_log: Log of normalization integral via plasma analogy
 * @N:     Number of particles
 * @m:     Laughlin exponent
 *
 * Returns: log(Z) where Z = integral |Psi_L|^2 d^{2N}z
 *
 * Plasma analogy (Laughlin, 1983):
 *   |Psi_L|^2 = exp(-beta * H_plasma)
 *   beta = 2/m (for Coulomb plasma in 2D)
 *   H_plasma = -2m * Sum_{j<k} log|z_j-z_k| + (m/2) * Sum_j |z_j|^2
 *
 * The normalization integral maps to the partition function
 * of a 2D one-component plasma at inverse temperature Gamma = 2m.
 *
 * At nu = 1/m, the plasma is in a fluid phase.
 * For m >= 70, the plasma freezes -> Wigner crystal.
 */
double laughlin_norm_log(int N, int m);

/**
 * laughlin_quasihole_wavefunction: Wavefunction with n_qh quasiholes
 * @N:        Number of electrons
 * @z:        Electron coordinates (length N)
 * @n_qh:     Number of quasiholes
 * @w:        Quasihole positions (length n_qh)
 * @m:        Laughlin exponent
 * @ell_B:    Magnetic length (m)
 *
 * Returns: Psi_qh = Prod_{i=1..N} Prod_{a=1..n_qh} (z_i - w_a)
 *                   * Psi_L(z_1,...,z_N)
 *
 * Each quasihole carries charge e* = e/m and obeys fractional statistics
 * with statistical angle theta = pi/m.
 */
double complex laughlin_quasihole_wavefunction(
    int N, const double complex *z, int n_qh,
    const double complex *w, int m, double ell_B);

/* ================================================================
 * L6: Moore-Read Pfaffian State (nu = 5/2)
 * ================================================================ */

/**
 * moore_read_wavefunction_value: Evaluate Moore-Read Pfaffian state
 * @N:        Number of electrons (must be even)
 * @z:        Electron coordinates (length N)
 * @ell_B:    Magnetic length (m)
 *
 * Returns: Psi_MR = Pf(1/(z_i - z_j)) * Prod_{i<j} (z_i - z_j)^2
 *                   * exp(-Sum |z_i|^2/4)
 *
 * Moore-Read Pfaffian state (NPB 1991):
 *   nu = 1/2 (with effective m=2 Laughlin factor for FQHE at 5/2)
 *
 * This is the leading candidate for the nu = 5/2 FQHE state.
 *
 * Key properties:
 *   1. Quasiholes obey non-Abelian braiding statistics
 *   2. Ground state degeneracy on torus = 6 (for genus 1)
 *   3. Edge states: chiral Majorana fermion + charged boson
 *   4. Can be used for topological quantum computing
 *
 * The Pfaffian is:
 *   Pf(M) = (1/(2^{N/2} (N/2)!)) * Sum_{sigma in S_N}
 *           sgn(sigma) * Prod_{k=1}^{N/2} M_{sigma(2k-1),sigma(2k)}
 *
 * Complexity: O(N^2) using optimized Pfaffian algorithm
 */
double complex moore_read_wavefunction_value(int N,
    const double complex *z, double ell_B);

/**
 * pfaffian_compute: Compute Pfaffian of antisymmetric matrix
 * @A:       Antisymmetric NxN matrix (stored row-major)
 * @N:       Dimension (must be even)
 *
 * Returns: Pf(A)
 *
 * Algorithm: Hessenberg-like reduction to block-diagonal form
 * Complexity: O(N^3) (or O(N^2) using optimized methods)
 */
double complex pfaffian_compute(const double complex *A, int N);

/**
 * moore_read_quasihole: Moore-Read with 2n quasiholes
 * @N:           Number of electrons (even)
 * @z:           Electron coordinates
 * @n_qh:        Number of quasihole pairs (each pair = 2 qh)
 * @w:           Quasihole positions (length 2*n_qh)
 * @ell_B:       Magnetic length (m)
 *
 * Non-Abelian quasiholes: the ground state degeneracy grows as
 * 2^{n_qh - 1} (for 2*n_qh quasiholes).
 *
 * This degeneracy is the basis for topological quantum computing:
 * braiding quasiholes implements unitary transformations
 * in the degenerate ground-state subspace.
 */
double complex moore_read_quasihole(int N, const double complex *z,
    int n_qh, const double complex *w, double ell_B);

/* ================================================================
 * L6: Jain Composite Fermion Wavefunctions
 * ================================================================ */

/**
 * jain_cf_wavefunction: Jain composite fermion wavefunction
 * @N:      Number of electrons
 * @z:      Electron coordinates (length N)
 * @p:      CF Landau level filling (integer)
 * @ell_B:  Magnetic length (m)
 *
 * Returns: Psi_CF = P_LLL [ Phi_p * Prod_{i<j} (z_i-z_j)^{2m} ]
 *
 * where Phi_p is the Slater determinant of p filled CF Landau levels
 * (which is the IQHE wavefunction for nu* = p)
 * and P_LLL is the lowest Landau level projection operator.
 *
 * For m=1: Jain sequence nu = p/(2p+1)
 *   p=1 -> nu=1/3 (Laughlin)
 *   p=2 -> nu=2/5
 *   p=3 -> nu=3/7
 *
 * Theorem (Jain, 1989): CF wavefunctions capture >99% overlap
 *   with exact diagonalization ground states.
 *
 * Complexity: O(N! * ...) — typically evaluated via Monte Carlo
 */
double complex jain_cf_wavefunction(int N, const double complex *z,
                                      int p, double ell_B);

/**
 * jain_cf_lll_projection: LLL projection of a wavefunction
 * @N:        Number of particles
 * @psi:      Input wavefunction values at positions z (length N_grid)
 * @z:        Coordinate grid (length N_grid)
 * @N_grid:   Grid size
 * @result:   [out] LLL-projected wavefunction (length N_grid)
 *
 * LLL projection: replace z-bar derivatives with z derivatives
 *   P_LLL: z* -> 2 * d/dz  (acting on analytic part)
 *
 * For Jain CF construction, the projection removes anti-holomorphic
 * dependence introduced by the Slater determinant of CF states.
 */
void jain_cf_lll_projection(int N, const double complex *psi,
                             const double complex *z, int N_grid,
                             double complex *result);

/* ================================================================
 * L6: Read-Rezayi Parafermion States (nu = k/(kM+2))
 * ================================================================ */

/**
 * read_rezayi_zk_wavefunction: Z_k parafermion FQHE state
 * @N:        Number of electrons (multiple of k)
 * @z:        Electron coordinates (length N)
 * @k:        Parafermion order (k=2 -> Moore-Read, k=3 -> RR N=3)
 * @M:        Laughlin exponent for charge part
 * @ell_B:    Magnetic length (m)
 *
 * Read-Rezayi states (PRB 1999):
 *   nu = k/(kM + 2)
 *
 * For k=2, M=1: nu = 2/(2*1+2) = 1/2 (Moore-Read / 5/2)
 * For k=3, M=1: nu = 3/5 (Read-Rezayi, candidate for 12/5)
 *
 * Edge theory: SU(2)_k WZW conformal field theory
 * Quasiholes: Z_k parafermions (non-Abelian for k>1)
 *
 * Ground state degeneracy on torus = (k+1)(k+2)/2
 */
double complex read_rezayi_zk_wavefunction(int N, const double complex *z,
    int k, int M, double ell_B);

/* ================================================================
 * L6: Halperin Multicomponent Wavefunctions
 * ================================================================ */

/**
 * halperin_mmn_wavefunction: Halperin (m,m,n) bilayer wavefunction
 * @N1:       Number of particles in layer 1
 * @N2:       Number of particles in layer 2
 * @z1:       Coordinates layer 1 (length N1)
 * @z2:       Coordinates layer 2 (length N2)
 * @m:        Intralayer exponent
 * @n:        Interlayer exponent
 * @ell_B:    Magnetic length (m)
 *
 * Psi = Prod_{i<j in 1} (z1_i - z1_j)^m
 *     * Prod_{i<j in 2} (z2_i - z2_j)^m
 *     * Prod_{i in 1, j in 2} (z1_i - z2_j)^n
 *     * exp(-Sum |z1|^2/4 - Sum |z2|^2/4)
 *
 * Filling factor: nu = nu_1 + nu_2 = 2/(m+n) (balanced case)
 *
 * (3,3,1) state: nu = 1/2 bilayer — candidate for nu=1/2 in wide wells
 * (3,3,2) state: nu = 2/5 bilayer
 */
double complex halperin_mmn_wavefunction(
    int N1, int N2, const double complex *z1, const double complex *z2,
    int m, int n, double ell_B);

/* ================================================================
 * L3: Associated Laguerre and Hermite Polynomials
 * ================================================================ */

/**
 * associated_laguerre: Evaluate L_n^alpha(x)
 * @n:      Polynomial degree
 * @alpha:  Associated parameter
 * @x:      Argument
 *
 * Returns: L_n^alpha(x)
 *
 * Rodrigues formula:
 *   L_n^alpha(x) = (x^{-alpha}*e^x / n!) * d^n/dx^n (x^{n+alpha} * e^{-x})
 *
 * Recurrence:
 *   L_0^alpha(x) = 1
 *   L_1^alpha(x) = 1 + alpha - x
 *   (n+1)*L_{n+1}^alpha = (2n+1+alpha-x)*L_n^alpha - (n+alpha)*L_{n-1}^alpha
 */
double associated_laguerre(int n, double alpha, double x);

/**
 * hermite_polynomial: Evaluate Hermite polynomial H_n(x)
 * @n: Degree
 * @x: Argument
 *
 * Returns: H_n(x)
 *
 * Recurrence:
 *   H_0(x) = 1, H_1(x) = 2x
 *   H_{n+1}(x) = 2x*H_n(x) - 2n*H_{n-1}(x)
 *
 * Used in Landau gauge wavefunctions
 */
double hermite_polynomial(int n, double x);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_HALL_WAVEFUNCTIONS_H */
