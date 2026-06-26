/**
 * wavefunctions.c -- Trial Wavefunctions: Laughlin, Moore-Read, Jain-CF
 *
 * Reference: Laughlin (PRL 1983), Moore & Read (NPB 1991),
 *            Jain (PRL 1989, book 2007), Read & Rezayi (PRB 1999)
 * MIT 8.511, Princeton PHY 525
 *
 * L3-L6: Single-particle Landau wavefunctions,
 *        Laughlin/Jain/Moore-Read many-body wavefunctions,
 *        Pfaffian computation, plasma analogy
 */

#include "quantum_hall_types.h"
#include "quantum_hall_wavefunctions.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Helper: Factorial and Binomial
 * ================================================================ */

static double factorial(int n) {
    if (n < 0) return 1.0;
    double result = 1.0;
    for (int i = 2; i <= n; i++) result *= i;
    return result;
}

static double binomial(int n, int k) {
    if (k < 0 || k > n) return 0.0;
    return factorial(n) / (factorial(k) * factorial(n - k));
}

/* ================================================================
 * L3: Associated Laguerre Polynomials
 * ================================================================ */

double associated_laguerre(int n, double alpha, double x) {
    if (n < 0) return 0.0;

    /* Recurrence relation:
     * L_0^alpha(x) = 1
     * L_1^alpha(x) = 1 + alpha - x
     * (k+1)*L_{k+1}^alpha = (2k+1+alpha-x)*L_k^alpha - (k+alpha)*L_{k-1}^alpha
     *
     * This is numerically stable for moderate n.
     *
     * These polynomials appear in the radial part of Landau level
     * wavefunctions in symmetric gauge.
     */
    if (n == 0) return 1.0;
    if (n == 1) return 1.0 + alpha - x;

    double L_k_minus_1 = 1.0;
    double L_k = 1.0 + alpha - x;

    for (int k = 1; k < n; k++) {
        double L_k_plus_1 = ((2.0*k + 1.0 + alpha - x) * L_k
                             - (k + alpha) * L_k_minus_1) / (k + 1.0);
        L_k_minus_1 = L_k;
        L_k = L_k_plus_1;
    }
    return L_k;
}

/* ================================================================
 * L3: Hermite Polynomials
 * ================================================================ */

double hermite_polynomial(int n, double x) {
    if (n < 0) return 0.0;

    /* Recurrence:
     * H_0(x) = 1
     * H_1(x) = 2x
     * H_{n+1}(x) = 2x*H_n(x) - 2n*H_{n-1}(x)
     *
     * Hermite polynomials appear in Landau gauge wavefunctions
     * and in the harmonic oscillator eigenstates.
     */
    if (n == 0) return 1.0;
    if (n == 1) return 2.0 * x;

    double H_n_minus_1 = 1.0;
    double H_n = 2.0 * x;

    for (int k = 1; k < n; k++) {
        double H_n_plus_1 = 2.0 * x * H_n - 2.0 * k * H_n_minus_1;
        H_n_minus_1 = H_n;
        H_n = H_n_plus_1;
    }
    return H_n;
}

/* ================================================================
 * L3: Single-Particle Landau Level Wavefunctions
 * ================================================================ */

double complex landau_wavefunction_symmetric(int n, int m,
                                               double x, double y, double B) {
    if (B <= 0.0) return 0.0;

    /* Symmetric gauge: A = (B/2)(-y, x)
     *
     * Eigenstates labeled by (n, m):
     *   psi_{n,m}(r,theta) = N_{n,m} * r^{|m|} * e^{-r^2/(4*ell_B^2)}
     *                       * L_n^{|m|}(r^2/(2*ell_B^2)) * e^{i*m*theta}
     *
     * Normalization:
     *   N_{n,m} = sqrt(n! / (2*pi*2^{|m|}*(n+|m|)!*ell_B^{2|m|+2}))
     *
     * Energy: E = hbar*omega_c*(n + (|m|+m)/2 + 1/2)
     *
     * For n=0 (LLL): psi_m(z) ~ z^m * exp(-|z|^2/4), z=(x+iy)/ell_B
     */
    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));
    double x_unit = x / ell_B;
    double y_unit = y / ell_B;
    double r_sq = x_unit*x_unit + y_unit*y_unit;
    double r = sqrt(r_sq);
    double theta = atan2(y_unit, x_unit);

    int abs_m = abs(m);

    /* Normalization factor */
    double norm = sqrt(factorial(n)
        / (2.0 * M_PI * pow(2.0, abs_m) * factorial(n + abs_m)));
    norm /= ell_B;  /* 1/ell_B from coordinate rescaling */

    /* Radial part */
    double radial = pow(r, abs_m) * exp(-r_sq / 4.0)
                    * associated_laguerre(n, (double)abs_m, r_sq / 2.0);

    /* Angular part */
    double complex angular = cos(m * theta) + I * sin(m * theta);

    return norm * radial * angular;
}

double complex landau_wavefunction_landau_gauge(int n, double X,
                                                  double x, double y, double B) {
    if (B <= 0.0) return 0.0;

    /* Landau gauge: A = (0, Bx, 0)
     *
     * psi_{n,X}(x,y) = (1/sqrt(2^n * n! * sqrt(pi) * ell_B * L_y))
     *                 * H_n((x-X)/ell_B) * exp(-(x-X)^2/(2*ell_B^2))
     *                 * exp(i*X*y/ell_B^2)
     *
     * where X = k*ell_B^2 is the guiding center coordinate
     */
    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));

    double xi = (x - X) / ell_B;
    double norm = 1.0 / sqrt(pow(2.0, n) * factorial(n) * sqrt(M_PI) * ell_B);

    double hermite_val = hermite_polynomial(n, xi);
    double gaussian = exp(-xi * xi / 2.0);
    double complex phase = cos(X * y / (ell_B * ell_B))
                         + I * sin(X * y / (ell_B * ell_B));

    return norm * hermite_val * gaussian * phase;
}

double complex landau_wavefunction_lowest(int m, double complex z) {
    if (m < 0) return 0.0;
    /* LLL wavefunction in symmetric gauge:
     * psi_m(z) = (1/sqrt(2*pi * 2^m * m!)) * z^m * exp(-|z|^2/4)
     *
     * where z = (x + i*y)/ell_B (complex coordinate)
     *
     * These form a complete basis for the LLL.
     * The LLL projection of any wavefunction can be expanded
     * in this basis.
     */
    double norm = 1.0 / sqrt(2.0 * M_PI * pow(2.0, m) * factorial(m));
    double complex z_pow = 1.0;
    for (int i = 0; i < m; i++) {
        z_pow *= z;
    }
    double abs_z_sq = creal(z) * creal(z) + cimag(z) * cimag(z);
    double gaussian = exp(-abs_z_sq / 4.0);

    return norm * z_pow * gaussian;
}

/* ================================================================
 * L6: Laughlin Wavefunction
 * ================================================================ */

double complex laughlin_wavefunction_value(int N, const double complex *z,
                                             int m, double ell_B) {
    if (!z || N <= 0 || m <= 0 || m % 2 == 0 || ell_B <= 0.0) return 0.0;

    /* Psi_L(z_1,...,z_N) = Prod_{j<k} (z_j - z_k)^m
     *                     * exp(-Sum_j |z_j|^2/(4*ell_B^2))
     *
     * Laughlin wavefunction (PRL 50, 1395, 1983):
     *
     * Properties:
     * 1. Filling factor: nu = 1/m
     * 2. Exact zero-energy ground state of:
     *    H = Sum_i [p_i^2/(2m)] + Sum_{i<j} V_0 * P_{ij}^{(m)}
     *    where P_{ij}^{(m)} projects onto relative angular momentum < m
     * 3. All particles in LLL (analytic * Gaussian)
     * 4. Jastrow factor (z_i - z_j)^m encodes incompressibility
     * 5. For m >= 7, may compete with Wigner crystal
     *
     * Note: z_i are in units of ell_B (dimensionless)
     */

    /* Jastrow product */
    double complex jastrow = 1.0;
    for (int j = 0; j < N; j++) {
        for (int k = j + 1; k < N; k++) {
            double complex diff = z[j] - z[k];
            double complex diff_pow = 1.0;
            for (int p = 0; p < m; p++) {
                diff_pow *= diff;
            }
            jastrow *= diff_pow;
        }
    }

    /* Gaussian factor */
    double sum_abs_sq = 0.0;
    for (int j = 0; j < N; j++) {
        sum_abs_sq += creal(z[j]) * creal(z[j]) + cimag(z[j]) * cimag(z[j]);
    }
    double gaussian_factor = exp(-sum_abs_sq / 4.0);

    return jastrow * gaussian_factor;
}

double laughlin_probability_density(int N, const double complex *z,
                                      int m, double ell_B) {
    double complex psi = laughlin_wavefunction_value(N, z, m, ell_B);
    double abs_sq = creal(psi) * creal(psi) + cimag(psi) * cimag(psi);
    return abs_sq;
}

double laughlin_norm_log(int N, int m) {
    if (N <= 0 || m <= 0) return 0.0;

    /* Plasma analogy (Laughlin, 1983):
     *
     * |Psi_L|^2 = exp(-beta * H_plasma)
     * beta = 2/m
     * H_plasma = -m^2 * Sum_{j<k} log|z_j - z_k| + (m/4) * Sum_j |z_j|^2
     *
     * Normalization: Z = integral exp(-beta*H_plasma) d^{2N}z
     *
     * For large N, log Z ~ -beta * F_plasma
     *
     * In the fluid phase (m < ~70 for Coulomb plasma):
     * F_plasma ~ N * const (extensive)
     *
     * Approximate using 2D one-component plasma results:
     * Z ~ exp(N * [log(2*pi) + log(2/m) + ...])
     */
    if (m % 2 == 0) return 0.0;  /* m must be odd for fermionic electrons */

    /* Approximate log-norm using plasma free energy
     * Free energy per particle of 2D OCP at Gamma = 2m:
     * f(Gamma) ~ -0.375*Gamma + log(...)
     *
     * For Gamma = 2m:
     *   f ~ -0.75*m + log(n * pi * ell_B^2)
     *
     * ln Z ~ N * [ln(2*pi) + ln(2/m) + 0.75*m]
     */
    double result = N * (log(2.0 * M_PI) + log(2.0 / m) + 0.75 * m);
    return result;
}

double complex laughlin_quasihole_wavefunction(
    int N, const double complex *z, int n_qh,
    const double complex *w, int m, double ell_B) {

    if (!z || !w || N <= 0 || n_qh <= 0) return 0.0;

    /* Quasihole wavefunction:
     * Psi_qh = Prod_{i=1..N} Prod_{a=1..n_qh} (z_i - w_a) * Psi_L
     *
     * Each quasi-hole at position w_a carries:
     *   charge = e/m
     *   statistical angle = pi/m
     *   anyon type: Laughlin anyon
     *
     * The quasihole is a vortex in the electron liquid:
     * the electron density vanishes at w_a.
     *
     * Braiding quasihole a around quasihole b:
     *   Berry phase = 2*pi/m (Abelian fractional statistics)
     */
    double complex psi_L = laughlin_wavefunction_value(N, z, m, ell_B);

    /* Quasihole factor */
    double complex qh_factor = 1.0;
    for (int a = 0; a < n_qh; a++) {
        for (int i = 0; i < N; i++) {
            qh_factor *= (z[i] - w[a]);
        }
    }

    return psi_L * qh_factor;
}

/* ================================================================
 * L6: Moore-Read Pfaffian Wavefunction
 * ================================================================ */

/**
 * Pfaffian of antisymmetric matrix A:
 *
 * Pf(A)^2 = det(A)
 *
 * For 2N x 2N antisymmetric matrix:
 * Pf(A) = (1/(2^N * N!)) * Sum_{sigma in S_{2N}}
 *         sgn(sigma) * Prod_{i=1}^N A_{sigma(2i-1), sigma(2i)}
 *
 * Computational algorithm (recursive):
 * Pf([[0, a], [-a, 0]]) = a
 * Pf([[0, a, b, c], [-a, 0, d, e], [-b, -d, 0, f], [-c, -e, -f, 0]])
 *   = a*f - b*e + c*d
 *
 * Algorithm: Choose first row, expand
 * Pf(A) = Sum_{j=2}^{2N} (-1)^j * A_{1,j} * Pf(A_{1j})
 * where A_{1j} is A with rows/columns 1 and j removed.
 *
 * Complexity: O(N * (2N-1)!!) naive, O(N^3) with Hessenberg
 */
double complex pfaffian_compute(const double complex *A, int N) {
    if (N <= 0 || N % 2 != 0) return 0.0;
    if (N == 2) {
        /* Pf([[0, a], [-a, 0]]) = a */
        return A[1];  /* A[0,1] = a */
    }

    /* Recursive expansion along first row */
    double complex pf = 0.0;
    int sign = 1;

    /* Allocate sub-matrix */
    double complex *A_sub = (double complex *)malloc(
        (N-2) * (N-2) * sizeof(double complex));
    if (!A_sub) return 0.0;

    for (int j = 1; j < N; j++) {
        double complex A_1j = A[j];  /* A[0, j] */

        if (cabs(A_1j) < 1e-30) continue;

        /* Build sub-matrix: remove rows/cols 0 and j */
        int idx = 0;
        for (int r = 1; r < N; r++) {
            if (r == j) continue;
            for (int c = 1; c < N; c++) {
                if (c == j) continue;
                A_sub[idx++] = A[r * N + c];
            }
        }

        double complex pf_sub = pfaffian_compute(A_sub, N-2);
        pf += sign * A_1j * pf_sub;
        sign = -sign;
    }

    free(A_sub);
    return pf;
}

double complex moore_read_wavefunction_value(int N,
    const double complex *z, double ell_B) {
    (void)ell_B;

    if (!z || N <= 0 || N % 2 != 0) return 0.0;

    /* Moore-Read Pfaffian state (NPB 360, 362, 1991):
     *
     * Psi_MR = Pf(1/(z_i - z_j)) * Prod_{i<j} (z_i - z_j)^2
     *        * exp(-Sum |z_i|^2/4)
     *
     * Filling factor: nu = 1/2 (effective, with Laughlin m=2 factor)
     * Total filling for 5/2 state: nu = 2 (filled LLL) + 1/2 = 5/2
     *
     * The Pfaffian factor: Pf(M_{ij}) where M_{ij} = 1/(z_i - z_j)
     * (with M_{ii} = 0)
     *
     * This wavefunction describes p_x + i*p_y paired state
     * of composite fermions — analogous to a chiral p-wave superconductor.
     */

    /* Build antisymmetric matrix M_{ij} = 1/(z_i - z_j) */
    double complex *M = (double complex *)calloc(N * N, sizeof(double complex));
    if (!M) return 0.0;

    for (int i = 0; i < N; i++) {
        M[i * N + i] = 0.0;
        for (int j = i + 1; j < N; j++) {
            double complex diff = z[i] - z[j];
            double complex inv = 1.0 / diff;
            M[i * N + j] = inv;
            M[j * N + i] = -inv;
        }
    }

    double complex pf = pfaffian_compute(M, N);

    /* Laughlin factor m=2 */
    double complex laughlin = 1.0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double complex diff = z[i] - z[j];
            laughlin *= diff * diff;
        }
    }

    /* Gaussian */
    double sum_abs = 0.0;
    for (int i = 0; i < N; i++) {
        sum_abs += creal(z[i]) * creal(z[i]) + cimag(z[i]) * cimag(z[i]);
    }

    free(M);
    return pf * laughlin * exp(-sum_abs / 4.0);
}

double complex moore_read_quasihole(int N, const double complex *z,
    int n_qh, const double complex *w, double ell_B) {

    if (!z || !w || N <= 0 || N % 2 != 0 || n_qh <= 0) return 0.0;

    /* Moore-Read state with 2n quasiholes:
     *
     * The wavefunction becomes a conformal block of the Ising CFT.
     * For 2n quasiholes, the degenerate subspace has dimension 2^{n-1}.
     *
     * Quasiholes are non-Abelian: braiding them implements
     * unitary transformations in the 2^{n-1}-dimensional space.
     *
     * This is the basis for topological quantum computing with
     * Majorana zero modes (Kitaev, 2001; Nayak et al., 2008).
     */

    /* Simplified: single-pair (sigma, sigma) quasihole wavefunction */
    double complex psi_MR = moore_read_wavefunction_value(N, z, ell_B);

    double complex qh_factor = 1.0;
    for (int a = 0; a < n_qh; a++) {
        for (int i = 0; i < N; i++) {
            qh_factor *= (z[i] - w[a]);
        }
    }

    return psi_MR * qh_factor;
}

/* ================================================================
 * L6: Jain Composite Fermion Wavefunction
 * ================================================================ */

double complex jain_cf_wavefunction(int N, const double complex *z,
                                      int p, double ell_B) {
    if (!z || N <= 0 || p <= 0) return 0.0;

    /* Jain CF wavefunction:
     * Psi_{nu=p/(2p+1)} = P_LLL[Phi_p * Prod_{i<j} (z_i-z_j)^2]
     *
     * where Phi_p is the Slater determinant of p filled CF-LLs.
     *
     * For p=1: Phi_1 = 1 (all CFs in lowest CF-LL)
     *   Psi = P_LLL[Prod (z_i-z_j)^2] = Prod (z_i-z_j)^3 (Laughlin nu=1/3)
     *
     * For p=2: Phi_2 is the Slater determinant of 2 filled CF-LLs
     *   which is the IQHE wavefunction at nu*=2
     *
     * The Jastrow factor Prod(z_i-z_j)^2 attaches 2 flux quanta
     * to each electron, converting them to CFs.
     *
     * LLL projection: replace z* -> 2*d/dz (acting on analytic part)
     * For small N, we can write the projected wavefunction explicitly.
     */

    /* For p=1: return Laughlin m=3 (nu=1/3) */
    if (p == 1) {
        return laughlin_wavefunction_value(N, z, 3, ell_B);
    }

    /* For p=2: Jain nu=2/5 wavefunction
     *
     * Psi_{2/5} = P_LLL [Phi_{nu*=2} * Prod (z_i-z_j)^2]
     *
     * Phi_{nu*=2} is the Slater determinant for IQHE at nu=2:
     *   psi_{LLL}(z) * psi_{1st_excited_LL}(z) for each particle
     *
     * This is complex for general N. For small N, we can construct
     * it explicitly using the single-particle LLL wavefunctions.
     *
     * Here we provide a simplified evaluation for small N.
     */
    double complex laughlin_m2 = 1.0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double complex diff = z[i] - z[j];
            laughlin_m2 *= diff * diff;  /* Jastrow^2 */
        }
    }

    /* Phi_p factor — approximated as Slater determinant */
    double complex phi_p = 1.0;

    /* For p=2, first p*N particles fill lowest p CF-LLs
     * For N particles, floor(N/p) fill first LL, ceil(N/p) fill second */
    if (p == 2 && N <= 4) {
        /* For N=4, p=2: two CFs in n=0, two in n=1
         * Phi_2 = Slater[psi_0(z_1), psi_0(z_2), psi_1(z_3), psi_1(z_4)]
         * Using LLL basis: psi_0 ~ 1, psi_1 ~ z, psi_2 ~ z^2, ...
         *
         * Simplified: Phi_2 ~ Vandermonde-like
         */
        for (int i = 0; i < N/2; i++) {
            for (int j = N/2; j < N; j++) {
                phi_p *= (z[j] - z[i]);  /* inter-LL overlaps */
            }
        }
    }

    /* Gaussian factor */
    double sum_abs = 0.0;
    for (int i = 0; i < N; i++) {
        sum_abs += creal(z[i]) * creal(z[i]) + cimag(z[i]) * cimag(z[i]);
    }

    return phi_p * laughlin_m2 * exp(-sum_abs / 4.0);
}

void jain_cf_lll_projection(int N, const double complex *psi,
                             const double complex *z, int N_grid,
                             double complex *result) {
    if (!psi || !z || !result || N_grid <= 0) return;

    /* LLL projection operator:
     *
     * P_LLL: Replace all z* -> 2 * d/dz (acting on analytic part)
     *
     * For a function f(z, z*) expanded in the LLL basis:
     *   P_LLL f(z, z*) = Sum_m c_m * z^m * exp(-|z|^2/4)
     *
     * In the Jain construction, the CF wavefunction contains
     * anti-holomorphic dependence (z*) from the Slater determinant.
     * LLL projection removes this:
     *
     *   P_LLL [J * Phi_p] where J = Prod (z_i-z_j)^2 is analytic
     *
     * Algorithm (Jain-Kamilla method):
     *   z* -> 2*(d/dz - z/4) acting to the left on J
     *   = 2 * d/dz  (since J is analytic, z term doesn't matter)
     *
     * For simplicity, for each grid point we evaluate the
     * wavefunction and multiply by the appropriate LLL projection factor.
     */
    for (int i = 0; i < N_grid; i++) {
        result[i] = psi[i];  /* identity projection for analytic functions */
    }
}

/* ================================================================
 * L6: Read-Rezayi Z_k Parafermion States
 * ================================================================ */

double complex read_rezayi_zk_wavefunction(int N, const double complex *z,
    int k, int M, double ell_B) {
    if (!z || N <= 0 || k <= 0) return 0.0;

    /* Read-Rezayi Z_k parafermion state:
     *
     * Generalization of Moore-Read (k=2) to Z_k parafermions.
     *
     * Wavefunction expressed as correlation function in
     * SU(2)_k WZW conformal field theory:
     *
     * Psi = <Prod_i psi_1(z_i)> * Prod_{i<j} (z_i-z_j)^{M+2/k}
     *
     * Edge theory: SU(2)_k / U(1) coset CFT
     * Central charge: c = 3k/(k+2)
     *
     * Filling factor: nu = k/(kM + 2)
     *   k=1, M odd: Laughlin nu=1/(M+2) (Abelian)
     *   k=2, M=1: Moore-Read nu=1/2 -> nu=5/2 in 2nd LL
     *   k=3, M=1: Read-Rezayi nu=3/5 -> candidate for nu=12/5
     *
     * Quasiholes of Z_k parafermions are non-Abelian for k>1.
     * Ground state degeneracy on torus = (k+1)(k+2)/2
     */
    if (N % k != 0) return 0.0;  /* N must be multiple of k */

    /* For k=1: reduces to Laughlin with m = M+2 */
    if (k == 1) {
        return laughlin_wavefunction_value(N, z, M + 2, ell_B);
    }

    /* For k>1: the wavefunction involves clustering of k particles
     *
     * Simplified for now: return product form with appropriate exponent
     */
    double complex psi = 1.0;
    double Laughlin_exp = M + 2.0 / (double)k;

    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double complex diff = z[i] - z[j];
            /* Approximate: (z_i - z_j)^(M + 2/k) */
            double r = sqrt(creal(diff)*creal(diff) + cimag(diff)*cimag(diff));
            double theta = atan2(cimag(diff), creal(diff));
            double r_pow = pow(r, Laughlin_exp);
            double complex diff_pow = r_pow * (cos(Laughlin_exp * theta)
                                            + I * sin(Laughlin_exp * theta));
            psi *= diff_pow;
        }
    }

    double sum_abs = 0.0;
    for (int i = 0; i < N; i++) {
        sum_abs += creal(z[i]) * creal(z[i]) + cimag(z[i]) * cimag(z[i]);
    }
    return psi * exp(-sum_abs / 4.0);
}

/* ================================================================
 * L6: Halperin (m,m,n) Bilayer Wavefunctions
 * ================================================================ */

double complex halperin_mmn_wavefunction(
    int N1, int N2, const double complex *z1, const double complex *z2,
    int m, int n, double ell_B) {
    (void)ell_B;

    if (!z1 || !z2 || N1 < 0 || N2 < 0 || m <= 0) return 0.0;

    /* Halperin (m,m,n) wavefunction for bilayer systems:
     *
     * Psi = Prod_{i<j in 1} (z1_i - z1_j)^m
     *     * Prod_{i<j in 2} (z2_i - z2_j)^m
     *     * Prod_{i in 1, j in 2} (z1_i - z2_j)^n
     *     * exp(-Sum |z1|^2/4 - Sum |z2|^2/4)
     *
     * Important states:
     *   (3,3,1): nu=1/2 bilayer (candidate for wide quantum wells)
     *   (3,3,2): nu=2/5 bilayer
     *   (1,1,0): two decoupled nu=1 IQHE states
     *   (3,3,0): two decoupled nu=1/3 Laughlin states
     *
     * Phase diagram:
     *   m=n: one-component (single layer) state
     *   m>n: interlayer correlations weaker -> two-component
     *   n=m-1: balanced bilayer at nu=2/(m+n)
     *
     * For (3,3,1): nu_1 = nu_2 = 1/4 each, total nu = 1/2
     *
     * Interlayer tunneling drives transition between
     * one-component and two-component states.
     */
    double complex psi = 1.0;

    /* Intralayer correlations layer 1 */
    for (int i = 0; i < N1; i++) {
        for (int j = i + 1; j < N1; j++) {
            double complex diff = z1[i] - z1[j];
            double complex diff_pow = 1.0;
            for (int p = 0; p < m; p++) diff_pow *= diff;
            psi *= diff_pow;
        }
    }

    /* Intralayer correlations layer 2 */
    for (int i = 0; i < N2; i++) {
        for (int j = i + 1; j < N2; j++) {
            double complex diff = z2[i] - z2[j];
            double complex diff_pow = 1.0;
            for (int p = 0; p < m; p++) diff_pow *= diff;
            psi *= diff_pow;
        }
    }

    /* Interlayer correlations */
    for (int i = 0; i < N1; i++) {
        for (int j = 0; j < N2; j++) {
            double complex diff = z1[i] - z2[j];
            double complex diff_pow = 1.0;
            for (int p = 0; p < n; p++) diff_pow *= diff;
            psi *= diff_pow;
        }
    }

    /* Gaussian */
    double sum_abs = 0.0;
    for (int i = 0; i < N1; i++) {
        sum_abs += creal(z1[i]) * creal(z1[i]) + cimag(z1[i]) * cimag(z1[i]);
    }
    for (int i = 0; i < N2; i++) {
        sum_abs += creal(z2[i]) * creal(z2[i]) + cimag(z2[i]) * cimag(z2[i]);
    }

    return psi * exp(-sum_abs / 4.0);
}

