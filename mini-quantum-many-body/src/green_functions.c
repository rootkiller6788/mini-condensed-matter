/**
 * @file green_functions.c
 * @brief Implementation of Green's function methods for quantum many-body theory
 *
 * Knowledge points covered:
 *   L1/L4: Retarded, advanced, Matsubara, time-ordered Green's functions
 *   L3:   Lehmann spectral representation
 *   L4:   Kramers-Kronig dispersion relations
 *   L5:   Matsubara frequency sums, Pade analytic continuation
 *
 * References: Mahan (2000), Fetter & Walecka (1971)
 */

#include "green_functions.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L4: Core Green's function formulas
 * ================================================================ */

double complex gf_retarded_bare(double omega, double eps_k, double eta) {
    /* G^R(k, omega) = 1 / (omega - eps_k + i*eta)
     * Analytic in upper half-plane.
     * Theorem: Im[G^R] < 0 for all omega.
     */
    if (eta <= 0.0) return 0.0 + 0.0 * I;
    double denom = omega - eps_k;
    double denom_sq = denom * denom + eta * eta;
    return (denom - eta * I) / denom_sq;
}

double complex gf_advanced_bare(double omega, double eps_k, double eta) {
    /* G^A(k, omega) = 1 / (omega - eps_k - i*eta)
     * G^A = (G^R)^* for real omega.
     */
    if (eta <= 0.0) return 0.0 + 0.0 * I;
    double denom = omega - eps_k;
    double denom_sq = denom * denom + eta * eta;
    return (denom + eta * I) / denom_sq;
}

double complex gf_matsubara_bare(int n, double beta, double eps_k, bool fermion) {
    /* G(k, i*omega_n) = 1 / (i*omega_n - eps_k)
     * omega_n = (2n+1)*pi/beta (fermion) or 2n*pi/beta (boson)
     * Reference: Matsubara (1955)
     */
    if (beta <= 0.0) return 0.0 + 0.0 * I;
    double omega_n = fermion ? matsubara_fermion(n, beta)
                             : matsubara_boson(n, beta);
    double denom_sq = omega_n * omega_n + eps_k * eps_k;
    if (denom_sq == 0.0) return 0.0 + 0.0 * I;
    return (-eps_k - omega_n * I) / denom_sq;
}

double complex gf_time_ordered_bare(double omega, double eps_k,
                                     double eta, double mu) {
    /* G^T(k, omega) = 1/(omega - eps_k + i*sgn(eps_k - mu)*eta)
     * At T=0, particles above mu and holes below mu.
     */
    if (eta <= 0.0) return 0.0 + 0.0 * I;
    double sign = (eps_k > mu) ? 1.0 : -1.0;
    double denom = omega - eps_k;
    double broad = sign * eta;
    double denom_sq = denom * denom + broad * broad;
    return (denom - broad * I) / denom_sq;
}

double complex gf_lesser_from_spectral(double omega, double spectral_weight,
                                        double beta, double mu) {
    /* G^<(omega) = i * A(omega) * f_FD(omega)
     * Kadanoff-Baym formalism.
     */
    double f = fermi_dirac(omega, beta, mu);
    return I * spectral_weight * f;
}

double complex gf_greater_from_spectral(double omega, double spectral_weight,
                                         double beta, double mu) {
    /* G^>(omega) = -i * A(omega) * (1 - f_FD(omega))
     */
    double f = fermi_dirac(omega, beta, mu);
    return -I * spectral_weight * (1.0 - f);
}

/* ================================================================
 * L3: Spectral function from Green's function
 * ================================================================ */

double spectral_weight_from_GR(double complex GR) {
    /* A(omega) = -(1/pi) * Im[G^R(omega)]
     * Normalization: integral of A over all omega = 1 for canonical particles
     */
    return -(1.0 / M_PI) * cimag(GR);
}

double complex lehmann_GR_from_spectral(const double* A, const double* omega_grid,
                                         size_t N_omega, double omega, double eta) {
    /* G^R(omega) = int_{-inf}^{inf} A(omega') / (omega - omega' + i*eta) domega'
     * Lehmann (1954) ? exact spectral representation.
     * Discretized via trapezoidal rule.
     */
    if (N_omega < 2 || !A || !omega_grid || eta <= 0.0)
        return 0.0 + 0.0 * I;

    double complex result = 0.0 + 0.0 * I;
    for (size_t i = 1; i < N_omega - 1; i++) {
        double dw = 0.5 * (omega_grid[i+1] - omega_grid[i-1]); /* trapezoidal weight */
        double denom = omega - omega_grid[i];
        double denom_sq = denom * denom + eta * eta;
        /* A(omega') * (omega - omega' - i*eta) / ((omega - omega')^2 + eta^2) */
        result += A[i] * (denom - eta * I) / denom_sq * dw;
    }
    return result;
}

double spectral_sum_rule(const double* A, const double* omega_grid,
                          size_t N_omega) {
    /* int A(omega) domega ? sum_i A_i * Delta_omega_i
     * Should equal 1 for normalized single-particle states.
     */
    if (N_omega < 2 || !A || !omega_grid) return 0.0;
    double total = 0.0;
    for (size_t i = 1; i < N_omega - 1; i++) {
        double dw = 0.5 * (omega_grid[i+1] - omega_grid[i-1]);
        total += A[i] * dw;
    }
    return total;
}

double* dos_from_spectral_function(const spectral_function_t* sf) {
    /* N(omega) = (1/N_k) * sum_k A(k, omega) */
    if (!sf || sf->N_k == 0 || sf->N_omega == 0) return NULL;
    double* dos = calloc(sf->N_omega, sizeof(double));
    if (!dos) return NULL;
    double inv_Nk = 1.0 / (double)sf->N_k;
    for (size_t iw = 0; iw < sf->N_omega; iw++) {
        double sum = 0.0;
        for (size_t ik = 0; ik < sf->N_k; ik++) {
            sum += sf->A[ik * sf->N_omega + iw];
        }
        dos[iw] = sum * inv_Nk;
    }
    return dos;
}

/* ================================================================
 * L4: Kramers-Kronig relations (dispersion relations)
 * ================================================================ */

double kramers_kronig_real(const double* ImG, const double* omega_grid,
                            size_t N_omega, double omega) {
    /* Re[G(omega)] = (1/pi) * P * int_{-inf}^{inf} Im[G(omega')] / (omega' - omega) domega'
     *
     * Causality ? analyticity in upper half-plane ? Kramers-Kronig.
     * Reference: Kramers (1927), Kronig (1926).
     */
    if (N_omega < 2 || !ImG || !omega_grid) return 0.0;
    double result = 0.0;
    for (size_t i = 1; i < N_omega - 1; i++) {
        double dw = 0.5 * (omega_grid[i+1] - omega_grid[i-1]);
        double dw_over_denom = (omega_grid[i] - omega);
        if (fabs(dw_over_denom) < 1e-14) {
            /* Skip singular point ? principal value */
            continue;
        }
        result += ImG[i] * dw / dw_over_denom;
    }
    return result / M_PI;
}

double kramers_kronig_imag(const double* ReG, const double* omega_grid,
                            size_t N_omega, double omega) {
    /* Im[G(omega)] = -(1/pi) * P * int Re[G(omega')] / (omega' - omega) domega' */
    if (N_omega < 2 || !ReG || !omega_grid) return 0.0;
    double result = 0.0;
    for (size_t i = 1; i < N_omega - 1; i++) {
        double dw = 0.5 * (omega_grid[i+1] - omega_grid[i-1]);
        double dw_over_denom = (omega_grid[i] - omega);
        if (fabs(dw_over_denom) < 1e-14) continue;
        result += ReG[i] * dw / dw_over_denom;
    }
    return -result / M_PI;
}

/* ================================================================
 * L5: Matsubara frequency sums
 * ================================================================ */

double matsubara_fermion(int n, double beta) {
    return (2.0 * n + 1.0) * M_PI / beta;
}

double matsubara_boson(int n, double beta) {
    return (2.0 * n) * M_PI / beta;
}

double matsubara_sum_single_pole(double eps_k, double beta, bool fermion) {
    /* (1/beta) * sum_n 1/(i*omega_n - eps_k)
     * = f_FD(eps_k) for fermions, -n_BE(eps_k) for bosons.
     * This is the basic Matsubara frequency summation theorem.
     */
    if (beta <= 0.0) return 0.0;
    if (fermion) {
        return fermi_dirac(eps_k, beta, 0.0);
    } else {
        return -bose_einstein(fabs(eps_k), beta);
    }
}

double fermi_dirac(double omega, double beta, double mu) {
    /* f_FD(omega) = 1 / (exp(beta*(omega - mu)) + 1) */
    if (beta <= 0.0) {
        /* T=0 limit: step function */
        return (omega < mu) ? 1.0 : ((omega == mu) ? 0.5 : 0.0);
    }
    double arg = beta * (omega - mu);
    /* Prevent overflow */
    if (arg > 50.0) return 0.0;
    if (arg < -50.0) return 1.0;
    return 1.0 / (exp(arg) + 1.0);
}

double bose_einstein(double omega, double beta) {
    /* n_BE(omega) = 1 / (exp(beta*omega) - 1) */
    if (beta <= 0.0 || omega <= 0.0) return INFINITY;
    double arg = beta * omega;
    if (arg > 50.0) return 0.0;
    if (arg < 1e-10) return INFINITY;
    return 1.0 / (exp(arg) - 1.0);
}

/* ================================================================
 * L5: Pade analytic continuation
 * ================================================================ */

int pade_fit(const double* iomega_n, const double complex* G_iomega,
             size_t N, pade_approx_t* pa) {
    /* Pade approximant via Thiele's reciprocal difference algorithm.
     * Given G(z_n) at N Matsubara points z_n = i*omega_n, find
     * rational function P_M(z)/Q_N(z) interpolating the data.
     *
     * Reference: Vidberg & Serene (1977), J. Low Temp. Phys. 29, 179.
     */
    if (N < 2 || !iomega_n || !G_iomega || !pa) return -1;
    if (N > 500) return -1; /* numerical stability limit */

    /* Allocate reciprocal differences table */
    size_t max_order = (N - 1) / 2;
    if (max_order < 1) return -1;
    pa->order = (int)max_order;

    /* Use continued fraction form:
     * G(z) = a1/(1 + a2*(z-z1)/(1 + a3*(z-z2)/(1 + ...)))
     *
     * We compute Thiele coefficients g_n from the data.
     */
    double complex* g = calloc(N, sizeof(double complex));
    if (!g) return -1;

    /* Copy data values */
    for (size_t i = 0; i < N; i++) {
        g[i] = G_iomega[i];
    }

    /* Reciprocal differences */
    double complex* cf_coeff = calloc(N, sizeof(double complex));
    if (!cf_coeff) { free(g); return -1; }
    cf_coeff[0] = g[0];

    for (size_t k = 1; k < N; k++) {
        /* Compute next column of reciprocal differences */
        for (size_t i = 0; i < N - k; i++) {
            double complex zi = I * iomega_n[i];
            double complex zk = I * iomega_n[i + k];
            double complex denom = g[i+1] - g[i];
            if (cabs(denom) < 1e-15) {
                g[i] = 0.0;
            } else {
                g[i] = (zi - zk) / denom;
            }
        }
        cf_coeff[k] = g[0];
    }

    /* Extract polynomial coefficients from continued fraction.
     * For simplicity, store the continued-fraction coefficients directly
     * and evaluate using forward recurrence.
     */
    pa->a = cf_coeff; /* continued-fraction coefficients */
    pa->b = calloc((size_t)(pa->order + 1), sizeof(double complex));
    if (!pa->b) { free(cf_coeff); free(g); return -1; }
    /* Store z-points for continued fraction evaluation */
    for (size_t i = 0; i < N && (int)i <= pa->order; i++) {
        pa->b[i] = I * iomega_n[i];
    }
    free(g);
    return 0;
}

double complex pade_eval(const pade_approx_t* pa, double complex z) {
    /* Evaluate continued-fraction Pade approximant at complex z.
     *
     * C_N(z) = a0 / (1 + a1*(z-z0) / (1 + a2*(z-z1) / (1 + ...)))
     *
     * Use backward recurrence for numerical stability.
     */
    if (!pa || pa->order < 1) return 0.0 + 0.0 * I;

    int n = pa->order;
    /* A_{m} = 1 + a_m*(z - z_{m-1}) */
    /* Use backward: f_m = a_m*(z - z_{m-1}) / (1 + f_{m+1}) */

    double complex f = 0.0; /* f_{n+1} = 0 */
    for (int m = n; m >= 1; m--) {
        double complex num = pa->a[m] * (z - pa->b[m - 1]);
        double complex denom = 1.0 + f;
        /* Guard against division by zero */
        if (cabs(denom) < 1e-15) {
            f = num / 1e-15;
        } else {
            f = num / denom;
        }
    }
    /* Final result: a0 / (1 + f1) */
    double complex denom = 1.0 + f;
    if (cabs(denom) < 1e-15) return pa->a[0] / 1e-15;
    return pa->a[0] / denom;
}

void pade_free(pade_approx_t* pa) {
    if (!pa) return;
    free(pa->a);
    free(pa->b);
    pa->a = NULL;
    pa->b = NULL;
    pa->order = 0;
}

/* ================================================================
 * Memory management
 * ================================================================ */

gf_spectrum_t* gf_spectrum_alloc(size_t N_omega) {
    gf_spectrum_t* gf = calloc(1, sizeof(gf_spectrum_t));
    if (!gf) return NULL;
    gf->N_omega = N_omega;
    gf->omega = calloc(N_omega, sizeof(double));
    gf->vals = calloc(N_omega, sizeof(double complex));
    if (!gf->omega || !gf->vals) {
        gf_spectrum_free(gf);
        return NULL;
    }
    return gf;
}

void gf_spectrum_free(gf_spectrum_t* gf) {
    if (!gf) return;
    free(gf->omega);
    free(gf->vals);
    free(gf);
}

gf_imagtime_t* gf_imagtime_alloc(size_t N_tau, double beta) {
    gf_imagtime_t* gf = calloc(1, sizeof(gf_imagtime_t));
    if (!gf) return NULL;
    gf->N_tau = N_tau;
    gf->beta = beta;
    gf->tau = calloc(N_tau, sizeof(double));
    gf->G = calloc(N_tau, sizeof(double complex));
    if (!gf->tau || !gf->G) {
        gf_imagtime_free(gf);
        return NULL;
    }
    return gf;
}

void gf_imagtime_free(gf_imagtime_t* gf) {
    if (!gf) return;
    free(gf->tau);
    free(gf->G);
    free(gf);
}

spectral_function_t* spectral_function_alloc(size_t N_k, size_t N_omega) {
    spectral_function_t* sf = calloc(1, sizeof(spectral_function_t));
    if (!sf) return NULL;
    sf->N_k = N_k;
    sf->N_omega = N_omega;
    sf->k_points = calloc(N_k, sizeof(double));
    sf->omega_grid = calloc(N_omega, sizeof(double));
    sf->A = calloc(N_k * N_omega, sizeof(double));
    if (!sf->k_points || !sf->omega_grid || !sf->A) {
        spectral_function_free(sf);
        return NULL;
    }
    return sf;
}

void spectral_function_free(spectral_function_t* sf) {
    if (!sf) return;
    free(sf->k_points);
    free(sf->omega_grid);
    free(sf->A);
    free(sf);
}
