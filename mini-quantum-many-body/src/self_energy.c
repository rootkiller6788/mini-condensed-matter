/**
 * @file self_energy.c
 * @brief Self-energy: Dyson equation, Hartree-Fock, GW approximation
 *
 * Knowledge points:
 *   L4: Dyson equation for dressed Green's function
 *   L5: Hartree and Fock (exchange) self-energies
 *   L5: GW approximation (Hedin's equations)
 *   L5: Self-consistent iteration
 *   L2: Quasiparticle weight and lifetime from self-energy
 */

#include "self_energy.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L4: Dyson equation
 * ================================================================ */

void dyson_equation(const double complex* G0, const double complex* Sigma,
                    const double* omega, size_t N_omega, double complex* G) {
    /* G(k, omega) = 1 / (G0^{-1} - Sigma)
     *            = G0 / (1 - G0 * Sigma)
     *
     * For bare G0 = 1/(omega - eps_k + i*eta), this gives:
     *   G = 1 / (omega - eps_k - Sigma(omega))
     *
     * Dyson (1949): this equation sums all one-particle irreducible diagrams.
     */
    if (!G0 || !Sigma || !G || !omega || N_omega == 0) return;

    for (size_t i = 0; i < N_omega; i++) {
        double complex g0 = G0[i];
        double complex sig = Sigma[i];
        /* G = G0 / (1 - G0 * Sigma) ? more stable than direct inversion */
        double complex denom = 1.0 - g0 * sig;
        if (cabs(denom) < 1e-15) {
            G[i] = 0.0 + 0.0 * I;
        } else {
            G[i] = g0 / denom;
        }
    }
}

void dyson_inverse(const double complex* G, const double complex* G0,
                   const double* omega, size_t N_omega, double complex* Sigma) {
    /* Sigma = G0^{-1} - G^{-1}
     *       = 1/G0 - 1/G  (scalar case)
     */
    if (!G || !G0 || !Sigma || !omega || N_omega == 0) return;

    for (size_t i = 0; i < N_omega; i++) {
        double complex invG0 = (cabs(G0[i]) > 1e-15) ? 1.0 / G0[i] : 0.0;
        double complex invG = (cabs(G[i]) > 1e-15) ? 1.0 / G[i] : 0.0;
        Sigma[i] = invG0 - invG;
    }
}

/* ================================================================
 * L5: Hartree-Fock self-energy
 * ================================================================ */

double self_energy_hartree(double V_q0, double density) {
    /* Sigma_H = V(q=0) * n
     * For jellium: V(0) = 0 after background subtraction.
     * For general interactions: V(0) * n is the direct (Hartree) term.
     */
    return V_q0 * density;
}

double self_energy_fock_egas(double k, double kF, double e2) {
    /* Fock (exchange) self-energy for 3D electron gas at T=0.
     *
     * Sigma_F(k) = -(e^2 / pi) * k_F * F(k/k_F)
     *
     * where F(x) = 1/2 + (1-x^2)/(4*x) * ln|(1+x)/(1-x)|
     *
     * Reference: Ashcroft & Mermin, Eq. (17.38)
     */
    if (kF <= 0.0 || e2 <= 0.0) return 0.0;

    double x = k / kF;
    if (x < 0.0) x = 0.0;

    double F;
    if (fabs(x) < 1e-10) {
        /* F(0) = 1/2 + (1)/(4x)*ln((1+x)/(1-x)) ? 1/2 + 1/2 = 1 */
        F = 1.0;
    } else if (fabs(x - 1.0) < 1e-10) {
        /* F(1) = 1/2 + 0 * ln(...) = 1/2 */
        F = 0.5;
    } else if (x > 1.0) {
        /* F(x > 1) = 1/2 + (1 - x^2)/(4x) * ln((x+1)/(x-1)) */
        F = 0.5 + (1.0 - x*x) / (4.0 * x) * log((x + 1.0) / (x - 1.0));
    } else {
        /* F(0 < x < 1) = 1/2 + (1 - x^2)/(4x) * ln((1+x)/(1-x)) */
        F = 0.5 + (1.0 - x*x) / (4.0 * x) * log((1.0 + x) / (1.0 - x));
    }

    return -(e2 / M_PI) * kF * F;
}

/* ================================================================
 * L5: GW self-energy
 * ================================================================ */

double complex self_energy_GW_plasmon_pole(double omega, double eps_k,
                                            double omega_pl, double M2) {
    /* Plasmon-pole GW self-energy (simplified):
     *
     * Sigma(k, omega) = M^2(k,q) / (omega - eps_{k+q} - omega_pl) * [f_BE + n_FD]
     *
     * At T=0 (no thermal factors):
     * Sigma(k, omega) = M^2 / (omega - eps_p - omega_pl + i*eta)
     *
     * Reference: Hybertsen & Louie (1986), PRB 34, 5390.
     */
    double eta = 0.01 * fabs(omega_pl);
    if (eta < 0.001) eta = 0.001;
    double denom = omega - eps_k - omega_pl;
    double denom_sq = denom * denom + eta * eta;
    return M2 * (denom - eta * I) / denom_sq;
}

double complex self_energy_second_order(double omega, double eps_k,
                                         double U, double beta) {
    (void)beta; /* reserved for finite-T extension */
    /* Second-order skeleton diagram.
     *
     * Sigma^(2)(omega) ? U^2 * (some integral over G0^3)
     *
     * For a simple single-orbital model:
     * Sigma^(2)(omega) ? U^2 / (omega - eps_k + i*eta)
     *
     * More accurate: this should be the convolution of three G0's.
     */
    double eta = 0.01;
    double denom = omega - eps_k;
    double denom_sq = denom * denom + eta * eta;
    /* Simple scaling: U^2 * G0 ? U^2 / (omega - eps_k + i*eta) */
    return U * U * (denom - eta * I) / denom_sq;
}

double self_energy_GW_iterate(double complex* G, double complex* Sigma,
                               const double* omega, size_t N_omega,
                               double W, double eps, double mixing) {
    /* One step of self-consistent GW update:
     *   Sigma_new = i * G * W  (schematic)
     *   G_new = 1 / (omega - eps - Sigma_new)
     *
     * With mixing for convergence:
     *   Sigma = (1 - mixing) * Sigma_old + mixing * Sigma_new
     */
    if (!G || !Sigma || !omega || N_omega == 0) return INFINITY;
    if (mixing <= 0.0) mixing = 0.5;
    if (mixing > 1.0) mixing = 1.0;

    double delta = 0.0;

    for (size_t i = 0; i < N_omega; i++) {
        /* Compute new self-energy: Sigma_new = i * G * W (simplified GW) */
        double complex sigma_new = I * G[i] * W;

        /* Mix */
        double complex sigma_mixed = (1.0 - mixing) * Sigma[i] + mixing * sigma_new;

        /* Update delta */
        delta += cabs(sigma_mixed - Sigma[i]);

        Sigma[i] = sigma_mixed;

        /* Update G via Dyson */
        double complex denom = omega[i] - eps - Sigma[i];
        double eta_eff = cimag(Sigma[i]);
        if (eta_eff >= 0.0) eta_eff = -0.01; /* ensure retarded */
        G[i] = 1.0 / (denom + eta_eff * I);
    }

    return delta / (double)N_omega;
}

/* ================================================================
 * L2: Quasiparticle properties
 * ================================================================ */

double quasiparticle_weight(const double* Sigma_re, const double* omega,
                             size_t N_omega, double E_k) {
    /* Z_k = 1 / (1 - dRe[Sigma]/domega |_{E_k})
     *
     * Numerical derivative via central finite difference.
     */
    if (!Sigma_re || !omega || N_omega < 3) return 1.0;

    /* Find index closest to E_k */
    size_t idx = 0;
    double min_dist = INFINITY;
    for (size_t i = 0; i < N_omega; i++) {
        double dist = fabs(omega[i] - E_k);
        if (dist < min_dist) { min_dist = dist; idx = i; }
    }

    /* Central difference */
    size_t il = (idx > 0) ? idx - 1 : 0;
    size_t ir = (idx + 1 < N_omega) ? idx + 1 : idx;
    if (il == ir) return 1.0;

    double dw = omega[ir] - omega[il];
    if (fabs(dw) < 1e-14) return 1.0;

    double dSigma = (Sigma_re[ir] - Sigma_re[il]) / dw;
    double denom = 1.0 - dSigma;
    if (fabs(denom) < 1e-10) return 1.0; /* degenerate case */

    return 1.0 / denom;
}

double quasiparticle_lifetime(const double* Sigma_im, const double* omega,
                               size_t N_omega, double E_k, double Z_k) {
    /* tau_k^{-1} = 2 * Z_k * |Im Sigma(E_k)|
     * Lifetime = tau_k
     */
    if (!Sigma_im || !omega || N_omega == 0 || Z_k <= 0.0) return INFINITY;

    /* Find index closest to E_k */
    size_t idx = 0;
    double min_dist = INFINITY;
    for (size_t i = 0; i < N_omega; i++) {
        double dist = fabs(omega[i] - E_k);
        if (dist < min_dist) { min_dist = dist; idx = i; }
    }

    double ImSigma = fabs(Sigma_im[idx]);
    double inv_tau = 2.0 * Z_k * ImSigma;
    if (inv_tau < 1e-15) return INFINITY;
    return 1.0 / inv_tau;
}

/* ================================================================
 * Memory management
 * ================================================================ */

self_energy_t* self_energy_alloc(size_t N_omega) {
    self_energy_t* se = calloc(1, sizeof(self_energy_t));
    if (!se) return NULL;
    se->N_omega = N_omega;
    se->omega = calloc(N_omega, sizeof(double));
    se->Sigma = calloc(N_omega, sizeof(double complex));
    if (!se->omega || !se->Sigma) { self_energy_free(se); return NULL; }
    return se;
}

void self_energy_free(self_energy_t* se) {
    if (!se) return;
    free(se->omega);
    free(se->Sigma);
    free(se);
}

dyson_gf_t* dyson_gf_alloc(size_t N_omega, size_t N_k) {
    dyson_gf_t* dgf = calloc(1, sizeof(dyson_gf_t));
    if (!dgf) return NULL;
    dgf->N_omega = N_omega;
    dgf->N_k = N_k;
    dgf->omega = calloc(N_omega, sizeof(double));
    dgf->G = calloc(N_omega * N_k, sizeof(double complex));
    dgf->G0 = calloc(N_omega * N_k, sizeof(double complex));
    dgf->Sigma = calloc(N_omega * N_k, sizeof(double complex));
    if (!dgf->omega || !dgf->G || !dgf->G0 || !dgf->Sigma) {
        dyson_gf_free(dgf); return NULL;
    }
    return dgf;
}

void dyson_gf_free(dyson_gf_t* dgf) {
    if (!dgf) return;
    free(dgf->omega);
    free(dgf->G);
    free(dgf->G0);
    free(dgf->Sigma);
    free(dgf);
}
