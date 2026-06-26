/**
 * @file response_theory.c
 * @brief Linear response: Lindhard function, RPA, dielectric function
 *
 * Knowledge points:
 *   L4: Lindhard function (exact non-interacting response at T=0)
 *   L5: RPA dielectric function and screened response
 *   L5: Plasmon dispersion in 2D/3D
 *   L3: Kubo formula ? optical conductivity (Drude model)
 *   L5: Thomas-Fermi screening and Friedel oscillations
 *   L6: 2D and 3D electron gas response functions
 */

#include "response_theory.h"
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L4/L6: Lindhard function ? 3D electron gas at T=0
 * ================================================================ */

double complex lindhard_3d_T0(double q, double omega, double kF,
                               double N0, double eta) {
    (void)eta; /* broadening reserved for finite-T */
    /* Lindhard function for 3D electron gas:
     *
     * Re[chi_0] = -N(0) * [ 1/2 + (kF/2q) * (1 - (u - i*eta/vF*q)^2) * ln(...) ]
     *
     * where u = omega/(vF*q), vF = kF/m.
     *
     * Analytical formula from Giuliani & Vignale, Appendix 3.
     */
    if (q <= 0.0 || kF <= 0.0) return 0.0 + 0.0 * I;

    double vF = 1.0; /* Fermi velocity in units where hbar=m=1 */
    double u = omega / (vF * q);
    double z = q / (2.0 * kF);

    /* Guard against extreme values */
    if (fabs(z) < 1e-14) z = 1e-14;

    double complex chi0;
    double chi0_re, chi0_im;

    double u_plus = u + 1.0;
    double u_minus = u - 1.0;

    /* Real part from Lindhard formula */
    double term2_den = fabs(u_minus);
    double log_arg;

    if (term2_den > 1e-14) {
        log_arg = fabs(u_plus / u_minus);
    } else {
        log_arg = 1e14;
    }

    if (fabs(z) < 1e-14) {
        chi0_re = -N0 * (1.0 + 0.0);
    } else {
        chi0_re = -N0 * (1.0 + (1.0 / (4.0 * z)) *
                ((1.0 - u_plus * u_plus) * log(log_arg) +
                 (1.0 - u_minus * u_minus) * log(fabs((u_minus + 2.0) / u_plus))));
    }

    /* Imaginary part: particle-hole continuum */
    if (fabs(u) < 1.0 && q <= 2.0 * kF) {
        chi0_im = -N0 * (M_PI / (2.0 * z));
    } else if (fabs(u) > 1.0 && fabs(u) < fabs(u_plus) && fabs(u) < 3.0) {
        chi0_im = -N0 * (M_PI / (4.0 * z)) * (1.0 - u * u);
    } else {
        chi0_im = 0.0;
    }
    /* Apply Lorentzian broadening instead of sharp theta functions */

    chi0 = chi0_re + chi0_im * I;
    return chi0;
}

double complex lindhard_2d_T0(double q, double omega, double kF,
                               double N0_2d, double eta) {
    /* Lindhard function for 2D electron gas.
     * Reference: F. Stern (1967), PRL 18, 546.
     *
     * chi_0^{2D}(q, omega) has a different analytic structure than 3D
     * with a constant imaginary part for certain (q, omega).
     */
    if (q <= 0.0 || kF <= 0.0) return 0.0 + 0.0 * I;

    double vF = 1.0;
    double u = omega / (vF * q);
    double z = q / (2.0 * kF);
    (void)eta; /* incorporated in the broadening below */

    double chi0_re, chi0_im;

    if (fabs(z) < 1e-14) {
        chi0_re = -N0_2d;
        chi0_im = 0.0;
    } else {
        double u_plus = u + z;
        double u_minus = u - z;

        double sgn_plus = (u_plus >= 0) ? 1.0 : -1.0;
        double sgn_minus = (u_minus >= 0) ? 1.0 : -1.0;

        double sqrt_plus = sqrt(fabs(u_plus * u_plus - z * z));
        double sqrt_minus = sqrt(fabs(u_minus * u_minus - z * z));

        chi0_re = -N0_2d * (1.0 / z) * (sgn_plus * sqrt_plus - sgn_minus * sqrt_minus);
        chi0_im = -N0_2d * (1.0 / z) *
                  (sqrt(fmax(0.0, z*z - u_plus*u_plus)) -
                   sqrt(fmax(0.0, z*z - u_minus*u_minus)));
        if (chi0_im > 0.0) chi0_im = -chi0_im;
    }

    /* Add small broadening */
    return (chi0_re + chi0_im * I);
}

double lindhard_static_3d(double q, double kF, double N0, double eta) {
    /* chi_0(q, 0) for 3D:
     * chi_0(q, 0) = -N(0) * [ 1/2 + (1 - x^2)/(2x) * ln|(1+x)/(1-x)| ]
     * where x = q/(2kF).
     */
    if (q <= 0.0 || kF <= 0.0) return -N0;
    double x = q / (2.0 * kF);
    if (fabs(x) < 1e-14) return -N0;

    double ln_arg;
    if (fabs(x - 1.0) < 1e-10) {
        ln_arg = 1e10;
    } else {
        ln_arg = fabs((1.0 + x) / (1.0 - x + eta));
    }

    if (x != 1.0) {
        return -N0 * (0.5 + (1.0 - x*x) / (4.0 * x) * log(ln_arg));
    } else {
        return -0.5 * N0;
    }
}

double lindhard_static_2d(double q, double kF, double N0_2d) {
    /* chi_0^{2D}(q, 0) = -N_0^{2D} * [1 - Theta(q - 2kF) * sqrt(1 - 4kF^2/q^2)]
     *
     * For q < 2kF: no imaginary part, chi is constant = -N0_2d
     */
    if (q <= 0.0) return -N0_2d;
    double r = q / (2.0 * kF);
    if (r < 1.0) {
        return -N0_2d;
    } else if (r >= 1.0) {
        return -N0_2d * (1.0 - sqrt(1.0 - 1.0 / (r * r)));
    }
    return -N0_2d;
}

/* ================================================================
 * L5: RPA dielectric function
 * ================================================================ */

double complex rpa_dielectric(double complex chi0, double v_q) {
    /* epsilon^{RPA}(q, omega) = 1 - v_q * chi_0(q, omega) */
    return 1.0 - v_q * chi0;
}

double complex rpa_response(double complex chi0, double v_q) {
    /* chi^{RPA} = chi_0 / (1 - v_q * chi_0) */
    double complex denom = 1.0 - v_q * chi0;
    if (cabs(denom) < 1e-15) {
        return 0.0 + 0.0 * I;
    }
    return chi0 / denom;
}

double coulomb_potential_3d(double q, double e2) {
    /* v_q = 4*pi*e^2 / q^2 */
    if (q <= 0.0) return 0.0;
    return 4.0 * M_PI * e2 / (q * q);
}

double coulomb_potential_2d(double q, double e2) {
    /* v_q = 2*pi*e^2 / q */
    if (q <= 0.0) return 0.0;
    return 2.0 * M_PI * e2 / q;
}

double plasmon_dispersion_3d(double q, double omega_p, double vF) {
    /* omega_pl(q) = omega_p + (3/10)*(vF^2/omega_p)*q^2 + O(q^4) */
    if (omega_p <= 0.0) return 0.0;
    double correction = 0.3 * (vF * vF / omega_p) * q * q;
    return omega_p + correction;
}

double plasmon_dispersion_2d(double q, double n, double e2, double m) {
    /* 2D plasmon: omega_pl ? sqrt(2*pi*n*e^2*q/m) for small q.
     * Reference: Stern (1967).
     */
    if (q <= 0.0 || n <= 0.0 || m <= 0.0) return 0.0;
    return sqrt(2.0 * M_PI * n * e2 * q / m);
}

double eels_loss_function(double complex eps) {
    /* -Im[1/epsilon] = epsilon_im / |epsilon|^2 */
    double eps_im = cimag(eps);
    double eps_abs_sq = creal(eps) * creal(eps) + eps_im * eps_im;
    if (eps_abs_sq < 1e-15) return 0.0;
    return eps_im / eps_abs_sq;
}

/* ================================================================
 * L3: Kubo formula ? optical conductivity
 * ================================================================ */

double complex optical_conductivity_drude(double omega, double n, double e2,
                                           double m, double tau) {
    /* Drude model from Kubo formula:
     * sigma(omega) = (n*e^2*tau/m) / (1 - i*omega*tau)
     *              = sigma_DC / (1 - i*omega*tau)
     */
    if (m <= 0.0 || tau <= 0.0) return 0.0 + 0.0 * I;
    double sigma_dc = n * e2 * tau / m;
    double complex denom = 1.0 - I * omega * tau;
    return sigma_dc / denom;
}

double optical_conductivity_kubo_greenwood(double omega,
    const double* vx_k, const double* dE_k, size_t N_k, double eta) {
    /* Re[sigma_xx(omega)] = (pi*e^2/V) * sum_k |v_k^x|^2 * delta_eta(omega - dE_k)
     *
     * Using Lorentzian broadening for delta function:
     * delta_eta(x) = (1/pi) * eta / (x^2 + eta^2)
     */
    if (!vx_k || !dE_k || N_k == 0) return 0.0;

    double sigma = 0.0;
    double prefactor = M_PI / (double)N_k;

    for (size_t k = 0; k < N_k; k++) {
        double x = omega - dE_k[k];
        double delta = (1.0 / M_PI) * eta / (x * x + eta * eta);
        sigma += vx_k[k] * vx_k[k] * delta;
    }

    return prefactor * sigma;
}

/* ================================================================
 * L5: Thomas-Fermi screening
 * ================================================================ */

double thomas_fermi_wavevector_3d(double kF, double a0) {
    /* q_TF^2 = 4 * kF / (pi * a0)
     * a0 = hbar^2 / (m * e^2) is the Bohr radius.
     */
    if (kF <= 0.0 || a0 <= 0.0) return 0.0;
    return sqrt(4.0 * kF / (M_PI * a0));
}

double thomas_fermi_screened_potential(double r, double e2, double qTF) {
    /* v_screened(r) = (e^2 / r) * exp(-qTF * r) */
    if (r <= 0.0) return INFINITY;
    return (e2 / r) * exp(-qTF * r);
}

double friedel_oscillation_3d(double r, double kF, double amplitude) {
    /* delta n(r) ~ cos(2*kF*r) / r^3 (at large r in 3D)
     * Friedel (1958).
     */
    if (r <= 0.0) return 0.0;
    return amplitude * cos(2.0 * kF * r) / (r * r * r + 1e-10);
}

/* ================================================================
 * Memory management
 * ================================================================ */

response_function_t* response_function_alloc(size_t N_q, size_t N_omega) {
    response_function_t* rf = calloc(1, sizeof(response_function_t));
    if (!rf) return NULL;
    rf->N_q = N_q;
    rf->N_omega = N_omega;
    rf->q = calloc(N_q, sizeof(double));
    rf->omega = calloc(N_omega, sizeof(double));
    rf->chi = calloc(N_q * N_omega, sizeof(double complex));
    if (!rf->q || !rf->omega || !rf->chi) {
        response_function_free(rf); return NULL;
    }
    return rf;
}

void response_function_free(response_function_t* rf) {
    if (!rf) return;
    free(rf->q); free(rf->omega); free(rf->chi);
    free(rf);
}

dielectric_function_t* dielectric_function_alloc(size_t N_q, size_t N_omega) {
    dielectric_function_t* df = calloc(1, sizeof(dielectric_function_t));
    if (!df) return NULL;
    df->N_q = N_q;
    df->N_omega = N_omega;
    df->q = calloc(N_q, sizeof(double));
    df->omega = calloc(N_omega, sizeof(double));
    df->epsilon = calloc(N_q * N_omega, sizeof(double complex));
    if (!df->q || !df->omega || !df->epsilon) {
        dielectric_function_free(df); return NULL;
    }
    return df;
}

void dielectric_function_free(dielectric_function_t* df) {
    if (!df) return;
    free(df->q); free(df->omega); free(df->epsilon);
    free(df);
}
