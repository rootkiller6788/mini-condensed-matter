/**
 * @file response_theory.h
 * @brief Linear response theory: Lindhard function, RPA, dielectric function
 *
 * Reference: D. Pines & P. Nozieres "Theory of Quantum Liquids" (1966)
 *            G.D. Mahan, Chapters 5-6
 *            G.F. Giuliani & G. Vignale "Quantum Theory of the Electron Liquid"
 *            MIT 8.511, Berkeley PHYS 242
 *
 * Knowledge Level Map:
 *   L1: Response function and dielectric function typedefs
 *   L2: Screening concept, collective excitations
 *   L3: Kubo formula (linear response in Liouville space)
 *   L4: Lindhard function (exact non-interacting response)
 *   L5: RPA summation, plasmon dispersion
 *   L6: 3D/2D electron gas dielectric functions
 */

#ifndef RESPONSE_THEORY_H
#define RESPONSE_THEORY_H

#include <complex.h>
#include <stddef.h>

/**
 * L1: Density-density response function chi(q, omega).
 */
typedef struct {
    double* q;               /**< wavevector magnitudes [N_q] */
    double* omega;           /**< frequency grid [N_omega] */
    double complex* chi;     /**< chi(q,omega) [N_q * N_omega] */
    size_t N_q;
    size_t N_omega;
} response_function_t;

/**
 * L1: Dielectric function epsilon(q, omega).
 */
typedef struct {
    double* q;
    double* omega;
    double complex* epsilon; /**< epsilon(q,omega) [N_q * N_omega] */
    size_t N_q;
    size_t N_omega;
} dielectric_function_t;

/* ================================================================
 * L4: Lindhard function (exact for non-interacting electron gas)
 * ================================================================ */

/**
 * Lindhard function: bare density response of 3D electron gas at T=0.
 *
 * chi_0(q, omega) = (1/V) sum_k  (f_k - f_{k+q}) / (omega + eps_k - eps_{k+q} + i*eta)
 *
 * Analytical formula (Lindhard, 1954):
 *
 * Re[chi_0] = -N(0) * [ 1/2 + (k_F/2q) * (1 - (omega/qv_F)^2) * ln|...| ]
 * Im[chi_0] comes from the particle-hole continuum.
 *
 * @param q          Wavevector magnitude
 * @param omega      Frequency
 * @param kF         Fermi wavevector
 * @param N0         Density of states at Fermi level = m*k_F / (pi^2 * hbar^2)
 * @param eta        Infinitesimal broadening
 * @return           chi_0(q, omega)
 *
 * Reference: J. Lindhard (1954), Kgl. Danske Videnskab. Selskab 28, 8.
 *
 * Complexity: O(1) ? uses analytical formula
 */
double complex lindhard_3d_T0(double q, double omega, double kF,
                               double N0, double eta);

/**
 * Lindhard function for 2D electron gas at T=0.
 *
 * chi_0^{2D}(q, omega) ? analytical expression by Stern (1967).
 *
 * @param q          Wavevector
 * @param omega      Frequency
 * @param kF         Fermi wavevector
 * @param N0_2d      DOS at Fermi level = m / (pi * hbar^2)
 * @param eta        Broadening
 * @return           chi_0^{2D}(q, omega)
 *
 * Reference: F. Stern (1967), Phys. Rev. Lett. 18, 546.
 *
 * Complexity: O(1)
 */
double complex lindhard_2d_T0(double q, double omega, double kF,
                               double N0_2d, double eta);

/**
 * Static Lindhard function (omega = 0) for 3D electron gas.
 *
 * chi_0(q, 0) = -N(0) * [ 1/2 + (1 - x^2)/(2x) * ln|(1+x)/(1-x)| ]
 *
 * where x = q/(2*k_F).
 *
 * @param q          Wavevector magnitude
 * @param kF         Fermi wavevector
 * @param N0         DOS at Fermi level
 * @param eta        Broadening (>0 prevents log singularity at q=2kF)
 * @return           chi_0(q, omega=0)
 *
 * Complexity: O(1)
 */
double lindhard_static_3d(double q, double kF, double N0, double eta);

/**
 * Static Lindhard function for 2D electron gas.
 *
 * chi_0^{2D}(q, 0) = -N_0^{2D} * [ 1 - Theta(q - 2kF) * sqrt(1 - 4*kF^2/q^2) ]
 *
 * Complexity: O(1)
 */
double lindhard_static_2d(double q, double kF, double N0_2d);

/* ================================================================
 * L5: RPA dielectric function and plasmon dispersion
 * ================================================================ */

/**
 * RPA dielectric function.
 *
 * epsilon^{RPA}(q, omega) = 1 - v_q * chi_0(q, omega)
 *
 * where v_q = 4*pi*e^2 / q^2 in 3D, v_q = 2*pi*e^2 / q in 2D.
 *
 * @param chi0       Bare polarizability chi_0(q, omega)
 * @param v_q        Coulomb interaction in momentum space
 * @return           epsilon^{RPA}(q, omega)
 *
 * Complexity: O(1)
 */
double complex rpa_dielectric(double complex chi0, double v_q);

/**
 * RPA density response (screened).
 *
 * chi^{RPA}(q, omega) = chi_0(q, omega) / epsilon^{RPA}(q, omega)
 *                      = chi_0 / (1 - v_q * chi_0)
 *
 * @param chi0       Bare response
 * @param v_q        Coulomb potential
 * @return           chi^{RPA}(q, omega)
 *
 * Complexity: O(1)
 */
double complex rpa_response(double complex chi0, double v_q);

/**
 * Coulomb potential in momentum space (3D):
 *
 * v_q = 4*pi*e^2 / q^2
 *
 * Complexity: O(1)
 */
double coulomb_potential_3d(double q, double e2);

/**
 * Coulomb potential in momentum space (2D):
 *
 * v_q = 2*pi*e^2 / q
 *
 * Complexity: O(1)
 */
double coulomb_potential_2d(double q, double e2);

/**
 * Plasmon dispersion in 3D RPA (long-wavelength limit).
 *
 * omega_pl(q) = omega_p * (1 + (9/10)*(q*v_F/omega_p)^2 + ...)
 *
 * where omega_p = sqrt(4*pi*n*e^2/m) is the classical plasma frequency.
 *
 * @param q          Wavevector
 * @param omega_p    Classical plasma frequency
 * @param vF         Fermi velocity
 * @return           Plasmon frequency at q
 *
 * Complexity: O(1)
 */
double plasmon_dispersion_3d(double q, double omega_p, double vF);

/**
 * Plasmon dispersion in 2D RPA.
 *
 * omega_pl^{2D}(q) ? sqrt(2*pi*n*e^2*q/m) for small q.
 *
 * @param q          Wavevector
 * @param n          Electron density (2D)
 * @param e2         e^2
 * @param m          Effective mass
 * @return           Plasmon frequency
 *
 * Complexity: O(1)
 */
double plasmon_dispersion_2d(double q, double n, double e2, double m);

/**
 * Electron energy-loss function (EELS).
 *
 * -Im[1/epsilon(q, omega)] = Im[epsilon] / |epsilon|^2
 *
 * Peaks in EELS correspond to plasmons.
 *
 * @param eps        Dielectric function epsilon(q, omega)
 * @return           -Im[1/eps]
 *
 * Complexity: O(1)
 */
double eels_loss_function(double complex eps);

/* ================================================================
 * L3: Kubo formula ? optical conductivity
 * ================================================================ */

/**
 * Optical conductivity from Kubo formula (non-interacting electrons).
 *
 * Re[sigma(omega)] = (pi*e^2/omega) * sum_k |v_k|^2 *
 *                     int dE A(k,E) * A(k,E+omega) * (f(E) - f(E+omega))
 *
 * Simplified Drude-like form:
 *
 * sigma(omega) = (n*e^2/m) * (tau / (1 - i*omega*tau))
 *
 * @param omega      Frequency
 * @param n          Electron density
 * @param e2         e^2
 * @param m          Effective mass
 * @param tau        Scattering time
 * @return           Complex optical conductivity sigma(omega)
 *
 * Reference: Kubo (1957), J. Phys. Soc. Jpn. 12, 570.
 *
 * Complexity: O(1)
 */
double complex optical_conductivity_drude(double omega, double n, double e2,
                                           double m, double tau);

/**
 * Optical conductivity for a tight-binding band (Kubo-Greenwood).
 *
 * Re[sigma_xx(omega)] = (pi*e^2/V) * sum_k |v_k^x|^2 * delta(omega - Delta E)
 *
 * @param omega      Frequency
 * @param N_k        Number of k-points
 * @param vx_k       x-velocity matrix elements [N_k]
 * @param dE_k       Energy differences for allowed transitions [N_k]
 * @param eta        Broadening
 * @return           Re[sigma_xx(omega)]
 *
 * Complexity: O(N_k)
 */
double optical_conductivity_kubo_greenwood(double omega,
    const double* vx_k, const double* dE_k, size_t N_k, double eta);

/* ================================================================
 * L5: Thomas-Fermi screening
 * ================================================================ */

/**
 * Thomas-Fermi screening wavevector for 3D electron gas.
 *
 * q_TF^2 = 4*pi*e^2 * N(0) = 4*k_F / (pi*a_0)
 *
 * @param kF         Fermi wavevector
 * @param a0         Bohr radius
 * @return           q_TF
 *
 * Complexity: O(1)
 */
double thomas_fermi_wavevector_3d(double kF, double a0);

/**
 * Thomas-Fermi screened Coulomb potential:
 *
 * v_screened(r) = (e^2/r) * exp(-q_TF * r)
 *
 * @param r          Distance
 * @param e2         e^2
 * @param qTF        Thomas-Fermi wavevector
 * @return           Screened potential
 *
 * Complexity: O(1)
 */
double thomas_fermi_screened_potential(double r, double e2, double qTF);

/**
 * Friedel oscillations: asymptotic form of screening charge.
 *
 * delta_n(r) ~ cos(2*k_F*r) / r^3   (in 3D)
 *
 * @param r          Distance
 * @param kF         Fermi wavevector
 * @param amplitude  Prefactor
 * @return           Oscillatory density deviation
 *
 * Complexity: O(1)
 */
double friedel_oscillation_3d(double r, double kF, double amplitude);

/* Memory */
response_function_t* response_function_alloc(size_t N_q, size_t N_omega);
void response_function_free(response_function_t* rf);
dielectric_function_t* dielectric_function_alloc(size_t N_q, size_t N_omega);
void dielectric_function_free(dielectric_function_t* df);

#endif /* RESPONSE_THEORY_H */
