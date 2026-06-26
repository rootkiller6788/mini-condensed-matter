/**
 * @file self_energy.h
 * @brief Self-energy methods: Dyson equation, GW, Hartree-Fock
 *
 * Reference: L. Hedin (1965), Phys. Rev. 139, A796 (GW method)
 *            G.D. Mahan, Chapters 3, 5, 9
 *            R.M. Martin, L. Reining, D.M. Ceperley "Interacting Electrons" (2016)
 *            MIT 8.511, Stanford PHYSICS 370
 *
 * Knowledge Level Map:
 *   L1: Self-energy struct definition
 *   L2: Quasiparticle concept (pole of G), lifetime
 *   L3: Feynman diagrams as algebraic expressions
 *   L4: Dyson equation (exact), Hedin equations
 *   L5: GW approximation, iterative self-consistency
 */

#ifndef SELF_ENERGY_H
#define SELF_ENERGY_H

#include <complex.h>
#include <stddef.h>
#include <stdbool.h>

/* L1: Self-energy on real/matsubara frequency grid */
typedef struct {
    double* omega;           /**< frequency grid [N_omega] */
    double complex* Sigma;   /**< self-energy Sigma(omega) [N_omega] */
    size_t N_omega;
} self_energy_t;

/* L1: Dressed Green's function container */
typedef struct {
    double* omega;           /**< frequency grid [N_omega] */
    double complex* G;       /**< G(omega) [N_omega] */
    double complex* G0;      /**< bare G0(omega) [N_omega] */
    double complex* Sigma;   /**< self-energy [N_omega] */
    size_t N_omega;
    size_t N_k;              /**< number of k-points (1 for single mode) */
} dyson_gf_t;

/**
 * L4: Dyson equation ? compute dressed Green's function from bare G0
 *     and self-energy Sigma.
 *
 * G(k, omega) = 1 / ( G0^{-1}(k, omega) - Sigma(k, omega) )
 *
 * Equivalently: G = G0 + G0 * Sigma * G
 *
 * Reference: Dyson (1949), Phys. Rev. 75, 1736.
 *
 * @param G0        Bare Green's function
 * @param Sigma     Self-energy
 * @param N_omega   Number of frequency points
 * @param omega     Frequency grid [N_omega]
 * @param G         Output: dressed Green's function [N_omega] (caller allocates)
 *
 * Complexity: O(N_omega)
 */
void dyson_equation(const double complex* G0, const double complex* Sigma,
                    const double* omega, size_t N_omega, double complex* G);

/**
 * L4: Inverse Dyson ? extract self-energy from G and G0.
 *
 * Sigma = G0^{-1} - G^{-1}
 *
 * Complexity: O(N_omega)
 */
void dyson_inverse(const double complex* G, const double complex* G0,
                   const double* omega, size_t N_omega, double complex* Sigma);

/**
 * L5: Hartree self-energy (first-order direct).
 *
 * Sigma_H(k) = sum_q V(q=0) * n_q
 *
 * For the homogeneous electron gas:
 *   Sigma_H = 0 (cancelled by positive background) or proportional
 *   to average density times V(0).
 *
 * @param V_q0       Coulomb interaction at q=0
 * @param density    Electron density n
 * @return           Hartree self-energy (real, frequency-independent)
 *
 * Complexity: O(1)
 */
double self_energy_hartree(double V_q0, double density);

/**
 * L5: Fock (exchange) self-energy (first-order exchange).
 *
 * Sigma_F(k, omega) = - sum_q V(q) * f_FD(eps_{k+q})
 *
 * For the electron gas:
 *   Sigma_F(k) = -(e^2/pi) * k_F * F(k/k_F)
 *
 * where F(x) is the Lindhard exchange function:
 *   F(x) = 1/2 + (1-x^2)/(4x) * ln|(1+x)/(1-x)|
 *
 * Reference: Ashcroft & Mermin, Chapter 17.
 *
 * @param k          Wavevector magnitude
 * @param kF         Fermi wavevector
 * @param e2         e^2 (squared electron charge in appropriate units)
 * @return           Fock self-energy at T=0
 *
 * Complexity: O(1)
 */
double self_energy_fock_egas(double k, double kF, double e2);

/**
 * L5: GW self-energy (first iteration, G0W0).
 *
 * Sigma(r, r', omega) = (i/2pi) int domega' G(r, r', omega+omega') * W(r, r', omega')
 *
 * In the plasmon-pole approximation:
 *   Sigma(k, omega) = sum_q [ M^2_{k,q} / (omega - eps_{k+q} - omega_pl(q)) ]
 *
 * This simplified version computes GW correction for electron gas
 * using the plasmon-pole model.
 *
 * @param omega      Frequency
 * @param eps_k      Bare band energy at k
 * @param omega_pl   Plasmon frequency at momentum q
 * @param M2         Squared matrix element |M_{k,q}|^2
 * @return           GW self-energy Sigma(k, omega)
 *
 * Reference: Hybertsen & Louie (1986), Phys. Rev. B 34, 5390.
 *
 * Complexity: O(1) per (k,omega) point
 */
double complex self_energy_GW_plasmon_pole(double omega, double eps_k,
                                            double omega_pl, double M2);

/**
 * L5: Second-order self-energy (skeleton diagram).
 *
 * Sigma^{(2)}(k, omega) = sum_{q, p} V(q) V(p) * G0 * G0 * G0
 *
 * Simplification for a single mode:
 *
 * @param omega      Frequency
 * @param eps_k      Bare energy
 * @param U          Effective interaction strength
 * @param beta       Inverse temperature
 * @return           Second-order self-energy
 *
 * Complexity: O(1) for single-mode approximation
 */
double complex self_energy_second_order(double omega, double eps_k,
                                         double U, double beta);

/**
 * L5: Self-consistent GW iteration (simplified one-shot update).
 *
 * Updates Sigma(k,omega) by recomputing G = (G0^{-1} - Sigma)^{-1}
 * and then Sigma = i * G * W (schematically).
 *
 * @param G          On input: current G; on output: updated G [N_omega]
 * @param Sigma      On input: current Sigma; on output: updated Sigma [N_omega]
 * @param omega      Frequency grid [N_omega]
 * @param N_omega    Number of frequencies
 * @param W          Screened interaction (real, frequency-independent approx.)
 * @param eps        Bare energy
 * @param mixing     Mixing parameter (0 < mixing <= 1) for convergence
 * @return           Change |Sigma_new - Sigma_old| (convergence measure)
 *
 * Complexity: O(N_omega)
 */
double self_energy_GW_iterate(double complex* G, double complex* Sigma,
                               const double* omega, size_t N_omega,
                               double W, double eps, double mixing);

/**
 * L2: Quasiparticle weight Z from self-energy.
 *
 * Z_k = 1 / (1 - dRe[Sigma(k,omega)]/domega |_{omega = E_k})
 *
 * @param Sigma_re   Re[Sigma(omega)] on frequency grid [N_omega]
 * @param omega      Frequency grid [N_omega]
 * @param N_omega    Number of points
 * @param E_k        Quasiparticle energy (pole of G)
 * @return           Quasiparticle weight Z_k
 *
 * Complexity: O(N_omega) for locating E_k index
 */
double quasiparticle_weight(const double* Sigma_re, const double* omega,
                             size_t N_omega, double E_k);

/**
 * L2: Quasiparticle lifetime tau_k from imaginary part of self-energy.
 *
 * tau_k^{-1} = 2 * Z_k * |Im Sigma(k, E_k)|
 *
 * @param Sigma_im   Im[Sigma(omega)] on frequency grid [N_omega]
 * @param omega      Frequency grid [N_omega]
 * @param N_omega    Number of points
 * @param E_k        Quasiparticle energy
 * @param Z_k        Quasiparticle weight
 * @return           Lifetime tau_k
 *
 * Complexity: O(N_omega)
 */
double quasiparticle_lifetime(const double* Sigma_im, const double* omega,
                               size_t N_omega, double E_k, double Z_k);

/* Memory */
self_energy_t* self_energy_alloc(size_t N_omega);
void self_energy_free(self_energy_t* se);
dyson_gf_t* dyson_gf_alloc(size_t N_omega, size_t N_k);
void dyson_gf_free(dyson_gf_t* dgf);

#endif /* SELF_ENERGY_H */
