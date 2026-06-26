/**
 * quantum_hall_anyons.h -- Anyon Statistics and Braiding in QHE
 *
 * Reference: Leinaas & Myrheim (1977), Wilczek (PRL 1982),
 *            Arovas, Schrieffer & Wilczek (PRL 1984),
 *            Nayak et al. (RMP, 2008), Kitaev (Ann Phys, 2006)
 * MIT 8.511, Stanford PHYSICS 370, Caltech Ph 230
 *
 * L2-L8: Abelian anyons (Laughlin), Non-Abelian anyons (Moore-Read),
 *        Fusion rules, Braiding matrices, Topological quantum computing
 */

#ifndef QUANTUM_HALL_ANYONS_H
#define QUANTUM_HALL_ANYONS_H

#include "quantum_hall_types.h"
#include <complex.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L2: Abelian Anyon Statistics
 * ================================================================ */

/**
 * anyon_statistical_phase: Berechnen den statistischen Winkel
 * @nu: Filling factor
 *
 * Returns: theta = pi * nu (rad)
 *
 * Theorem (Arovas, Schrieffer, Wilczek, 1984):
 *   Adiabatic transport of a quasiparticle around another
 *   yields Berry phase: gamma = 2*theta = 2*pi*nu
 *
 * For nu = 1/3: theta = pi/3 (anyon)
 * For nu = 1:   theta = pi   (fermion)
 * For nu = 0:   theta = 0    (boson)
 *
 * The statistical angle interpolates continuously
 * between bosons and fermions.
 */
double anyon_statistical_phase(double nu);

/**
 * anyon_exchange_phase: Phase from exchanging two identical anyons
 * @nu: Filling factor
 *
 * Returns: theta_ex = pi * nu (rad)
 *
 * Psi(r1,r2) = exp(i*pi*nu) * Psi(r2,r1) (counterclockwise exchange)
 *
 * This generalizes: Psi(r1,r2) = exp(i*theta) * Psi(r2,r1)
 *   theta = 0   -> bosons
 *   theta = pi  -> fermions
 *   theta in (0, pi) -> anyons
 */
double anyon_exchange_phase(double nu);

/**
 * anyon_braid_phase_abelian: Braiding phase for Abelian anyons
 * @nu:            Filling factor
 * @winding:       Number of times particle a winds around b
 *
 * Returns: gamma = 2*pi*nu*winding (rad)
 *
 * For counterclockwise winding: gamma = 2*pi*nu
 * For clockwise winding: gamma = -2*pi*nu
 */
double anyon_braid_phase_abelian(double nu, int winding);

/**
 * anyon_init: Initialize an anyon struct
 * @type:          Anyon type
 * @nu:            Filling factor (used for statistical angle)
 * @result:        [out] anyon_t
 */
void anyon_init(anyon_type_t type, double nu, anyon_t *result);

/* ================================================================
 * L2: Abelian Anyon Fusion Rules
 * ================================================================ */

/**
 * anyon_fusion_laughlin: Fusion of Laughlin quasiparticles
 * @n1:    Number of quasiparticles of type a
 * @n2:    Number of quasiparticles of type b
 * @nu:    Filling factor
 *
 * Returns: Fusion channel charge (in units of e)
 *
 * Fusion rule for Laughlin nu = 1/m anyons:
 *   a x b = c, where charge c = (a*q_a + b*q_b) mod e
 *
 * Quasiparticle charge: e* = e/m
 * Fusion of m quasiparticles: m * (e/m) = e (an electron)
 *
 * This is the fundamental fusion rule: m anyons fuse to an electron.
 */
double anyon_fusion_laughlin(int n1, int n2, double nu);

/**
 * anyon_fusion_multiplicity: Number of fusion channels
 * @type_a: First anyon type
 * @type_b: Second anyon type
 *
 * Returns: N_{ab}^c — fusion multiplicity
 *
 * For Abelian anyons: N_{ab}^c = 1 for exactly one c, 0 otherwise
 * For Non-Abelian anyons: N_{ab}^c can be >1
 */
int anyon_fusion_multiplicity(anyon_type_t type_a, anyon_type_t type_b);

/* ================================================================
 * L8: Non-Abelian Anyons - Moore-Read (Ising) Category
 * ================================================================ */

/**
 * ising_fusion_rules: Ising anyon fusion rules
 * @a, b:   Anyon labels (0=I, 1=sigma, 2=psi)
 * @result: [out] Fusion outcome array (at most 4 channels)
 * @n_channels: [out] Number of fusion channels
 *
 * Ising category fusion rules:
 *   sigma x sigma = I + psi      (2 channels -> non-Abelian!)
 *   sigma x psi   = sigma
 *   psi   x psi   = I
 *   I     x X     = X           (I is identity)
 *
 * Quantum dimensions:
 *   d_I = 1, d_sigma = sqrt(2), d_psi = 1
 * Total quantum dimension: D = sqrt(1^2 + (sqrt(2))^2 + 1^2) = 2
 *
 * This is the anyon content of the Moore-Read Pfaffian state (nu=5/2).
 */
void ising_fusion_rules(int a, int b, int *result, int *n_channels);

/**
 * ising_braiding_matrix_R: R-matrix for Ising anyons
 * @a, b:   Anyon labels
 * @c:      Fusion channel
 * @R_ab_c: [out] Braiding phase factor exp(i*theta)
 *
 * Ising R-matrices:
 *   R_sigma_sigma^I = exp(-i*pi/8)
 *   R_sigma_sigma^psi = exp(i*3*pi/8)
 *   R_psi_psi^I = exp(i*pi) = -1
 *
 * These braiding phases are the building blocks for
 * topological quantum gates in the Ising TQFT.
 */
void ising_braiding_matrix_R(int a, int b, int c, double complex *R_ab_c);

/**
 * ising_F_matrix: F-matrix (associativity) for Ising anyons
 * @a,b,c,d: Anyon labels
 * @e,f:     Intermediate fusion channels
 *
 * Returns: F^{abc}_{def} matrix element
 *
 * F-matrix for Ising category (sigma-sigma-sigma):
 *   F^{sigma,sigma,sigma}_{sigma} = (1/sqrt(2)) * [[1,1],[1,-1]]
 *
 * The F-matrix encodes the associativity of fusion
 * and is essential for computing braiding evolutions.
 */
double complex ising_F_matrix(int a, int b, int c, int d, int e, int f);

/* ================================================================
 * L8: Fibonacci Anyons
 * ================================================================ */

/**
 * fibonacci_fusion_rules: Fibonacci anyon fusion rules
 * @a, b:       Anyon labels (0=1, 1=tau)
 * @result:     [out] Fusion results
 * @n_channels: [out] Number of channels
 *
 * Fibonacci anyon fusion:
 *   tau x tau = 1 + tau
 *   tau x 1   = tau
 *   1   x 1   = 1
 *
 * Quantum dimensions: d_1 = 1, d_tau = phi (golden ratio)
 * Total quantum dimension: D = sqrt(1 + phi^2)
 *
 * Fibonacci anyons are universal for topological quantum computing:
 * braiding alone can approximate any unitary gate.
 *
 * Candidate realization: nu = 12/5 Read-Rezayi (k=3) state.
 */
void fibonacci_fusion_rules(int a, int b, int *result, int *n_channels);

/**
 * fibonacci_braiding_matrix_R: R-matrix for Fibonacci anyons
 * @a, b:   Anyon labels
 * @c:      Fusion channel
 * @R:      [out] Complex braiding phase
 *
 * R_tau_tau^1 = exp(-4*pi*i/5)
 * R_tau_tau^tau = exp(3*pi*i/5)
 */
void fibonacci_braiding_matrix_R(int a, int b, int c, double complex *R);

/**
 * fibonacci_F_matrix_element: F-matrix element for Fibonacci
 * @a,b,c,d: Anyon labels
 * @e,f:     Intermediate channels
 *
 * Returns: F^{abc}_{def}
 *
 * F^{tau,tau,tau}_{tau} = [[phi^{-1}, phi^{-1/2}], [phi^{-1/2}, -phi^{-1}]]
 * where phi = (1+sqrt(5))/2 is the golden ratio
 */
double complex fibonacci_F_matrix_element(int a, int b, int c, int d,
                                            int e, int f);

/* ================================================================
 * L8: Topological Quantum Computing Operations
 * ================================================================ */

/**
 * topological_braid_operator: Compute braiding operator for 2 anyons
 * @type_a, @type_b: Anyon types
 * @fusion_channel:  Fusion channel c in a x b -> c
 * @clockwise:       1 for clockwise, 0 for counterclockwise
 * @result:          [out] Complex phase factor
 *
 * Counterclockwise braid of a around b in channel c:
 *   B_{ab}^c = R_{ab}^c  (for Abelian)
 *   B = F * R * F^{-1}    (for Non-Abelian, depends on fusion tree)
 */
void topological_braid_operator(anyon_type_t type_a, anyon_type_t type_b,
    int fusion_channel, int clockwise, double complex *result);

/**
 * topological_F_move: F-move transformation
 * @anyon_labels: Array of 5 anyon labels [a,b,c,d,e]
 *                 where e is the total fusion channel
 * @new_basis:    [out] Complex amplitude in new basis
 *
 * F-move: reassociates the fusion tree
 *   ((a x b) x c) -> (a x (b x c))
 *
 * The F-move is the topological analog of 6j-symbols
 * in angular momentum theory.
 */
void topological_F_move(const int *anyon_labels, double complex *new_basis);

/* ================================================================
 * L8: Anyon Interferometry
 * ================================================================ */

/**
 * anyon_interferometer_signal: Anyon Fabry-Perot interferometer
 * @nu:            Filling factor
 * @n_qp_inside:   Number of trapped quasiparticles
 * @n_qp_loop:     Quasiparticles encircling the loop
 * @B:             Magnetic field (T)
 * @area:          Interferometer area (m^2)
 *
 * Returns: Interference current modulation (dimensionless)
 *
 * For Abelian anyons:
 *   I ~ cos(2*pi*B*A/Phi_0 + 2*pi*n_qp_inside*nu + 2*pi*nu*n_qp_loop)
 *
 * For Non-Abelian anyons:
 *   Interference pattern depends on fusion channel
 *   -> provides readout of topological qubit state
 */
double anyon_interferometer_signal(double nu, int n_qp_inside,
    int n_qp_loop, double B, double area);

/**
 * anyon_shot_noise_fano: Fano factor for anyon tunneling
 * @nu:          Filling factor
 * @backscattering: Backscattering probability
 *
 * Returns: Fano factor F = S_I/(2*e*I)
 *
 * For nu = 1/3: F = 1/3 (fractional Fano factor)
 * For nu = 1:   F = 1 (Poissonian, full shot noise)
 *
 * Fractional Fano factor directly measures the fractional
 * charge of tunneling quasiparticles.
 */
double anyon_shot_noise_fano(double nu, double backscattering);

/* ================================================================
 * L8: Topological Entanglement Entropy
 * ================================================================ */

/**
 * topological_entanglement_entropy: Compute TEE
 * @total_quantum_dimension: Total quantum dimension D
 *
 * Returns: gamma = log(D)
 *
 * Topological entanglement entropy (Kitaev-Preskill, 2006;
 * Levin-Wen, 2006):
 *
 * S = alpha*L - gamma + ...
 * gamma = log(D) = log(sqrt(Sum_a d_a^2))
 *
 * where d_a are quantum dimensions of anyon types.
 *
 * For Laughlin nu=1/m: D = sqrt(m), gamma = (1/2)*log(m)
 * For Moore-Read:      D = 4,      gamma = log(4) = 2*log(2)
 * For Fibonacci:       D = sqrt(1+phi^2), gamma ~ log(1.17)
 */
double topological_entanglement_entropy(double total_quantum_dimension);

/**
 * quantum_dimension_laughlin: Quantum dimension for Laughlin state
 * @m: Laughlin exponent
 *
 * Returns: d_a^2 for each anyon type, total D
 *
 * For nu = 1/m Laughlin state:
 *   Anyon types: a = 0, 1, ..., m-1 (m types)
 *   Quantum dimensions: all d_a = 1
 *   Total quantum dimension: D = sqrt(m)
 *
 * @d_a:    [out] Array of squared quantum dimensions (length m)
 * @D:      [out] Total quantum dimension
 */
void quantum_dimension_laughlin(int m, double *d_a, double *D);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_HALL_ANYONS_H */
