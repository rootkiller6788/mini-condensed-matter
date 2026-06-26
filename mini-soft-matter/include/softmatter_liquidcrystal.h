/**
 * @file softmatter_liquidcrystal.h
 * @brief Liquid crystal physics: order parameters, elastic theory,
 *        phase transitions, and electro-optical effects.
 *
 * Reference: de Gennes & Prost "The Physics of Liquid Crystals" (1993),
 *            Chandrasekhar "Liquid Crystals" (1992),
 *            Kleman & Lavrentovich "Soft Matter Physics" (2003).
 *
 * Knowledge coverage:
 *   L1: Scalar & tensor order parameters, director field
 *   L2: Orientational order, nematic/smectic/cholesteric phases
 *   L3: Q-tensor algebra, Frank-Oseen free energy functional
 *   L4: Maier-Saupe theory, Landau-de Gennes theory
 *   L5: Fredericks transition computation, defect energy
 *   L6: Nematic-isotropic transition, twist cell, Freedericksz threshold
 */

#ifndef SOFTMATTER_LIQUIDCRYSTAL_H
#define SOFTMATTER_LIQUIDCRYSTAL_H

#include "softmatter_common.h"

/* ============================================================
 * L1 — Liquid Crystal Descriptors
 * ============================================================ */

/** Nematic liquid crystal state */
typedef struct {
    SMVec3    director;         /**< Average molecular orientation n */
    double    S;                /**< Scalar order parameter (0 to 1) */
    double    T;                /**< Temperature [K] */
    SMLCPhase phase;            /**< Current phase */
} SMNematicState;

/** Frank elastic constants [N] */
typedef struct {
    double K11;                 /**< Splay elastic constant */
    double K22;                 /**< Twist elastic constant */
    double K33;                 /**< Bend elastic constant */
    double K24;                 /**< Saddle-splay (surface) constant */
} SMFrankConstants;

/** Dielectric anisotropy properties */
typedef struct {
    double eps_parallel;        /**< Dielectric constant parallel to director */
    double eps_perp;            /**< Dielectric constant perpendicular to director */
    double delta_eps;           /**< Dielectric anisotropy = eps_para - eps_perp */
} SMDielectricAnisotropy;

/** Fredericks transition parameters */
typedef struct {
    double d;                   /**< Cell thickness [m] */
    double V;                   /**< Applied voltage [V] */
    double V_th;                /**< Threshold voltage [V] */
    double theta_m;             /**< Maximum tilt angle at midplane [rad] */
    int    geometry;            /**< 0=splay, 1=twist, 2=bend */
} SMFredericksTransition;

/** Landau-de Gennes free energy expansion parameters [J/m^3] */
typedef struct {
    double A;                   /**< Prefactor of (T - T*) term */
    double B;                   /**< Cubic term coefficient */
    double C;                   /**< Quartic term coefficient */
    double T_star;              /**< Supercooling limit temperature [K] */
} SMLandauDeGennes;

/** Defect descriptor */
typedef struct {
    SMVec3    position;         /**< Defect core position [m] */
    double    strength;         /**< Topological charge / winding number */
    double    core_radius;      /**< Defect core radius [m] */
    double    core_energy;      /**< Core energy per unit length [J/m] */
    int       type;             /**< 0=point, 1=line, 2=wall */
} SMLCDefect;

/** Helical cholesteric pitch */
typedef struct {
    double p;                   /**< Pitch length (distance for full 2*pi rotation) [m] */
    double q0;                  /**< Wave number q0 = 2*pi/p [1/m] */
    double htp;                 /**< Helical twisting power of chiral dopant [1/(m·wt)] */
} SMCholestericPitch;

/** Smectic layer description */
typedef struct {
    double d_layer;             /**< Layer spacing [m] */
    double psi;                 /**< Layer displacement field [m] */
    double B_compress;          /**< Layer compression modulus [J/m^3] */
    double tilt_angle;          /**< Molecular tilt from layer normal [rad] (SmC) */
} SMSmecticLayer;

/* ============================================================
 * L2 — Scalar Order Parameter S
 * ============================================================ */

/**
 * Scalar nematic order parameter from orientational distribution.
 * S = <P_2(cos theta)> = <(3*cos^2(theta) - 1)/2>
 * where theta is the angle between molecular axis and director.
 *
 * For perfect alignment: S = 1
 * For isotropic: S = 0
 * Reference: Tsvetkov (1942)
 *
 * @param theta   array of angles from director [rad]
 * @param n       number of molecules
 * @return        scalar order parameter S
 */
double sm_nematic_order_S(const double *theta, int n);

/**
 * Order parameter S from Maier-Saupe mean-field theory (self-consistent).
 * S = I_{3/2}(m) / I_{1/2}(m) - 1,  where m = (3S * U) / (2 * k_B T)
 * I_n are modified Bessel functions.
 * This computes S for given temperature and interaction strength U.
 * Reference: Maier & Saupe (1958, 1959)
 *
 * @param T     temperature [K]
 * @param U     mean-field interaction strength [J]
 * @param tol   convergence tolerance
 * @return      self-consistent order parameter S
 */
double sm_maier_saupe_S(double T, double U, double tol);

/**
 * Nematic-isotropic transition temperature from Maier-Saupe theory.
 * T_NI = 0.22019 * U / k_B
 */
double sm_maier_saupe_T_NI(double U);

/**
 * Maier-Saupe free energy density [J/m^3].
 *
 * @param S     order parameter
 * @param T     temperature [K]
 * @param U     interaction strength [J]
 * @param n0    number density of molecules [1/m^3]
 * @return      free energy density
 */
double sm_maier_saupe_free_energy_density(double S, double T, double U, double n0);

/* ============================================================
 * L3 — Q-Tensor Algebra
 * ============================================================ */

/**
 * Make biaxial Q-tensor from eigenvalues.
 * For uniaxial: lambda1 = 2S/3, lambda2 = lambda3 = -S/3.
 */
SMQTensor sm_qtensor_from_eigenvalues(double lambda1, double lambda2,
                                       double lambda3, SMVec3 e1, SMVec3 e2,
                                       SMVec3 e3);

/**
 * Norm of Q-tensor: sqrt(Q_ij * Q_ij).
 */
double sm_qtensor_norm(const SMQTensor *Q);

/**
 * Q-tensor addition: C = A + B.
 */
SMQTensor sm_qtensor_add(const SMQTensor *A, const SMQTensor *B);

/**
 * Elastic free energy density from Q-tensor (Landau-de Gennes).
 * f_LdG = (L1/2)*(d_k Q_ij)^2 + (L2/2)*(d_i Q_ij)*(d_k Q_kj)
 *       + (L3/2)*Q_ij*(d_i Q_kl)*(d_j Q_kl)
 * plus bulk free energy.
 *
 * For simplicity, one-constant approximation:
 * f_el = (L/2) * (grad Q)^2
 */
double sm_ldg_elastic_energy_density(const SMQTensor *Q,
                                      const SMQTensor *gradQ[3],
                                      double L1, double L2, double L3);

/* ============================================================
 * L4 — Frank-Oseen Elastic Free Energy
 * ============================================================ */

/**
 * Frank-Oseen free energy density in director representation.
 * f_FO = (K11/2)*(div n)^2 + (K22/2)*(n·curl n + q0)^2
 *      + (K33/2)*(n × curl n)^2 - (K24/2)*div(n·div n + n × curl n)
 *
 * For given director n and its spatial derivatives.
 * Reference: Frank (1958), Oseen (1933)
 *
 * @param n           director field at point
 * @param grad_n      spatial gradient of director components [dn_i/dx_j]
 * @param K           Frank elastic constants
 * @param q0          spontaneous twist wave number (0 for non-chiral) [1/m]
 * @return            free energy density [J/m^3]
 */
double sm_frank_oseen_energy_density(SMVec3 n, const double grad_n[3][3],
                                      const SMFrankConstants *K, double q0);

/**
 * Simplified Frank-Oseen in one-constant approximation (K11=K22=K33=K).
 * f = (K/2) * [(div n)^2 + (curl n)^2]
 */
double sm_frank_oseen_one_constant(SMVec3 n, const double grad_n[3][3], double K);

/**
 * Compute divergence of director field.
 */
double sm_director_divergence(SMVec3 n, const double grad_n[3][3]);

/**
 * Compute curl of director field.
 */
SMVec3 sm_director_curl(SMVec3 n, const double grad_n[3][3]);

/* ============================================================
 * L4 — Landau-de Gennes Free Energy Expansion
 * ============================================================ */

/**
 * Landau-de Gennes bulk free energy density (Q-tensor expansion):
 * f_bulk = (A/2)*Tr(Q^2) + (B/3)*Tr(Q^3) + (C/4)*(Tr(Q^2))^2
 * where A = a*(T - T*).
 * Reference: de Gennes (1971)
 *
 * @param Q     Q-tensor
 * @param ldg   Landau-de Gennes parameters
 * @return      bulk free energy density [J/m^3]
 */
double sm_ldg_bulk_free_energy_density(const SMQTensor *Q,
                                        const SMLandauDeGennes *ldg);

/**
 * Equilibrium scalar order parameter from Landau-de Gennes theory.
 * For uniaxial: S_eq solves  A*S + (2B/9)*S^2 + (2C/9)*S^3 = 0  (approximate)
 * More precisely: A*q + (B/3)*q^2 + (2C/3)*q^3 = 0 where S = 1.5*q
 *
 * @param ldg  Landau-de Gennes parameters
 * @param T    temperature [K]
 * @return     equilibrium S (-1/2 <= S <= 1)
 */
double sm_ldg_equilibrium_S(const SMLandauDeGennes *ldg, double T);

/**
 * Nematic-isotropic transition temperature from LdG.
 */
double sm_ldg_T_NI(const SMLandauDeGennes *ldg);

/**
 * Latent heat of NI transition from LdG [J/m^3].
 */
double sm_ldg_latent_heat(const SMLandauDeGennes *ldg);

/* ============================================================
 * L5 — Fredericks Transition
 * ============================================================ */

/**
 * Fredericks transition threshold voltage.
 * V_th = pi * sqrt(K_ii / (eps_0 * |delta_eps|))
 * where K_ii = K11 (splay), K22 (twist), K33 (bend).
 * Reference: Fredericks & Zolina (1933)
 *
 * @param K           Frank constants
 * @param dielec      dielectric anisotropy
 * @param geometry    0=splay, 1=twist, 2=bend
 * @return            threshold voltage [V]
 */
double sm_fredericks_threshold_voltage(const SMFrankConstants *K,
                                        const SMDielectricAnisotropy *dielec,
                                        int geometry);

/**
 * Midplane tilt angle vs voltage above threshold.
 * For small tilt: theta_m = theta_0 * sqrt((V/V_th)^2 - 1)
 * More accurate: use elliptic integrals.
 *
 * @param V_applied   applied voltage [V]
 * @param V_th        threshold voltage [V]
 * @return            maximum tilt angle at midplane [rad]
 */
double sm_fredericks_tilt_angle(double V_applied, double V_th);

/**
 * Optical retardation of Fredericks cell.
 * Delta_phi = (2*pi*d/lambda) * [n_e(theta) - n_o]
 * where n_e(theta) = n_e * n_o / sqrt(n_e^2*sin^2(theta) + n_o^2*cos^2(theta))
 *
 * @param d           cell thickness [m]
 * @param lambda      wavelength [m]
 * @param n_o         ordinary refractive index
 * @param n_e         extraordinary refractive index
 * @param theta_avg   average tilt angle [rad]
 * @return            optical retardation [rad]
 */
double sm_fredericks_retardation(double d, double lambda, double n_o,
                                  double n_e, double theta_avg);

/* ============================================================
 * L2 — Cholesteric & Smectic Phases
 * ============================================================ */

/**
 * Cholesteric pitch from helical twisting power.
 * p = 1 / (htp * c) where c is chiral dopant concentration.
 */
double sm_cholesteric_pitch_from_dopant(double htp, double concentration);

/**
 * Bragg reflection wavelength for cholesteric.
 * lambda_B = n_avg * p * cos(theta)
 * where p is the pitch and theta is the angle of incidence.
 */
double sm_cholesteric_bragg_wavelength(double n_avg, double p, double theta);

/**
 * Smectic layer compression energy density.
 * f = (B/2) * (du/dz)^2  where u is layer displacement.
 */
double sm_smectic_compression_energy(double B, double dudz);

/* ============================================================
 * L5 — Defect Energy & Topology
 * ============================================================ */

/**
 * Frank-Oseen energy for a disclination line.
 * W = pi * K * s^2 * ln(R/r_core) per unit length.
 * where s is the disclination strength (winding number).
 *
 * @param K        average Frank constant [N]
 * @param s        disclination strength (±1/2, ±1, ...)
 * @param R        outer cutoff (system size) [m]
 * @param r_core   core radius [m]
 * @return         energy per unit length [J/m]
 */
double sm_disclination_energy(double K, double s, double R, double r_core);

/**
 * Escape in the third dimension energy comparison.
 * For s = +1 defect, compare planar vs escaped configuration.
 * Returns energy per unit length for escaped configuration.
 */
double sm_escaped_disclination_energy(double K11, double K33,
                                       double R, double r_core);

/* ============================================================
 * L7 — LCD Electro-optical Response
 * ============================================================ */

/**
 * Liquid crystal display (LCD) transmission (simplified TN cell).
 * T = sin^2((pi/2) * sqrt(1 + u^2)) / (1 + u^2)
 * where u = 2*d*delta_n / lambda (Maupin parameter).
 * Reference: Gooch & Tarry (1975)
 *
 * @param d            cell thickness [m]
 * @param delta_n      birefringence (n_e - n_o)
 * @param wavelength   light wavelength [m]
 * @return             transmission (0 to 1)
 */
double sm_lcd_tn_transmission(double d, double delta_n, double wavelength);

/**
 * LC response time (turn-on).
 * tau_on = gamma1 * d^2 / (eps_0 * |delta_eps| * (V^2 - V_th^2))
 */
double sm_lc_response_time_on(double gamma1, double d, double delta_eps,
                               double V, double V_th);

/**
 * LC decay time (turn-off).
 * tau_off = gamma1 * d^2 / (pi^2 * K)
 */
double sm_lc_response_time_off(double gamma1, double d, double K);

#endif /* SOFTMATTER_LIQUIDCRYSTAL_H */
