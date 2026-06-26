/**
 * @file softmatter_colloid.h
 * @brief Colloidal physics: DLVO, depletion, Brownian motion, structure.
 *
 * Reference: Israelachvili "Intermolecular and Surface Forces" (2011),
 *            Hunter "Foundations of Colloid Science" (2001),
 *            Russel, Saville & Schowalter "Colloidal Dispersions" (1989).
 *
 * Knowledge coverage:
 *   L1: Colloid particle descriptor, interaction potentials
 *   L2: Brownian motion, depletion force, electrostatic double layer
 *   L3: Poisson-Boltzmann equation, DLVO superposition
 *   L4: DLVO theory, Stokes-Einstein, Asakura-Oosawa depletion
 *   L5: Colloidal aggregation kinetics, structure factor computation
 *   L6: Hard-sphere colloids, charged colloids, depletion systems
 */

#ifndef SOFTMATTER_COLLOID_H
#define SOFTMATTER_COLLOID_H

#include "softmatter_common.h"
#include <stddef.h>

/* ============================================================
 * L1 — Colloidal Particle and Dispersion Types
 * ============================================================ */

/** Single colloidal particle */
typedef struct {
    double radius;           /**< Particle radius a [m] */
    double surface_potential;/**< Surface (zeta) potential psi_0 [V] */
    double surface_charge;   /**< Surface charge density sigma [C/m^2] */
    double density;          /**< Particle mass density [kg/m^3] */
    double hamaker;          /**< Hamaker constant for particle-medium-particle [J] */
} SMColloidParticle;

/** Electrolyte solution properties */
typedef struct {
    double ion_concentration;/**< Bulk ion concentration n_0 [ions/m^3] */
    int    z;                /**< Ion valence (symmetric z:z electrolyte) */
    double permittivity;     /**< Medium dielectric constant (relative) */
    double debye_length;     /**< Debye screening length kappa^{-1} [m] */
} SMElectrolyte;

/** Inter-particle interaction stored as potential energy value */
typedef struct {
    double V_total;          /**< Total interaction energy [J] */
    double V_vdw;            /**< van der Waals component [J] */
    double V_edl;            /**< Electrostatic double layer component [J] */
    double V_depletion;      /**< Depletion component [J] */
    double V_steric;         /**< Steric (polymer brush) component [J] */
} SMColloidInteraction;

/** Brownian dynamics state */
typedef struct {
    SMVec3 position;         /**< Current position [m] */
    SMVec3 velocity;         /**< Current velocity [m/s] */
    double D_t;              /**< Translational diffusion coefficient [m^2/s] */
    double D_r;              /**< Rotational diffusion coefficient [1/s] */
    double dt;               /**< Time step [s] */
    double T;                /**< Temperature [K] */
} SMBrownianState;

/** Structure factor S(q) result */
typedef struct {
    int    n_q;              /**< Number of q-points */
    double *q;               /**< Wavevector magnitudes q [1/m] */
    double *S;               /**< Static structure factor S(q) */
    double S_0;              /**< S(q→0), related to osmotic compressibility */
} SMStructureFactor;

/** Pair correlation function g(r) */
typedef struct {
    int    n_r;              /**< Number of r-bins */
    double *r;               /**< Radial distances [m] */
    double *g;               /**< Pair correlation function g(r) */
    double dr;               /**< Bin width [m] */
} SMPairCorrelation;

/** DLVO potential parameters */
typedef struct {
    SMColloidParticle p1;    /**< Particle 1 */
    SMColloidParticle p2;    /**< Particle 2 */
    SMElectrolyte     elec;  /**< Electrolyte medium */
    double T;                /**< Temperature [K] */
} SMDLVOParams;

/** Asakura-Oosawa depletion parameters */
typedef struct {
    double radius_big;       /**< Large colloidal particle radius [m] */
    double radius_small;     /**< Depletant (small particle/polymer) radius [m] */
    double n_depl;           /**< Depletant number density [1/m^3] */
    double T;                /**< Temperature [K] */
} SMDepletionParams;

/** Colloidal aggregation kinetic parameters */
typedef struct {
    double k_fast;           /**< Fast aggregation rate constant (DLCA) [m^3/s] */
    double k_slow;           /**< Slow aggregation rate constant (RLCA) [m^3/s] */
    double W;                /**< Stability ratio W = k_fast / k_slow */
    double t_half;           /**< Half-life of singlet concentration [s] */
} SMAggregationKinetics;

/* ============================================================
 * L2 — Brownian Motion
 * ============================================================ */

/**
 * Mean squared displacement for free Brownian particle.
 * <x^2(t)> = 2 * d * D * t  (d = spatial dimension)
 * Reference: Einstein (1905)
 *
 * @param D    diffusion coefficient [m^2/s]
 * @param t    time [s]
 * @param d    spatial dimension (1, 2, or 3)
 * @return     MSD [m^2]
 */
double sm_brownian_msd(double D, double t, int d);

/**
 * Brownian step: draw Gaussian displacement with correct variance.
 * Uses Box-Muller transform for N(0, sigma^2) with sigma = sqrt(2*D*dt).
 *
 * @param D     diffusion coefficient [m^2/s]
 * @param dt    time step [s]
 * @param u1    uniform random number U(0,1)
 * @param u2    uniform random number U(0,1)
 * @return      displacement in one spatial dimension [m]
 */
double sm_brownian_step_1d(double D, double dt, double u1, double u2);

/**
 * Full 3D Brownian step (returns displacement vector).
 */
SMVec3 sm_brownian_step_3d(double D, double dt, double u1, double u2,
                            double u3, double u4, double u5, double u6);

/**
 * Update Brownian state with overdamped Langevin equation.
 * r(t+dt) = r(t) + sqrt(2*D*dt) * xi,  where xi ~ N(0,1) iid
 * Reference: Ermak & McCammon (1978)
 */
void sm_brownian_update(SMBrownianState *state, double u1, double u2);

/**
 * Rotational Brownian step: delta_theta^2 = 2 * D_r * dt.
 */
double sm_rotational_brownian_step(double D_r, double dt, double u1, double u2);

/* ============================================================
 * L4 — Stokes-Einstein & Hydrodynamic Radius
 * ============================================================ */

/**
 * Stokes drag coefficient for sphere: gamma = 6 * pi * eta * a.
 * Reference: Stokes (1851)
 */
double sm_stokes_drag(double viscosity, double radius);

/**
 * Hydrodynamic radius from diffusion coefficient (Stokes-Einstein inversion).
 * R_h = k_B T / (6 * pi * eta * D)
 */
double sm_hydrodynamic_radius(double D, double T, double viscosity);

/* ============================================================
 * L2 — Debye Screening Length
 * ============================================================ */

/**
 * Debye screening length: kappa^{-1} = sqrt(eps_0 * eps_r * k_B T / (2 * e^2 * z^2 * n_0))
 * Reference: Debye & Hückel (1923)
 *
 * @param elec  electrolyte parameters
 * @param T     temperature [K]
 * @return      Debye length [m]
 */
double sm_debye_length(const SMElectrolyte *elec, double T);

/**
 * Update electrolyte with computed Debye length.
 */
void sm_electrolyte_update(SMElectrolyte *elec, double T);

/* ============================================================
 * L4 — van der Waals Interaction
 * ============================================================ */

/**
 * van der Waals energy between two spheres (Derjaguin approximation).
 * V_vdw = -A * a1 * a2 / (6 * h * (a1 + a2))
 * where h is surface-to-surface separation.
 * Reference: Hamaker (1937)
 *
 * @param p1, p2  colloidal particles
 * @param h       surface separation [m]
 * @return        van der Waals energy [J]
 */
double sm_vdw_sphere_sphere(const SMColloidParticle *p1,
                             const SMColloidParticle *p2, double h);

/**
 * van der Waals energy for sphere-plane geometry.
 * V = -A * a / (6 * h)
 */
double sm_vdw_sphere_plane(const SMColloidParticle *p, double h);

/**
 * Retarded van der Waals (Casimir-Polder regime, h > ~10 nm).
 * V_retarded ~ -A * a / (h^2) * const
 */
double sm_vdw_retarded_sphere_plane(const SMColloidParticle *p, double h);

/* ============================================================
 * L4 — Electrostatic Double Layer Interaction
 * ============================================================ */

/**
 * Electrostatic double layer repulsion between two spheres.
 * Linear superposition approximation (LSA):
 * V_edl = 4*pi*eps*a * psi_0^2 * exp(-kappa * h) / (h + 2a)
 * (simplified for kappa*a >> 1)
 * Reference: Bell, Levine, McCartney (1970)
 *
 * @param p1, p2  colloidal particles
 * @param elec    electrolyte parameters
 * @param h       surface separation [m]
 * @param T       temperature [K]
 * @return        electrostatic energy [J]
 */
double sm_edl_sphere_sphere(const SMColloidParticle *p1,
                             const SMColloidParticle *p2,
                             const SMElectrolyte *elec, double h, double T);

/**
 * Constant surface charge EDL interaction (Derjaguin approximation).
 */
double sm_edl_constant_charge(const SMColloidParticle *p1,
                               const SMColloidParticle *p2,
                               const SMElectrolyte *elec, double h, double T);

/**
 * Constant surface potential EDL interaction.
 */
double sm_edl_constant_potential(const SMColloidParticle *p1,
                                  const SMColloidParticle *p2,
                                  const SMElectrolyte *elec, double h, double T);

/* ============================================================
 * L4 — DLVO Total Interaction
 * ============================================================ */

/**
 * Full DLVO interaction between two colloidal particles.
 * V_DLVO(h) = V_vdw(h) + V_edl(h)
 * Reference: Derjaguin & Landau (1941), Verwey & Overbeek (1948)
 *
 * @param params  DLVO parameters
 * @param h       surface separation [m]
 * @return        interaction with all components filled
 */
SMColloidInteraction sm_dlvo_total(const SMDLVOParams *params, double h);

/**
 * Secondary minimum analysis: find h where dV/dh = 0 and V < 0 but h > primary min.
 * Returns 1 if secondary minimum exists, 0 otherwise.
 */
int sm_dlvo_secondary_minimum(const SMDLVOParams *params,
                               double *h_min, double *V_min);

/**
 * Primary minimum depth and energy barrier height.
 * Barrier is the maximum between secondary min and primary min.
 */
double sm_dlvo_energy_barrier(const SMDLVOParams *params);

/* ============================================================
 * L2 — Depletion Interaction (Asakura-Oosawa)
 * ============================================================ */

/**
 * Depletion interaction between two large spheres in solution of small depletants.
 * V_dep(h) = -P * V_overlap(h)
 * where P = n_depl * k_B T (ideal gas osmotic pressure of depletants)
 * and V_overlap is the overlapping excluded volume.
 *
 * For h < 2*r_small: V_overlap = pi * (2*r_small - h)^2 * (3*r_big + 2*r_small + h/2) / 6
 * (simplified to V_overlap = pi*(2*r_s - h)^2 * (3*r_b + r_s) / 12 for small depletants)
 * Reference: Asakura & Oosawa (1954, 1958), Vrij (1976)
 *
 * @param params  depletion parameters
 * @param h       surface separation [m]
 * @return        depletion energy [J]
 */
double sm_depletion_energy(const SMDepletionParams *params, double h);

/**
 * Overlap volume of excluded-volume shells for two spheres.
 */
double sm_depletion_overlap_volume(double r_big, double r_small, double h);

/**
 * Contact depletion energy (h=0).
 * V_dep(0) = -n_depl * k_B T * pi * (2*r_s)^2 * (3*r_b + r_s) / 12
 */
double sm_depletion_contact_energy(const SMDepletionParams *params);

/* ============================================================
 * L5 — Colloidal Aggregation Kinetics (Smoluchowski)
 * ============================================================ */

/**
 * Smoluchowski fast aggregation rate constant.
 * k_fast = 8 * k_B T / (3 * eta)  for diffusion-limited aggregation.
 * Reference: von Smoluchowski (1917)
 *
 * @param T    temperature [K]
 * @param eta  viscosity [Pa·s]
 * @return     rate constant [m^3/s]
 */
double sm_smoluchowski_rate_fast(double T, double eta);

/**
 * Stability ratio W from DLVO barrier.
 * W = 2 * a * integral_{0}^{inf} exp(V(h)/k_B T) / (h + 2a)^2 dh
 * Approximated as W ~ (1/(2*kappa*a)) * exp(V_barrier / k_B T)
 * Reference: Fuchs (1934), McGown & Parfitt (1967)
 *
 * @param params   DLVO params
 * @param barrier  energy barrier height [J]
 * @return         stability ratio W
 */
double sm_stability_ratio(const SMDLVOParams *params, double barrier);

/**
 * Singlet concentration decay from Smoluchowski kinetics.
 * n_1(t) = n_0 / (1 + t/t_half)
 * where t_half = 3 * eta / (4 * k_B * T * n_0) for fast aggregation.
 */
double sm_singlet_concentration(double n_0, double t, double t_half);

/**
 * Full aggregation kinetics structure.
 */
SMAggregationKinetics sm_aggregation_kinetics(const SMDLVOParams *params,
                                                double n_0, double eta);

/* ============================================================
 * L5 — Structure Factor S(q) and g(r)
 * ============================================================ */

/**
 * Hard-sphere structure factor (Percus-Yevick approximation).
 * Reference: Wertheim (1963), Thiele (1963)
 *
 * @param q      wavevector magnitude [1/m]
 * @param a      particle radius [m]
 * @param phi    volume fraction
 * @return       S(q)
 */
double sm_hard_sphere_structure_factor(double q, double a, double phi);

/**
 * Hard-sphere pair correlation function g(r) at contact.
 * Carnahan-Starling: g(2a+) = (1 - phi/2) / (1 - phi)^3
 * Reference: Carnahan & Starling (1969)
 */
double sm_hard_sphere_g_contact(double phi);

/**
 * Osmotic pressure of hard-sphere suspension (Carnahan-Starling).
 * Pi/(n*k_B*T) = (1 + phi + phi^2 - phi^3) / (1 - phi)^3
 */
double sm_hard_sphere_osmotic_pressure(double phi, double n, double T);

/**
 * Calculate full g(r) for hard spheres using Percus-Yevick.
 * Allocates and returns SMPairCorrelation; caller must free r and g arrays.
 */
SMPairCorrelation *sm_hard_sphere_pair_correlation(double a, double phi,
                                                    int n_bins, double r_max);

/**
 * Form factor for homogeneous sphere.
 * P(q) = [3*(sin(qa) - qa*cos(qa)) / (qa)^3]^2
 * Reference: Rayleigh (1911), Guinier (1939)
 */
double sm_sphere_form_factor(double q, double a);

/**
 * Calculate S(q) at multiple q-points.
 * Allocates within; caller must free q and S arrays.
 */
SMStructureFactor *sm_structure_factor_compute(double a, double phi,
                                                double q_min, double q_max,
                                                int n_q);

#endif /* SOFTMATTER_COLLOID_H */
