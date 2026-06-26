/**
 * @file softmatter_gel.h
 * @brief Gelation, network elasticity, percolation, and viscoelasticity.
 *
 * Reference: Flory "Principles of Polymer Chemistry" (1953),
 *            de Gennes "Scaling Concepts in Polymer Physics" (1979),
 *            Stauffer & Aharony "Introduction to Percolation Theory" (1994),
 *            Rubinstein & Colby "Polymer Physics" (2003).
 *
 * Knowledge coverage:
 *   L1: Gel, network, junction descriptors
 *   L2: Sol-gel transition, percolation threshold, rubber elasticity
 *   L3: Graph theory for percolation, critical exponents
 *   L4: Flory-Stockmayer gelation, affine/phantom network models
 *   L5: Viscoelasticity models, percolation algorithms
 *   L6: Vulcanized rubber, associating polymers, biopolymer gels
 */

#ifndef SOFTMATTER_GEL_H
#define SOFTMATTER_GEL_H

#include "softmatter_common.h"

/* ============================================================
 * L1 — Gel & Network Types
 * ============================================================ */

/** Crosslink/junction descriptor */
typedef struct {
    int    functionality;    /**< Number of chains meeting at junction (f ≥ 3) */
    double bond_energy;      /**< Energy per bond [J] */
    int    is_permanent;     /**< 1=chemical (covalent), 0=physical (reversible) */
} SMCrosslink;

/** Polymer network (gel) descriptor */
typedef struct {
    int     N_c;            /**< Number of chains (elastically active) */
    int     N_x;            /**< Number of crosslinks */
    int     N_mono;         /**< Monomers per chain between crosslinks */
    double  M_c;            /**< Molecular weight between crosslinks [kg/mol] */
    double  phi;            /**< Polymer volume fraction */
    double  phi_0;          /**< Volume fraction at preparation (reference) state */
    double  G;              /**< Shear modulus [Pa] */
    SMGelState state;        /**< Gel state */
} SMPolymerNetwork;

/** Flory-Stockmayer gelation model parameters */
typedef struct {
    int     f;              /**< Functionality of branching units */
    double  p;              /**< Extent of reaction (fraction of reacted groups) */
    double  p_c;            /**< Critical extent at gel point */
    double  P_gel;          /**< Gel fraction (probability a monomer is in the gel) */
    double  M_w;            /**< Weight-average molecular weight (pre-gel) */
    double  M_n;            /**< Number-average molecular weight */
} SMFloryStockmayer;

/** Percolation model on lattice */
typedef struct {
    int     L;              /**< Linear lattice size */
    int     N_sites;        /**< Total number of sites (L^d) */
    double  p;              /**< Occupation probability */
    double  p_c;            /**< Percolation threshold */
    double  P_inf;          /**< Strength of infinite cluster (order parameter) */
    double  S_mean;         /**< Mean finite cluster size */
    double  xi;             /**< Correlation length [lattice units] */
} SMPercolation;

/** Rubber elasticity model parameters */
typedef struct {
    double  G_affine;       /**< Affine model shear modulus [Pa] */
    double  G_phantom;      /**< Phantom network model shear modulus [Pa] */
    double  nu_c;           /**< Number density of elastically active chains [1/m^3] */
    double  nu_x;           /**< Number density of crosslinks [1/m^3] */
    double  phi;            /**< Polymer volume fraction */
} SMRubberElasticity;

/** Viscoelastic model (Maxwell / Kelvin-Voigt / Standard Linear Solid) */
typedef struct {
    double  E_inst;         /**< Instantaneous modulus [Pa] */
    double  E_eq;           /**< Equilibrium (long-time) modulus [Pa] */
    double  tau;            /**< Relaxation time [s] */
    double  eta;            /**< Viscosity [Pa·s] */
    int     model_type;     /**< 0=Maxwell, 1=Kelvin-Voigt, 2=SLS */
} SMViscoelasticModel;

/** Gel swelling equilibrium */
typedef struct {
    double  Q;              /**< Swelling ratio = V_swollen / V_dry */
    double  phi_eq;         /**< Equilibrium polymer volume fraction */
    double  chi;            /**< Flory interaction parameter */
    double  Pi_mix;         /**< Mixing contribution to osmotic pressure [Pa] */
    double  Pi_el;          /**< Elastic contribution to osmotic pressure [Pa] */
} SMSwellingEquilibrium;

/* ============================================================
 * L2 — Rubber Elasticity (Affine & Phantom Network)
 * ============================================================ */

/**
 * Affine network model shear modulus.
 * G = nu_c * k_B * T  (for affine deformation of crosslinks)
 * Reference: Kuhn (1936), Wall (1942), Flory (1953)
 *
 * @param nu_c   number density of elastically active chains [1/m^3]
 * @param T      temperature [K]
 * @return       shear modulus [Pa]
 */
double sm_affine_modulus(double nu_c, double T);

/**
 * Phantom network model shear modulus.
 * G = (1 - 2/f) * nu_c * k_B * T
 * where f is the functionality of crosslinks.
 * Reference: James & Guth (1943, 1947)
 *
 * @param nu_c   number density of chains [1/m^3]
 * @param f      crosslink functionality (typically 4 for tetrafunctional)
 * @param T      temperature [K]
 * @return       shear modulus [Pa]
 */
double sm_phantom_modulus(double nu_c, int f, double T);

/**
 * Mooney-Rivlin constitutive equation for uniaxial extension.
 * sigma = 2*(C1 + C2/lambda)*(lambda^2 - 1/lambda)
 * where lambda is the extension ratio, C1 = G/2 in affine model.
 * Reference: Mooney (1940), Rivlin (1948)
 *
 * @param lambda  extension ratio (stretched length / original length)
 * @param C1      first Mooney-Rivlin constant [Pa]
 * @param C2      second Mooney-Rivlin constant [Pa]
 * @return        nominal stress (force / original area) [Pa]
 */
double sm_mooney_rivlin_stress(double lambda, double C1, double C2);

/**
 * Neo-Hookean stress (C2=0 limit of Mooney-Rivlin).
 * sigma = G * (lambda - 1/lambda^2)
 */
double sm_neo_hookean_stress(double lambda, double G);

/* ============================================================
 * L4 — Flory-Stockmayer Gelation Theory
 * ============================================================ */

/**
 * Gel point (critical extent of reaction).
 * p_c = 1 / (f - 1) for f-functional polycondensation.
 * Reference: Flory (1941), Stockmayer (1943)
 *
 * @param f  functionality of branching units
 * @return   critical extent of reaction p_c
 */
double sm_flory_stockmayer_gel_point(int f);

/**
 * Gel fraction above gel point (Flory's recursive approach).
 * For f-functional polycondensation:
 * P_gel = 1 - (1-p+p*phi)^f + f*p*phi /(1-p+p*phi)
 * where phi is the extinction probability.
 *
 * @param p   extent of reaction (p > p_c)
 * @param f   functionality
 * @return    gel fraction
 */
double sm_gel_fraction(double p, int f);

/**
 * Weight-average molecular weight divergence near gel point.
 * M_w ~ (p_c - p)^{-1} for p < p_c.
 *
 * @param p         extent of reaction
 * @param p_c       critical extent
 * @param m0        monomer molecular weight [kg/mol]
 * @return          weight-average MW [kg/mol]
 */
double sm_weight_average_MW(double p, double p_c, double m0);

/**
 * Full Flory-Stockmayer model computation.
 */
SMFloryStockmayer sm_flory_stockmayer_compute(int f, double p);

/* ============================================================
 * L5 — Percolation Theory
 * ============================================================ */

/**
 * Percolation threshold approximations for various lattices.
 *   square: p_c ≈ 0.592746
 *   triangular: p_c = 1/2 (exact)
 *   honeycomb: p_c = 1 - 2*sin(pi/18) ≈ 0.6527
 *   simple cubic: p_c ≈ 0.3116
 *   BCC: p_c ≈ 0.180
 *   FCC: p_c ≈ 0.119
 *
 * @param lattice_type  0=square, 1=tri, 2=honeycomb, 3=SC, 4=BCC, 5=FCC
 * @return              percolation threshold
 */
double sm_percolation_threshold(int lattice_type);

/**
 * Universal critical exponents for percolation (d=3):
 * beta = 0.41 (order parameter: P_inf ~ (p-p_c)^beta)
 * gamma = 1.80 (susceptibility: S_mean ~ (p_c-p)^{-gamma} for p<p_c)
 * nu = 0.88 (correlation length: xi ~ |p-p_c|^{-nu})
 * tau = 2.18 (cluster size distribution: n_s ~ s^{-tau})
 *
 * Returns the exponent value by index: 0=beta, 1=gamma, 2=nu, 3=tau.
 */
double sm_percolation_exponent(int index);

/**
 * Infinite cluster strength scaling.
 * P_inf = A * (p - p_c)^beta for p > p_c
 */
double sm_percolation_order_parameter(double p, double p_c, double A, double beta);

/**
 * Mean cluster size scaling below threshold.
 * S = B * (p_c - p)^{-gamma} for p < p_c
 */
double sm_percolation_mean_cluster_size(double p, double p_c, double B, double gamma);

/**
 * Correlation length scaling.
 * xi = xi_0 * |p - p_c|^{-nu}
 */
double sm_percolation_correlation_length(double p, double p_c,
                                          double xi_0, double nu);

/**
 * Cluster number distribution: n_s = s^{-tau} * f(s/s_max)
 * with s_max ~ |p-p_c|^{-1/sigma}, sigma = 1/(beta+gamma).
 */
double sm_percolation_cluster_distribution(int s, double tau, double s_max);

/* ============================================================
 * L2 — Gel Swelling Equilibrium
 * ============================================================ */

/**
 * Flory-Rehner equation for gel swelling equilibrium.
 * ln(1-phi) + phi + chi*phi^2 + (nu_c*v1)*(phi^{1/3}*phi_0^{2/3} - phi/2) = 0
 * where phi is the polymer volume fraction, phi_0 is the reference state,
 * v1 is the solvent molecular volume, nu_c is the chain density per dry volume.
 * Reference: Flory & Rehner (1943)
 *
 * @param phi_guess  initial guess for equilibrium phi
 * @param chi        Flory interaction parameter
 * @param nu_c_dry   chain density in dry state [1/m^3]
 * @param v_solvent  solvent molecular volume [m^3]
 * @param phi_0      reference state volume fraction
 * @param tol        convergence tolerance
 * @return           equilibrium polymer volume fraction
 */
double sm_flory_rehner_equilibrium(double phi_guess, double chi,
                                    double nu_c_dry, double v_solvent,
                                    double phi_0, double tol);

/**
 * Swelling ratio Q = 1/phi.
 */
double sm_swelling_ratio(double phi);

/**
 * Full swelling equilibrium structure.
 */
SMSwellingEquilibrium sm_swelling_equilibrium_compute(double chi,
    double nu_c_dry, double v_solvent, double phi_0, double T);

/* ============================================================
 * L5 — Viscoelasticity Models
 * ============================================================ */

/**
 * Maxwell model: spring and dashpot in series.
 * Stress relaxation: sigma(t) = sigma_0 * exp(-t/tau)
 * tau = eta / E
 *
 * Creep compliance: J(t) = 1/E + t/eta
 *
 * @param model  Maxwell model parameters
 * @param t      time [s]
 * @param strain applied strain (for stress calculation)
 * @return       stress at time t [Pa]
 */
double sm_maxwell_stress_relaxation(const SMViscoelasticModel *model,
                                     double t, double strain);

/**
 * Kelvin-Voigt model: spring and dashpot in parallel.
 * Creep: epsilon(t) = (sigma_0/E) * (1 - exp(-t/tau))
 * tau = eta / E
 */
double sm_kelvin_voigt_creep(const SMViscoelasticModel *model,
                              double t, double stress);

/**
 * Standard Linear Solid (Zener model): Maxwell + spring in parallel.
 * sigma + tau_sigma * dsigma/dt = E_eq*(epsilon + tau_eps * depsilon/dt)
 *
 * Relaxation modulus: E(t) = E_eq + (E_inst - E_eq)*exp(-t/tau)
 */
double sm_sls_relaxation_modulus(const SMViscoelasticModel *model, double t);

/**
 * Complex modulus from SLS model (frequency domain).
 * E*(omega) = E' + i*E''
 * E'(omega) = E_eq + (E_inst - E_eq)*omega^2*tau^2/(1+omega^2*tau^2)
 * E''(omega) = (E_inst - E_eq)*omega*tau/(1+omega^2*tau^2)
 *
 * @param model  SLS model
 * @param omega  angular frequency [rad/s]
 * @param E_storage [out] storage modulus E' [Pa]
 * @param E_loss    [out] loss modulus E'' [Pa]
 */
void sm_sls_complex_modulus(const SMViscoelasticModel *model, double omega,
                             double *E_storage, double *E_loss);

/**
 * Loss tangent tan(delta) = E'' / E'.
 */
double sm_loss_tangent(double E_loss, double E_storage);

/**
 * Time-temperature superposition (WLF equation).
 * log10(a_T) = -C1*(T - T_ref) / (C2 + T - T_ref)
 * Reference: Williams, Landel & Ferry (1955)
 *
 * @param T       temperature [K]
 * @param T_ref   reference temperature [K]
 * @param C1, C2  WLF constants (typically C1=17.44, C2=51.6 for many polymers)
 * @return        shift factor log10(a_T)
 */
double sm_wlf_shift_factor(double T, double T_ref, double C1, double C2);

/* ============================================================
 * L6 — Microtheology via Stokes-Einstein
 * ============================================================ */

/**
 * Complex shear modulus from particle mean-squared displacement.
 * G*(omega) = k_B T / (i*omega * pi*a * <Delta_r^2(omega)>)
 * Generalized Stokes-Einstein relation.
 * Reference: Mason & Weitz (1995)
 *
 * @param omega   angular frequency [rad/s]
 * @param a       probe particle radius [m]
 * @param msd     mean squared displacement at time t=1/omega [m^2]
 * @param T       temperature [K]
 * @return        approximate |G*| [Pa]
 */
double sm_microrheology_G(double omega, double a, double msd, double T);

/**
 * Mean-squared displacement from complex modulus (inverse GSER).
 */
double sm_microrheology_msd(double omega, double a, double G_mag, double T);

#endif /* SOFTMATTER_GEL_H */
