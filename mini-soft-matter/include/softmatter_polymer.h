/**
 * @file softmatter_polymer.h
 * @brief Polymer physics: statistical mechanics of single chains, solutions,
 *        and melts.
 *
 * Reference: de Gennes "Scaling Concepts in Polymer Physics" (1979),
 *            Doi & Edwards "The Theory of Polymer Dynamics" (1986),
 *            Rubinstein & Colby "Polymer Physics" (2003).
 *
 * Knowledge coverage:
 *   L1: Polymer chain models (ideal, worm-like, self-avoiding)
 *   L2: Entropic elasticity, excluded volume, blob concept
 *   L3: Path integral for polymer chains, Edwards Hamiltonian
 *   L4: Flory-Huggins theory, Flory theorem, scaling relations
 *   L5: Chain statistics computation, correlation functions
 *   L6: Ideal chain, self-avoiding walk, theta chain
 */

#ifndef SOFTMATTER_POLYMER_H
#define SOFTMATTER_POLYMER_H

#include "softmatter_common.h"
#include <stddef.h>

/* ============================================================
 * L1 — Polymer Chain Type Definitions
 * ============================================================ */

/** Monomer properties */
typedef struct {
    double mass;            /**< Monomer mass [kg] */
    double bond_length;     /**< Characteristic bond length a [m] */
    char   monomer_id[16];  /**< Chemical identifier (e.g. "CH2-CH2") */
} SMMonomer;

/** Polymer chain descriptor */
typedef struct {
    SMMonomer monomer;      /**< Repeat unit properties */
    int       N;            /**< Number of monomers (degree of polymerization) */
    double    L_contour;    /**< Contour length L = N * a [m] */
    double    L_p;          /**< Persistence length [m] */
    double    a_eff;        /**< Effective monomer size [m] */
} SMPolymer;

/** Chain statistics result */
typedef struct {
    double R_ee_mean;       /**< Mean end-to-end distance [m] */
    double R_ee_rms;        /**< RMS end-to-end distance [m] */
    double R_g;             /**< Radius of gyration [m] */
    double R_h;             /**< Hydrodynamic radius [m] */
} SMChainStats;

/** Flory-Huggins mixture parameters */
typedef struct {
    int    N_A;             /**< Degree of polymerization of species A */
    int    N_B;             /**< Degree of polymerization of species B */
    double chi;             /**< Flory interaction parameter */
    double phi;             /**< Volume fraction of species A */
    double T;               /**< Temperature [K] */
} SMFloryHuggins;

/** Phase equilibrium result */
typedef struct {
    double phi1;            /**< Coexisting composition 1 */
    double phi2;            /**< Coexisting composition 2 */
    double chi_critical;    /**< Critical chi parameter */
    double phi_critical;    /**< Critical composition */
    int    is_unstable;     /**< 1 if spinodal unstable, 0 otherwise */
} SMPhaseEquilibrium;

/** Rouse model dynamic properties */
typedef struct {
    double tau_R;           /**< Rouse relaxation time [s] */
    double D_CM;            /**< Center-of-mass diffusion coefficient [m^2/s] */
    double zeta_N;          /**< Total friction coefficient */
    int    N_modes;         /**< Number of Rouse modes included */
} SMRouseModel;

/** Zimm model (includes hydrodynamic interactions) */
typedef struct {
    double tau_Z;           /**< Zimm relaxation time [s] */
    double D_Z;             /**< Zimm diffusion coefficient [m^2/s] */
    double R_h;             /**< Hydrodynamic radius [m] */
} SMZimmModel;

/** Reptation model parameters (tube model, de Gennes 1971) */
typedef struct {
    double tau_rep;         /**< Reptation time [s] */
    double D_rep;           /**< Reptation diffusion coefficient [m^2/s] */
    double a_tube;          /**< Tube diameter [m] */
    double L_tube;          /**< Tube contour length [m] */
    double Z_ent;           /**< Number of entanglements per chain */
} SMReptationModel;

/** Polymer brush parameters */
typedef struct {
    double sigma;           /**< Grafting density [chains/m^2] */
    double h;               /**< Brush height [m] */
    double N;               /**< Degree of polymerization */
    double a;               /**< Monomer size [m] */
    int    regime;          /**< 0=mushroom, 1=overlap, 2=stretched (Alexander-de Gennes) */
} SMPolymerBrush;

/* ============================================================
 * L2 — Ideal Chain Statistics (Gaussian/Freely-Jointed)
 * ============================================================ */

/**
 * Freely-jointed chain end-to-end distance.
 * Theory: <R^2> = N * a^2 for N segments of length a.
 * Reference: Kuhn (1934), Guth & Mark (1934)
 *
 * @param N  number of Kuhn segments
 * @param a  Kuhn length [m]
 * @return   RMS end-to-end distance sqrt(<R^2>) [m]
 */
double sm_fjc_end_to_end_rms(int N, double a);

/**
 * Freely-jointed chain radius of gyration.
 * Theory: <R_g^2> = N * a^2 / 6 for large N.
 * Reference: Debye (1946)
 *
 * @param N  number of Kuhn segments
 * @param a  Kuhn length [m]
 * @return   radius of gyration [m]
 */
double sm_fjc_radius_of_gyration(int N, double a);

/**
 * Freely-jointed chain full probability distribution of end-to-end vector.
 * P(R) dR = (3/(2*pi*N*a^2))^(3/2) * exp(-3R^2/(2*N*a^2)) * 4*pi*R^2 dR
 * (Gaussian chain limit)
 *
 * @param R   end-to-end distance [m]
 * @param N   number of Kuhn segments
 * @param a   Kuhn length [m]
 * @return    P(R) [1/m], probability density at R
 */
double sm_fjc_end_to_end_distribution(double R, int N, double a);

/**
 * Kuhn segment count from persistence length.
 * b = 2 * L_p (for worm-like chain in stiff limit)
 * N_Kuhn = L_contour / b
 */
int sm_kuhn_segments(double L_contour, double L_p);

/* ============================================================
 * L2 — Worm-Like Chain (WLC, Kratky-Porod model)
 * ============================================================ */

/**
 * Worm-like chain end-to-end distance (exact).
 * <R^2> = 2 * L_p * L * [1 - (L_p/L) * (1 - exp(-L/L_p))]
 * Reference: Kratky & Porod (1949), Marko & Siggia (1995)
 *
 * @param L     contour length [m]
 * @param L_p   persistence length [m]
 * @return      RMS end-to-end distance [m]
 */
double sm_wlc_end_to_end_rms(double L, double L_p);

/**
 * Worm-like chain radius of gyration (Benoit-Doty formula).
 * <R_g^2> = L*L_p/3 - L_p^2 + 2*L_p^3/L - 2*L_p^4 * (1-exp(-L/L_p))/L^2
 * Reference: Benoit & Doty (1953)
 *
 * @param L     contour length [m]
 * @param L_p   persistence length [m]
 * @return      radius of gyration [m]
 */
double sm_wlc_radius_of_gyration(double L, double L_p);

/**
 * Worm-like chain force-extension (Marko-Siggia interpolation).
 * F = (k_B T / L_p) * [x/L + 1/(4*(1-x/L)^2) - 1/4]
 * where x is the end-to-end extension.
 * Reference: Marko & Siggia (1995)
 *
 * @param extension      end-to-end extension x [m]
 * @param L               contour length [m]
 * @param L_p             persistence length [m]
 * @param T               temperature [K]
 * @return                force [N]
 */
double sm_wlc_force_extension(double extension, double L, double L_p, double T);

/* ============================================================
 * L2 — Self-Avoiding Walk (SAW) & Excluded Volume
 * ============================================================ */

/**
 * Self-avoiding walk radius of gyration (Flory theory).
 * R_g = a * N^nu,  nu = 0.588 (3D SAW), nu = 0.5 (ideal)
 * Reference: Flory (1949), de Gennes (1972)
 *
 * @param N   number of monomers
 * @param a   monomer size [m]
 * @param nu  Flory exponent (0.588 for good solvent, 0.5 for theta)
 * @return    radius of gyration [m]
 */
double sm_saw_radius_of_gyration(int N, double a, double nu);

/**
 * Flory exponent from space dimension d.
 * nu = 3/(d + 2) for d <= 4 (Flory theory)
 * nu = 1/2 for d >= 4 (mean-field, upper critical dimension)
 */
double sm_flory_exponent(int d);

/**
 * Overlap concentration c* at which polymer coils start to overlap.
 * c* = N / (R_g^3) ~ N^{1-3*nu}
 * Reference: de Gennes (1979)
 *
 * @param N    degree of polymerization
 * @param a    monomer size [m]
 * @param nu   Flory exponent
 * @return     overlap concentration [monomers/m^3]
 */
double sm_overlap_concentration(int N, double a, double nu);

/**
 * Blob size in semidilute solution (de Gennes scaling).
 * xi = R_g * (c/c*)^{nu/(1-3*nu)}
 * For good solvent: xi ~ c^{-0.77}
 */
double sm_blob_size(double concentration, double c_star, double R_g, double nu);

/**
 * Number of monomers per blob.
 */
double sm_monomers_per_blob(double blob_size, double a, double nu);

/* ============================================================
 * L4 — Flory-Huggins Solution Theory
 * ============================================================ */

/**
 * Flory-Huggins free energy of mixing per site.
 * F_mix/(k_B T) = (phi/N)*ln(phi) + ((1-phi)/N)*ln(1-phi) + chi*phi*(1-phi)
 * Reference: Flory (1942), Huggins (1942)
 *
 * @param fh   Flory-Huggins parameters (N, chi, phi, T)
 * @return     F_mix / (k_B T) per lattice site [dimensionless]
 */
double sm_flory_huggins_free_energy(const SMFloryHuggins *fh);

/**
 * Chemical potential difference (derivative of F with respect to phi).
 * d(F_mix)/dphi evaluated analytically.
 */
double sm_flory_huggins_chemical_potential(const SMFloryHuggins *fh);

/**
 * Osmotic pressure from Flory-Huggins theory.
 * Pi * v / (k_B T) = phi/N + (1/2 - chi)*phi^2 + phi^3/3 + ...
 *
 * @param fh         Flory-Huggins parameters
 * @param v_monomer  monomer volume [m^3]
 * @return           osmotic pressure [Pa]
 */
double sm_osmotic_pressure(const SMFloryHuggins *fh, double v_monomer);

/* ============================================================
 * L4 — Phase Behavior & Spinodal Decomposition
 * ============================================================ */

/**
 * Calculate phase equilibrium (binodal) for polymer solution.
 * Uses symmetric Flory-Huggins for binary polymer blend or solution.
 * Reference: Flory (1953) "Principles of Polymer Chemistry", Ch. 13
 *
 * @param fh  Flory-Huggins parameters
 * @return    phase equilibrium data
 */
SMPhaseEquilibrium sm_phase_equilibrium(const SMFloryHuggins *fh);

/**
 * Spinodal condition: d^2(F_mix)/dphi^2 = 0.
 * chi_s = 1/(2*N*phi*(1-phi)) for symmetric blend.
 */
double sm_spinodal_chi(const SMFloryHuggins *fh);

/**
 * Critical point for Flory-Huggins.
 * phi_c = 1/(1 + sqrt(N_B/N_A))
 * chi_c = (1/sqrt(N_A) + 1/sqrt(N_B))^2 / 2
 */
void sm_flory_huggins_critical_point(int N_A, int N_B,
                                      double *phi_c, double *chi_c);

/* ============================================================
 * L5 — Polymer Dynamics
 * ============================================================ */

/**
 * Rouse model parameterization.
 * Rouse time tau_R = zeta * N^2 * a^2 / (3 * pi^2 * k_B * T)
 * for N monomers with friction coefficient zeta each.
 * Reference: Rouse (1953)
 *
 * @param poly  polymer descriptor
 * @param T     temperature [K]
 * @param zeta  monomer friction coefficient [kg/s]
 * @return      Rouse model parameters
 */
SMRouseModel sm_rouse_model(const SMPolymer *poly, double T, double zeta);

/**
 * Zimm model parameterization (includes hydrodynamic interactions).
 * tau_Z ~ eta * R_g^3 / (k_B T)
 * Reference: Zimm (1956)
 *
 * @param poly  polymer descriptor
 * @param T     temperature [K]
 * @param eta   solvent viscosity [Pa·s]
 * @return      Zimm model parameters
 */
SMZimmModel sm_zimm_model(const SMPolymer *poly, double T, double eta);

/**
 * Reptation time for entangled polymer.
 * tau_rep ~ tau_R * (N/N_e)^3 where N_e is entanglement length.
 * Reference: de Gennes (1971), Doi & Edwards (1986)
 *
 * @param poly  polymer descriptor
 * @param N_e   entanglement length
 * @param T     temperature [K]
 * @param zeta  monomer friction coefficient [kg/s]
 * @return      Reptation model parameters
 */
SMReptationModel sm_reptation_model(const SMPolymer *poly, int N_e,
                                     double T, double zeta);

/* ============================================================
 * L6 — Entropic Elasticity of Single Chain
 * ============================================================ */

/**
 * Free energy of stretching a single ideal chain.
 * F(R) = (3 * k_B * T * R^2) / (2 * N * a^2) + const
 * Reference: Treloar (1975), Rubinstein & Colby (2003) §2.4
 *
 * @param R    end-to-end distance [m]
 * @param N    number of Kuhn segments
 * @param a    Kuhn length [m]
 * @param T    temperature [K]
 * @return     free energy [J]
 */
double sm_chain_stretch_free_energy(double R, int N, double a, double T);

/**
 * Entropic force: f = -dF/dR.
 * For ideal chain: f = (3 * k_B * T * R) / (N * a^2)
 */
double sm_chain_entropic_force(double R, int N, double a, double T);

/* ============================================================
 * L6 — Polymer Brush (Alexander-de Gennes)
 * ============================================================ */

/**
 * Polymer brush height in good solvent.
 * Alexander model: h = N * a * (sigma * a^2)^{(1-nu)/(3*nu)}
 * de Gennes scaling for semidilute brush.
 * Reference: Alexander (1977), de Gennes (1980)
 *
 * @param sigma  grafting density [chains/m^2]
 * @param N      degree of polymerization
 * @param a      monomer size [m]
 * @param nu     Flory exponent
 * @return       brush height [m]
 */
double sm_brush_height_alexander(double sigma, int N, double a, double nu);

/**
 * Mushroom-to-brush crossover grafting density.
 * sigma* = 1 / (pi * R_g^2)
 */
double sm_brush_crossover_density(int N, double a, double nu);

/* ============================================================
 * L6 — LCST/UCST Behavior
 * ============================================================ */

/**
 * LCST temperature estimation from chi(T) = A + B/T.
 * Given two chi values at two temperatures, solve for LCST.
 *
 * @param chi1, T1  chi at temperature T1
 * @param chi2, T2  chi at temperature T2
 * @param chi_crit  critical chi value
 * @return          estimated LCST or UCST [K], -1 if none
 */
double sm_lcst_estimate(double chi1, double T1, double chi2, double T2,
                         double chi_crit);

#endif /* SOFTMATTER_POLYMER_H */
