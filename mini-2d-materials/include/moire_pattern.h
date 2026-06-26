/**
 * @file moire_pattern.h
 * @brief Moire superlattices in twisted 2D materials
 *
 * When two layers of a 2D crystal are rotated by a small angle theta,
 * the interference between their lattices creates a long-wavelength
 * moire pattern. The moire superlattice hosts flat bands at magic
 * angles, where electron interactions dominate.
 *
 * References:
 *   - Bistritzer and MacDonald, PNAS 108, 12233 (2011)
 *   - Cao et al., Nature 556, 43 (2018) - magic-angle superconductivity
 *   - Lopes dos Santos et al., PRL 99, 256802 (2007)
 *   - Andrei and MacDonald, Nature Mater. 19, 1265 (2020)
 *
 * L1 Definitions: MoireSuperlattice, CommensurateAngle, MagicAngle
 * L2 Concepts:    moire bands, flat band physics, twistronics
 * L3 Structures:  moire reciprocal lattice, interlayer coupling
 * L4 Laws:        BM continuum model for twisted bilayer graphene
 * L6 Canonical:   Magic angle ~1.05 degrees in tBG
 * L8 Advanced:    Correlated insulators, superconductivity in moire systems
 * L9 Frontiers:   Exotic phases in moire heterostructures
 */

#ifndef MOIRE_PATTERN_H
#define MOIRE_PATTERN_H

#include "graphene_lattice.h"
#include <stddef.h>

/* ---------------------------------------------------------------------------
 * L1: Definitions
 * --------------------------------------------------------------------------- */

/**
 * @brief Moire superlattice formed by two rotated hexagonal lattices
 *
 * For rotation angle theta between two identical hexagonal lattices:
 *   L_M = a / [2 sin(theta/2)]  ~=  a / theta   (for small theta)
 *
 * The moire BZ is the difference between the rotated BZs.
 */
typedef struct {
    double theta;          /* twist angle (radians) */
    double theta_degrees;  /* twist angle (degrees) */
    double L_M;            /* moire wavelength (A) */
    double a_mono;         /* monolayer lattice constant (A) */

    /* Moire reciprocal lattice vectors */
    KVec2D G_M1;           /* moire reciprocal vector 1 */
    KVec2D G_M2;           /* moire reciprocal vector 2 */
    double  A_M;           /* moire unit cell area (A^2) */

    /* Number of carbon atoms per moire unit cell */
    size_t  N_atoms_per_cell;
} MoireSuperlattice;

/**
 * @brief Commensurate angle condition
 *
 * For commensurate structures, the rotation angle satisfies:
 *   cos theta = (3m^2 + 3mr + r^2/2) / (3m^2 + 3mr + r^2)
 * where m, r are integers with gcd(r,3) = 1.
 *
 * The supercell contains N = 4(m^2 + mr + r^2) atoms.
 */
typedef struct {
    int    m;              /* integer parameter */
    int    r;              /* integer parameter, gcd(r,3)=1 */
    double cos_theta;      /* cos of commensurate angle */
    double theta_degrees;  /* commensurate angle (degrees) */
    size_t N_atoms;        /* atoms per moire supercell */
    double L_M;            /* moire wavelength (A) */
} CommensurateAngle;

/**
 * @brief Magic angle parameters for twisted bilayer graphene
 *
 * At magic angles (~1.05 deg), the Fermi velocity at the Dirac point
 * renormalizes to zero, producing flat bands where kinetic energy
 * is quenched and Coulomb interactions dominate.
 */
typedef struct {
    double theta_degrees;   /* magic angle (degrees) */
    double theta_radians;   /* magic angle (radians) */
    double alpha;           /* dimensionless: w/(hbar v_F k_theta) */
    double renormalized_vf; /* renormalized Fermi velocity / bare v_F */
    int    is_magic;        /* 1 if v_F ~ 0 (flat band), 0 otherwise */
} MagicAngle;

/* ---------------------------------------------------------------------------
 * L2: Moire superlattice construction
 * --------------------------------------------------------------------------- */

/**
 * Initialize a moire superlattice for given twist angle theta.
 *
 * The moire reciprocal lattice: G_M = G_1 - G_2 where G_1, G_2
 * are reciprocal lattice vectors of the rotated layers.
 *
 * For small theta: G_M = DeltaK = 2|K| sin(theta/2)
 *   = (4*pi/(sqrt(3)*a)) * sin(theta/2) ~ (2*pi/(sqrt(3)*a)) * theta
 *
 * @param ms      moire superlattice struct
 * @param theta   twist angle (radians)
 * @param a_mono  monolayer lattice constant (A)
 */
void moire_superlattice_init(MoireSuperlattice *ms,
                              double theta, double a_mono);

/**
 * Find the smallest commensurate twist angle for given m, r.
 *
 * @param ca    commensurate angle output
 * @param m     first integer parameter
 * @param r     second integer parameter (coprime to 3)
 * @param a0    monolayer lattice constant (A)
 */
void commensurate_angle_from_mr(CommensurateAngle *ca,
                                 int m, int r, double a0);

/**
 * List the first max_n commensurate angles with smallest
 * moire wavelengths (largest angles up to max_theta_deg).
 *
 * @param angles        output array
 * @param max_n         max angles to compute
 * @param a0            monolayer lattice constant (A)
 * @param max_theta_deg maximum angle (degrees)
 * @return              number of angles found
 */
int commensurate_angles_list(CommensurateAngle *angles,
                              int max_n, double a0, double max_theta_deg);

/* ---------------------------------------------------------------------------
 * L4: Bistritzer-MacDonald continuum model
 * --------------------------------------------------------------------------- */

/**
 * @brief Parameters for the BM continuum model of twisted bilayer graphene
 *
 * H_BM = [ h(-theta/2, k)      T(r)     ]
 *        [ T^dagger(r)      h(+theta/2, k) ]
 *
 * where h(theta, k) describes Dirac fermions in each layer and
 * T(r) is the interlayer tunneling modulated by the moire pattern.
 */
typedef struct {
    double theta;          /* twist angle (radians) */
    double hbar_vf;        /* monolayer hbar v_F (eV*A) */
    double w_AA;           /* AA interlayer coupling (eV) */
    double w_AB;           /* AB interlayer coupling (eV) */
    double k_theta;        /* |DeltaK| = (8*pi/3a) sin(theta/2) */
    double alpha_coupling; /* dimensionless: w/(hbar v_F k_theta) */
} BMContinuumParams;

/**
 * Initialize BM continuum model parameters.
 *
 * Defaults from Bistritzer and MacDonald (2011):
 *   v_F = 10^6 m/s -> hbar v_F ~ 0.658 eV*A
 *   w_AA ~ w_AB ~ 0.11 eV (this ratio is debated)
 *   k_theta = |DeltaK| ~ theta * 4*pi/(3a) for small theta
 *
 * @param params  BM model parameters
 * @param theta   twist angle (radians)
 * @param hbar_vf monolayer hbar v_F (eV*A)
 * @param w_AA    AA coupling (eV)
 * @param w_AB    AB coupling (eV)
 */
void bm_continuum_init(BMContinuumParams *params,
                       double theta, double hbar_vf,
                       double w_AA, double w_AB);

/**
 * Compute the renormalized Fermi velocity at the Dirac point
 * for a given dimensionless coupling alpha = w/(hbar v_F k_theta).
 *
 * From BM model (Eq. 15 of Bistritzer and MacDonald 2011):
 *   v_F* / v_F = (1 - 3*alpha^2) / (1 + 6*alpha^2)
 *
 * Magic angle condition: v_F* = 0 -> alpha = 1/sqrt(3) ~ 0.577
 *   -> theta_magic ~ [3*sqrt(3)*a*w] / [4*pi*hbar*v_F]
 *   ~ 1.05 degrees for w = 0.11 eV
 *
 * @param alpha  dimensionless coupling strength alpha
 * @return       v_F* / v_F (0 for magic angle)
 */
double bm_renormalized_velocity(double alpha);

/**
 * Compute the magic angle in radians for given TBG parameters.
 *
 * theta_magic = 3*sqrt(3)*a*w / (4*pi*hbar*v_F)
 *
 * @param hbar_vf  hbar v_F (eV*A)
 * @param a0       C-C bond length (A)
 * @param w        effective interlayer coupling (eV)
 * @return         magic angle (radians)
 */
double moire_magic_angle(double hbar_vf, double a0, double w);

/* ---------------------------------------------------------------------------
 * L5: Moire band structure computation
 * --------------------------------------------------------------------------- */

/**
 * @brief Moire band structure at a given twist angle
 */
typedef struct {
    double *k_distance;     /* k-path distances */
    double *energies;       /* band energies, n_bands x n_kpts */
    int     n_kpts;
    int     n_bands;
    double  band_width;     /* width of the first moire band (eV) */
    double  fermi_velocity; /* renormalized v_F at Dirac point (m/s) */
    int     is_flat_band;   /* 1 if band width < 0.01 eV */
} MoireBandStructure;

/**
 * Compute the moire band structure for twisted bilayer graphene
 * using the BM continuum model truncated to N plane waves.
 *
 * @param params    BM continuum model parameters
 * @param n_pw      number of plane waves (reciprocal lattice shells)
 * @param kpath_x   k-path x coordinates
 * @param kpath_y   k-path y coordinates
 * @param n_kpts    number of k-points
 * @param mbs       output moire band structure
 */
void bm_compute_bands(const BMContinuumParams *params, int n_pw,
                      const double *kpath_x, const double *kpath_y,
                      int n_kpts, MoireBandStructure *mbs);

/**
 * Free moire band structure memory.
 */
void moire_band_structure_free(MoireBandStructure *mbs);

/**
 * Compute the band width of a specific moire band
 * (flat band diagnostic: width -> 0 at magic angle).
 *
 * @param energies  array of band energies for all k-points
 * @param n_kpts    number of k-points
 * @param n_bands   total number of bands
 * @param band_idx  index of band to measure (0 = first above CNP)
 * @return          E_max - E_min for this band (eV)
 */
double moire_flat_band_width(const double *energies,
                              int n_kpts, int n_bands, int band_idx);

/**
 * Scan twist angles to find the magic angle where band width
 * is minimized (flat band condition).
 *
 * @param hbar_vf   monolayer hbar v_F (eV*A)
 * @param w_AA,w_AB interlayer couplings (eV)
 * @param n_angles  number of angles to scan
 * @param angles    input: array of angles to test (radians)
 * @param widths    output: band width for each angle (eV)
 * @param ma        output: magic angle with minimum band width
 */
void moire_find_magic_angle(double hbar_vf, double w_AA, double w_AB,
                            int n_angles, const double *angles,
                            double *widths, MagicAngle *ma);

#endif /* MOIRE_PATTERN_H */
