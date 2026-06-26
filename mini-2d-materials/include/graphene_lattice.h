/**
 * @file graphene_lattice.h
 * @brief Graphene crystal lattice — honeycomb geometry, sublattices A/B,
 *        reciprocal lattice, K/K' Dirac points, Bloch Hamiltonian.
 *
 * Reference: Katsnelson "Graphene: Carbon in Two Dimensions" (2012)
 *            Castro Neto et al., Rev. Mod. Phys. 81, 109 (2009)
 * Corresponding MIT course: 8.511 Theory of Solids
 *
 * L1 Definitions: graphene_cell, reciprocal_vector, dirac_point
 * L2 Concepts:    sublattice pseudospin, Dirac cone, chirality
 * L3 Structures:  Bravais lattice + basis vectors
 * L4 Laws:        Tight-binding Hamiltonian on honeycomb lattice
 * L6 Canonical:   Graphene Dirac cone band structure
 */

#ifndef GRAPHENE_LATTICE_H
#define GRAPHENE_LATTICE_H

#include <stddef.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * L1: Fundamental definitions — graphene crystal structure
 * --------------------------------------------------------------------------- */

/** Graphene lattice constant (A), a ~ 2.46 A for carbon */
#define GRAPHENE_LATTICE_CONSTANT_A  2.46
#define GRAPHENE_CC_BOND_LENGTH      1.42
#define GRAPHENE_FERMI_VELOCITY      1.0e6
#define GRAPHENE_HBARVF_EV_ANGSTROM  0.6582

/**
 * @brief 2D vector in real space (units: A)
 */
typedef struct {
    double x, y;
} Vec2D;

/**
 * @brief 2D vector in reciprocal space (units: 1/A)
 */
typedef struct {
    double kx, ky;
} KVec2D;

/**
 * @brief Graphene honeycomb lattice — two interpenetrating triangular sublattices
 *
 * Bravais lattice with a 2-atom basis {A, B}.
 * Sublattice symmetry gives Dirac fermion spectrum.
 */
typedef struct {
    Vec2D  a1, a2;       /* primitive lattice vectors */
    Vec2D  delta1, delta2, delta3; /* NN vectors to sublattice B */
    double a0;           /* NN C-C distance (A) */
    double a_lat;        /* lattice constant (A) */
    double area_uc;      /* unit cell area (A^2) */
} GrapheneLattice;

/**
 * @brief Reciprocal lattice of graphene with high-symmetry points
 */
typedef struct {
    KVec2D b1, b2;       /* primitive reciprocal vectors */
    KVec2D K, Kp;        /* Dirac points (valleys +1, -1) */
    KVec2D Gamma;        /* BZ center */
    KVec2D M;            /* edge mid-point */
    double bz_area;      /* Brillouin zone area (1/A^2) */
} GrapheneReciprocalLattice;

/**
 * @brief Dirac cone properties at a single valley (K or K')
 *
 * Near the Dirac point, linear dispersion: E±(q) = ± hbar v_F |q|
 * H = hbar v_F (τ_z σ_x q_x + σ_y q_y), τ_z = ±1 for K/K'.
 */
typedef struct {
    KVec2D  dirac_point;
    double  v_fermi;
    int     valley_index;
    double  chirality_angle;
} DiracCone;

/* ---------------------------------------------------------------------------
 * L2: Core concepts — Bloch Hamiltonian, chirality, pseudospin
 * --------------------------------------------------------------------------- */

/**
 * Compute f(k) = Σ_j exp(i k·δ_j), the off-diagonal element of the
 * graphene Bloch Hamiltonian (up to factor -t).
 *
 * H(k) = [  0        f(k)  ]
 *        [ f*(k)      0    ]
 *
 * E±(k) = ±|f(k)|. Dirac points are where f(k) = 0.
 *
 * @param lat  graphene lattice with NN vectors δ_{1,2,3}
 * @param k    wavevector in the Brillouin zone
 * @return     complex value f(k)
 */
double complex graphene_f_k(const GrapheneLattice *lat, KVec2D k);

/**
 * Diagonalize the 2×2 graphene Bloch Hamiltonian H(k).
 *
 * @param lat      graphene lattice parameters
 * @param k        wavevector
 * @param e_plus   output: conduction band energy E+ (eV)
 * @param e_minus  output: valence band energy  E- (eV)
 * @param vec      output: eigenvector (2 complex components) for E+
 *
 * Particle-hole symmetry: E+(k) = -E-(k) when only NN hopping is present.
 */
void graphene_diagonalize(const GrapheneLattice *lat, KVec2D k,
                          double *e_plus, double *e_minus,
                          double complex vec[2]);

/* ---------------------------------------------------------------------------
 * L3: Brillouin zone integration mesh
 * --------------------------------------------------------------------------- */

/**
 * @brief k-space integration mesh on the hexagonal BZ
 */
typedef struct {
    KVec2D *points;
    double *weights;
    size_t  n_points;
    double  total_weight;
} BZMesh;

/**
 * Generate a Monkhorst-Pack k-point mesh adapted for hexagonal BZ.
 *
 * @param rlat  reciprocal lattice
 * @param nx    divisions along b1
 * @param ny    divisions along b2
 * @return      initialized BZ mesh (caller must call bz_mesh_free)
 */
BZMesh bz_mesh_create(const GrapheneReciprocalLattice *rlat, int nx, int ny);

/**
 * Free BZ mesh memory.
 */
void bz_mesh_free(BZMesh *mesh);

/* ---------------------------------------------------------------------------
 * L4: Lattice construction — direct and reciprocal
 * --------------------------------------------------------------------------- */

/**
 * Initialize the graphene lattice with standard C-C spacing.
 *
 * a0 = 1.42 A, a_lat = √3 * a0 ~ 2.46 A
 * δ_1 = a0(√3/2, 1/2), δ_2 = a0(-√3/2, 1/2), δ_3 = a0(0, -1)
 * a_1 = a_lat(√3/2, 1/2), a_2 = a_lat(√3/2, -1/2)
 */
void graphene_lattice_init(GrapheneLattice *lat);

/**
 * Initialize the reciprocal lattice from the real-space lattice.
 *
 * b_i · a_j = 2π δ_{ij}
 *
 * High-symmetry points:
 *   Γ = (0, 0)
 *   K = (b_1 + b_2)/3, K' = (2b_1 + b_2)/3
 *   M = b_1/2
 */
void graphene_reciprocal_init(const GrapheneLattice *lat,
                              GrapheneReciprocalLattice *rlat);

/**
 * Compute C-C bond distance from lattice constant.
 */
static inline double graphene_cc_bond(double a) {
    return a / sqrt(3.0);
}

/**
 * Compute primitive cell area = |a1 × a2|.
 */
static inline double graphene_cell_area(const GrapheneLattice *lat) {
    return fabs(lat->a1.x * lat->a2.y - lat->a1.y * lat->a2.x);
}

/* ---------------------------------------------------------------------------
 * L6: High-symmetry k-path for band structure
 * --------------------------------------------------------------------------- */

#define KMESH_PATH_NSEGMENTS 3

/**
 * Distribute k-points along Γ→K→M→Γ.
 *
 * @param rlat     reciprocal lattice
 * @param npoints  points per segment
 * @param kpath    output array (size ≥ 3*npoints+1)
 * @param max_len  capacity of kpath
 * @return         total number of k-points written
 */
size_t graphene_kpath_gamma_K_M_gamma(const GrapheneReciprocalLattice *rlat,
                                       int npoints, KVec2D *kpath,
                                       size_t max_len);

#endif /* GRAPHENE_LATTICE_H */
