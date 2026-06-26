/**
 * @file tight_binding_2d.h
 * @brief Generic tight-binding framework for 2D materials
 *
 * Supports arbitrary 2D crystals with multiple orbitals per site,
 * nearest-neighbor and extended hopping, spin-orbit coupling.
 *
 * Reference: Slater & Koster, Phys. Rev. 94, 1498 (1954)
 *            S. Reich et al., Phys. Rev. B 66, 035412 (2002)
 *
 * L1 Definitions: TBHamiltonian, OrbitalBasis, HoppingTerm
 * L2 Concepts:    LCAO, bandstructure from TB, Bloch sums
 * L3 Structures:  Hamiltonian in k-space, eigenvalue problem
 * L4 Laws:        Bloch theorem: ψ_{n,k}(r+R) = e^{ik·R} ψ_{n,k}(r)
 * L5 Methods:     Jacobi diagonalization, k-space sampling
 */

#ifndef TIGHT_BINDING_2D_H
#define TIGHT_BINDING_2D_H

#include <stddef.h>
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Definitions — TB model building blocks
 * --------------------------------------------------------------------------- */

#define TB_MAX_ORBITALS  32

/**
 * @brief Single orbital in the tight-binding basis
 */
typedef struct {
    int    site;
    int    l;            /* orbital angular momentum quantum number */
    int    m;            /* magnetic quantum number */
    int    spin;         /* +1 up, -1 down */
    double onsite_e;     /* on-site energy (eV) */
} TbOrbital;

/**
 * @brief Hopping term connecting two orbitals
 *
 * Cell displacement R = n1*a1 + n2*a2.
 */
typedef struct {
    int            i_orb;
    int            j_orb;
    int            n1, n2;       /* cell displacement */
    double complex t_ij;         /* hopping amplitude (eV) */
} TbHopping;

/**
 * @brief Full tight-binding model for a 2D crystal
 */
typedef struct {
    TbOrbital *orbitals;
    size_t     n_orbitals;
    TbHopping *hoppings;
    size_t     n_hoppings;
    double     a_lat;
} TbModel2D;

/* ---------------------------------------------------------------------------
 * L2: Model construction
 * --------------------------------------------------------------------------- */

/**
 * Initialize empty tight-binding model.
 *
 * @param model       pointer to model struct
 * @param n_orbitals  number of orbitals in the basis
 * @param a_lat       lattice constant (A)
 */
void tb_model_init(TbModel2D *model, size_t n_orbitals, double a_lat);

/**
 * Add a hopping term to the model. O(1) amortized.
 */
void tb_model_add_hopping(TbModel2D *model, TbHopping hop);

/**
 * Free all memory associated with the TB model.
 */
void tb_model_free(TbModel2D *model);

/* ---------------------------------------------------------------------------
 * L3: k-space Hamiltonian construction and diagonalization
 * --------------------------------------------------------------------------- */

/**
 * Build the Bloch Hamiltonian matrix H_{αβ}(k) for k-point (kx, ky).
 *
 * H_{αβ}(k) = ε_α δ_{αβ} + Σ_R t_{αβ}(R) exp(i k·R)
 *
 * where ε_α is on-site energy, t_{αβ}(R) are hopping amplitudes,
 * R = n1*a1 + n2*a2 is the cell displacement.
 *
 * @param model  TB model
 * @param kx, ky wavevector components (1/A)
 * @param H      output: n×n complex Hermitian matrix (row-major)
 *               pre-allocated by caller, size n_orbitals^2
 *
 * Theorem: H(k+G) = H(k) for any reciprocal lattice vector G.
 */
void tb_build_hamiltonian_k(const TbModel2D *model, double kx, double ky,
                            double complex *H);

/**
 * Diagonalize n×n Hermitian matrix using Jacobi algorithm.
 *
 * On input, H contains the Hamiltonian; on output it is the
 * matrix of eigenvectors (columns). Eigenvalues stored in energies[].
 *
 * @param n            matrix size
 * @param H            n×n complex Hermitian (row-major), modified in-place
 * @param energies     output: eigenvalues sorted ascending (eV)
 * @param eigenvectors output: n×n complex matrix (row-major), columns=eigenvectors
 *
 * Complexity: O(n³) per k-point.
 */
void tb_diag_hermitian(int n, double complex *H, double *energies,
                       double complex *eigenvectors);

/* ---------------------------------------------------------------------------
 * L5: Band structure computation
 * --------------------------------------------------------------------------- */

/**
 * @brief Band structure along a k-path
 */
typedef struct {
    double *k_distance;   /* cumulative distance along k-path */
    double *energies;     /* n_bands × n_kpts, row = band, col = kpt */
    int     n_kpts;
    int     n_bands;
} BandStructure;

/**
 * Compute band structure along k-path.
 *
 * @param model   TB model
 * @param kpath_x x-components of k-points
 * @param kpath_y y-components of k-points
 * @param n_kpts  number of k-points
 * @param bands   output band structure (allocated by this function)
 */
void tb_compute_band_structure(const TbModel2D *model,
                               const double *kpath_x,
                               const double *kpath_y,
                               int n_kpts, BandStructure *bands);

/**
 * Free band structure memory.
 */
void tb_band_structure_free(BandStructure *bands);

/* ---------------------------------------------------------------------------
 * L1: Standard 2D material TB factory functions
 * --------------------------------------------------------------------------- */

/**
 * Build monolayer graphene TB model (2 orbitals, NN hopping t_nn).
 *
 * Parameters: p_z orbitals on A/B sublattices, t ~ 2.8 eV.
 * Reproduces Dirac cone band structure.
 *
 * @param model  output model (initialized to 2 orbitals, a_lat = √3*a0)
 * @param t_nn   NN hopping (eV), typically 2.8
 * @param a0     C-C bond length (A), typically 1.42
 */
void tb_build_graphene(TbModel2D *model, double t_nn, double a0);

/**
 * Build monolayer MoS2 three-band model.
 *
 * Orbitals: d_{z²}, d_{xy}, d_{x²-y²} on Mo sites.
 * Includes spin-orbit coupling at VBM.
 * Direct band gap at K-points.
 *
 * @param model  output model (initialized to 3 orbitals)
 * @param delta  band gap parameter (eV), typically 1.66 for MoS2
 * @param t_0    in-plane hopping (eV)
 * @param a0     Mo-S bond length (A)
 */
void tb_build_mos2_threeband(TbModel2D *model, double delta, double t_0,
                              double a0);

/**
 * Build AB-stacked bilayer graphene TB model (4 orbitals).
 *
 * Parameters (McCann & Koshino 2013):
 *   γ0 = intralayer NN hopping (~3.16 eV)
 *   γ1 = interlayer dimer coupling (~0.381 eV)
 *   γ3 = interlayer trigonal warping (~0.38 eV)
 *   γ4 = interlayer coupling (~0.14 eV)
 *
 * @param model   output model (initialized to 4 orbitals)
 * @param params  array [γ0, γ1, γ3, γ4]
 * @param a0      C-C bond length (A)
 */
void tb_build_bilayer_graphene(TbModel2D *model,
                                const double params[4], double a0);

#endif /* TIGHT_BINDING_2D_H */
