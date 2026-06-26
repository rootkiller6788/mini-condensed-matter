/**
 * @file berry_curvature.h
 * @brief Berry curvature and topological invariants in 2D materials
 *
 * The Berry curvature Omega_n(k) = nabla_k x A_n(k) acts as an effective
 * magnetic field in k-space, responsible for anomalous velocity,
 * valley Hall effect, and topological band classification.
 *
 * References:
 *   - Xiao, Chang and Niu, Rev. Mod. Phys. 82, 1959 (2010)
 *   - Thouless et al., PRL 49, 405 (1982) - TKNN invariant
 *   - Haldane, PRL 61, 2015 (1988)
 *
 * L1 Definitions: BerryConnection, BerryCurvature, ChernNumber
 * L2 Concepts:    geometric phase, anomalous velocity, valley Hall effect
 * L3 Structures:  U(1) Berry connection, k-space flux
 * L4 Laws:        TKNN formula: sigma_xy = (e2/h) * Sigma_n C_n
 * L6 Canonical:   Chern number of gapped graphene, Haldane model
 * L8 Advanced:    Topological phase transitions
 */

#ifndef BERRY_CURVATURE_H
#define BERRY_CURVATURE_H

#include "graphene_lattice.h"
#include <complex.h>
#include <stddef.h>

/* ---------------------------------------------------------------------------
 * L1: Definitions
 * --------------------------------------------------------------------------- */

/**
 * @brief Berry connection A_n(k) = i <u_nk|nabla_k|u_nk>
 *
 * A 2D vector field in k-space. Under gauge transformation
 * |u_nk> -> e^{i xi(k)}|u_nk>, A -> A - nabla_k xi.
 */
typedef struct {
    double ax;       /* x-component (dimensionless per 1/A) */
    double ay;       /* y-component */
} BerryConnection;

/**
 * @brief Berry curvature Omega_n(k) = partial_x A_y - partial_y A_x
 *
 * Gauge-invariant, acts as effective B-field in k-space.
 * The flux through the BZ gives the Chern number.
 */
typedef struct {
    double omega;    /* Berry curvature (Angstrom^2) */
} BerryCurvature;

/**
 * @brief Chern number C = (1/2pi) int_{BZ} Omega(k) d^2k
 *
 * C is a topological invariant - integer that cannot change
 * without closing the band gap.
 * C != 0 signals Quantum Anomalous Hall / Quantum Hall phase.
 */
typedef struct {
    int    band_index;
    double chern_number;
    int    is_topological;   /* non-zero if |C| > 0.001 */
} ChernNumber;

/**
 * @brief Berry curvature field evaluated on a k-mesh
 */
typedef struct {
    double *omega;        /* Omega(k) at each k-point */
    KVec2D *k_grid;       /* k-point coordinates */
    size_t  n_kpts;
    double  BZ_area;
} BerryCurvatureField;

/* ---------------------------------------------------------------------------
 * L2: Berry connection and curvature computation
 * --------------------------------------------------------------------------- */

/**
 * Compute Berry connection A(k) from eigenvectors at nearby k-points
 * using finite-difference method on a plaquette.
 *
 * For small displacement dk:
 *   A_mu(k) ~ Im[<u_nk|u_{n,k+dk_mu}> - 1] / dk_mu
 *
 * @param u_k        eigenvector at center point
 * @param u_k_dx     eigenvector at k + dkx
 * @param u_k_dy     eigenvector at k + dky
 * @param dkx, dky   k-space step sizes (1/A)
 * @param n_comp     number of band components
 * @param conn       output Berry connection
 */
void berry_connection_fd(const double complex *u_k,
                         const double complex *u_k_dx,
                         const double complex *u_k_dy,
                         double dkx, double dky, int n_comp,
                         BerryConnection *conn);

/**
 * Compute Berry curvature Omega(k) from eigenvectors on a k-plaquette
 * using the gauge-invariant formula (Fukui, Hatsugai, Suzuki 2005):
 *
 * Omega_n(k) = -Im[ln(U_x(k) * U_y(k+dx) * U_x_conj(k+dy) * U_y_conj(k))]
 *                / (dkx * dky)
 *
 * where U_mu(k) = <u_nk|u_{n,k+dmu}> / |<u_nk|u_{n,k+dmu}>|
 *
 * This formula is manifestly gauge-invariant, numerically robust.
 *
 * @param u00,u10,u11,u01  eigenvectors at 4 corners of plaquette
 * @param dkx, dky         k-space step sizes (1/A)
 * @param n_comp           number of band components
 * @param curv             output Berry curvature
 */
void berry_curvature_placket(const double complex *u00,
                             const double complex *u10,
                             const double complex *u11,
                             const double complex *u01,
                             double dkx, double dky, int n_comp,
                             BerryCurvature *curv);

/* ---------------------------------------------------------------------------
 * L3: Chern number computation
 * --------------------------------------------------------------------------- */

/**
 * Compute the Chern number for a given band by integrating Berry
 * curvature over the entire Brillouin zone.
 *
 * C_n = (1/2pi) * sum_{k in BZ mesh} Omega_n(k) * (Dkx * Dky)
 *
 * @param omega_field  Berry curvature evaluated on BZ mesh
 * @param dA           k-space area element (dkx * dky)
 * @return             Chern number (should be close to integer)
 */
double chern_number_from_field(const BerryCurvatureField *omega_field,
                               double dA);

/**
 * @brief Function pointer type for getting eigenvectors at k
 *
 * Signature: get_evecs(kx, ky, data, n_bands, evecs)
 * where evecs is n_bands x n_bands complex matrix (row-major,
 * columns = eigenvectors).
 */
typedef void (*evecs_func_t)(double kx, double ky, void *data,
                              int n_bands, double complex *evecs);

/**
 * Compute Chern numbers for all bands via plaquette method on k-grid.
 *
 * @param rlat        reciprocal lattice
 * @param model_func  function providing H(k) eigenvectors
 * @param model_data  user data passed to model_func
 * @param n_bands     number of bands
 * @param nx, ny      grid dimensions
 * @param chern       output: Chern number for each band
 */
void chern_number_grid(const GrapheneReciprocalLattice *rlat,
                       evecs_func_t model_func, void *model_data,
                       int n_bands, int nx, int ny,
                       ChernNumber *chern);

/* ---------------------------------------------------------------------------
 * L4: Haldane model - topological phase on honeycomb lattice
 * --------------------------------------------------------------------------- */

/**
 * @brief Haldane model parameters
 *
 * Realizes Quantum Anomalous Hall phase without net magnetic flux.
 * Adds complex next-NN hopping to graphene, breaking T-symmetry.
 *
 * H = -t1 sum_{<ij>} c_i^dagger c_j - t2 sum_{<<ij>>} e^{+- i phi}
 *       c_i^dagger c_j + M sum_i epsilon_i c_i^dagger c_i
 *
 * where epsilon_i = +1 on sublattice A, -1 on sublattice B.
 */
typedef struct {
    double t1;           /* NN hopping (eV), ~2.8 */
    double t2;           /* NNN hopping magnitude (eV) */
    double phi;          /* NNN hopping phase (rad), breaks T-symmetry */
    double M;            /* sublattice mass (eV), breaks inversion */
    double a0;           /* C-C bond length (A) */
} HaldaneModelParams;

/**
 * Build the 2x2 k-space Hamiltonian for the Haldane model.
 *
 * H(k) = d_0(k) I + d(k) dot sigma
 *
 * d_0(k) = 2 t2 cos(phi) * sum_i cos(k dot b_i)
 * d_x(k) = -t1 * sum_i cos(k dot delta_i)
 * d_y(k) = -t1 * sum_i sin(k dot delta_i)
 * d_z(k) = M - 2 t2 sin(phi) * sum_i sin(k dot b_i)
 *
 * where b_i are next-nearest-neighbor vectors.
 *
 * @param params  Haldane model parameters
 * @param kx, ky  wavevector components
 * @param H       4-element output (2x2 Hermitian, row-major)
 */
void haldane_hamiltonian_k(const HaldaneModelParams *params,
                           double kx, double ky, double complex H[4]);

/**
 * Compute the Chern number phase diagram for the Haldane model.
 *
 * Topological phase boundary: |M| = 3*sqrt(3) * t2 * sin(phi)
 * C = +1 when M < M_c, C = 0 when M > M_c (for phi > 0).
 *
 * @param params  model parameters
 * @return        Chern number (computed numerically)
 */
int haldane_chern_number(const HaldaneModelParams *params);

/* ---------------------------------------------------------------------------
 * L6: Berry curvature around Dirac points in gapped graphene
 * --------------------------------------------------------------------------- */

/**
 * Compute Berry curvature field for gapped graphene (e.g., BN substrate)
 * concentrated near K and Kprime points.
 *
 * For H = hbar v_F (sigma_x k_x + sigma_y k_y) + Delta sigma_z:
 *   Omega_c(k) = -hbar^2 v_F^2 * Delta
 *                / [2 * (Delta^2 + hbar^2 v_F^2 k^2)^{3/2}]
 *
 * Curvatures at K and Kprime have opposite signs -> net zero Chern
 * but finite valley Chern number (valley Hall effect).
 *
 * @param rlat       reciprocal lattice
 * @param hbar_vf    hbar v_F (eV*A)
 * @param mass_gap   Delta (eV)
 * @param nx, ny     grid size
 * @param omega_field output Berry curvature field (allocated, must free)
 */
void gapped_graphene_berry_field(const GrapheneReciprocalLattice *rlat,
                                  double hbar_vf, double mass_gap,
                                  int nx, int ny,
                                  BerryCurvatureField *omega_field);

/**
 * Free a Berry curvature field.
 */
void berry_curvature_field_free(BerryCurvatureField *field);

#endif /* BERRY_CURVATURE_H */
