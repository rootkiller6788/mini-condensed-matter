/**
 * @file graphene_lattice.c
 * @brief Implementation of graphene crystal lattice geometry,
 *        Bloch Hamiltonian diagonalization, and BZ mesh.
 *
 * L1: graphene_lattice_init, graphene_reciprocal_init
 * L2: graphene_f_k, graphene_diagonalize
 * L3: bz_mesh_create, bz_mesh_free
 * L4: graphene_kpath_gamma_K_M_gamma
 * L6: Band structure along high-symmetry path
 */

#include "graphene_lattice.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* ========================================================================
 * Lattice initialization
 * ======================================================================== */

void graphene_lattice_init(GrapheneLattice *lat)
{
    /* Default C-C bond length and lattice constant */
    lat->a0   = GRAPHENE_CC_BOND_LENGTH;
    lat->a_lat = lat->a0 * sqrt(3.0);  /* a = sqrt(3) * a0 */

    /* Primitive lattice vectors — standard graphene convention
     * a1 = a0 * (sqrt(3), 0)
     * a2 = a0 * (sqrt(3)/2, 3/2)
     * Both have length sqrt(3)*a0 = a_lat and are at 60 deg.
     */
    double a0 = lat->a0;
    double sqrt3 = sqrt(3.0);
    double sqrt3_2 = sqrt3 / 2.0;
    lat->a1.x = a0 * sqrt3;
    lat->a1.y = 0.0;
    lat->a2.x = a0 * sqrt3_2;
    lat->a2.y = a0 * 1.5;

    /* Nearest-neighbor vectors from A to its three B neighbors.
     * Standard set (Castro Neto convention), all at 120 deg:
     *   delta_1 = a0 * (0, 1)
     *   delta_2 = a0 * (sqrt(3)/2, -1/2)
     *   delta_3 = a0 * (-sqrt(3)/2, -1/2)
     * All have length a0 and sum to zero (three-fold symmetry).
     */
    lat->delta1.x =  0.0;           lat->delta1.y =  a0;
    lat->delta2.x =  a0 * sqrt3_2;  lat->delta2.y = -a0 * 0.5;
    lat->delta3.x = -a0 * sqrt3_2;  lat->delta3.y = -a0 * 0.5;

    /* Unit cell area = |a1 x a2| */
    lat->area_uc = graphene_cell_area(lat);
}

void graphene_reciprocal_init(const GrapheneLattice *lat,
                               GrapheneReciprocalLattice *rlat)
{
    /* Reciprocal lattice vectors: b_i · a_j = 2π δ_{ij}
     *
     * b1 = 2π * (a2_y, -a2_x) / (a1_x*a2_y - a1_y*a2_x)
     * b2 = 2π * (-a1_y, a1_x) / (a1_x*a2_y - a1_y*a2_x)
     */
    double det = lat->a1.x * lat->a2.y - lat->a1.y * lat->a2.x;
    double two_pi = 2.0 * M_PI;

    rlat->b1.kx =  two_pi * lat->a2.y / det;
    rlat->b1.ky = -two_pi * lat->a2.x / det;
    rlat->b2.kx = -two_pi * lat->a1.y / det;
    rlat->b2.ky =  two_pi * lat->a1.x / det;

    /* High-symmetry points in the BZ */
    rlat->Gamma.kx = 0.0;
    rlat->Gamma.ky = 0.0;

    /* K = (2*b1 + b2) / 3 — the standard Dirac point
     * K.kx = (2*(2π/(a√3)) + 2π/(a√3)) / 3 = 2π/(a√3)
     * K.ky = (2*(2π/a) + (-2π/a)) / 3 = 2π/(3a)
     */
    rlat->K.kx = (2.0*rlat->b1.kx + rlat->b2.kx) / 3.0;
    rlat->K.ky = (2.0*rlat->b1.ky + rlat->b2.ky) / 3.0;

    /* K' = (b1 + 2*b2) / 3 — the other Dirac point */
    rlat->Kp.kx = (rlat->b1.kx + 2.0*rlat->b2.kx) / 3.0;
    rlat->Kp.ky = (rlat->b1.ky + 2.0*rlat->b2.ky) / 3.0;

    /* M = b1 / 2 */
    rlat->M.kx = rlat->b1.kx / 2.0;
    rlat->M.ky = rlat->b1.ky / 2.0;

    /* BZ area = |b1 x b2| = (2π)^2 / |a1 x a2| */
    rlat->bz_area = (two_pi * two_pi) / fabs(det);
}

/* ========================================================================
 * Bloch Hamiltonian: H(k) = [0, f(k); f*(k), 0]
 * ======================================================================== */

double complex graphene_f_k(const GrapheneLattice *lat, KVec2D k)
{
    /* f(k) = sum_{j=1}^3 exp(i k·delta_j)
     *
     * The exponential phases encode the relative positions of
     * the three nearest neighbors within the honeycomb lattice.
     */
    double complex f = 0.0;

    /* delta_1 */
    double kd1 = k.kx * lat->delta1.x + k.ky * lat->delta1.y;
    f += cos(kd1) + I * sin(kd1);

    /* delta_2 */
    double kd2 = k.kx * lat->delta2.x + k.ky * lat->delta2.y;
    f += cos(kd2) + I * sin(kd2);

    /* delta_3 */
    double kd3 = k.kx * lat->delta3.x + k.ky * lat->delta3.y;
    f += cos(kd3) + I * sin(kd3);

    return f;
}

void graphene_diagonalize(const GrapheneLattice *lat, KVec2D k,
                          double *e_plus, double *e_minus,
                          double complex vec[2])
{
    /* H(k) = [ 0        -t*f(k) ]
     *        [ -t*f*(k)  0      ]
     *
     * Eigenvalues: E±(k) = ±|t * f(k)|
     *
     * Physically, t ~ 2.8 eV is the nearest-neighbor hopping integral.
     * For the normalized f(k) we compute here, the eigenvalues are ±|f(k)|
     * (the factor -t is handled by scaling).
     */

    double complex f = graphene_f_k(lat, k);
    double abs_f = cabs(f);

    /* Conduction and valence band energies */
    *e_plus  =  abs_f;   /* E+ */
    *e_minus = -abs_f;   /* E- (particle-hole symmetric) */

    /* Eigenvector for E+:
     * For H(k) = [[0, f], [conj(f), 0]],
     * the E+ eigenvector is [1, conj(f)/abs(f)]^T * (1/sqrt(2))
     * or equivalently [1, e^{-i phi_k}]^T / sqrt(2) where phi_k = arg(f).
     */
    double norm = sqrt(2.0);
    vec[0] = 1.0 / norm;               /* sublattice A amplitude */

    if (abs_f > 1e-15) {
        /* Phase convention: vec[1] = conj(f) / abs(f) = e^{-i arg(f)} */
        vec[1] = (conj(f) / abs_f) / norm;
    } else {
        /* At Dirac point, f=0, any state is degenerate. */
        vec[1] = 0.0;
    }
}

/* ========================================================================
 * Brillouin zone mesh (Monkhorst-Pack adapted for hexagon)
 * ======================================================================== */

BZMesh bz_mesh_create(const GrapheneReciprocalLattice *rlat,
                       int nx, int ny)
{
    BZMesh mesh;
    mesh.n_points = (size_t)(nx) * (size_t)(ny);
    mesh.points   = (KVec2D *)malloc(mesh.n_points * sizeof(KVec2D));
    mesh.weights  = (double *)malloc(mesh.n_points * sizeof(double));

    if (!mesh.points || !mesh.weights) {
        fprintf(stderr, "bz_mesh_create: allocation failed\n");
        mesh.n_points = 0;
        return mesh;
    }

    /* Uniform grid in reciprocal coordinates:
     * k = (i/nx) * b1 + (j/ny) * b2   for i=0..nx-1, j=0..ny-1
     *
     * Each point weight = BZ_area / (nx*ny)  (equal weight).
     */
    double weight = rlat->bz_area / (double)(nx * ny);
    mesh.total_weight = rlat->bz_area;

    size_t idx = 0;
    for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
            double fi = (double)i / (double)nx;
            double fj = (double)j / (double)ny;
            mesh.points[idx].kx = fi * rlat->b1.kx + fj * rlat->b2.kx;
            mesh.points[idx].ky = fi * rlat->b1.ky + fj * rlat->b2.ky;
            mesh.weights[idx] = weight;
            idx++;
        }
    }

    return mesh;
}

void bz_mesh_free(BZMesh *mesh)
{
    free(mesh->points);
    free(mesh->weights);
    mesh->points  = NULL;
    mesh->weights = NULL;
    mesh->n_points = 0;
}

/* ========================================================================
 * High-symmetry k-path: Gamma -> K -> M -> Gamma
 * ======================================================================== */

/**
 * Linear interpolation between two k-points.
 */
static void kpath_interpolate(KVec2D start, KVec2D end,
                               int n, KVec2D *out)
{
    for (int i = 0; i <= n; i++) {
        double t = (double)i / (double)n;
        out[i].kx = start.kx + t * (end.kx - start.kx);
        out[i].ky = start.ky + t * (end.ky - start.ky);
    }
}

size_t graphene_kpath_gamma_K_M_gamma(const GrapheneReciprocalLattice *rlat,
                                       int npoints, KVec2D *kpath,
                                       size_t max_len)
{
    /* Path: Gamma -> K -> M -> Gamma
     * Each segment has npoints intervals (npoints+1 points),
     * but we share endpoints to avoid duplication.
     */
    size_t total = (size_t)(3 * npoints + 1);
    if (total > max_len) {
        return 0;
    }

    /* Gamma -> K */
    kpath_interpolate(rlat->Gamma, rlat->K, npoints, kpath);
    /* K -> M (offset by npoints, re-using K) */
    kpath_interpolate(rlat->K, rlat->M, npoints, kpath + npoints);
    /* M -> Gamma */
    kpath_interpolate(rlat->M, rlat->Gamma, npoints, kpath + 2*npoints);

    return total;
}
