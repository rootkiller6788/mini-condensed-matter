/**
 * @file tight_binding_2d.c
 * @brief Generic tight-binding framework for 2D materials.
 *
 * Implements: model construction, k-space Hamiltonian assembly,
 * Jacobi diagonalization, band structure computation,
 * and factory functions for standard 2D materials.
 *
 * L1: tb_model_init, tb_build_graphene, tb_build_mos2_threeband
 * L2: tb_model_add_hopping
 * L3: tb_build_hamiltonian_k
 * L5: tb_diag_hermitian, tb_compute_band_structure
 */

#include "tight_binding_2d.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <assert.h>

/* ========================================================================
 * Model construction
 * ======================================================================== */

void tb_model_init(TbModel2D *model, size_t n_orbitals, double a_lat)
{
    model->n_orbitals = n_orbitals;
    model->a_lat      = a_lat;
    model->orbitals   = (TbOrbital *)calloc(n_orbitals, sizeof(TbOrbital));
    model->hoppings   = NULL;
    model->n_hoppings = 0;

    if (!model->orbitals) {
        fprintf(stderr, "tb_model_init: allocation failed\n");
        model->n_orbitals = 0;
    }
}

void tb_model_add_hopping(TbModel2D *model, TbHopping hop)
{
    /* Validate indices */
    if (hop.i_orb < 0 || hop.i_orb >= (int)model->n_orbitals ||
        hop.j_orb < 0 || hop.j_orb >= (int)model->n_orbitals) {
        fprintf(stderr, "tb_model_add_hopping: orbital index out of range\n");
        return;
    }

    size_t n = model->n_hoppings + 1;
    TbHopping *new_hops = (TbHopping *)realloc(model->hoppings,
                                                n * sizeof(TbHopping));
    if (!new_hops) {
        fprintf(stderr, "tb_model_add_hopping: realloc failed\n");
        return;
    }
    model->hoppings = new_hops;
    model->hoppings[model->n_hoppings] = hop;
    model->n_hoppings = n;
}

void tb_model_free(TbModel2D *model)
{
    free(model->orbitals);
    free(model->hoppings);
    model->orbitals = NULL;
    model->hoppings = NULL;
    model->n_orbitals = 0;
    model->n_hoppings = 0;
}

/* ========================================================================
 * k-space Hamiltonian: H_{ab}(k) = eps_a delta_{ab}
 *     + sum_R t_{ab}(R) * exp(i k·R)
 * ======================================================================== */

void tb_build_hamiltonian_k(const TbModel2D *model,
                            double kx, double ky,
                            double complex *H)
{
    int n = (int)model->n_orbitals;
    /* Zero the matrix */
    memset(H, 0, (size_t)(n * n) * sizeof(double complex));

    /* On-site energies on the diagonal */
    for (int a = 0; a < n; a++) {
        H[a * n + a] = model->orbitals[a].onsite_e;
    }

    /* Hopping terms with Bloch phase factors
     *
     * For each hopping t_{ab} from orbital a in cell (0,0)
     * to orbital b in cell (n1, n2), the k-space contribution is:
     *
     * H_{ab}(k) += t_{ab} * exp(i (n1*k·a1 + n2*k·a2))
     *
     * where a1, a2 are real-space lattice vectors.
     * We use the lattice constant a_lat to construct the phase.
     */
    double a0 = model->a_lat / sqrt(3.0); /* a_lat = sqrt(3)*a0 */
    double sqrt3 = sqrt(3.0);
    /* Real-space lattice vectors for graphene (standard convention):
     * a1 = a0*(sqrt(3), 0),  a2 = a0*(sqrt(3)/2, 3/2) */
    double a1x = a0 * sqrt3,       a1y = 0.0;
    double a2x = a0 * sqrt3 / 2.0, a2y = a0 * 1.5;

    for (size_t h = 0; h < model->n_hoppings; h++) {
        TbHopping hop = model->hoppings[h];
        int a_idx = hop.i_orb;
        int b_idx = hop.j_orb;

        /* Compute k·R = n1*(a1·k) + n2*(a2·k) */
        double R_kx = hop.n1 * a1x + hop.n2 * a2x;
        double R_ky = hop.n1 * a1y + hop.n2 * a2y;
        double k_dot_R = kx * R_kx + ky * R_ky;

        double complex phase = cos(k_dot_R) + I * sin(k_dot_R);

        /* Add hopping: H_{ab} += t_{ab}(R) * e^{i k·R} */
        H[a_idx * n + b_idx] += hop.t_ij * phase;

        /* Hermiticity: H_{ba} = t_{ba}^* * e^{-i k·R}
         * = conj(t_{ab}) * e^{-i k·R} if t_{ba} = conj(t_{ab})
         * But for general t_{ab}, we add the Hermitian conjugate separately.
         * For standard tight-binding with real t, this is automatic.
         * Here we add the conjugate relation explicitly.
         */
        H[b_idx * n + a_idx] += conj(hop.t_ij) * conj(phase);
    }
}

/* ========================================================================
 * Jacobi diagonalization for Hermitian matrices
 * ======================================================================== */

/**
 * Maximum iterations for Jacobi algorithm.
 */
#define JACOBI_MAX_ITER  200
#define JACOBI_TOL       1e-12

/**
 * Apply a Jacobi rotation to zero out off-diagonal element (p, q).
 *
 * The rotation angle satisfies: tan(2θ) = 2|H_{pq}|/(H_{pp} - H_{qq})
 */
static void jacobi_rotate(int n, double complex *H, double complex *V,
                          int p, int q)
{
    if (p == q) return;

    double complex Hpq = H[p * n + q];
    double Hpp = creal(H[p * n + p]);
    double Hqq = creal(H[q * n + q]);
    double abs_Hpq = cabs(Hpq);

    /* Skip if already very small */
    if (abs_Hpq < JACOBI_TOL * 0.1) return;

    double theta;
    if (fabs(Hpp - Hqq) < 1e-15) {
        theta = M_PI / 4.0;
    } else {
        theta = 0.5 * atan2(2.0 * abs_Hpq, Hpp - Hqq);
    }

    double c = cos(theta);
    double s = sin(theta);

    /* Phase factor for the rotation to make Hpq real */
    double complex phase = (abs_Hpq > 1e-20) ? (Hpq / abs_Hpq) : 1.0;
    double complex cs = c;
    double complex s_phase = s * conj(phase);

    /* Update matrix H: rotate rows and columns p, q */
    for (int i = 0; i < n; i++) {
        if (i != p && i != q) {
            double complex Hip = H[i * n + p];
            double complex Hiq = H[i * n + q];
            H[i * n + p]     = cs * Hip + s_phase * Hiq;
            H[p * n + i]     = conj(H[i * n + p]);
            H[i * n + q]     = cs * Hiq - conj(s_phase) * Hip;
            H[q * n + i]     = conj(H[i * n + q]);
        }
    }

    /* Rotate the diagonal block */
    double complex Hpp_new = c*c * Hpp + s*s * Hqq
        + 2.0 * c * s * creal(Hpq * phase);
    double complex Hqq_new = s*s * Hpp + c*c * Hqq
        - 2.0 * c * s * creal(Hpq * phase);
    H[p * n + p] = Hpp_new;
    H[q * n + q] = Hqq_new;
    H[p * n + q] = 0.0;
    H[q * n + p] = 0.0;

    /* Accumulate eigenvectors in V */
    if (V) {
        for (int i = 0; i < n; i++) {
            double complex Vip = V[i * n + p];
            double complex Viq = V[i * n + q];
            V[i * n + p] = cs * Vip + s_phase * Viq;
            V[i * n + q] = cs * Viq - conj(s_phase) * Vip;
        }
    }
}

void tb_diag_hermitian(int n, double complex *H, double *energies,
                       double complex *eigenvectors)
{
    /* Initialize eigenvector matrix as identity (columns = eigenvectors) */
    if (eigenvectors) {
        memset(eigenvectors, 0, (size_t)(n * n) * sizeof(double complex));
        for (int i = 0; i < n; i++) {
            eigenvectors[i * n + i] = 1.0;
        }
    }

    /* Jacobi iteration: repeatedly zero largest off-diagonal */
    double off_diag_norm;
    int iter = 0;

    do {
        /* Find the largest off-diagonal element */
        int p = 0, q = 1;
        double max_off = 0.0;

        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double abs_val = cabs(H[i * n + j]);
                if (abs_val > max_off) {
                    max_off = abs_val;
                    p = i;
                    q = j;
                }
            }
        }

        /* Apply Jacobi rotation */
        jacobi_rotate(n, H, eigenvectors, p, q);

        /* Compute off-diagonal norm for convergence check */
        off_diag_norm = 0.0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double abs_val = cabs(H[i * n + j]);
                off_diag_norm += abs_val * abs_val;
            }
        }
        off_diag_norm = sqrt(off_diag_norm);

        iter++;
    } while (off_diag_norm > JACOBI_TOL && iter < JACOBI_MAX_ITER);

    /* Extract eigenvalues from the (now diagonal) H */
    for (int i = 0; i < n; i++) {
        energies[i] = creal(H[i * n + i]);
    }

    /* Sort eigenvalues and eigenvectors by energy (bubble sort) */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (energies[i] > energies[j]) {
                /* Swap energies */
                double tmp_e = energies[i];
                energies[i] = energies[j];
                energies[j] = tmp_e;

                /* Swap corresponding eigenvectors (columns) */
                if (eigenvectors) {
                    for (int k = 0; k < n; k++) {
                        double complex tmp_v = eigenvectors[k * n + i];
                        eigenvectors[k * n + i] = eigenvectors[k * n + j];
                        eigenvectors[k * n + j] = tmp_v;
                    }
                }
            }
        }
    }
}

/* ========================================================================
 * Band structure computation
 * ======================================================================== */

void tb_compute_band_structure(const TbModel2D *model,
                               const double *kpath_x,
                               const double *kpath_y,
                               int n_kpts, BandStructure *bands)
{
    int n = (int)model->n_orbitals;
    bands->n_kpts  = n_kpts;
    bands->n_bands = n;
    bands->k_distance = (double *)malloc((size_t)n_kpts * sizeof(double));
    bands->energies   = (double *)malloc((size_t)(n_kpts * n) * sizeof(double));

    if (!bands->k_distance || !bands->energies) {
        fprintf(stderr, "tb_compute_band_structure: allocation failed\n");
        return;
    }

    double complex *H = (double complex *)malloc(
        (size_t)(n * n) * sizeof(double complex));
    double complex *evecs = (double complex *)malloc(
        (size_t)(n * n) * sizeof(double complex));

    if (!H || !evecs) {
        fprintf(stderr, "tb_compute_band_structure: work allocation failed\n");
        free(H); free(evecs);
        return;
    }

    double k_dist = 0.0;
    bands->k_distance[0] = 0.0;

    for (int ik = 0; ik < n_kpts; ik++) {
        /* Compute cumulative k-path distance */
        if (ik > 0) {
            double dx = kpath_x[ik] - kpath_x[ik-1];
            double dy = kpath_y[ik] - kpath_y[ik-1];
            k_dist += sqrt(dx*dx + dy*dy);
            bands->k_distance[ik] = k_dist;
        }

        /* Build and diagonalize H(k) */
        tb_build_hamiltonian_k(model, kpath_x[ik], kpath_y[ik], H);
        tb_diag_hermitian(n, H,
                          &bands->energies[ik * n], evecs);
    }

    free(H);
    free(evecs);
}

void tb_band_structure_free(BandStructure *bands)
{
    free(bands->k_distance);
    free(bands->energies);
    bands->k_distance = NULL;
    bands->energies   = NULL;
    bands->n_kpts = 0;
    bands->n_bands = 0;
}

/* ========================================================================
 * Factory: Monolayer graphene
 * ======================================================================== */

void tb_build_graphene(TbModel2D *model, double t_nn, double a0)
{
    double a = a0 * sqrt(3.0);
    tb_model_init(model, 2, a);

    /* Orbital 0: sublattice A, p_z */
    model->orbitals[0].site = 0;
    model->orbitals[0].l = 1;
    model->orbitals[0].m = 0;
    model->orbitals[0].spin = 0;
    model->orbitals[0].onsite_e = 0.0;

    /* Orbital 1: sublattice B, p_z */
    model->orbitals[1].site = 1;
    model->orbitals[1].l = 1;
    model->orbitals[1].m = 0;
    model->orbitals[1].spin = 0;
    model->orbitals[1].onsite_e = 0.0;

    /* Three NN hoppings with correct cell offsets for the standard
     * graphene lattice convention:
     *   delta_1 = a0*(0, 1)       → B in cell (0,0):  (n1=0,  n2=0)
     *   delta_2 = a0*(s3/2, -1/2) → B in cell (1,-1): (n1=1,  n2=-1)
     *   delta_3 = a0*(-s3/2, -1/2)→ B in cell (0,-1): (n1=0,  n2=-1)
     * where s3 = sqrt(3).
     */
    TbHopping hop;
    hop.t_ij = -t_nn;
    hop.i_orb = 0;
    hop.j_orb = 1;

    /* NN1: delta_1, B in same cell */
    hop.n1 = 0; hop.n2 = 0;
    tb_model_add_hopping(model, hop);

    /* NN2: delta_2, B in cell (1, -1) */
    hop.n1 = 1; hop.n2 = -1;
    tb_model_add_hopping(model, hop);

    /* NN3: delta_3, B in cell (0, -1) */
    hop.n1 = 0; hop.n2 = -1;
    tb_model_add_hopping(model, hop);
}

/* ========================================================================
 * Factory: MoS2 three-band model
 * ======================================================================== */

void tb_build_mos2_threeband(TbModel2D *model, double delta, double t_0,
                              double a0)
{
    (void)a0;
    tb_model_init(model, 3, 3.16);  /* a ~ 3.16 A for MoS2 */

    /* Based on Xiao et al., PRL 108, 196802 (2012):
     * Three d-orbitals on Mo: d_{z^2}, d_{xy}, d_{x^2-y^2}
     * Effective Hamiltonian at K-points with SOC.
     */

    /* Orbital 0: d_{z^2} */
    model->orbitals[0].site = 0;
    model->orbitals[0].l = 2;
    model->orbitals[0].m = 0;
    model->orbitals[0].onsite_e = delta / 2.0;

    /* Orbital 1: d_{xy} */
    model->orbitals[1].site = 0;
    model->orbitals[1].l = 2;
    model->orbitals[1].m = -1;
    model->orbitals[1].onsite_e = -delta / 2.0;

    /* Orbital 2: d_{x^2-y^2} */
    model->orbitals[2].site = 0;
    model->orbitals[2].l = 2;
    model->orbitals[2].m = +1;
    model->orbitals[2].onsite_e = -delta / 2.0;

    /* Hybridization between d-orbitals.
     * This is a simplified three-band model capturing the gap at K.
     * Full parametrization: Liu et al., PRB 88, 085433 (2013).
     */
    TbHopping hop;
    /* Hopping between d_{z^2} and d_{xy} at K:
     * effectively represented as NNN hoppings
     */
    hop.t_ij = t_0;
    hop.i_orb = 0; hop.j_orb = 1;
    hop.n1 = 1; hop.n2 = 0;
    tb_model_add_hopping(model, hop);

    hop.i_orb = 0; hop.j_orb = 2;
    hop.n1 = 0; hop.n2 = 1;
    tb_model_add_hopping(model, hop);

    /* Direct coupling between d_{xy} and d_{x^2-y^2} */
    hop.t_ij = t_0 * 0.5;
    hop.i_orb = 1; hop.j_orb = 2;
    hop.n1 = 1; hop.n2 = 1;
    tb_model_add_hopping(model, hop);
}

/* ========================================================================
 * Factory: AB-stacked bilayer graphene (4 orbitals)
 * ======================================================================== */

void tb_build_bilayer_graphene(TbModel2D *model,
                                const double params[4], double a0)
{
    double gamma0 = params[0];  /* intralayer NN */
    double gamma1 = params[1];  /* interlayer dimer */
    double gamma3 = params[2];  /* trigonal warping */
    double gamma4 = params[3];  /* interlayer coupling */

    double a = a0 * sqrt(3.0);
    tb_model_init(model, 4, a);

    /* Orbitals:
     * 0: A1 (bottom layer, sublattice A)
     * 1: B1 (bottom layer, sublattice B)
     * 2: A2 (top layer, sublattice A, dimer with B1)
     * 3: B2 (top layer, sublattice B)
     *
     * AB stacking: A2 sits directly above B1.
     */

    /* On-site energies (all zero for pristine bilayer) */
    for (int i = 0; i < 4; i++) {
        model->orbitals[i].site = i;
        model->orbitals[i].l = 1;
        model->orbitals[i].m = 0;
        model->orbitals[i].onsite_e = 0.0;
    }

    TbHopping hop;

    /* Bottom layer intralayer: A1-B1 (same as monolayer) */
    hop.i_orb = 0; hop.j_orb = 1;
    hop.n1 = 0; hop.n2 = 0;
    hop.t_ij = -gamma0;
    tb_model_add_hopping(model, hop);

    /* A1-B1 via delta_2 equivalent */
    hop.n1 = -1; hop.n2 = 0;
    tb_model_add_hopping(model, hop);

    /* A1-B1 via delta_3 equivalent */
    hop.n1 = 0; hop.n2 = -1;
    tb_model_add_hopping(model, hop);

    /* Top layer intralayer: A2-B2 */
    hop.i_orb = 2; hop.j_orb = 3;
    hop.n1 = 0; hop.n2 = 0;
    hop.t_ij = -gamma0;
    tb_model_add_hopping(model, hop);

    hop.n1 = -1; hop.n2 = 0;
    tb_model_add_hopping(model, hop);

    hop.n1 = 0; hop.n2 = -1;
    tb_model_add_hopping(model, hop);

    /* Interlayer dimer coupling: B1-A2 (gamma1) */
    hop.i_orb = 1; hop.j_orb = 2;
    hop.n1 = 0; hop.n2 = 0;
    hop.t_ij = gamma1;
    tb_model_add_hopping(model, hop);

    /* Trigonal warping: A1-B2 (gamma3) */
    hop.i_orb = 0; hop.j_orb = 3;
    hop.n1 = 0; hop.n2 = 0;
    hop.t_ij = gamma3;
    tb_model_add_hopping(model, hop);

    /* Interlayer A1-A2 and B1-B2 (gamma4) */
    hop.i_orb = 0; hop.j_orb = 2;
    hop.n1 = 0; hop.n2 = 0;
    hop.t_ij = gamma4;
    tb_model_add_hopping(model, hop);

    hop.i_orb = 1; hop.j_orb = 3;
    hop.t_ij = gamma4;
    tb_model_add_hopping(model, hop);
}
