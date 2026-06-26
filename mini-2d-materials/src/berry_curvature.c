/**
 * @file berry_curvature.c
 * @brief Berry curvature and Chern number computation for 2D materials.
 *
 * Implements: Berry connection via finite difference,
 * plaquette method for gauge-invariant Omega(k),
 * Chern number integration, Haldane model diagonalization,
 * and gapped graphene Berry curvature field.
 *
 * L2: berry_connection_fd, berry_curvature_placket
 * L3: chern_number_from_field, chern_number_grid
 * L4: haldane_hamiltonian_k, haldane_chern_number
 * L6: gapped_graphene_berry_field
 */

#include "berry_curvature.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ========================================================================
 * Berry connection via finite difference
 * ======================================================================== */

void berry_connection_fd(const double complex *u_k,
                         const double complex *u_k_dx,
                         const double complex *u_k_dy,
                         double dkx, double dky, int n_comp,
                         BerryConnection *conn)
{
    if (fabs(dkx) < 1e-15 || fabs(dky) < 1e-15) {
        conn->ax = 0.0;
        conn->ay = 0.0;
        return;
    }

    /* A_x = i <u_k | u_k_dx - u_k> / dkx
     *     = Im[<u_k | u_k_dx> - 1] / dkx  (since <u_k|u_k> = 1)
     *
     * Actually, the conventional form:
     * A_x(k) = i <u_k | partial_x u_k>
     *       ~ i <u_k | u_{k+dx} - u_k> / dkx
     *       = (i <u_k | u_{k+dx}> - i) / dkx
     *       = Im[<u_k | u_k_dx>] / (-dkx)
     *
     * Standard formula:
     *   A_x = Im[log <u_k|u_{k+dx}>] / dkx
     */

    /* Compute overlap S_x = <u_k|u_{k+dx}> */
    double complex Sx = 0.0;
    double complex Sy = 0.0;
    for (int i = 0; i < n_comp; i++) {
        Sx += conj(u_k[i]) * u_k_dx[i];
        Sy += conj(u_k[i]) * u_k_dy[i];
    }

    /* Phase of overlap */
    double phi_x = atan2(cimag(Sx), creal(Sx));
    double phi_y = atan2(cimag(Sy), creal(Sy));

    /* A_x = phi_x / dkx, A_y = phi_y / dky
     * The sign convention: A = i <u|nabla u>
     */
    conn->ax = phi_x / dkx;
    conn->ay = phi_y / dky;
}

/* ========================================================================
 * Berry curvature via gauge-invariant plaquette method
 * ======================================================================== */

void berry_curvature_placket(const double complex *u00,
                             const double complex *u10,
                             const double complex *u11,
                             const double complex *u01,
                             double dkx, double dky, int n_comp,
                             BerryCurvature *curv)
{
    if (fabs(dkx) < 1e-15 || fabs(dky) < 1e-15) {
        curv->omega = 0.0;
        return;
    }

    /* Fukui-Hatsugai-Suzuki formula (2005):
     * U_x(k) = <u_k|u_{k+dx}> / |<u_k|u_{k+dx}>|
     * Omega = -Im[ln( U_x(0,0) * U_y(1,0) * U_x*(0,1) * U_y*(0,0) )]
     *         / (dkx * dky)
     */

    /* Compute the four overlaps */
    double complex Ux00 = 0.0, Uy00 = 0.0;
    double complex Ux01 = 0.0, Uy10 = 0.0;

    for (int i = 0; i < n_comp; i++) {
        Ux00 += conj(u00[i]) * u10[i];  /* <u00|u10> */
        Uy10 += conj(u10[i]) * u11[i];  /* <u10|u11> */
        Ux01 += conj(u01[i]) * u11[i];  /* <u01|u11> */
        Uy00 += conj(u00[i]) * u01[i];  /* <u00|u01> */
    }

    /* Normalize to unit magnitude (U(1) link variables) */
    double abs_ux00 = cabs(Ux00);
    double abs_uy10 = cabs(Uy10);
    double abs_ux01 = cabs(Ux01);
    double abs_uy00 = cabs(Uy00);

    if (abs_ux00 < 1e-15 || abs_uy10 < 1e-15 ||
        abs_ux01 < 1e-15 || abs_uy00 < 1e-15) {
        curv->omega = 0.0;
        return;
    }

    double complex link_x00 = Ux00 / abs_ux00;
    double complex link_y10 = Uy10 / abs_uy10;
    double complex link_x01 = Ux01 / abs_ux01;
    double complex link_y00 = Uy00 / abs_uy00;

    /* Wilson loop around plaquette */
    double complex plaq = link_x00 * link_y10
                         * conj(link_x01) * conj(link_y00);

    /* Berry curvature = -Im[ln(plaq)] / (dkx * dky) */
    double flux = -atan2(cimag(plaq), creal(plaq));

    /* Map to [-pi, pi] */
    if (flux > M_PI)  flux -= 2.0 * M_PI;
    if (flux < -M_PI) flux += 2.0 * M_PI;

    curv->omega = flux / (dkx * dky);
}

/* ========================================================================
 * Chern number integration
 * ======================================================================== */

double chern_number_from_field(const BerryCurvatureField *omega_field,
                               double dA)
{
    double C = 0.0;
    double two_pi = 2.0 * M_PI;

    for (size_t ik = 0; ik < omega_field->n_kpts; ik++) {
        C += omega_field->omega[ik] * dA;
    }

    return C / two_pi;
}

/* ========================================================================
 * Chern number grid computation using plaquette method
 * ======================================================================== */

void chern_number_grid(const GrapheneReciprocalLattice *rlat,
                       evecs_func_t model_func, void *model_data,
                       int n_bands, int nx, int ny,
                       ChernNumber *chern)
{
    /* Allocate work arrays for 4 corners of each plaquette */
    size_t mat_size = (size_t)(n_bands * n_bands);
    double complex *u[4];
    for (int c = 0; c < 4; c++) {
        u[c] = (double complex *)malloc(mat_size * sizeof(double complex));
        if (!u[c]) {
            for (int j = 0; j < c; j++) free(u[j]);
            return;
        }
    }

    /* Step sizes */
    double dkx = (rlat->b1.kx) / (double)nx;  /* b1/nx */
    double dky = (rlat->b2.ky) / (double)ny;  /* b2/ny */

    /* Initialize Chern number accumulators */
    double *chern_sum = (double *)calloc((size_t)n_bands, sizeof(double));
    if (!chern_sum) {
        for (int j = 0; j < 4; j++) free(u[j]);
        return;
    }

    /* Loop over all plaquettes */
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            /* k-points of the 4 corners */
            double kx00 = ix * dkx,      ky00 = iy * dky;
            double kx10 = (ix+1) * dkx,  ky10 = iy * dky;
            double kx11 = (ix+1) * dkx,  ky11 = (iy+1) * dky;
            double kx01 = ix * dkx,      ky01 = (iy+1) * dky;

            /* Get eigenvectors at the 4 corners */
            model_func(kx00, ky00, model_data, n_bands, u[0]);
            model_func(kx10, ky10, model_data, n_bands, u[1]);
            model_func(kx11, ky11, model_data, n_bands, u[2]);
            model_func(kx01, ky01, model_data, n_bands, u[3]);

            /* Compute Berry curvature for each band */
            for (int b = 0; b < n_bands; b++) {
                BerryCurvature curv;
                /* Extract eigenvector for band b from each matrix.
                 * evecs are stored column-major (cols = eigenvectors).
                 * So eigenvector b is: u[corner][row + b*n_bands]
                 */
                berry_curvature_placket(
                    &u[0][b * n_bands],  /* start of column b */
                    &u[1][b * n_bands],
                    &u[2][b * n_bands],
                    &u[3][b * n_bands],
                    dkx, dky, n_bands, &curv);

                chern_sum[b] += curv.omega * dkx * dky;
            }
        }
    }

    /* Chern number = sum / (2*pi) */
    double two_pi = 2.0 * M_PI;
    for (int b = 0; b < n_bands; b++) {
        chern[b].band_index = b;
        chern[b].chern_number = chern_sum[b] / two_pi;
        chern[b].is_topological = (fabs(chern[b].chern_number) > 0.001) ? 1 : 0;
    }

    free(chern_sum);
    for (int j = 0; j < 4; j++) free(u[j]);
}

/* ========================================================================
 * Haldane model Hamiltonian
 * ======================================================================== */

void haldane_hamiltonian_k(const HaldaneModelParams *params,
                           double kx, double ky, double complex H[4])
{
    double t1  = params->t1;
    double t2  = params->t2;
    double phi = params->phi;
    double M   = params->M;
    double a0  = params->a0;

    double a = a0 * sqrt(3.0);
    double sqrt3_2 = sqrt(3.0) / 2.0;

    /* NN vectors (delta_i) */
    double d1x =  a0 * sqrt3_2;  double d1y =  a0 * 0.5;
    double d2x = -a0 * sqrt3_2;  double d2y =  a0 * 0.5;
    double d3x =  0.0;           double d3y = -a0;

    /* NNN vectors (b_i = a_i but from sublattice A to next A)
     * b1 = a1, b2 = a2, b3 = a2 - a1 */
    double b1x =  a * sqrt3_2;  double b1y =  a * 0.5;
    double b2x =  a * sqrt3_2;  double b2y = -a * 0.5;
    double b3x =  0.0;          double b3y = -a;

    /* d_0(k) = 2*t2*cos(phi) * sum cos(k·b_i) */
    double sum_cos_b = cos(kx*b1x + ky*b1y)
                     + cos(kx*b2x + ky*b2y)
                     + cos(kx*b3x + ky*b3y);
    double d0 = 2.0 * t2 * cos(phi) * sum_cos_b;

    /* d_x(k) = -t1 * sum cos(k·delta_i) */
    double sum_cos_d = cos(kx*d1x + ky*d1y)
                     + cos(kx*d2x + ky*d2y)
                     + cos(kx*d3x + ky*d3y);
    double dx = -t1 * sum_cos_d;

    /* d_y(k) = -t1 * sum sin(k·delta_i) */
    double sum_sin_d = sin(kx*d1x + ky*d1y)
                     + sin(kx*d2x + ky*d2y)
                     + sin(kx*d3x + ky*d3y);
    double dy = -t1 * sum_sin_d;

    /* d_z(k) = M - 2*t2*sin(phi) * sum sin(k·b_i) */
    double sum_sin_b = sin(kx*b1x + ky*b1y)
                     + sin(kx*b2x + ky*b2y)
                     + sin(kx*b3x + ky*b3y);
    double dz = M - 2.0 * t2 * sin(phi) * sum_sin_b;

    /* H = d0 * I + dx*sx + dy*sy + dz*sz */
    H[0] = d0 + dz;          /* H_11 */
    H[1] = dx - I * dy;      /* H_12 */
    H[2] = dx + I * dy;      /* H_21 = H_12^* */
    H[3] = d0 - dz;          /* H_22 */
}

/* ========================================================================
 * Haldane model eigenvectors provider for chern_number_grid
 * ======================================================================== */

typedef struct {
    HaldaneModelParams params;
} HaldaneEvecData;

static void haldane_evec_func(double kx, double ky, void *data,
                               int n_bands, double complex *evecs)
{
    (void)n_bands;  /* always 2 */
    HaldaneEvecData *hd = (HaldaneEvecData *)data;
    double complex H[4];
    haldane_hamiltonian_k(&hd->params, kx, ky, H);

    /* Diagonalize 2x2 Hermitian matrix analytically */
    (void)(creal(H[0] + H[3]) / 2.0);  /* d0, used only in formal expression */
    double dz = creal(H[0] - H[3]) / 2.0;
    double dx = creal(H[1]);
    double dy = cimag(H[1]);

    double d_norm = sqrt(dx*dx + dy*dy + dz*dz);

    /* Eigenvectors in column-major order: evecs[i + band*n_bands] */
    /* Band 0 (lower energy): */
    if (d_norm > 1e-15) {
        double N_lower = sqrt(2.0 * d_norm * (d_norm + dz));
        if (N_lower > 1e-15) {
            evecs[0] = (dx - I*dy) / N_lower;
            evecs[1] = (d_norm + dz) / N_lower;
        } else {
            evecs[0] = 1.0; evecs[1] = 0.0;
        }

        /* Band 1 (upper energy): */
        double N_upper = sqrt(2.0 * d_norm * (d_norm - dz));
        if (N_upper > 1e-15) {
            evecs[2] = (dx - I*dy) / N_upper;
            evecs[3] = (dz - d_norm) / N_upper;
        } else {
            evecs[2] = 0.0; evecs[3] = 1.0;
        }
    } else {
        /* Degenerate case */
        evecs[0] = 1.0; evecs[1] = 0.0;
        evecs[2] = 0.0; evecs[3] = 1.0;
    }
}

int haldane_chern_number(const HaldaneModelParams *params)
{
    /* Build reciprocal lattice from the Haldane parameters */
    GrapheneLattice lat;
    memset(&lat, 0, sizeof(lat));
    lat.a0 = params->a0;
    lat.a_lat = params->a0 * sqrt(3.0);
    double sqrt3_2 = sqrt(3.0) / 2.0;
    double a = lat.a_lat;
    lat.a1.x = a * sqrt3_2; lat.a1.y =  a * 0.5;
    lat.a2.x = a * sqrt3_2; lat.a2.y = -a * 0.5;
    lat.area_uc = graphene_cell_area(&lat);

    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    /* Compute Chern numbers via grid integration */
    HaldaneEvecData hd;
    hd.params = *params;

    ChernNumber chern[2] = {{0,0,0}, {1,0,0}};
    int nx = 32, ny = 32;

    chern_number_grid(&rlat, haldane_evec_func, &hd, 2, nx, ny, chern);

    /* Return the Chern number of the lower band */
    return (int)round(chern[0].chern_number);
}

/* ========================================================================
 * Gapped graphene Berry curvature field
 * ======================================================================== */

void gapped_graphene_berry_field(const GrapheneReciprocalLattice *rlat,
                                  double hbar_vf, double mass_gap,
                                  int nx, int ny,
                                  BerryCurvatureField *omega_field)
{
    omega_field->n_kpts = (size_t)(nx * ny);
    omega_field->omega  = (double *)malloc(
        omega_field->n_kpts * sizeof(double));
    omega_field->k_grid = (KVec2D *)malloc(
        omega_field->n_kpts * sizeof(KVec2D));

    if (!omega_field->omega || !omega_field->k_grid) {
        fprintf(stderr, "gapped_graphene_berry_field: allocation failed\n");
        return;
    }

    double dkx = rlat->b1.kx / (double)nx;
    double dky = rlat->b2.ky / (double)ny;
    omega_field->BZ_area = rlat->bz_area;

    size_t idx = 0;

    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) {
            /* k-point measured from Gamma (but Dirac points are at K, K')
             * The Berry curvature of gapped graphene is peaked near K and K'.
             * For the Dirac Hamiltonian near a single valley:
             *   Omega(k_rel) = -hbar_vf^2 * Delta
             *                  / [2 * (Delta^2 + hbar_vf^2 * k_rel^2)^{3/2}]
             *
             * k_rel = k - K (or k - K'), measured from Dirac point.
             */

            double kx = ix * dkx;
            double ky = iy * dky;

            omega_field->k_grid[idx].kx = kx;
            omega_field->k_grid[idx].ky = ky;

            /* Sum contributions from both valleys (K and K') */
            double omega_sum = 0.0;

            /* K valley */
            double kx_rel_K  = kx - rlat->K.kx;
            double ky_rel_K  = ky - rlat->K.ky;
            double k_rel_K2  = kx_rel_K*kx_rel_K + ky_rel_K*ky_rel_K;
            double denom_K   = mass_gap*mass_gap + hbar_vf*hbar_vf * k_rel_K2;
            if (denom_K > 1e-30) {
                omega_sum += -hbar_vf * hbar_vf * mass_gap
                             / (2.0 * pow(denom_K, 1.5));
            }

            /* K' valley (opposite sign of Berry curvature) */
            double kx_rel_Kp = kx - rlat->Kp.kx;
            double ky_rel_Kp = ky - rlat->Kp.ky;
            double k_rel_Kp2 = kx_rel_Kp*kx_rel_Kp + ky_rel_Kp*ky_rel_Kp;
            double denom_Kp  = mass_gap*mass_gap + hbar_vf*hbar_vf * k_rel_Kp2;
            if (denom_Kp > 1e-30) {
                omega_sum += hbar_vf * hbar_vf * mass_gap
                             / (2.0 * pow(denom_Kp, 1.5));
            }

            omega_field->omega[idx] = omega_sum;
            idx++;
        }
    }
}

void berry_curvature_field_free(BerryCurvatureField *field)
{
    free(field->omega);
    free(field->k_grid);
    field->omega   = NULL;
    field->k_grid  = NULL;
    field->n_kpts  = 0;
}
