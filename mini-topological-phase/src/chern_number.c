/**
 * chern_number.c — Chern Number and TKNN Formula
 *
 * Implements multiple methods for computing the first Chern number
 * (TKNN invariant) of 2D band insulators.
 *
 * L1 Definition: C = (1/2*pi) * Integral_BZ F_xy(k) d^2k  (integer)
 *
 * L4 Fundamental Law: TKNN formula
 *   sigma_xy = C * e^2/h
 *   where C in Z is the first Chern number of the occupied Bloch bundle.
 *
 * L5 Computational Methods:
 *   1. Fukui-Hatsugai-Suzuki (lattice gauge theory) — guaranteed integer
 *   2. d-vector winding (skyrmion density) — for 2-band models
 *   3. Berry curvature integration (finite differences)
 *
 * L8 Advanced: Valley Chern number for graphene-like systems
 *
 * References:
 *   Thouless, Kohmoto, Nightingale, den Nijs, PRL 49, 405 (1982)
 *   Kohmoto, Ann. Phys. 160, 343 (1985)
 *   Fukui, Hatsugai, Suzuki, JPSJ 74, 1674 (2005)
 */

#include "chern_number.h"
#include <stdlib.h>
#include <math.h>

/* =========================================================================
 * Chern Number via Fukui-Hatsugai-Suzuki (L5)
 * ========================================================================= */

/**
 * tp_chern_number_fhs — Chern number using lattice gauge theory.
 *
 * Algorithm (Fukui-Hatsugai-Suzuki, 2005):
 *
 * 1. On each mesh point (k_i, k_j), diagonalize H to get |u(k_i,k_j)>
 *    for the occupied band.
 *
 * 2. Compute U(1) link variables:
 *    U_x(k_i,k_j) = <u(k_i,k_j) | u(k_{i+1},k_j)> / |<...>|
 *    U_y(k_i,k_j) = <u(k_i,k_j) | u(k_i,k_{j+1})> / |<...>|
 *
 * 3. Berry curvature on each plaquette:
 *    F(k_i,k_j) = -Im log[ U_x(k_i,k_j) * U_y(k_{i+1},k_j)
 *                         * U_x^*(k_i,k_{j+1}) * U_y^*(k_i,k_j) ]
 *
 * 4. Chern number:
 *    C = (1/(2*pi)) * Sum_{i=0}^{Nx-2} Sum_{j=0}^{Ny-2} F(k_i,k_j)
 *
 * This method is exactly gauge-invariant. The complex logarithm keeps
 * F(k_i,k_j) in the principal branch (-pi, pi], and the sum divided
 * by 2*pi yields an integer exactly (within floating-point rounding).
 *
 * Why it works: The product of link variables around a plaquette measures
 * the U(1) holonomy (Berry phase) of parallel transport around that
 * plaquette. The total Berry flux through the BZ torus is the sum of
 * all plaquette fluxes, which equals 2*pi * C.
 *
 * Minimum mesh: Nx,Ny >= 10 ensures each plaquette flux < pi/2, avoiding
 * branch-cut issues. For gapless systems, the method fails.
 */
int tp_chern_number_fhs(const tp_bz_mesh_2d *mesh,
                         tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                         void *ctx)
{
    if (!mesh || !H_fn) return 0;
    size_t Nx = mesh->Nx, Ny = mesh->Ny;
    if (Nx < 3 || Ny < 3) return 0;

    /* Allocate state storage with periodic extension (Nx+1 x Ny+1) */
    size_t Nxp = Nx + 1, Nyp = Ny + 1;
    tp_complex_2vec *states = malloc(Nxp * Nyp * sizeof(tp_complex_2vec));
    double complex *Ux = malloc(Nxp * Ny * sizeof(double complex));
    double complex *Uy = malloc(Nx * Nyp * sizeof(double complex));
    if (!states || !Ux || !Uy) {
        free(states); free(Ux); free(Uy);
        return 0;
    }

    /* Step 1: Get eigenvectors at all mesh points (+ periodic wrap) */
    for (size_t i = 0; i < Nxp; i++) {
        double kx = (i < Nx) ? mesh->kx[i] : mesh->kx[0];
        for (size_t j = 0; j < Nyp; j++) {
            double ky = (j < Ny) ? mesh->ky[j] : mesh->ky[0];
            tp_herm_2x2 H = H_fn(kx, ky, ctx);
            double ev;
            tp_herm_2x2_eigensystem(&H, &ev, NULL,
                                     &states[i + j * Nxp], NULL);
        }
    }

    /* Step 2: U_x link variables */
    for (size_t j = 0; j < Ny; j++) {
        for (size_t i = 0; i < Nxp; i++) {
            size_t ip1 = (i + 1) % Nxp;
            tp_complex_2vec si = states[i + j * Nxp];
            tp_complex_2vec sj = states[ip1 + j * Nxp];
            double complex ov = conj(si.c0) * sj.c0 + conj(si.c1) * sj.c1;
            double abs_ov = cabs(ov);
            Ux[i + j * Nxp] = (abs_ov > 1e-15) ? (ov / abs_ov) : 1.0;
        }
    }

    /* U_y link variables */
    for (size_t i = 0; i < Nx; i++) {
        for (size_t j = 0; j < Nyp; j++) {
            size_t jp1 = (j + 1) % Nyp;
            tp_complex_2vec si = states[i + j * Nxp];
            tp_complex_2vec sj = states[i + jp1 * Nxp];
            double complex ov = conj(si.c0) * sj.c0 + conj(si.c1) * sj.c1;
            double abs_ov = cabs(ov);
            Uy[i + j * Nx] = (abs_ov > 1e-15) ? (ov / abs_ov) : 1.0;
        }
    }

    /* Step 3 & 4: Sum plaquette fluxes */
    double total_flux = 0.0;
    for (size_t j = 0; j < Ny - 1; j++) {
        for (size_t i = 0; i < Nx - 1; i++) {
            /* Product around plaquette:
             * U_x(i,j) -> U_y(i+1,j) -> U_x^*(i,j+1) -> U_y^*(i,j) */
            double complex plaq = Ux[i + j * Nxp]
                                * Uy[(i+1) + j * Nx]
                                * conj(Ux[i + (j+1) * Nxp])
                                * conj(Uy[i + j * Nx]);
            total_flux += carg(plaq);  /* arg = -Im log, but for flux we sum directly */
        }
    }

    free(Uy);
    free(Ux);
    free(states);

    /* Chern number = total_flux / (2*pi)
     * The arg values are in (-pi, pi], sum gives total Berry flux.
     * For the FHS convention, the curvature F = -arg(...) but the signs
     * work out so that C = Sum(arg) / (2*pi). We take the negative
     * because the conventional curvature is F = -arg(plaq). */
    double C_exact = -total_flux / TP_2PI;

    /* Round to nearest integer (handles floating-point drift) */
    return (int)round(C_exact);
}

/* =========================================================================
 * Chern Number via d-vector Winding (L5)
 * ========================================================================= */

/**
 * tp_chern_number_winding — Chern number from skyrmion density.
 *
 * For a 2-band system with H(k) = d(k).sigma, the Chern number of the
 * lower (occupied) band is the Pontryagin index (winding number) of
 * the map d_hat : T^2 -> S^2:
 *
 *   C = (1/(4*pi)) * Integral d^2k  d_hat . (partial_kx d_hat x partial_ky d_hat)
 *
 * This is identical to the skyrmion number in magnetism. The integrand
 * is the "skyrmion density" or "Berry curvature density" at each k.
 *
 * For the discrete BZ mesh, we compute:
 *   Omega(k_i,k_j) = d_hat . (partial_x d_hat x partial_y d_hat) * dk_x * dk_y
 * The Chern number C = (1/(4*pi)) * Sum Omega.
 *
 * The skyrmion formula explicitly shows the topological nature: the
 * integrand is the Jacobian of the map d_hat: T^2 -> S^2, and C is
 * its degree.
 *
 * Comparison with FHS: For well-converged meshes, both methods give
 * identical results. The skyrmion method is more direct for 2-band
 * models but does not generalize beyond 2 bands.
 */
int tp_chern_number_winding(
    const tp_bz_mesh_2d *mesh,
    tp_pauli_vector (*d_fn)(double kx, double ky, void *ctx),
    void *ctx)
{
    if (!mesh || !d_fn) return 0;
    size_t Nx = mesh->Nx, Ny = mesh->Ny;
    if (Nx < 3 || Ny < 3) return 0;

    double sum_omega = 0.0;
    double dk = 0.5 * (mesh->dkx + mesh->dky);
    double dkx = mesh->dkx;
    double dky = mesh->dky;

    for (size_t i = 0; i < Nx; i++) {
        for (size_t j = 0; j < Ny; j++) {
            /* Compute Omega at (kx_i, ky_j) using central differences */
            sum_omega += tp_skyrme_density(d_fn,
                                            mesh->kx[i], mesh->ky[j],
                                            dk, ctx) * dkx * dky;
        }
    }

    double C = sum_omega / (4.0 * TP_PI);
    return (int)round(C);
}

/**
 * tp_skyrme_density — skyrmion density at a single k-point.
 *
 * Omega(k) = d_hat . (partial_kx d_hat x partial_ky d_hat)
 *
 * Using d_hat = d/|d|, the partial derivatives are:
 *   partial_mu d_hat = (partial_mu d)/|d| - d*(d . partial_mu d)/|d|^3
 *
 * The triple product is:
 *   d_hat . (partial_x d_hat x partial_y d_hat) = d . (partial_x d x partial_y d) / |d|^3
 *
 * since d_hat is parallel to d and the triple product is homogeneous of
 * degree 3 in |d|.
 *
 * This is the standard formula appearing in textbooks.
 */
double tp_skyrme_density(
    tp_pauli_vector (*d_fn)(double kx, double ky, void *ctx),
    double kx, double ky, double dk, void *ctx)
{
    /* Get d-vector at 4 neighboring points for central differences */
    tp_pauli_vector d_xp = d_fn(kx + dk, ky, ctx);
    tp_pauli_vector d_xm = d_fn(kx - dk, ky, ctx);
    tp_pauli_vector d_yp = d_fn(kx, ky + dk, ctx);
    tp_pauli_vector d_ym = d_fn(kx, ky - dk, ctx);
    tp_pauli_vector d_00 = d_fn(kx, ky, ctx);

    /* Central-difference derivatives of d (not d_hat) */
    tp_pauli_vector dd_dkx, dd_dky;
    dd_dkx.d0 = (d_xp.d0 - d_xm.d0) / (2.0 * dk);
    dd_dkx.d1 = (d_xp.d1 - d_xm.d1) / (2.0 * dk);
    dd_dkx.d2 = (d_xp.d2 - d_xm.d2) / (2.0 * dk);
    dd_dkx.d3 = (d_xp.d3 - d_xm.d3) / (2.0 * dk);

    dd_dky.d0 = (d_yp.d0 - d_ym.d0) / (2.0 * dk);
    dd_dky.d1 = (d_yp.d1 - d_ym.d1) / (2.0 * dk);
    dd_dky.d2 = (d_yp.d2 - d_ym.d2) / (2.0 * dk);
    dd_dky.d3 = (d_yp.d3 - d_ym.d3) / (2.0 * dk);

    /* d_hat = d/|d|. Omega = d_hat . (partial_x d_hat x partial_y d_hat)
     *   = d . (partial_x d x partial_y d) / |d|^3
     *
     * The cross product of the spatial parts:
     * (dd_dkx x dd_dky)_1 = dd_dkx.d2 * dd_dky.d3 - dd_dkx.d3 * dd_dky.d2
     * (dd_dkx x dd_dky)_2 = dd_dkx.d3 * dd_dky.d1 - dd_dkx.d1 * dd_dky.d3
     * (dd_dkx x dd_dky)_3 = dd_dkx.d1 * dd_dky.d2 - dd_dkx.d2 * dd_dky.d1
     */
    double cross1 = dd_dkx.d2 * dd_dky.d3 - dd_dkx.d3 * dd_dky.d2;
    double cross2 = dd_dkx.d3 * dd_dky.d1 - dd_dkx.d1 * dd_dky.d3;
    double cross3 = dd_dkx.d1 * dd_dky.d2 - dd_dkx.d2 * dd_dky.d1;

    /* d . cross = d1*cross1 + d2*cross2 + d3*cross3 */
    double triple_product = d_00.d1 * cross1 + d_00.d2 * cross2 + d_00.d3 * cross3;

    double norm3 = tp_pauli_norm(&d_00);
    norm3 = norm3 * norm3 * norm3; /* |d|^3 */

    if (norm3 < 1e-15) return 0.0; /* gap closing */

    return triple_product / norm3;
}

/* =========================================================================
 * Hall Conductance (L6: Integer Quantum Hall Effect)
 * ========================================================================= */

/**
 * tp_hall_conductance — TKNN formula in natural units.
 *
 * sigma_xy = C * e^2/h = C / RK
 * where RK = h/e^2 = 25812.8074593045... Ohm (von Klitzing constant)
 *
 * The quantization of Hall conductance in units of e^2/h is exact
 * (the fractional accuracy is better than 10^{-8}). This is the
 * most precisely measured quantization in condensed matter physics
 * and is now used as the standard of resistance.
 */
double tp_hall_conductance(int C)
{
    return (double)C;
}

double tp_hall_conductance_si(int C)
{
    return (double)C / TP_RK;
}

/* =========================================================================
 * Valley Chern Number (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_valley_chern_number — valley-resolved Chern number.
 *
 * In honeycomb lattice systems with broken inversion symmetry (e.g.,
 * gapped graphene, TMDs), the Chern number of each valley K/K' can
 * be ±1/2. The total Chern number C = C_K + C_K' = 0 (TRS preserved),
 * but the valley Chern number C_V = C_K - C_K' = ±1 quantizes the
 * valley Hall effect.
 *
 * We compute the Chern number restricted to a circular region of
 * radius R around the valley center k0 = (k0x, k0y) in the BZ.
 *
 * This requires integrating the Berry curvature only over k-points
 * satisfying |k - k0| < R. The contribution is a half-integer when
 * R encompasses exactly one Dirac point.
 *
 * Reference: Xiao, Yao, Niu, PRL 99, 236809 (2007)
 */
double tp_valley_chern_number(const tp_bz_mesh_2d *mesh,
                               tp_herm_2x2 (*H_fn)(double kx, double ky,
                                                    void *ctx),
                               double k0x, double k0y, double radius,
                               void *ctx)
{
    if (!mesh || !H_fn) return 0.0;
    size_t Nx = mesh->Nx, Ny = mesh->Ny;

    /* Compute Berry curvature on each plaquette and sum only inside valley */
    size_t Nxp = Nx + 1, Nyp = Ny + 1;
    tp_complex_2vec *states = malloc(Nxp * Nyp * sizeof(tp_complex_2vec));
    if (!states) return 0.0;

    /* Get all states */
    for (size_t i = 0; i < Nxp; i++) {
        double kx = (i < Nx) ? mesh->kx[i] : mesh->kx[0];
        for (size_t j = 0; j < Nyp; j++) {
            double ky = (j < Ny) ? mesh->ky[j] : mesh->ky[0];
            tp_herm_2x2 H = H_fn(kx, ky, ctx);
            double ev;
            tp_herm_2x2_eigensystem(&H, &ev, NULL,
                                     &states[i + j * Nxp], NULL);
        }
    }

    double total_flux = 0.0;
    for (size_t j = 0; j < Ny - 1; j++) {
        for (size_t i = 0; i < Nx - 1; i++) {
            /* Check if this plaquette center is within valley radius */
            double kx_ctr = 0.5 * (mesh->kx[i] + mesh->kx[i+1]);
            double ky_ctr = 0.5 * (mesh->ky[j] + mesh->ky[j+1]);
            double dx = kx_ctr - k0x;
            double dy = ky_ctr - k0y;
            if (dx*dx + dy*dy > radius*radius) continue;

            /* Compute link variables on the fly */
            /* U_x(i,j) */
            tp_complex_2vec s00 = states[i + j * Nxp];
            tp_complex_2vec s10 = states[(i+1) + j * Nxp];
            tp_complex_2vec s01 = states[i + (j+1) * Nxp];
            tp_complex_2vec s11 = states[(i+1) + (j+1) * Nxp];

            double complex Ux00 = conj(s00.c0)*s10.c0 + conj(s00.c1)*s10.c1;
            double complex Uy10 = conj(s10.c0)*s11.c0 + conj(s10.c1)*s11.c1;
            double complex Ux01 = conj(s01.c0)*s11.c0 + conj(s01.c1)*s11.c1;
            double complex Uy00 = conj(s00.c0)*s01.c0 + conj(s00.c1)*s01.c1;

            double axx = cabs(Ux00), ay10 = cabs(Uy10);
            double ax01 = cabs(Ux01), ay00 = cabs(Uy00);
            if (axx < 1e-15) axx = 1e-15;
            if (ay10 < 1e-15) ay10 = 1e-15;
            if (ax01 < 1e-15) ax01 = 1e-15;
            if (ay00 < 1e-15) ay00 = 1e-15;

            double complex plaq = (Ux00/axx) * (Uy10/ay10)
                                * conj(Ux01/ax01) * conj(Uy00/ay00);
            total_flux += carg(plaq);
        }
    }

    free(states);
    return -total_flux / TP_2PI;
}
