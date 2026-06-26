/**
 * berry_phase.c — Berry Phase and Berry Curvature Calculations
 *
 * Implements the geometric phase and curvature associated with the
 * U(1) Berry connection on the Bloch bundle.
 *
 * L1 Definitions:
 *   - Berry connection: A(k) = -i <u_k|nabla_k|u_k>
 *   - Berry curvature: F_xy(k) = partial_kx A_y - partial_ky A_x
 *   - Berry phase: gamma = oint_C A . dk
 *
 * L4 Fundamental Law (TKNN):
 *   sigma_xy = (e^2/h) * (1/2*pi) * Integral_BZ F_xy d^2k
 *
 * L5 Computational Methods:
 *   - Fukui-Hatsugai-Suzuki lattice gauge method
 *   - King-Smith-Vanderbilt polarization formula
 *   - Finite-difference Berry curvature
 *
 * References:
 *   Fukui, Hatsugai, Suzuki, JPSJ 74, 1674 (2005)
 *   King-Smith & Vanderbilt, PRB 47, 1651 (1993)
 *   Resta, RMP 66, 899 (1994)
 *   Xiao, Chang, Niu, RMP 82, 1959 (2010)
 */

#include "berry_phase.h"
#include <stdlib.h>
#include <math.h>

/* =========================================================================
 * Berry Connection (L1: Definition)
 * ========================================================================= */

/**
 * tp_berry_connection_1d — discrete Berry connection on 1D BZ.
 *
 * The Berry connection A_n(k) = -i <u_nk | partial_k | u_nk> is a
 * gauge-dependent quantity. It transforms as A(k) -> A(k) + partial_k alpha(k)
 * under the gauge transformation |u_k> -> e^{i*alpha(k)}|u_k>.
 *
 * Discrete formula using the "logarithm of overlap":
 *   A(k_i) = -Im[ log <u(k_i) | u(k_{i+1})> ] / Delta_k
 *
 * Here k_i is the midpoint between mesh points i and i+1.
 * The connection diverges at band degeneracies (gap closings).
 *
 * For N mesh points with periodic boundary conditions, the sum
 *   Sum_i A(k_i) * Delta_k = -Im[ Sum_i log <u_i | u_{i+1}> ]
 * equals the total Berry phase (mod 2*pi).
 *
 * NOTE: The gauge is fixed by the choice of eigenvector phase from the
 * solver. Different eigensolvers may give different A(k), but the
 * integrated Berry phase is gauge-invariant mod 2*pi.
 */
int tp_berry_connection_1d(const tp_bz_mesh_1d *mesh,
                            tp_complex_2vec (*vec_fn)(double k, void *ctx),
                            void *ctx,
                            double *A_out)
{
    if (!mesh || !vec_fn || !A_out || mesh->N < 2) return -1;

    size_t N = mesh->N;
    tp_complex_2vec *states = malloc(N * sizeof(tp_complex_2vec));
    if (!states) return -1;

    /* Get eigenstates at each k-point */
    for (size_t i = 0; i < N; i++) {
        states[i] = vec_fn(mesh->k[i], ctx);
    }

    /* Compute link variables U_i = <u_i | u_{i+1}>
     * A(k_i) = -Im(log(U_i)) / dk */
    for (size_t i = 0; i < N; i++) {
        size_t j = (i + 1) % N; /* periodic: next k-point */

        /* Overlap: <u_i | u_{i+1}> */
        double complex overlap = conj(states[i].c0) * states[j].c0
                               + conj(states[i].c1) * states[j].c1;

        /* U_i normalized: maintains gauge invariance of curvature */
        double abs_ov = cabs(overlap);
        if (abs_ov < 1e-15) {
            /* Degeneracy: gap closing, connection singular */
            A_out[i] = 0.0;
        } else {
            double phase = carg(overlap);
            A_out[i] = -phase / mesh->dk;
        }
    }

    free(states);
    return 0;
}

/* =========================================================================
 * Berry Phase (L1: Definition, L6: Canonical Problem)
 * ========================================================================= */

/**
 * tp_berry_phase_closed — Berry phase for a closed loop.
 *
 * The gauge-invariant Berry phase gamma = -Im log Prod_i <u(k_i)|u(k_{i+1})>.
 *
 * For a 1D band insulator, the Berry phase across the Brillouin zone
 * is the Zak phase. For inversion-symmetric insulators, gamma = 0 or pi
 * (mod 2*pi), providing a Z2 classification.
 *
 * Algorithm (King-Smith & Vanderbilt, 1993):
 *   1. Compute overlaps O_i = <u(k_i) | u(k_{i+1})>
 *   2. Compute product P = Prod_{i=0}^{N-1} O_i
 *   3. gamma = -Im[log(P)]
 *
 * The gauge-invariance follows from the cyclic property of the product.
 */
double tp_berry_phase_closed(const tp_bz_mesh_1d *mesh,
                              tp_complex_2vec (*vec_fn)(double k, void *ctx),
                              void *ctx)
{
    if (!mesh || !vec_fn || mesh->N < 2) return 0.0;

    size_t N = mesh->N;
    double complex product = 1.0;

    /* First, get all states */
    tp_complex_2vec *states = malloc(N * sizeof(tp_complex_2vec));
    if (!states) return 0.0;
    for (size_t i = 0; i < N; i++) {
        states[i] = vec_fn(mesh->k[i], ctx);
    }

    /* Compute product of overlaps */
    for (size_t i = 0; i < N; i++) {
        size_t j = (i + 1) % N;
        double complex overlap = conj(states[i].c0) * states[j].c0
                               + conj(states[i].c1) * states[j].c1;
        product *= overlap;
    }

    free(states);

    /* Berry phase = -Im[log(product)] = -arg(product) */
    double phase = -carg(product);
    return phase;
}

/* =========================================================================
 * Berry Curvature (L1: Definition)
 * ========================================================================= */

/**
 * tp_berry_curvature_2d — 2D Berry curvature via Fukui-Hatsugai-Suzuki.
 *
 * This is the definitive method for computing Berry curvature on a
 * discrete BZ mesh. The key insight is treating the overlap matrices
 * as U(1) link variables on the k-space lattice.
 *
 * For each plaquette with corners (k, k+dx, k+dx+dy, k+dy), the
 * Berry flux is:
 *   F_12(k) = -Im log[ U_1(k) * U_2(k+dx) * U_1^*(k+dy) * U_2^*(k) ]
 *
 * where U_mu(k) = <u(k) | u(k+dmu)> / |<u(k) | u(k+dmu)>|.
 *
 * This formula is exactly gauge-invariant and gives the total Chern
 * number as Sum F_12 / (2*pi), which is guaranteed to be an integer
 * for any mesh with a non-zero gap.
 *
 * Reference: Fukui, Hatsugai, Suzuki, JPSJ 74, 1674 (2005), Eq. (16)
 *
 * @param F_out  output: (Nx-1)*(Ny-1) array of Berry curvature values
 *               on plaquettes. F_out[i + j*(Nx-1)] for plaquette at (i,j).
 */
int tp_berry_curvature_2d(const tp_bz_mesh_2d *mesh,
                           tp_complex_2vec (*vec_fn)(double kx, double ky,
                                                      int band, void *ctx),
                           int band_idx,
                           void *ctx,
                           double *F_out)
{
    if (!mesh || !vec_fn || !F_out) return -1;
    size_t Nx = mesh->Nx, Ny = mesh->Ny;
    if (Nx < 3 || Ny < 3) return -1;

    /* Allocate state array: extra row/col for periodic wrapping */
    size_t Nxp = Nx + 1, Nyp = Ny + 1;
    tp_complex_2vec *states = malloc(Nxp * Nyp * sizeof(tp_complex_2vec));
    if (!states) return -1;

    /* Get states on a Nx+1 x Ny+1 grid (with periodic wrap) */
    for (size_t i = 0; i < Nxp; i++) {
        double kx = (i < Nx) ? mesh->kx[i] : mesh->kx[0]; /* wrap */
        for (size_t j = 0; j < Nyp; j++) {
            double ky = (j < Ny) ? mesh->ky[j] : mesh->ky[0]; /* wrap */
            states[i + j * Nxp] = vec_fn(kx, ky, band_idx, ctx);
        }
    }

    /* Compute link variables U_x and U_y */
    double complex *Ux = malloc(Nxp * Ny * sizeof(double complex));
    double complex *Uy = malloc(Nx * Nyp * sizeof(double complex));
    if (!Ux || !Uy) {
        free(states); free(Ux); free(Uy); return -1;
    }

    /* U_x(k_i, k_j) = <u(k_i, k_j) | u(k_{i+1}, k_j)> / |...| */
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

    /* U_y(k_i, k_j) = <u(k_i, k_j) | u(k_i, k_{j+1})> / |...| */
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

    /* Compute Berry curvature on each plaquette:
     * F(i,j) = -Im log[ Ux(i,j) * Uy(i+1,j) * conj(Ux(i,j+1)) * conj(Uy(i,j)) ] */
    for (size_t j = 0; j < Ny - 1; j++) {
        for (size_t i = 0; i < Nx - 1; i++) {
            double complex plaq = Ux[i + j * Nxp]
                                * Uy[(i+1) + j * Nx]
                                * conj(Ux[i + (j+1) * Nxp])
                                * conj(Uy[i + j * Nx]);
            F_out[i + j * (Nx - 1)] = -carg(plaq);
        }
    }

    free(Uy);
    free(Ux);
    free(states);
    return 0;
}

/**
 * tp_berry_curvature_at_k — Berry curvature at a single k-point.
 *
 * For a 2-band Hamiltonian with eigenvector |u_k> of the lower band,
 * the Berry curvature is:
 *   F_xy(k) = -2 Im <partial_kx u_k | partial_ky u_k>
 *
 * Using finite differences with step dk:
 *   partial_mu u_k ~ (u_{k+mu*dk} - u_{k-mu*dk}) / (2*dk)
 *
 * This gives:
 *   F_xy(k) = -Im[ <u_{k+dx} - u_{k-dx} | u_{k+dy} - u_{k-dy}> ] / (2*dk^2)
 *
 * For the 2-band case, we can use the d-vector formula more directly
 * (see tp_skyrme_density in chern_number.c).
 *
 * This function uses the eigenvector finite-difference approach, which
 * is generalizable to multi-band cases.
 */
double tp_berry_curvature_at_k(
    tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
    double kx, double ky, double dk, void *ctx)
{
    /* Get eigenvectors at the 4 neighboring points */
    tp_herm_2x2 H_pp = H_fn(kx + dk, ky + dk, ctx);
    tp_herm_2x2 H_pm = H_fn(kx + dk, ky - dk, ctx);
    tp_herm_2x2 H_mp = H_fn(kx - dk, ky + dk, ctx);
    tp_herm_2x2 H_mm = H_fn(kx - dk, ky - dk, ctx);
    tp_herm_2x2 H_00 = H_fn(kx, ky, ctx);

    /* Diagonalize each */
    tp_complex_2vec u_pp, u_pm, u_mp, u_mm, u_00;
    double ev;
    tp_herm_2x2_eigensystem(&H_pp, &ev, NULL, &u_pp, NULL);
    tp_herm_2x2_eigensystem(&H_pm, &ev, NULL, &u_pm, NULL);
    tp_herm_2x2_eigensystem(&H_mp, &ev, NULL, &u_mp, NULL);
    tp_herm_2x2_eigensystem(&H_mm, &ev, NULL, &u_mm, NULL);
    tp_herm_2x2_eigensystem(&H_00, &ev, NULL, &u_00, NULL);

    /* Finite-difference derivative in x: (u_{+dx} - u_{-dx})/(2*dk) */
    /* Fix the gauge: align phases with u_00 */
    double complex phase_px = conj(u_00.c0) * u_pp.c0 + conj(u_00.c1) * u_pp.c1;
    double complex phase_mx = conj(u_00.c0) * u_mp.c0 + conj(u_00.c1) * u_mp.c1;
    double complex phase_py = conj(u_00.c0) * u_pp.c0 + conj(u_00.c1) * u_pp.c1;
    double complex phase_my = conj(u_00.c0) * u_pm.c0 + conj(u_00.c1) * u_pm.c1;

    /* Check for gauge discontinuities: if phase < 0 for the same kx comparison... */
    (void)phase_px; (void)phase_mx; (void)phase_py; (void)phase_my;

    /* Use central difference on both axes with gauge-fixed states.
     * The phase alignment is done by the gauge-fixing below. */
    tp_herm_2x2 H_0p = H_fn(kx, ky + dk, ctx);
    tp_herm_2x2 H_0m = H_fn(kx, ky - dk, ctx);
    tp_herm_2x2 H_p0 = H_fn(kx + dk, ky, ctx);
    tp_herm_2x2 H_m0 = H_fn(kx - dk, ky, ctx);

    tp_complex_2vec u_0p, u_0m, u_p0, u_m0;
    tp_herm_2x2_eigensystem(&H_0p, &ev, NULL, &u_0p, NULL);
    tp_herm_2x2_eigensystem(&H_0m, &ev, NULL, &u_0m, NULL);
    tp_herm_2x2_eigensystem(&H_p0, &ev, NULL, &u_p0, NULL);
    tp_herm_2x2_eigensystem(&H_m0, &ev, NULL, &u_m0, NULL);

    /* Fix gauge: make sure <u_00|u_neighbor> is real and positive */
    {
        double complex ov, pc;
        /* fix gauge of u_p0 relative to u_00 */
        ov = conj(u_00.c0) * u_p0.c0 + conj(u_00.c1) * u_p0.c1;
        pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
        u_p0.c0 /= pc; u_p0.c1 /= pc;
        /* u_m0 */
        ov = conj(u_00.c0) * u_m0.c0 + conj(u_00.c1) * u_m0.c1;
        pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
        u_m0.c0 /= pc; u_m0.c1 /= pc;
        /* u_0p */
        ov = conj(u_00.c0) * u_0p.c0 + conj(u_00.c1) * u_0p.c1;
        pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
        u_0p.c0 /= pc; u_0p.c1 /= pc;
        /* u_0m */
        ov = conj(u_00.c0) * u_0m.c0 + conj(u_00.c1) * u_0m.c1;
        pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
        u_0m.c0 /= pc; u_0m.c1 /= pc;
    }

    /* Finite-difference derivatives (gauge-fixed) */
    tp_complex_2vec dx_u, dy_u;
    dx_u.c0 = (u_p0.c0 - u_m0.c0) / (2.0 * dk);
    dx_u.c1 = (u_p0.c1 - u_m0.c1) / (2.0 * dk);
    dy_u.c0 = (u_0p.c0 - u_0m.c0) / (2.0 * dk);
    dy_u.c1 = (u_0p.c1 - u_0m.c1) / (2.0 * dk);

    /* F_xy = -2 Im <dx_u | dy_u> */
    double complex inner = conj(dx_u.c0) * dy_u.c0 + conj(dx_u.c1) * dy_u.c1;
    return -2.0 * cimag(inner);
}

/* =========================================================================
 * Wilson Loop (L3: Holonomy, L8: Non-Abelian Berry Phase)
 * ========================================================================= */

/**
 * tp_wilson_loop_1d — hybrid Wannier charge centers.
 *
 * The Wilson loop along one momentum direction at fixed orthogonal
 * momentum encodes the Berry phase evolution, which determines the
 * Wannier center positions and hence the electronic polarization.
 *
 * For a 2-band system, we compute the Berry phase of the occupied
 * (lower) band along k_y at each k_x:
 *
 *   W(k_x) = -Im log Prod_{j=0}^{Ny-1} <u(k_x, k_{y,j}) | u(k_x, k_{y,j+1})>
 *
 * The winding of W(k_x) as k_x goes from -pi to pi equals the Chern number.
 *
 * Reference: Soluyanov & Vanderbilt, PRB 83, 235401 (2011)
 */
int tp_wilson_loop_1d(const tp_bz_mesh_2d *mesh,
                       tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                       void *ctx,
                       double *theta)
{
    if (!mesh || !H_fn || !theta) return -1;
    size_t Nx = mesh->Nx, Ny = mesh->Ny;
    if (Nx < 2 || Ny < 2) return -1;

    for (size_t ix = 0; ix < Nx; ix++) {
        double kx = mesh->kx[ix];

        /* Compute Berry phase along k_y at fixed k_x */
        double complex product = 1.0;
        for (size_t iy = 0; iy < Ny; iy++) {
            double ky_i = mesh->ky[iy];
            double ky_next = mesh->ky[(iy + 1) % Ny];

            tp_herm_2x2 Hi = H_fn(kx, ky_i, ctx);
            tp_herm_2x2 Hj = H_fn(kx, ky_next, ctx);

            tp_complex_2vec ui, uj;
            double ev;
            tp_herm_2x2_eigensystem(&Hi, &ev, NULL, &ui, NULL);
            tp_herm_2x2_eigensystem(&Hj, &ev, NULL, &uj, NULL);

            double complex overlap = conj(ui.c0) * uj.c0 + conj(ui.c1) * uj.c1;
            product *= overlap;
        }

        theta[ix] = -carg(product);
    }

    return 0;
}

/* =========================================================================
 * Zak Phase (L6: 1D Topological Invariant)
 * ========================================================================= */

/**
 * tp_zak_phase — Zak phase for a 1D band insulator.
 *
 * The Zak phase gamma = i * Integral_{-pi}^{pi} <u_k|partial_k|u_k> dk
 * is the 1D analog of the Berry phase across the full BZ.
 *
 * For an inversion-symmetric insulator with inversion centers at
 * positions tau, the Zak phase is quantized:
 *   gamma = pi * Sum_{occupied} xi_n(0) * xi_n(pi)
 * where xi_n(k) are the parity eigenvalues at TRIM.
 *
 * This quantization forms the basis for the Z2 classification of
 * 1D topological insulators (e.g., SSH model, polyacetylene).
 */
double tp_zak_phase(const tp_bz_mesh_1d *mesh,
                     tp_herm_2x2 (*H_fn)(double k, void *ctx),
                     void *ctx)
{
    if (!mesh || !H_fn || mesh->N < 2) return 0.0;

    size_t N = mesh->N;
    double complex product = 1.0;

    for (size_t i = 0; i < N; i++) {
        double ki = mesh->k[i];
        double kj = mesh->k[(i + 1) % N];

        tp_herm_2x2 Hi = H_fn(ki, ctx);
        tp_herm_2x2 Hj = H_fn(kj, ctx);

        tp_complex_2vec ui, uj;
        double ev;
        tp_herm_2x2_eigensystem(&Hi, &ev, NULL, &ui, NULL);
        tp_herm_2x2_eigensystem(&Hj, &ev, NULL, &uj, NULL);

        double complex overlap = conj(ui.c0) * uj.c0 + conj(ui.c1) * uj.c1;
        product *= overlap;
    }

    return -carg(product);
}

/* =========================================================================
 * Quantum Metric (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_quantum_metric — Fubini-Study metric on the Bloch bundle.
 *
 * The quantum geometric tensor:
 *   Q_{ij} = <partial_i u | (1 - |u><u|) | partial_j u>
 *
 * separates into symmetric (metric) and antisymmetric (curvature) parts:
 *   g_{ij} = Re[Q_{ij}] — quantum metric
 *   F_{ij} = -2 Im[Q_{ij}] — Berry curvature
 *
 * The quantum metric determines the spread of maximally localized
 * Wannier functions:
 *   Omega = <r^2> - <r>^2 = A_c * Integral d^2k Tr[g(k)]
 *
 * where A_c is the unit cell area. The minimal Wannier spread is
 * bounded by the Chern number via the relation:
 *   <r^2> - <r>^2 >= A_c * |C| / (2*pi)
 *
 * Reference: Marzari & Vanderbilt, PRB 56, 12847 (1997)
 *            Roy, PRB 90, 165139 (2014)
 */
void tp_quantum_metric(tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                        double kx, double ky, double dk,
                        double *g_xx, double *g_xy,
                        double *g_yx, double *g_yy,
                        void *ctx)
{
    /* Get the lower-band eigenvector at reference point and neighbors */
    tp_herm_2x2 H00 = H_fn(kx, ky, ctx);
    tp_herm_2x2 H_xp = H_fn(kx + dk, ky, ctx);
    tp_herm_2x2 H_xm = H_fn(kx - dk, ky, ctx);
    tp_herm_2x2 H_yp = H_fn(kx, ky + dk, ctx);
    tp_herm_2x2 H_ym = H_fn(kx, ky - dk, ctx);

    tp_complex_2vec u00, u_xp, u_xm, u_yp, u_ym;
    double ev;
    tp_herm_2x2_eigensystem(&H00, &ev, NULL, &u00, NULL);
    tp_herm_2x2_eigensystem(&H_xp, &ev, NULL, &u_xp, NULL);
    tp_herm_2x2_eigensystem(&H_xm, &ev, NULL, &u_xm, NULL);
    tp_herm_2x2_eigensystem(&H_yp, &ev, NULL, &u_yp, NULL);
    tp_herm_2x2_eigensystem(&H_ym, &ev, NULL, &u_ym, NULL);

    /* Gauge-fix neighbors to u00 */
    double complex ov, pc;
    ov = conj(u00.c0) * u_xp.c0 + conj(u00.c1) * u_xp.c1;
    pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
    u_xp.c0 /= pc; u_xp.c1 /= pc;

    ov = conj(u00.c0) * u_xm.c0 + conj(u00.c1) * u_xm.c1;
    pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
    u_xm.c0 /= pc; u_xm.c1 /= pc;

    ov = conj(u00.c0) * u_yp.c0 + conj(u00.c1) * u_yp.c1;
    pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
    u_yp.c0 /= pc; u_yp.c1 /= pc;

    ov = conj(u00.c0) * u_ym.c0 + conj(u00.c1) * u_ym.c1;
    pc = (cabs(ov) > 1e-15) ? (ov / cabs(ov)) : 1.0;
    u_ym.c0 /= pc; u_ym.c1 /= pc;

    /* Central-difference derivatives */
    tp_complex_2vec dxu, dyu;
    dxu.c0 = (u_xp.c0 - u_xm.c0) / (2.0 * dk);
    dxu.c1 = (u_xp.c1 - u_xm.c1) / (2.0 * dk);
    dyu.c0 = (u_yp.c0 - u_ym.c0) / (2.0 * dk);
    dyu.c1 = (u_yp.c1 - u_ym.c1) / (2.0 * dk);

    /* Q_xx = <dx_u|dx_u> - <dx_u|u><u|dx_u> */
    double complex dx_dx = conj(dxu.c0) * dxu.c0 + conj(dxu.c1) * dxu.c1;
    double complex dx_u  = conj(dxu.c0) * u00.c0 + conj(dxu.c1) * u00.c1;
    double complex u_dx  = conj(u00.c0) * dxu.c0 + conj(u00.c1) * dxu.c1;
    double complex Q_xx = dx_dx - u_dx * dx_u; /* note: conj(u_dx) = dx_u */

    /* Q_yy */
    double complex dy_dy = conj(dyu.c0) * dyu.c0 + conj(dyu.c1) * dyu.c1;
    double complex u_dy  = conj(u00.c0) * dyu.c0 + conj(u00.c1) * dyu.c1;
    double complex dy_u  = conj(dyu.c0) * u00.c0 + conj(dyu.c1) * u00.c1;
    double complex Q_yy = dy_dy - u_dy * dy_u;

    /* Q_xy */
    double complex dx_dy = conj(dxu.c0) * dyu.c0 + conj(dxu.c1) * dyu.c1;
    double complex Q_xy = dx_dy - dx_u * u_dy;

    /* Q_yx = conj(Q_xy) for the geometric tensor */
    double complex Q_yx = conj(Q_xy);

    if (g_xx) *g_xx = creal(Q_xx);
    if (g_xy) *g_xy = creal(Q_xy);
    if (g_yx) *g_yx = creal(Q_yx);
    if (g_yy) *g_yy = creal(Q_yy);
}
