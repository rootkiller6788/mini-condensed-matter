/**
 * @file spin_skyrmion.c
 * @brief Implementation of magnetic skyrmion structures and topology
 *
 * Implements 2D magnetization grid operations, topological charge
 * computation, skyrmion energy calculations, Neel/Bloch profile
 * generation, and Thiele-equation dynamics.
 *
 * Theorem references:
 *   - Topological charge: Q = (1/4pi) integral m · (dm/dx x dm/dy) dxdy ∈ Z
 *   - Berg-Luscher plaquette solid angle method
 *   - Thiele equation: G x (v_s - v_d) + D(beta*v_s - alpha*v_d) = 0
 *
 * Knowledge coverage: L1 skyrmion charge Q, L2 topological protection,
 *   L3 homotopy pi_2(S^2), L4 skyrmion energy functional,
 *   L6 Neel/Bloch profiles, L8 Thiele dynamics/skyrmion Hall effect
 */

#include "spin_skyrmion.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

/* =================================================================
 * L1/L3: 2D Magnetization Grid Operations
 * ================================================================ */

MagnetizationGrid2D *mag_grid2d_alloc(int Nx, int Ny, double dx, double dy) {
    MagnetizationGrid2D *grid = (MagnetizationGrid2D *)malloc(sizeof(MagnetizationGrid2D));
    if (!grid) return NULL;

    grid->Nx = Nx;
    grid->Ny = Ny;
    grid->dx = dx;
    grid->dy = dy;

    /* Allocate 2D array: m[Nx][Ny] */
    grid->m = (Spin3 **)malloc(Nx * sizeof(Spin3 *));
    for (int i = 0; i < Nx; i++) {
        grid->m[i] = (Spin3 *)malloc(Ny * sizeof(Spin3));
        for (int j = 0; j < Ny; j++) {
            /* Initialize to +z (uniform ferromagnetic state) */
            grid->m[i][j] = spin3_make(0.0, 0.0, 1.0);
        }
    }
    return grid;
}

void mag_grid2d_free(MagnetizationGrid2D *grid) {
    if (!grid) return;
    for (int i = 0; i < grid->Nx; i++) {
        free(grid->m[i]);
    }
    free(grid->m);
    free(grid);
}

void mag_grid2d_uniform(MagnetizationGrid2D *grid, Spin3 m0) {
    Spin3 m = spin3_normalize(m0);
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            grid->m[i][j] = m;
        }
    }
}

void mag_grid2d_copy(MagnetizationGrid2D *dst, MagnetizationGrid2D *src) {
    if (!dst || !src) return;
    int nx = (dst->Nx < src->Nx) ? dst->Nx : src->Nx;
    int ny = (dst->Ny < src->Ny) ? dst->Ny : src->Ny;
    for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
            dst->m[i][j] = src->m[i][j];
        }
    }
}

/* =================================================================
 * L1: Topological Charge (Skyrmion Number)
 * ================================================================ */

double skyrmion_plaquette_solid_angle(Spin3 v1, Spin3 v2, Spin3 v3, Spin3 v4) {
    /* Compute the solid angle subtended by four unit vectors
     * at the corners of a spherical quadrilateral.
     *
     * Using the Berg-Luscher (1981) formula:
     *
     * The solid angle Omega of a spherical triangle with vertices
     * a, b, c (unit vectors) is:
     *   Omega = 2 * arctan( a·(b x c) / (1 + a·b + b·c + c·a) )
     *
     * For a quadrilateral, we split into two triangles:
     *   Omega = Omega(v1,v2,v3) + Omega(v1,v3,v4)
     *
     * Each Omega ∈ (-2pi, 2pi). The sum over all plaquettes
     * yields 4pi * Q, where Q ∈ Z.
     */

    /* Triangle 1: (v1, v2, v3) */
    double triple1 = spin3_dot(v1, spin3_cross(v2, v3));
    double denom1 = 1.0 + spin3_dot(v1, v2) + spin3_dot(v2, v3) + spin3_dot(v3, v1);
    double Omega1 = 2.0 * atan2(triple1, denom1);

    /* Triangle 2: (v1, v3, v4) */
    double triple2 = spin3_dot(v1, spin3_cross(v3, v4));
    double denom2 = 1.0 + spin3_dot(v1, v3) + spin3_dot(v3, v4) + spin3_dot(v4, v1);
    double Omega2 = 2.0 * atan2(triple2, denom2);

    return Omega1 + Omega2;
}

double skyrmion_topological_charge(MagnetizationGrid2D *grid) {
    /* Q = (1/4pi) * integral m · (dm/dx x dm/dy) dx dy
     *
     * Discretized using plaquette solid angles:
     * Q = (1/4pi) * sum_{i,j} Omega_{i,j}
     *
     * where Omega_{i,j} is the solid angle of the spherical
     * quadrilateral formed by (m_{i,j}, m_{i+1,j}, m_{i+1,j+1}, m_{i,j+1}).
     *
     * For a continuous, non-singular texture on an infinite plane
     * with m -> constant at infinity, Q is an integer.
     * Q = 0: topologically trivial (ferromagnet)
     * Q = +1: skyrmion (m wraps sphere once)
     * Q = -1: antiskyrmion (opposite chirality)
     */

    double Q = 0.0;

    for (int i = 0; i < grid->Nx - 1; i++) {
        for (int j = 0; j < grid->Ny - 1; j++) {
            Spin3 v1 = grid->m[i][j];
            Spin3 v2 = grid->m[i+1][j];
            Spin3 v3 = grid->m[i+1][j+1];
            Spin3 v4 = grid->m[i][j+1];

            Q += skyrmion_plaquette_solid_angle(v1, v2, v3, v4);
        }
    }

    return Q / (4.0 * M_PI);
}

double skyrmion_winding_number(MagnetizationGrid2D *grid,
                                int x0, int y0, int radius) {
    /* Compute the winding number along a circular loop.
     *
     * This is the 1D analog of the topological charge:
     *   w = (1/2pi) * integral dphi * (m x dm/dphi)_z
     *
     * For an xy-plane magnetization, the winding number
     * counts how many times the in-plane component rotates
     * as we go around the loop.
     *
     * w = +1: vortex
     * w = -1: antivortex
     * w = +1 with out-of-plane core: meron / half-skyrmion
     */

    int n_points = (int)(2.0 * M_PI * radius);
    if (n_points < 8) n_points = 8;
    if (n_points > 1000) n_points = 1000;

    double winding = 0.0;
    double prev_phi = 0.0;
    int first = 1;

    for (int k = 0; k < n_points; k++) {
        double phi = 2.0 * M_PI * k / n_points;
        int ix = (int)(x0 + radius * cos(phi) + 0.5);
        int iy = (int)(y0 + radius * sin(phi) + 0.5);

        /* Clamp to grid */
        if (ix < 0) ix = 0;
        if (ix >= grid->Nx) ix = grid->Nx - 1;
        if (iy < 0) iy = 0;
        if (iy >= grid->Ny) iy = grid->Ny - 1;

        Spin3 m = grid->m[ix][iy];
        /* Project to xy-plane and compute angle */
        double m_phi = atan2(m.y, m.x);

        if (!first) {
            double dphi = m_phi - prev_phi;
            /* Handle phase wrap */
            while (dphi > M_PI) dphi -= 2.0 * M_PI;
            while (dphi < -M_PI) dphi += 2.0 * M_PI;
            winding += dphi;
        }

        prev_phi = m_phi;
        first = 0;
    }

    return winding / (2.0 * M_PI);
}

/* =================================================================
 * L4/L6: Skyrmion Energy
 * ================================================================ */

double skyrmion_exchange_energy(MagnetizationGrid2D *grid, double A_ex) {
    /* Exchange energy on a 2D grid:
     *
     * E_ex = A_ex * sum_{i,j} [(dm/dx)^2 + (dm/dy)^2] * dx*dy
     *
     * Using forward differences at each cell.
     */
    double energy = 0.0;
    double dA = grid->dx * grid->dy;

    for (int i = 0; i < grid->Nx - 1; i++) {
        for (int j = 0; j < grid->Ny - 1; j++) {
            Spin3 dmx = spin3_sub(grid->m[i+1][j], grid->m[i][j]);
            Spin3 dmy = spin3_sub(grid->m[i][j+1], grid->m[i][j]);

            double grad_sq = spin3_dot(dmx, dmx) / (grid->dx * grid->dx)
                           + spin3_dot(dmy, dmy) / (grid->dy * grid->dy);

            energy += A_ex * grad_sq * dA;
        }
    }
    return energy;
}

double skyrmion_dmi_energy(MagnetizationGrid2D *grid, double D) {
    /* Interfacial DMI energy on a 2D grid:
     *
     * E_DMI = D * sum [m_z * div(m) - (m · grad) m_z] * dx*dy
     *
     * Discrete form (Néel-type interfacial DMI).
     */
    double energy = 0.0;
    double dA = grid->dx * grid->dy;

    for (int i = 1; i < grid->Nx - 1; i++) {
        for (int j = 1; j < grid->Ny - 1; j++) {
            Spin3 m = grid->m[i][j];

            /* Gradients using central differences */
            double dmx_dx = (grid->m[i+1][j].x - grid->m[i-1][j].x) / (2.0 * grid->dx);
            double dmy_dy = (grid->m[i][j+1].y - grid->m[i][j-1].y) / (2.0 * grid->dy);
            double dmz_dx = (grid->m[i+1][j].z - grid->m[i-1][j].z) / (2.0 * grid->dx);
            double dmz_dy = (grid->m[i][j+1].z - grid->m[i][j-1].z) / (2.0 * grid->dy);

            /* w_DMI = D * [m_z * (dmx/dx + dmy/dy) - m_x * dmz/dx - m_y * dmz/dy] */
            double w_dmi = D * (m.z * (dmx_dx + dmy_dy)
                               - m.x * dmz_dx
                               - m.y * dmz_dy);

            energy += w_dmi * dA;
        }
    }
    return energy;
}

double skyrmion_anisotropy_energy(MagnetizationGrid2D *grid,
                                   double Ku, Spin3 easy_axis) {
    /* Uniaxial anisotropy energy: E_ani = Ku * sum sin^2(theta) * dA */
    double energy = 0.0;
    double dA = grid->dx * grid->dy;

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            double cos_th = spin3_dot(grid->m[i][j], easy_axis);
            double sin_sq = 1.0 - cos_th * cos_th;
            if (sin_sq < 0.0) sin_sq = 0.0;
            energy += Ku * sin_sq * dA;
        }
    }
    return energy;
}

double skyrmion_zeeman_energy(MagnetizationGrid2D *grid,
                               double Ms, Spin3 H_ext) {
    /* Zeeman energy: E_Z = -mu0*Ms * sum m_i · H_ext * dA */
    double energy = 0.0;
    double dA = grid->dx * grid->dy;

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            energy -= MU_0 * Ms * spin3_dot(grid->m[i][j], H_ext) * dA;
        }
    }
    return energy;
}

double skyrmion_total_energy(MagnetizationGrid2D *grid, SkyrmionParams *params) {
    double E_ex  = skyrmion_exchange_energy(grid, params->A_ex);
    double E_dmi = skyrmion_dmi_energy(grid, params->D);
    double E_ani = skyrmion_anisotropy_energy(grid, params->Ku, params->easy_axis);
    Spin3 H_ext_vec = spin3_make(0.0, 0.0, params->H_ext);
    double E_zee = skyrmion_zeeman_energy(grid, params->Ms, H_ext_vec);

    return E_ex + E_dmi + E_ani + E_zee;
}

/* =================================================================
 * L6: Skyrmion Profiles
 * ================================================================ */

void skyrmion_set_neel_profile(MagnetizationGrid2D *grid,
                                double cx, double cy,
                                double R, double w, int polarity) {
    /* Set a Néel-type skyrmion profile on the grid.
     *
     * Néel skyrmion: the spins rotate in the radial plane
     * (like a hedgehog). The azimuthal angle phi equals the
     * polar angle of the position vector.
     *
     * m(r, phi) = (sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta))
     *
     * where phi = atan2(y, x) and
     * theta(r) is the radial profile.
     *
     * Radial profile (domain wall ansatz):
     *   theta(r) = 2 * arctan(sinh(R/w) / sinh(r/w))
     *
     * or simpler model:
     *   theta(r) = pi * (1 - r/R) for r < R, clamped to [0, pi]
     *
     * For r >> R: theta -> 0 (m points up = background)
     * For r = 0:  theta -> pi (m points down = skyrmion core)
     * Polarity = +1 means core points down (theta(0) ~ pi)
     * Polarity = -1 means core points up (theta(0) ~ 0)
     */

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            double x = i * grid->dx - cx;
            double y = j * grid->dy - cy;
            double r = sqrt(x * x + y * y);

            /* Radial profile theta(r) */
            double theta;
            if (w > 1e-30) {
                /* Domain wall ansatz */
                double sinh_Rw = sinh(R / w);
                double sinh_rw = sinh(r / w);
                if (sinh_rw < 1e-30) sinh_rw = 1e-30;
                theta = 2.0 * atan(sinh_Rw / sinh_rw);
            } else {
                /* Linear profile fallback */
                theta = M_PI * (1.0 - r / R);
                if (theta < 0.0) theta = 0.0;
                if (theta > M_PI) theta = M_PI;
            }

            if (polarity < 0) {
                theta = M_PI - theta;
            }

            double phi = atan2(y, x);

            /* Unit vector for a Neel skyrmion.
             * Neel: m_phi = phi (radial direction in x-y projection) */
            double sin_th = sin(theta);
            double cos_th = cos(theta);

            Spin3 m;
            m.x = sin_th * cos(phi);
            m.y = sin_th * sin(phi);
            m.z = cos_th;

            grid->m[i][j] = m;
        }
    }
}

void skyrmion_set_bloch_profile(MagnetizationGrid2D *grid,
                                 double cx, double cy,
                                 double R, double w, int polarity) {
    /* Set a Bloch-type skyrmion profile.
     *
     * Bloch skyrmion: the spins rotate tangentially around the core.
     * The azimuthal angle is phi + pi/2 (90-degree shift from Neel).
     *
     * m(r, phi) = (sin(theta)*cos(phi+pi/2), sin(theta)*sin(phi+pi/2), cos(theta))
     *           = (-sin(theta)*sin(phi), sin(theta)*cos(phi), cos(theta))
     */

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            double x = i * grid->dx - cx;
            double y = j * grid->dy - cy;
            double r = sqrt(x * x + y * y);

            double theta;
            if (w > 1e-30) {
                double sinh_Rw = sinh(R / w);
                double sinh_rw = sinh(r / w);
                if (sinh_rw < 1e-30) sinh_rw = 1e-30;
                theta = 2.0 * atan(sinh_Rw / sinh_rw);
            } else {
                theta = M_PI * (1.0 - r / R);
                if (theta < 0.0) theta = 0.0;
                if (theta > M_PI) theta = M_PI;
            }

            if (polarity < 0) {
                theta = M_PI - theta;
            }

            double phi = atan2(y, x);
            double sin_th = sin(theta);
            double cos_th = cos(theta);

            Spin3 m;
            /* Bloch: 90-degree shift */
            m.x = -sin_th * sin(phi);
            m.y =  sin_th * cos(phi);
            m.z = cos_th;

            grid->m[i][j] = m;
        }
    }
}

double skyrmion_estimate_radius(SkyrmionParams *params) {
    /* Estimate equilibrium skyrmion radius.
     *
     * The skyrmion size results from the competition between
     * exchange (favors large R) and DMI (favors small R):
     *
     * R_eq ~ pi * D * sqrt(A_ex / (2*Ku))
     *
     * More precisely, from energy minimization:
     *   R_eq ~ pi * D / (2 * sqrt(A_ex * Ku))
     *
     * Reference: Rohart & Thiaville, PRB 88, 184422 (2013)
     */

    if (params->Ku < 1e-30) {
        /* No anisotropy: skyrmion size limited by system size */
        return 1e-6;  /* 1 micron */
    }

    double Dw = domain_wall_width(params->A_ex, params->Ku);
    double R = M_PI * params->D / (2.0 * params->A_ex) * Dw * Dw;

    /* Typical skyrmion radius is 5-100 nm */
    if (R < 1e-9) R = 1e-9;
    if (R > 1e-6) R = 1e-6;

    return R;
}

double domain_wall_width(double A_ex, double Ku) {
    /* Bloch domain wall width parameter:
     *
     * Delta = sqrt(A_ex / Ku)
     *
     * This is the characteristic length scale over which
     * the magnetization rotates across a domain wall.
     *
     * Typical values: Fe ~ 40 nm, Co ~ 15 nm, Permalloy ~ 5 nm
     */
    if (Ku < 1e-30) return 1e-6;
    return sqrt(A_ex / Ku);
}

double domain_wall_energy_density(double A_ex, double Ku) {
    /* 180-degree Bloch domain wall energy per unit area:
     *
     * sigma_DW = 4 * sqrt(A_ex * Ku)
     *
     * This is the energy cost per unit area of a domain wall.
     * Reference: Kittel, Rev. Mod. Phys. 21, 541 (1949)
     */
    return 4.0 * sqrt(A_ex * Ku);
}

/* =================================================================
 * L8: Skyrmion Dynamics — Thiele Equation
 * ================================================================ */

Spin3 skyrmion_thiele_velocity(double Q, double alpha, double beta,
                                double J, double P, double Ms) {
    /* Thiele equation for current-driven skyrmion motion:
     *
     * G x (v_s - v) + D · (beta * v_s - alpha * v) = 0
     *
     * where G = (0, 0, 4*pi*Q) is the gyrocoupling vector,
     * D is the dissipation dyadic (~ identity for circular skyrmions),
     * v_s = (mu_B * P * J) / (e * Ms) is the spin drift velocity.
     *
     * Solving for velocity v:
     *
     * v_x = (beta/alpha * (alpha^2 + beta^2) * alpha * D * v_s_x
     *       + (beta - alpha) * G * v_s_y) / (alpha^2 * D^2 + G^2)
     *
     * Simplified for D ~ 1:
     *   v_x = v_s * (alpha*beta + Q^2) / (alpha^2 + Q^2)  [simplified]
     *
     * Reference: Thiele, PRL 30, 230 (1973)
     *           Sampaio et al., Nature Nano. 8, 839 (2013)
     */

    /* Gyrovector magnitude: G = 4*pi*Q (in units of 1/t) */
    double G = 4.0 * M_PI * Q;

    /* Spin drift velocity: v_s = (mu_B * P * J) / (e * Ms) */
    double v_s = MU_B * P * J / (fabs(E_CHARGE) * Ms);

    /* D ~ pi^2 for a circular skyrmion (approximate) */
    double D_diss = M_PI * M_PI;

    double denom = alpha * alpha * D_diss * D_diss + G * G;

    if (fabs(denom) < 1e-30) {
        return spin3_make(0.0, 0.0, 0.0);
    }

    /* Velocity components from Thiele equation:
     * v_x = v_s * D_diss * (alpha*beta*D_diss + G*(beta - alpha)*v_s_y/v_s)
     * Assuming v_s is along +x direction. */
    double vx = v_s * D_diss * (alpha * beta * D_diss) / denom;
    double vy = v_s * G * (beta - alpha) * D_diss / denom;

    return spin3_make(vx, vy, 0.0);
}

double skyrmion_hall_angle(double Q, double alpha) {
    /* Skyrmion Hall angle:
     *
     * tan(theta_SkH) = G / (alpha * D)
     *
     * For Q = 1, alpha = 0.1, D ~ pi^2:
     *   tan(theta_SkH) = 4*pi / (0.1 * pi^2) ~ 4/pi ~ 1.27
     *   theta_SkH ~ 52 degrees
     *
     * The skyrmion Hall effect causes skyrmions to move at an angle
     * relative to the driving current. This is a consequence of the
     * Magnus force from the non-zero topological charge.
     *
     * For alpha -> 0: theta_SkH -> 90 deg (pure transverse motion, like vortices)
     * For alpha -> inf: theta_SkH -> 0 deg (motion along current)
     */

    double G = 4.0 * M_PI * Q;
    double D = M_PI * M_PI;  /* dissipation dyadic for circular skyrmion */

    if (alpha < 1e-15) return M_PI / 2.0;
    return atan2(G, alpha * D);
}
