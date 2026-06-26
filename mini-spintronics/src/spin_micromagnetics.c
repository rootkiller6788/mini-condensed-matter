/**
 * @file spin_micromagnetics.c
 * @brief 3D micromagnetic simulation framework
 *
 * Implements 3D magnetization grid, effective field computation,
 * energy diagnostics, and energy density mapping for full
 * micromagnetic simulations.
 *
 * Knowledge coverage: L1 3D grid, L2 effective fields,
 *   L4 Brown's micromagnetics, L5 energy computation,
 *   L7 device simulation framework
 */

#include "spin_micromagnetics.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

/* =================================================================
 * L1: 3D Micromagnetic Grid
 * ================================================================ */

MicromagneticGrid3D *mm_grid3d_alloc(int Nx, int Ny, int Nz,
    double dx, double dy, double dz, double Ms) {
    MicromagneticGrid3D *grid = (MicromagneticGrid3D *)malloc(
        sizeof(MicromagneticGrid3D));
    if (!grid) return NULL;

    grid->Nx = Nx; grid->Ny = Ny; grid->Nz = Nz;
    grid->dx = dx; grid->dy = dy; grid->dz = dz;
    grid->Ms = Ms;

    /* Allocate 3D array: m[Nx][Ny][Nz] */
    grid->m = (Spin3 ***)malloc(Nx * sizeof(Spin3 **));
    grid->Ku = (double **)malloc(Nx * sizeof(double *));
    grid->easy_axis = (Spin3 **)malloc(Nx * sizeof(Spin3 *));

    for (int i = 0; i < Nx; i++) {
        grid->m[i] = (Spin3 **)malloc(Ny * sizeof(Spin3 *));
        grid->Ku[i] = (double *)malloc(Ny * sizeof(double));
        grid->easy_axis[i] = (Spin3 *)malloc(Ny * sizeof(Spin3));
        for (int j = 0; j < Ny; j++) {
            grid->m[i][j] = (Spin3 *)malloc(Nz * sizeof(Spin3));
            for (int k = 0; k < Nz; k++) {
                grid->m[i][j][k] = spin3_make(0.0, 0.0, 1.0);
            }
            grid->Ku[i][j] = 0.0;
            grid->easy_axis[i][j] = spin3_make(0.0, 0.0, 1.0);
        }
    }
    return grid;
}

void mm_grid3d_free(MicromagneticGrid3D *grid) {
    if (!grid) return;
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            free(grid->m[i][j]);
        }
        free(grid->m[i]);
        free(grid->Ku[i]);
        free(grid->easy_axis[i]);
    }
    free(grid->m);
    free(grid->Ku);
    free(grid->easy_axis);
    free(grid);
}

void mm_grid3d_set_uniform(MicromagneticGrid3D *grid, Spin3 m0) {
    Spin3 m = spin3_normalize(m0);
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                grid->m[i][j][k] = m;
            }
        }
    }
}

void mm_grid3d_set_random(MicromagneticGrid3D *grid, unsigned int seed) {
    /* Initialize magnetization with random directions.
     * Uses a simple LCG for reproducibility.
     */
    unsigned int state = seed;
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                /* Generate three quasi-random numbers */
                state = state * 1103515245 + 12345;
                double u1 = (double)(state & 0x7FFFFFFF) / 0x7FFFFFFF;
                state = state * 1103515245 + 12345;
                double u2 = (double)(state & 0x7FFFFFFF) / 0x7FFFFFFF;
                state = state * 1103515245 + 12345;
                double u3 = (double)(state & 0x7FFFFFFF) / 0x7FFFFFFF;

                /* Box-Muller for two Gaussian random numbers */
                double r = sqrt(-2.0 * log(u1 + 1e-30));
                double theta_rand = 2.0 * M_PI * u2;
                double g1 = r * cos(theta_rand);
                double g2 = r * sin(theta_rand);

                /* Random unit vector from 3 Gaussians */
                Spin3 v = spin3_make(g1, g2, u3 - 0.5);
                grid->m[i][j][k] = spin3_normalize(v);
            }
        }
    }
}

double mm_grid3d_average_mz(MicromagneticGrid3D *grid) {
    double sum = 0.0;
    int N = grid->Nx * grid->Ny * grid->Nz;
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                sum += grid->m[i][j][k].z;
            }
        }
    }
    return sum / (double)N;
}

/* =================================================================
 * L2/L4: Effective Field Computation
 * ================================================================ */

void mm_compute_exchange_field(MicromagneticGrid3D *grid,
    double A_ex, Spin3 ***H_ex) {
    /* Exchange field: H_ex = (2*A_ex/(mu0*Ms)) * Laplacian(m)
     *
     * Uses the 6-neighbor (7-point) stencil for the Laplacian.
     */
    double prefactor = 2.0 * A_ex / (MU_0 * grid->Ms);

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                Spin3 laplacian = spin3_make(0.0, 0.0, 0.0);
                Spin3 m_center = grid->m[i][j][k];

                /* +x neighbor */
                if (i + 1 < grid->Nx) {
                    Spin3 diff = spin3_sub(grid->m[i+1][j][k], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }
                /* -x neighbor */
                if (i - 1 >= 0) {
                    Spin3 diff = spin3_sub(grid->m[i-1][j][k], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }
                /* +y neighbor */
                if (j + 1 < grid->Ny) {
                    Spin3 diff = spin3_sub(grid->m[i][j+1][k], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }
                /* -y neighbor */
                if (j - 1 >= 0) {
                    Spin3 diff = spin3_sub(grid->m[i][j-1][k], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }
                /* +z neighbor */
                if (k + 1 < grid->Nz) {
                    Spin3 diff = spin3_sub(grid->m[i][j][k+1], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }
                /* -z neighbor */
                if (k - 1 >= 0) {
                    Spin3 diff = spin3_sub(grid->m[i][j][k-1], m_center);
                    laplacian = spin3_add(laplacian, diff);
                }

                /* Normalize by dx^2 (assuming cubic cells) */
                double inv_dx2 = 1.0 / (grid->dx * grid->dx);
                H_ex[i][j][k] = spin3_scale(prefactor * inv_dx2, laplacian);
            }
        }
    }
}

void mm_compute_anisotropy_field(MicromagneticGrid3D *grid, Spin3 ***H_ani) {
    /* Uniaxial anisotropy field:
     * H_ani = (2*Ku/(mu0*Ms)) * (m · e) * e
     */
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                double Ku_ijk = grid->Ku[i][j];
                if (fabs(Ku_ijk) < 1e-30) {
                    H_ani[i][j][k] = spin3_make(0.0, 0.0, 0.0);
                    continue;
                }
                Spin3 e = grid->easy_axis[i][j];
                Spin3 m = grid->m[i][j][k];
                double proj = spin3_dot(m, e);
                double prefactor = 2.0 * Ku_ijk / (MU_0 * grid->Ms);
                H_ani[i][j][k] = spin3_scale(prefactor * proj, e);
            }
        }
    }
}

void mm_compute_zeeman_field(MicromagneticGrid3D *grid, Spin3 H_ext,
    Spin3 ***H_zee) {
    /* The Zeeman field is uniform: H_zee = H_ext at all cells. */
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                H_zee[i][j][k] = H_ext;
            }
        }
    }
}

void mm_compute_dmi_field(MicromagneticGrid3D *grid, double D,
    int z_interface, Spin3 ***H_dmi) {
    /* Interfacial DMI effective field at a specific z-plane.
     *
     * Only computed for cells at z = z_interface.
     * For other cells, H_dmi = 0.
     */

    double prefactor = D / (MU_0 * grid->Ms * grid->dx);

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                if (k != z_interface) {
                    H_dmi[i][j][k] = spin3_make(0.0, 0.0, 0.0);
                    continue;
                }

                /* Use neighbors in the same z-plane for DMI field */
                Spin3 m_center = grid->m[i][j][k];
                Spin3 m_xp = (i+1 < grid->Nx) ? grid->m[i+1][j][k] : m_center;
                Spin3 m_xn = (i-1 >= 0) ? grid->m[i-1][j][k] : m_center;
                Spin3 m_yp = (j+1 < grid->Ny) ? grid->m[i][j+1][k] : m_center;
                Spin3 m_yn = (j-1 >= 0) ? grid->m[i][j-1][k] : m_center;

                /* x-gradient of m_z */
                double dmz_dx = (m_xp.z - m_xn.z) / (2.0 * grid->dx);
                /* y-gradient of m_z */
                double dmz_dy = (m_yp.z - m_yn.z) / (2.0 * grid->dy);

                Spin3 H;
                H.x =  prefactor * dmz_dy;
                H.y = -prefactor * dmz_dx;
                H.z =  0.0;

                H_dmi[i][j][k] = H;
            }
        }
    }
}

void mm_assemble_effective_field(MicromagneticGrid3D *grid,
    Spin3 ***H_ex, Spin3 ***H_ani, Spin3 ***H_zee,
    Spin3 ***H_dmi, Spin3 ***H_total) {
    /* H_total = H_ex + H_ani + H_zee + H_dmi */
    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                Spin3 H = spin3_make(0.0, 0.0, 0.0);
                H = spin3_add(H, H_ex[i][j][k]);
                H = spin3_add(H, H_ani[i][j][k]);
                H = spin3_add(H, H_zee[i][j][k]);
                if (H_dmi) {
                    H = spin3_add(H, H_dmi[i][j][k]);
                }
                H_total[i][j][k] = H;
            }
        }
    }
}

/* =================================================================
 * L5: Total Energy Computation
 * ================================================================ */

double mm_exchange_energy(MicromagneticGrid3D *grid, double A_ex) {
    /* Exchange energy of the 3D grid using finite differences.
     * E_ex = A_ex * sum |grad m|^2 * dV
     */
    double energy = 0.0;
    double dV = grid->dx * grid->dy * grid->dz;

    for (int i = 0; i < grid->Nx - 1; i++) {
        for (int j = 0; j < grid->Ny - 1; j++) {
            for (int k = 0; k < grid->Nz - 1; k++) {
                Spin3 dmx = spin3_sub(grid->m[i+1][j][k], grid->m[i][j][k]);
                Spin3 dmy = spin3_sub(grid->m[i][j+1][k], grid->m[i][j][k]);
                Spin3 dmz = spin3_sub(grid->m[i][j][k+1], grid->m[i][j][k]);

                double grad_sq = spin3_dot(dmx, dmx) / (grid->dx * grid->dx)
                               + spin3_dot(dmy, dmy) / (grid->dy * grid->dy)
                               + spin3_dot(dmz, dmz) / (grid->dz * grid->dz);

                energy += A_ex * grad_sq * dV;
            }
        }
    }
    return energy;
}

double mm_anisotropy_energy(MicromagneticGrid3D *grid) {
    double energy = 0.0;
    double dV = grid->dx * grid->dy * grid->dz;

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                double Ku_ijk = grid->Ku[i][j];
                if (fabs(Ku_ijk) < 1e-30) continue;
                Spin3 m = grid->m[i][j][k];
                Spin3 e = grid->easy_axis[i][j];
                double cos_th = spin3_dot(m, e);
                double sin_sq = 1.0 - cos_th * cos_th;
                if (sin_sq < 0.0) sin_sq = 0.0;
                energy += Ku_ijk * sin_sq * dV;
            }
        }
    }
    return energy;
}

double mm_zeeman_energy(MicromagneticGrid3D *grid, Spin3 H_ext) {
    double energy = 0.0;
    double dV = grid->dx * grid->dy * grid->dz;

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                energy -= MU_0 * grid->Ms * spin3_dot(grid->m[i][j][k], H_ext) * dV;
            }
        }
    }
    return energy;
}

double mm_dmi_energy(MicromagneticGrid3D *grid, double D, int z_interface) {
    /* DMI energy for the interfacial layer at z = z_interface. */
    if (z_interface < 0 || z_interface >= grid->Nz) return 0.0;

    double energy = 0.0;
    double dA = grid->dx * grid->dy;
    int k = z_interface;

    for (int i = 1; i < grid->Nx - 1; i++) {
        for (int j = 1; j < grid->Ny - 1; j++) {
            Spin3 m = grid->m[i][j][k];

            double dmx_dx = (grid->m[i+1][j][k].x - grid->m[i-1][j][k].x)
                          / (2.0 * grid->dx);
            double dmy_dy = (grid->m[i][j+1][k].y - grid->m[i][j-1][k].y)
                          / (2.0 * grid->dy);
            double dmz_dx = (grid->m[i+1][j][k].z - grid->m[i-1][j][k].z)
                          / (2.0 * grid->dx);
            double dmz_dy = (grid->m[i][j+1][k].z - grid->m[i][j-1][k].z)
                          / (2.0 * grid->dy);

            double w_dmi = D * (m.z * (dmx_dx + dmy_dy)
                              - m.x * dmz_dx - m.y * dmz_dy);
            energy += w_dmi * dA;
        }
    }
    return energy;
}

double mm_total_energy(MicromagneticGrid3D *grid, double A_ex, double D,
    Spin3 H_ext) {
    double E_ex  = mm_exchange_energy(grid, A_ex);
    double E_ani = mm_anisotropy_energy(grid);
    double E_zee = mm_zeeman_energy(grid, H_ext);
    /* DMI energy at the bottom interface (k=0) */
    double E_dmi = (grid->Nz > 0) ? mm_dmi_energy(grid, D, 0) : 0.0;

    return E_ex + E_ani + E_zee + E_dmi;
}

/* =================================================================
 * L5/L7: Energy Density Map
 * ================================================================ */

void mm_energy_density_map(MicromagneticGrid3D *grid, double A_ex,
    Spin3 H_ext, double ***energy_density) {
    /* Compute local energy density at each cell.
     *
     * This is useful for visualizing energy hot-spots,
     * domain walls, and other micromagnetic features.
     */
    double inv_dx2 = 1.0 / (grid->dx * grid->dx);
    double inv_dy2 = 1.0 / (grid->dy * grid->dy);
    double inv_dz2 = 1.0 / (grid->dz * grid->dz);

    for (int i = 0; i < grid->Nx; i++) {
        for (int j = 0; j < grid->Ny; j++) {
            for (int k = 0; k < grid->Nz; k++) {
                Spin3 m = grid->m[i][j][k];
                double w = 0.0;

                /* Exchange energy density */
                if (i > 0 && i < grid->Nx-1
                    && j > 0 && j < grid->Ny-1
                    && k > 0 && k < grid->Nz-1) {
                    Spin3 dmx = spin3_sub(grid->m[i+1][j][k],
                                          grid->m[i-1][j][k]);
                    Spin3 dmy = spin3_sub(grid->m[i][j+1][k],
                                          grid->m[i][j-1][k]);
                    Spin3 dmz = spin3_sub(grid->m[i][j][k+1],
                                          grid->m[i][j][k-1]);
                    double grad_sq = (spin3_dot(dmx, dmx) * inv_dx2
                                    + spin3_dot(dmy, dmy) * inv_dy2
                                    + spin3_dot(dmz, dmz) * inv_dz2) / 4.0;
                    w += A_ex * grad_sq;
                }

                /* Anisotropy energy density */
                double Ku_ijk = grid->Ku[i][j];
                if (fabs(Ku_ijk) > 1e-30) {
                    Spin3 e = grid->easy_axis[i][j];
                    double cos_th = spin3_dot(m, e);
                    double sin_sq = 1.0 - cos_th * cos_th;
                    if (sin_sq < 0.0) sin_sq = 0.0;
                    w += Ku_ijk * sin_sq;
                }

                /* Zeeman energy density */
                w -= MU_0 * grid->Ms * spin3_dot(m, H_ext);

                energy_density[i][j][k] = w;
            }
        }
    }
}
