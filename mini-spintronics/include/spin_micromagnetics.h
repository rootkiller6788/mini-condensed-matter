/**
 * @file spin_micromagnetics.h
 * @brief Micromagnetic simulation framework — 3D grid, energy minimization
 *
 * Micromagnetics discretizes the magnetization field M(r) onto a
 * computational grid and evolves it according to the LLG equation.
 * This header defines the 3D grid, effective field computation,
 * and energy diagnostics needed for full micromagnetic simulations.
 *
 * Knowledge coverage:
 *   L1 — 3D magnetization grid, effective field components
 *   L2 — Micromagnetic energy functional
 *   L4 — Brown's equations, micromagnetics theory
 *   L5 — Energy minimization, effective field assembly
 *   L7 — STT-MRAM device simulation framework
 */

#ifndef SPIN_MICROMAGNETICS_H
#define SPIN_MICROMAGNETICS_H

#include "spin_core.h"
#include "spin_interactions.h"
#include "spin_dynamics.h"
#include "spin_transport.h"

/* === L1: 3D Micromagnetic Grid === */

/**
 * @brief 3D micromagnetic simulation mesh
 *
 * Discretizes a ferromagnet into Nx x Ny x Nz cells,
 * each holding a magnetization vector and material parameters.
 */
typedef struct {
    int    Nx, Ny, Nz;
    double dx, dy, dz;
    double Ms;
    Spin3  ***m;
    double **Ku;       /* per-cell uniaxial anisotropy */
    Spin3  **easy_axis; /* per-cell easy axis direction */
} MicromagneticGrid3D;

MicromagneticGrid3D *mm_grid3d_alloc(int Nx, int Ny, int Nz,
    double dx, double dy, double dz, double Ms);
void mm_grid3d_free(MicromagneticGrid3D *grid);
void mm_grid3d_set_uniform(MicromagneticGrid3D *grid, Spin3 m0);
void mm_grid3d_set_random(MicromagneticGrid3D *grid, unsigned int seed);
double mm_grid3d_average_mz(MicromagneticGrid3D *grid);

/* === L2/L4: Effective Field Computation === */

/**
 * @brief Compute the exchange field at all grid points
 *
 * Uses the 6-neighbor Laplacian stencil:
 *   H_ex[i] = (2*A_ex/(mu0*Ms*dx^2)) * sum_{nn} (m_nn - m_i)
 */
void mm_compute_exchange_field(MicromagneticGrid3D *grid,
    double A_ex, Spin3 ***H_ex);

/**
 * @brief Compute the uniaxial anisotropy field
 *   H_ani[i] = (2*Ku[i]/(mu0*Ms)) * (m_i · e_i) * e_i
 */
void mm_compute_anisotropy_field(MicromagneticGrid3D *grid, Spin3 ***H_ani);

/**
 * @brief Compute the Zeeman (external) field
 */
void mm_compute_zeeman_field(MicromagneticGrid3D *grid, Spin3 H_ext,
    Spin3 ***H_zee);

/**
 * @brief Compute the interfacial DMI effective field
 *
 * Only defined for cells in a given z-plane (the interface).
 */
void mm_compute_dmi_field(MicromagneticGrid3D *grid, double D,
    int z_interface, Spin3 ***H_dmi);

/**
 * @brief Assemble the total effective field
 *   H_total = H_ext + H_ex + H_ani + H_demag + H_DMI
 */
void mm_assemble_effective_field(MicromagneticGrid3D *grid,
    Spin3 ***H_ex, Spin3 ***H_ani, Spin3 ***H_zee,
    Spin3 ***H_dmi, Spin3 ***H_total);

/* === L5: Energy Computation === */

/**
 * @brief Total micromagnetic energy of the 3D grid
 *
 * E = E_ex + E_ani + E_Zeeman + E_demag (+ E_DMI)
 */
double mm_total_energy(MicromagneticGrid3D *grid, double A_ex, double D,
    Spin3 H_ext);

/**
 * @brief Exchange energy of the 3D grid
 */
double mm_exchange_energy(MicromagneticGrid3D *grid, double A_ex);

/**
 * @brief Anisotropy energy of the 3D grid
 */
double mm_anisotropy_energy(MicromagneticGrid3D *grid);

/**
 * @brief Zeeman energy of the 3D grid
 */
double mm_zeeman_energy(MicromagneticGrid3D *grid, Spin3 H_ext);

/**
 * @brief DMI energy of the 3D grid (interface layer at z)
 */
double mm_dmi_energy(MicromagneticGrid3D *grid, double D, int z_interface);

/* === L5/L7: Time Evolution and Diagnostics === */

/**
 * @brief Energy density at each cell (useful for diagnostics)
 *
 * @param grid  Simulation grid
 * @param A_ex  Exchange stiffness
 * @param H_ext External field
 * @param energy_density Output array [Nz][Ny][Nx]
 */
void mm_energy_density_map(MicromagneticGrid3D *grid, double A_ex,
    Spin3 H_ext, double ***energy_density);

#endif /* SPIN_MICROMAGNETICS_H */
