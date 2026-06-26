/**
 * @file spin_skyrmion.h
 * @brief Magnetic skyrmions — topology, energy, stability, dynamics
 *
 * Magnetic skyrmions are topologically protected spin textures in
 * chiral magnets with DMI. Characterized by topological charge Q,
 * particle-like properties, and current-driven motion.
 *
 * Knowledge coverage:
 *   L1 — Skyrmion topological charge Q, winding number
 *   L2 — Topological protection, skyrmion lattice
 *   L3 — Winding number, homotopy group pi_2(S^2) = Z
 *   L4 — Skyrmion energy functional (E_ex+E_DMI+E_ani+E_Zeeman)
 *   L6 — Neel/Bloch profiles, skyrmion stability phase diagram
 *   L8 — Thiele equation, skyrmion Hall effect
 */

#ifndef SPIN_SKYRMION_H
#define SPIN_SKYRMION_H

#include "spin_core.h"
#include "spin_interactions.h"

/* === L1/L3: 2D Magnetization Grid === */

typedef struct {
    int    Nx, Ny;
    double dx, dy;
    Spin3  **m;
} MagnetizationGrid2D;

MagnetizationGrid2D *mag_grid2d_alloc(int Nx, int Ny, double dx, double dy);
void mag_grid2d_free(MagnetizationGrid2D *grid);
void mag_grid2d_uniform(MagnetizationGrid2D *grid, Spin3 m0);
void mag_grid2d_copy(MagnetizationGrid2D *dst, MagnetizationGrid2D *src);

/* === L1: Topological Charge === */

double skyrmion_topological_charge(MagnetizationGrid2D *grid);
double skyrmion_plaquette_solid_angle(Spin3 v1, Spin3 v2, Spin3 v3, Spin3 v4);
double skyrmion_winding_number(MagnetizationGrid2D *grid,
    int x0, int y0, int radius);

/* === L4/L6: Skyrmion Energy and Stability === */

typedef struct {
    double A_ex, D, Ku;
    Spin3  easy_axis;
    double Ms, H_ext;
} SkyrmionParams;

double skyrmion_total_energy(MagnetizationGrid2D *grid, SkyrmionParams *params);
double skyrmion_exchange_energy(MagnetizationGrid2D *grid, double A_ex);
double skyrmion_dmi_energy(MagnetizationGrid2D *grid, double D);
double skyrmion_anisotropy_energy(MagnetizationGrid2D *grid,
    double Ku, Spin3 easy_axis);
double skyrmion_zeeman_energy(MagnetizationGrid2D *grid,
    double Ms, Spin3 H_ext);

/* === L6: Skyrmion Profiles === */

void   skyrmion_set_neel_profile(MagnetizationGrid2D *grid,
    double cx, double cy, double R, double w, int polarity);
void   skyrmion_set_bloch_profile(MagnetizationGrid2D *grid,
    double cx, double cy, double R, double w, int polarity);
double skyrmion_estimate_radius(SkyrmionParams *params);
double domain_wall_width(double A_ex, double Ku);
double domain_wall_energy_density(double A_ex, double Ku);

/* === L8: Skyrmion Dynamics === */

Spin3  skyrmion_thiele_velocity(double Q, double alpha, double beta,
    double J, double P, double Ms);
double skyrmion_hall_angle(double Q, double alpha);

#endif /* SPIN_SKYRMION_H */
