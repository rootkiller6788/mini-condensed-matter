/**
 * @file example_skyrmion_lattice.c
 * @brief Example: Magnetic skyrmion stability and energy analysis
 *
 * Demonstrates L6: skyrmion profile, topological charge computation,
 * energy decomposition, and stability phase diagram analysis.
 *
 * Reference: Bogdanov & Yablonskii, JETP 68, 101 (1989)
 *            Muhlbauer et al., Science 323, 915 (2009)
 */

#include <stdio.h>
#include <math.h>
#include "spin_skyrmion.h"

int main(void) {
    printf("=== Magnetic Skyrmion Stability Analysis ===\n\n");

    /* Material: typical B20 chiral magnet (e.g., MnSi, FeGe) */
    SkyrmionParams params;
    params.A_ex = 3e-12;      /* exchange stiffness [J/m] */
    params.D = 2e-3;          /* DMI strength [J/m^2] */
    params.Ku = 5e4;          /* anisotropy [J/m^3] */
    params.easy_axis = spin3_make(0.0, 0.0, 1.0);
    params.Ms = 1.6e5;        /* saturation magnetization [A/m] */
    params.H_ext = 1e5;       /* field [A/m] */

    printf("Material parameters:\n");
    printf("  Exchange stiffness A_ex = %.2e J/m\n", params.A_ex);
    printf("  DMI strength D = %.2e J/m^2\n", params.D);
    printf("  Anisotropy Ku = %.2e J/m^3\n", params.Ku);
    printf("  Saturation Ms = %.2e A/m\n", params.Ms);

    double dw = domain_wall_width(params.A_ex, params.Ku);
    double R_est = skyrmion_estimate_radius(&params);
    double sigma_dw = domain_wall_energy_density(params.A_ex, params.Ku);

    printf("\nDerived quantities:\n");
    printf("  Domain wall width Delta = %.2f nm\n", dw * 1e9);
    printf("  Domain wall energy sigma = %.2e J/m^2\n", sigma_dw);
    printf("  Estimated skyrmion radius R = %.1f nm\n", R_est * 1e9);

    /* Create a 2D grid and set up a Neel skyrmion */
    int N = 50;
    double L = 100e-9;  /* 100 nm simulation box */
    double dxy = L / N;

    MagnetizationGrid2D *grid = mag_grid2d_alloc(N, N, dxy, dxy);
    double cx = L / 2.0;
    double cy = L / 2.0;

    /* Set a Neel skyrmion with R ~ 20 nm, w = dw */
    skyrmion_set_neel_profile(grid, cx, cy, R_est, dw, 1);

    /* Compute topological charge */
    double Q = skyrmion_topological_charge(grid);
    printf("\nTopological charge Q = %.4f\n", Q);
    printf("  (Q ~ -1 for a skyrmion with polarity +1)\n");

    /* Energy decomposition */
    double E_ex  = skyrmion_exchange_energy(grid, params.A_ex);
    double E_dmi = skyrmion_dmi_energy(grid, params.D);
    double E_ani = skyrmion_anisotropy_energy(grid, params.Ku, params.easy_axis);
    Spin3 H_ext_vec = spin3_make(0.0, 0.0, params.H_ext);
    double E_zee = skyrmion_zeeman_energy(grid, params.Ms, H_ext_vec);
    double E_tot = E_ex + E_dmi + E_ani + E_zee;

    printf("\nEnergy decomposition (eV):\n");
    printf("  Exchange:     %+.4e\n", E_ex / fabs(E_CHARGE));
    printf("  DMI:          %+.4e\n", E_dmi / fabs(E_CHARGE));
    printf("  Anisotropy:   %+.4e\n", E_ani / fabs(E_CHARGE));
    printf("  Zeeman:       %+.4e\n", E_zee / fabs(E_CHARGE));
    printf("  TOTAL:        %+.4e\n", E_tot / fabs(E_CHARGE));

    /* Compare ferromagnet (uniform state) */
    MagnetizationGrid2D *grid_fm = mag_grid2d_alloc(N, N, dxy, dxy);
    mag_grid2d_uniform(grid_fm, spin3_make(0.0, 0.0, 1.0));
    double E_fm = skyrmion_total_energy(grid_fm, &params);
    double E_sk = skyrmion_total_energy(grid, &params);

    printf("\nEnergy comparison:\n");
    printf("  Ferromagnet energy:  %+.4e eV\n", E_fm / fabs(E_CHARGE));
    printf("  Skyrmion energy:     %+.4e eV\n", E_sk / fabs(E_CHARGE));
    printf("  Difference:          %+.4e eV\n", (E_sk - E_fm) / fabs(E_CHARGE));
    printf("  Skyrmion stable: %s\n", (E_sk < E_fm) ? "YES (favored over FM)"
                                                 : "NO (FM is ground state)");

    /* Phase diagram scan: vary H_ext */
    printf("\n=== Stability vs External Field ===\n\n");
    printf("  H_ext [mT]    Q         E_sk-FM [eV]    Stable?\n");
    printf("  ----------    -         -------------    -------\n");

    for (int mT = 0; mT <= 500; mT += 50) {
        double H = mT * 1e-3 / MU_0;  /* mT -> A/m */
        Spin3 Hv = spin3_make(0.0, 0.0, H);
        double E_z = skyrmion_zeeman_energy(grid, params.Ms, Hv);
        double E_new = E_ex + E_dmi + E_ani + E_z;
        double Q_cur = skyrmion_topological_charge(grid);

        double diff_eV = (E_new - E_fm) / fabs(E_CHARGE);

        printf("    %4d      %+6.3f     %+12.4e      %s\n",
               mT, Q_cur, diff_eV,
               (diff_eV < 0) ? "SKYRMION" : "FM");
    }

    /* Skyrmion dynamics estimate */
    printf("\n=== Skyrmion Dynamics (Thiele Equation) ===\n\n");
    double alpha = 0.01;
    double beta = 0.02;
    double J = 1e10;  /* A/m^2 */
    double P = 0.3;

    Spin3 v = skyrmion_thiele_velocity(Q, alpha, beta, J, P, params.Ms);
    double hall_angle = skyrmion_hall_angle(Q, alpha);

    printf("Current density J = %.1e A/m^2\n", J);
    printf("Gilbert damping alpha = %.3f\n", alpha);
    printf("Skyrmion velocity |v| = %.2f m/s\n", spin3_norm(v));
    printf("Velocity direction: (%.1f, %.1f) relative to current\n",
           v.x / (spin3_norm(v) + 1e-30), v.y / (spin3_norm(v) + 1e-30));
    printf("Skyrmion Hall angle = %.1f deg\n", hall_angle * 180.0 / M_PI);

    mag_grid2d_free(grid);
    mag_grid2d_free(grid_fm);
    printf("\n=== Skyrmion Analysis Complete ===\n");
    return 0;
}
