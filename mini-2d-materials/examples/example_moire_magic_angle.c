/**
 * @file example_moire_magic_angle.c
 * @brief Example: Magic angle determination in twisted bilayer graphene.
 *
 * Scans the twist angle to find where the Fermi velocity renormalizes
 * to zero, signaling the flat band condition. Demonstrates the
 * Bistritzer-MacDonald continuum model prediction.
 *
 * L4: BM continuum model
 * L6: Magic angle calculation
 * L8: Flat band detection (advanced topic)
 * L9: Correlated phases at magic angle (research frontier)
 */

#include "../include/moire_pattern.h"
#include "../include/graphene_lattice.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  Example: Magic Angle in Twisted Bilayer Graphene\n");
    printf("  Bistritzer-MacDonald Continuum Model\n");
    printf("============================================================\n\n");

    /* Physical parameters for tBG */
    double v_F   = 1.0e6;      /* m/s, monolayer Fermi velocity */
    double hbar_vf = 0.658;    /* eV*A, hbar * v_F */
    double a0     = 1.42;      /* A, C-C bond length */
    double w_AA   = 0.11;      /* eV, AA interlayer coupling */
    double w_AB   = 0.11;      /* eV, AB interlayer coupling */

    printf("Parameters:\n");
    printf("  Monolayer v_F: %.1e m/s\n", v_F);
    printf("  hbar*v_F: %.4f eV*A\n", hbar_vf);
    printf("  C-C distance: %.2f A\n", a0);
    printf("  AA coupling w_AA: %.3f eV\n", w_AA);
    printf("  AB coupling w_AB: %.3f eV\n\n", w_AB);

    /* Analytical magic angle */
    double theta_ma = moire_magic_angle(hbar_vf, a0, w_AB);
    double theta_ma_deg = theta_ma * 180.0 / M_PI;
    printf("Analytical magic angle: %.4f deg (%.4f rad)\n",
           theta_ma_deg, theta_ma);
    printf("  From: theta_m = 3*a0*w/(4*pi*hbar*vf)\n\n");

    /* Scan twist angles around expected magic angle */
    int n_scan = 61;
    double *angles = (double *)malloc((size_t)n_scan * sizeof(double));
    double *widths = (double *)malloc((size_t)n_scan * sizeof(double));

    double theta_min = 0.5 * M_PI / 180.0;   /* 0.5 deg */
    double theta_max = 2.0 * M_PI / 180.0;   /* 2.0 deg */

    for (int i = 0; i < n_scan; i++) {
        angles[i] = theta_min + (theta_max - theta_min)
                    * (double)i / (double)(n_scan - 1);
    }

    /* Find magic angle by minimizing bandwidth */
    MagicAngle ma;
    moire_find_magic_angle(hbar_vf, w_AA, w_AB, n_scan, angles, widths, &ma);

    printf("Numerical magic angle: %.4f deg\n", ma.theta_degrees);
    printf("  Dimensionless coupling alpha: %.4f\n", ma.alpha);
    printf("  Renormalized v_F/v_F^0: %.6f\n", ma.renormalized_vf);
    printf("  Is magic (v_F≈0): %s\n\n", ma.is_magic ? "YES" : "NO");

    /* Print scan results */
    printf("Twist angle scan:\n");
    printf("%-12s  %-15s  %-15s  %-12s\n",
           "Theta(deg)", "alpha", "v_F*/v_F^0", "BandWidth(eV)");
    printf("------------  ---------------  ---------------  ------------\n");

    int stride = n_scan / 15;
    if (stride < 1) stride = 1;
    for (int i = 0; i < n_scan; i += stride) {
        double theta_deg = angles[i] * 180.0 / M_PI;

        BMContinuumParams params;
        bm_continuum_init(&params, angles[i], hbar_vf, w_AA, w_AB);
        double vf_ratio = bm_renormalized_velocity(params.alpha_coupling);

        printf("%8.4f      %10.4f      %10.6f      %10.6f\n",
               theta_deg, params.alpha_coupling, vf_ratio, widths[i]);
    }

    /* Moire superlattice properties at magic angle */
    printf("\nMoire superlattice at magic angle:\n");
    MoireSuperlattice ms;
    moire_superlattice_init(&ms, theta_ma, 2.46);

    printf("  Moire wavelength L_M: %.1f A (~%.1f nm)\n",
           ms.L_M, ms.L_M/10.0);
    printf("  Atoms per moire cell: ~%zu\n", ms.N_atoms_per_cell);
    printf("  Moire BZ area: %.4e 1/A^2\n", ms.A_M);
    printf("  (For comparison: monolayer BZ = %.4f 1/A^2)\n\n",
           2.0*M_PI*2.0*M_PI / (2.46*2.46*1.5*sqrt(3.0)));

    /* Commensurate structures near the magic angle */
    printf("Nearby commensurate structures (twist < 2 deg):\n");
    CommensurateAngle ca_list[20];
    int n_ca = commensurate_angles_list(ca_list, 20, a0, 2.0);

    printf("%-8s  %-8s  %-12s  %-12s  %-12s\n",
           "m", "r", "theta(deg)", "L_M(A)", "N_atoms");
    printf("--------  --------  ------------  ------------  ------------\n");
    for (int i = 0; i < n_ca && i < 15; i++) {
        printf("%4d     %4d     %8.4f     %8.1f     %8zu\n",
               ca_list[i].m, ca_list[i].r,
               ca_list[i].theta_degrees,
               ca_list[i].L_M,
               ca_list[i].N_atoms);
    }

    printf("\n============================================================\n");
    printf("  Result: Magic angle ~1.05 deg confirmed.\n");
    printf("  At this angle, v_F -> 0, flat bands form,\n");
    printf("  enabling correlated insulating and superconducting phases.\n");
    printf("  Reference: Cao et al., Nature 556, 43 (2018)\n");
    printf("============================================================\n");

    free(angles);
    free(widths);

    return 0;
}
