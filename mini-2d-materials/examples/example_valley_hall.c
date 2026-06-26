/**
 * @file example_valley_hall.c
 * @brief Example: Valley Hall effect in gapped graphene.
 *
 * Computes the valley Hall conductivity and valley polarization
 * under optical pumping, demonstrating valleytronic functionality.
 *
 * L6: Valley Hall effect in gapped graphene
 * L7: Valleytronics application — valley current generation
 * L8: Valley-selective optical control
 */

#include "../include/graphene_lattice.h"
#include "../include/berry_curvature.h"
#include "../include/valleytronics.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <complex.h>

int main(void)
{
    printf("============================================================\n");
    printf("  Example: Valley Hall Effect and Valleytronics\n");
    printf("  Gapped Graphene (BN substrate or TMD)\n");
    printf("============================================================\n\n");

    /* Parameters for gapped graphene on hBN */
    double gap = 0.05;         /* eV, sublattice gap from BN substrate */
    double mu  = 0.10;         /* eV, chemical potential (electron doped) */
    double E_x = 1e5;          /* V/m, in-plane electric field */

    printf("Device parameters:\n");
    printf("  Band gap Delta: %.3f eV (from BN substrate)\n", gap);
    printf("  Chemical potential mu: %.3f eV (n-type)\n", mu);
    printf("  Electric field E_x: %.1e V/m\n\n", E_x);

    /* Valley Hall conductivity */
    double sigma_K  = valley_hall_conductivity(gap, mu, +1);
    double sigma_Kp = valley_hall_conductivity(gap, mu, -1);

    printf("Valley Hall conductivity:\n");
    printf("  sigma_xy(K)  = %+.4f e^2/h\n", sigma_K);
    printf("  sigma_xy(K') = %+.4f e^2/h\n", sigma_Kp);
    printf("  Total charge Hall: %.4f e^2/h (cancels!)\n",
           sigma_K + sigma_Kp);
    printf("  Valley Hall: %.4f e^2/h (finite!)\n\n",
           sigma_K - sigma_Kp);

    /* Generated valley current */
    double j_v = valley_current_density(gap, mu, E_x);
    printf("Transverse valley current density:\n");
    printf("  j_v = %.4e A/m\n", j_v);
    printf("  Direction: y (transverse to E_x, x)\n\n");

    /* Optical valley polarization */
    printf("Optical valley initialization (circular polarization):\n");
    printf("%-12s  %-10s  %-6s  %-6s\n",
           "Photon(eV)", "Detuning", "sigma+", "sigma-");
    printf("------------  ----------  ------  ------\n");

    double photon_energies[] = {0.06, 0.08, 0.10, 0.15, 0.20};

    for (int i = 0; i < 5; i++) {
        double hw = photon_energies[i];
        double P_pos = valley_polarization_optical(hw, gap, +1);
        double P_neg = valley_polarization_optical(hw, gap, -1);
        printf("%8.3f      %+7.3f    %+.3f   %+.3f\n",
               hw, hw - gap, P_pos, P_neg);
    }

    /* Valley filter demonstration */
    printf("\nValley filter efficiency (gapped graphene constriction):\n");
    double W = 500.0;  /* A */
    double T_K  = 0.95;   /* transmission for K valley */
    double T_Kp = 0.05;   /* transmission for K' valley */
    double g_K, g_Kp;

    /* Using the inline valley filter efficiency logic */
    double hbar_vf = 0.658;
    double k_F = mu / hbar_vf;
    int N_modes = (int)(k_F * W / M_PI);
    if (N_modes < 1) N_modes = 1;
    g_K  = 2.0 * (double)N_modes * T_K;
    g_Kp = 2.0 * (double)N_modes * T_Kp;
    double eta = (g_K - g_Kp) / (g_K + g_Kp);

    printf("  Constriction width: %.1f A, N_modes: %d\n", W, N_modes);
    printf("  G_K  = %.2f e^2/h\n", g_K);
    printf("  G_K' = %.2f e^2/h\n", g_Kp);
    printf("  Valley filtering efficiency eta = %.4f\n", eta);

    printf("\n============================================================\n");
    printf("  Valley Hall effect enables:\n");
    printf("  - Valley-selective current generation\n");
    printf("  - Optical valley initialization (circular dichroism)\n");
    printf("  - Valley filters and valley FETs\n");
    printf("  Applications: valleytronic logic, quantum info\n");
    printf("============================================================\n");

    return 0;
}
