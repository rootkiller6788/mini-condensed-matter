/**
 * @file polymer_scaling.c
 * @brief Example: Polymer chain scaling laws across solvent qualities.
 *
 * Demonstrates how the radius of gyration scales with degree of polymerization
 * in good, theta, and poor solvent conditions. Includes overlap concentration
 * and blob size calculations for the semidilute regime (de Gennes scaling).
 *
 * Reference: de Gennes "Scaling Concepts in Polymer Physics" (1979)
 */
#include <stdio.h>
#include <math.h>
#include "softmatter_common.h"
#include "softmatter_polymer.h"

int main(void)
{
    printf("=== Polymer Scaling Laws ===\n\n");
    printf("Monomer size a = 0.5 nm\n");
    printf("Temperature T = 300 K\n\n");

    double a = 0.5e-9; /* 0.5 nm monomer */

    printf("%-8s %-8s %-16s %-16s %-16s\n",
           "N", "nu", "R_g (nm)", "c* (1/m^3)", "R_g/R_g_ideal");
    printf("---------------------------------------------------------------\n");

    int N_values[] = {10, 50, 100, 500, 1000, 5000};
    double nu_values[] = {0.588, 0.5, 0.333}; /* good, theta, poor */
    const char *solvent_names[] = {"Good", "Theta", "Poor"};

    for (int s = 0; s < 3; s++) {
        double nu = nu_values[s];
        printf("\n--- %s solvent (nu = %.3f) ---\n", solvent_names[s], nu);
        for (int i = 0; i < 6; i++) {
            int N = N_values[i];
            double Rg = sm_saw_radius_of_gyration(N, a, nu);
            double Rg_ideal = sm_saw_radius_of_gyration(N, a, 0.5);
            double c_star = sm_overlap_concentration(N, a, nu);
            printf("%-8d %-8.3f %-16.3f %-16.3e %-16.3f\n",
                   N, nu, Rg * 1e9, c_star, Rg / Rg_ideal);
        }
    }

    /* Semidilute regime: blob scaling */
    printf("\n=== Semidilute Blob Scaling (Good Solvent) ===\n\n");
    int N_semi = 1000;
    double Rg_semi = sm_saw_radius_of_gyration(N_semi, a, 0.588);
    double c_star_semi = sm_overlap_concentration(N_semi, a, 0.588);

    printf("N = %d, R_g = %.3f nm, c* = %.3e m^{-3}\n",
           N_semi, Rg_semi * 1e9, c_star_semi);
    printf("\n%12s %16s %16s %16s\n",
           "c/c*", "blob size (nm)", "g (mon/blob)", "xi/R_g");
    printf("------------------------------------------------------------\n");

    for (int i = 0; i <= 10; i++) {
        double factor = pow(10.0, (double)i * 0.5);
        double c = c_star_semi * factor;
        double xi = sm_blob_size(c, c_star_semi, Rg_semi, 0.588);
        double g = sm_monomers_per_blob(xi, a, 0.588);
        if (xi > 0 && g > 0)
            printf("%12.1f %16.3f %16.1f %16.4f\n",
                   factor, xi * 1e9, g, xi / Rg_semi);
    }

    /* Entropic elasticity demonstration */
    printf("\n=== Entropic Elasticity of a Single Chain ===\n\n");
    int N_ent = 100;
    double a_ent = 1.0e-9;
    double L_max = (double)N_ent * a_ent;
    printf("N = %d, Kuhn length a = 1.0 nm, L_max = %.1f nm\n",
           N_ent, L_max * 1e9);
    printf("\n%12s %16s %16s\n",
           "R/R_max", "Force (pN)", "F_energy (k_B T)");
    printf("-------------------------------------------\n");
    for (int i = 0; i <= 9; i++) {
        double frac = 0.1 * (double)i;
        double R = frac * (double)N_ent * a_ent;
        double force = sm_chain_entropic_force(R, N_ent, a_ent, 300.0);
        double F = sm_chain_stretch_free_energy(R, N_ent, a_ent, 300.0);
        printf("%12.2f %16.1f %16.2f\n",
               frac, force * 1e12, F / (SM_KB * 300.0));
    }

    return 0;
}
