/**
 * @file membrane_vesicle.c
 * @brief Example: Membrane elasticity and vesicle mechanics.
 *
 * Demonstrates Helfrich bending energy for spheres, cylinders, and
 * vesicles. Computes undulation spectrum, tether forces, and
 * vesicle shape transitions (ADE model).
 *
 * Reference: Helfrich (1973), Seifert (1997), Boal (2012)
 */
#include <stdio.h>
#include <math.h>
#include "softmatter_common.h"
#include "softmatter_membrane.h"

int main(void)
{
    printf("=== Membrane & Vesicle Mechanics ===\n\n");

    /* DOPC lipid bilayer parameters */
    SMHelfrichParams hp;
    hp.kappa = 20.0 * SM_KB * 300.0; /* ~20 kT */
    hp.kappa_G = -0.8 * hp.kappa;     /* Gaussian modulus ~ -0.8*kappa */
    hp.c0 = 0.0;                       /* symmetric bilayer */
    hp.sigma = 0.0;                    /* zero tension initially */

    printf("Lipid bilayer bending rigidity:\n");
    printf("  kappa = %.1f kT = %.2e J\n", hp.kappa / (SM_KB * 300.0), hp.kappa);
    printf("  kappa_G = %.1f kT = %.2e J\n",
           hp.kappa_G / (SM_KB * 300.0), hp.kappa_G);
    printf("  c0 = %.2f /μm\n", hp.c0 * 1e6);

    /* Sphere energy */
    printf("\n=== Spherical Vesicle Energy ===\n\n");
    printf("%12s %16s %16s %16s\n",
           "R (μm)", "Area (μm^2)", "E_bend (kT)", "E_bend (J)");
    printf("----------------------------------------------------------\n");
    double kT = SM_KB * 300.0;
    for (double R = 0.1e-6; R <= 5.0e-6; R *= 1.5) {
        double E = sm_helfrich_energy_sphere(R, &hp);
        printf("%12.2f %16.2f %16.1f %16.2e\n",
               R * 1e6, sm_sphere_area(R) * 1e12, E / kT, E);
    }

    /* Cylinder (tubule) energy */
    printf("\n=== Membrane Tubule Energy ===\n\n");
    printf("%12s %16s %16s %16s\n",
           "R (nm)", "L (μm)", "E (kT)", "E (J)");
    printf("----------------------------------------------\n");
    double L_tube = 5.0e-6; /* 5 μm */
    for (double R = 5e-9; R <= 100e-9; R *= 2.0) {
        double E = sm_helfrich_energy_cylinder(R, L_tube, &hp);
        printf("%12.1f %16.1f %16.1f %16.2e\n",
               R * 1e9, L_tube * 1e6, E / kT, E);
    }

    /* Undulation spectrum */
    printf("\n=== Membrane Undulation Spectrum ===\n\n");
    double sigma_values[] = {0.0, 1e-6, 1e-4};
    const char *sigma_labels[] = {"zero tension", "low tension (1 μN/m)",
                                   "high tension (0.1 mN/m)"};
    double area = 1.0e-12; /* 1 μm^2 */

    for (int s = 0; s < 3; s++) {
        printf("\n%s:\n", sigma_labels[s]);
        printf("%12s %20s %20s %20s\n",
               "q (1/μm)", "<|h_q|^2> (m^4)", "amplitude (nm)", "kappa_eff/kappa");
        printf("----------------------------------------------------------------\n");
        for (int i = 0; i <= 8; i++) {
            double q = (2.0 + (double)i * 4.0) * 1e6;
            double amp = sm_membrane_undulation_amplitude(q, hp.kappa,
                              sigma_values[s], area, 300.0);
            double amp_nm = sqrt(amp) * 1e9;
            double keff = sm_membrane_effective_kappa(q, hp.kappa,
                               sigma_values[s]);
            printf("%12.1f %20.4e %20.2f %20.3f\n",
                   q * 1e-6, amp, amp_nm, keff / hp.kappa);
        }
    }

    /* Capillary length */
    printf("\n=== Capillary Length ===\n\n");
    for (int i = -6; i <= -2; i++) {
        double sigma = pow(10.0, (double)i);
        double xi = sm_membrane_capillary_length(hp.kappa, sigma);
        printf("sigma = %.0e N/m → xi = %.2f nm\n", sigma, xi * 1e9);
    }

    /* Vesicle shapes */
    printf("\n=== Vesicle Shape Classification ===\n\n");
    double R0 = 5.0e-6; /* 5 μm */
    double A = 4.0 * SM_PI * R0 * R0;

    for (double v = 0.5; v <= 1.0; v += 0.1) {
        double V = v * (4.0/3.0) * SM_PI * R0 * R0 * R0;
        double v_check = sm_vesicle_reduced_volume(V, A);
        SMVesicleGeometry geo = sm_vesicle_geometry(A, V);

        SMADEParams ade;
        ade.kappa = hp.kappa;
        ade.kappa_G = hp.kappa_G;
        ade.alpha = hp.kappa;
        ade.Delta_A0 = 0.0;
        ade.D = 4e-9;

        double E_obl, E_pro;
        sm_vesicle_ade_energy(v_check, 0.0, &ade, geo.equivalent_radius,
                              &E_obl, &E_pro);

        const char *shape;
        if (v_check > 0.95) shape = "sphere-like";
        else if (E_obl < E_pro) shape = "oblate (discocyte)";
        else shape = "prolate (stomatocyte)";

        printf("v = %.2f (V = %.1f fL) → %s (E_obl=%.0f kT, E_pro=%.0f kT)\n",
               v_check, V * 1e15, shape, E_obl / kT, E_pro / kT);
    }

    /* Tether forces */
    printf("\n=== Membrane Tether Forces ===\n\n");
    printf("%12s %16s %16s %16s\n",
           "sigma (N/m)", "R_tube (nm)", "f (pN)", "f/kT per μm");
    printf("--------------------------------------------------\n");
    for (int i = -7; i <= -3; i++) {
        double sigma = pow(10.0, (double)i);
        double R_tube = (sigma > 0) ? sqrt(hp.kappa / (2.0 * sigma)) : 50e-9;
        double f = sm_membrane_tether_force(R_tube, hp.kappa, sigma);
        printf("%12.0e %16.1f %16.1f %16.1f\n",
               sigma, R_tube * 1e9, f * 1e12, f / kT * 1e6);
    }

    return 0;
}
