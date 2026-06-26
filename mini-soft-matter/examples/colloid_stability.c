/**
 * @file colloid_stability.c
 * @brief Example: DLVO colloidal stability of charged nanoparticles.
 *
 * Computes the DLVO interaction energy profile between two identical
 * charged colloidal particles in electrolyte solution. Finds the
 * energy barrier that controls aggregation kinetics.
 *
 * Reference: Israelachvili "Intermolecular and Surface Forces" (2011)
 */
#include <stdio.h>
#include <math.h>
#include "softmatter_common.h"
#include "softmatter_colloid.h"

int main(void)
{
    printf("=== DLVO Colloidal Stability ===\n\n");

    /* Silica nanoparticles in water at pH 7 */
    SMDLVOParams params;
    params.p1.radius = 50e-9;           /* 50 nm radius */
    params.p1.surface_potential = -0.04; /* -40 mV zeta potential */
    params.p1.hamaker = SM_HAMAKER_SIO2_WATER;
    params.p2 = params.p1;              /* identical particles */
    params.elec.ion_concentration = 6.022e24; /* 0.01 M NaCl */
    params.elec.z = 1;
    params.elec.permittivity = 78.5;    /* water */
    params.T = 298.15;
    sm_electrolyte_update(&params.elec, params.T);

    double kappa_inv = params.elec.debye_length;
    printf("Particle radius: %.0f nm\n", params.p1.radius * 1e9);
    printf("Surface potential: %.0f mV\n", params.p1.surface_potential * 1e3);
    printf("Ionic strength: 0.01 M\n");
    printf("Debye length kappa^{-1}: %.2f nm\n", kappa_inv * 1e9);

    /* Energy vs separation */
    printf("\n%12s %16s %16s %16s %16s\n",
           "h (nm)", "V_vdw/kT", "V_edl/kT", "V_total/kT", "V_total (J)");
    printf("-------------------------------------------------------------------\n");

    double kT = SM_KB * params.T;
    double barrier = -1e100;
    double barrier_h = 0.0;

    for (int i = 0; i < 40; i++) {
        double h = (0.2 + (double)i * 1.0) * 1e-9; /* 0.2-40 nm */
        SMColloidInteraction inter = sm_dlvo_total(&params, h);
        if (inter.V_total > barrier) {
            barrier = inter.V_total;
            barrier_h = h;
        }
        printf("%12.1f %16.3f %16.3f %16.3f %16.3e\n",
               h * 1e9,
               inter.V_vdw / kT,
               inter.V_edl / kT,
               inter.V_total / kT,
               inter.V_total);
    }

    /* Energy barrier summary */
    double barrier_found = sm_dlvo_energy_barrier(&params);
    printf("\n--- Stability Analysis ---\n");
    printf("Energy barrier height: %.1f kT (%.2e J)\n",
           barrier_found / kT, barrier_found);
    printf("Barrier position: ~%.1f nm\n", barrier_h * 1e9);

    /* Aggregation kinetics */
    SMAggregationKinetics kin = sm_aggregation_kinetics(&params, 1e18, 8.9e-4);
    printf("Fast aggregation rate: %.2e m^3/s\n", kin.k_fast);
    printf("Stability ratio W: %.1f\n", kin.W);
    printf("Half-life of singlets: %.2f s\n", kin.t_half);

    /* Depletion interaction example */
    printf("\n=== Depletion Interaction ===\n\n");
    SMDepletionParams dp;
    dp.radius_big = 500e-9;     /* 500 nm colloid */
    dp.radius_small = 10e-9;    /* 10 nm polymer depletant */
    dp.n_depl = 1e23;           /* depletant number density */
    dp.T = 298.15;

    printf("Large particle: %.0f nm, depletant: %.0f nm\n",
           dp.radius_big * 1e9, dp.radius_small * 1e9);
    printf("Depletant concentration: %.1e m^{-3}\n", dp.n_depl);
    printf("\n%12s %16s %16s\n",
           "h (nm)", "V_dep (kT)", "V_dep (J)");
    printf("------------------------------------------\n");

    for (double h_nm = 0.0; h_nm < 25.0; h_nm += 2.0) {
        double h = h_nm * 1e-9;
        double V_dep = sm_depletion_energy(&dp, h);
        printf("%12.1f %16.3f %16.4e\n",
               h_nm, V_dep / kT, V_dep);
    }

    /* Hard sphere structure factor */
    printf("\n=== Hard Sphere Structure Factor ===\n\n");
    double a_hs = 100e-9;
    double phi_hs = 0.3;
    printf("Particle radius: %.0f nm, volume fraction: %.2f\n",
           a_hs * 1e9, phi_hs);
    printf("Contact g(r): %.3f\n",
           sm_hard_sphere_g_contact(phi_hs));
    printf("Osmotic pressure: %.1f Pa\n",
           sm_hard_sphere_osmotic_pressure(phi_hs, 3.0/(4.0*SM_PI*a_hs*a_hs*a_hs),
                                           params.T));

    printf("\n%12s %16s\n", "q (1/um)", "S(q)");
    printf("---------------------------\n");
    for (int i = 0; i <= 10; i++) {
        double q = (1.0 + (double)i * 2.0) * 1e6;
        double S = sm_hard_sphere_structure_factor(q, a_hs, phi_hs);
        printf("%12.1f %16.4f\n", q * 1e-6, S);
    }

    return 0;
}
