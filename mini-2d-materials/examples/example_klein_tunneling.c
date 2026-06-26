/**
 * @file example_klein_tunneling.c
 * @brief Example: Klein tunneling through a potential barrier in graphene.
 *
 * Demonstrates perfect transmission at normal incidence due to
 * chirality conservation — the condensed matter realization of
 * the Klein paradox.
 *
 * L4: Klein tunneling law
 * L6: Graphene ballistic transport
 * L7: Applications — graphene electronics
 */

#include "../include/dirac_2d.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  Example: Klein Tunneling in Graphene\n");
    printf("  Perfect Transmission at Normal Incidence\n");
    printf("============================================================\n\n");

    /* Physical parameters */
    double v_F = 1.0e6;       /* m/s */
    double E_F = 0.05;        /* eV, Fermi energy */
    double V0  = 0.30;        /* eV, barrier height (6x E_F) */
    double D   = 80.0;        /* A, barrier width */
    double W   = 1000.0;      /* A, sample width */

    printf("Physical parameters:\n");
    printf("  Fermi energy E_F: %.3f eV\n", E_F);
    printf("  Barrier height V0: %.3f eV (V0/E_F = %.1f)\n", V0, V0/E_F);
    printf("  Barrier width D: %.1f A (~%.1f nm)\n", D, D/10.0);
    printf("  Sample width W: %.1f A (~%.1f nm)\n", W, W/10.0);
    printf("  Dirac velocity v_F: %.1e m/s\n\n", v_F);

    /* For a Schrodinger electron: T(normal) = exp(-2*kappa*D)
     * kappa = sqrt(2m(V0-E_F))/hbar ~ sqrt(2*m_e*0.25*1.602e-19)/1.054e-34
     *       ~ sqrt(2*9.11e-31*0.25*1.602e-19)/1.054e-34
     *       ~ sqrt(7.3e-50)/1.054e-34 ~ 8.1e8 1/m ~ 0.081 1/A
     * T_Schrodinger = exp(-2*0.081*80) ~ exp(-13) ~ 2e-6
     */

    printf("Classical expectation (Schrodinger electron):\n");
    double kappa = 0.081;  /* 1/A */
    double T_sch = exp(-2.0 * kappa * D);
    printf("  T_Schrodinger(normal) = exp(-2*kappa*D) = %.2e\n\n", T_sch);

    printf("Klein tunneling in graphene (Dirac fermion):\n");
    printf("  Chirality conservation -> perfect transmission at phi=0\n\n");

    /* Compute transmission as a function of incident angle */
    KleinBarrierParams params;
    params.barrier_height = V0;
    params.barrier_width  = D;
    params.fermi_energy   = E_F;

    printf("%-12s  %-15s  %-12s\n", "Angle(deg)", "Transmission T", "1-T");
    printf("------------  ---------------  ------------\n");

    double angles_deg[] = {0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0,
                           40.0, 50.0, 60.0, 70.0, 80.0, 85.0};

    for (int i = 0; i < 13; i++) {
        params.incident_angle = angles_deg[i] * M_PI / 180.0;
        double T = klein_tunneling_transmission(&params);
        printf("%8.1f      %12.6f      %10.2e\n",
               angles_deg[i], T, 1.0 - T);
    }

    /* Conductance through the barrier */
    double G = klein_barrier_conductance(&params, W);
    printf("\nBarrier conductance: G = %.4f (e^2/h)\n", G);
    printf("  (Classical would be ~exp(-13) = 0)\n");

    /* Angle-resolved pseudospin demonstration */
    printf("\nPseudospin-momentum locking (origin of Klein tunneling):\n");
    DiracHamiltonian2D h;
    dirac_hamiltonian_init(&h, v_F, 0.0, +1);

    for (int i = 0; i <= 6; i++) {
        double phi = (double)i * M_PI / 6.0;  /* 0 to pi */
        KVec2D k = {cos(phi), sin(phi)};
        DiracEigenstate state;
        dirac_solve_eigenstate(&h, k, &state);

        double s_angle = atan2(state.pseudo.sy, state.pseudo.sx);
        printf("  phi_k = %6.1f deg -> pseudospin angle = %6.1f deg (lock angle = %6.1f deg)\n",
               phi*180.0/M_PI, s_angle*180.0/M_PI,
               (phi - s_angle)*180.0/M_PI);
    }

    printf("\n============================================================\n");
    printf("  Key result: T(normal incidence) = 1.0\n");
    printf("  This is the Klein paradox realized in graphene.\n");
    printf("  Origin: chirality conservation prevents backscattering.\n");
    printf("============================================================\n");

    return 0;
}
