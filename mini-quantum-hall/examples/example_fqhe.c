/**
 * example_fqhe.c -- Fractional Quantum Hall Effect Example
 *
 * Demonstrates FQHE states, composite fermion theory,
 * Jain sequence, and Laughlin wavefunction concepts.
 *
 * Reference: Tsui, Stormer, Gossard (1982), Laughlin (1983), Jain (1989)
 */
#include "quantum_hall_types.h"
#include "quantum_hall_models.h"
#include "quantum_hall_wavefunctions.h"
#include <stdio.h>
#include <math.h>
#include <complex.h>

int main(void) {
    printf("========================================\n");
    printf("  Fractional Quantum Hall Effect\n");
    printf("  FQHE: Laughlin States & Composite Fermions\n");
    printf("========================================\n\n");

    double B = 10.0;  /* 10 Tesla */
    double dielec = 12.9;  /* GaAs dielectric constant */

    /* Primary FQHE states */
    printf("--- Primary FQHE Fractions (Laughlin Sequence) ---\n\n");
    printf("  Fraction  nu      Gap (meV)     qp charge (e)\n");
    printf("  --------  ---     ---------     -------------\n");

    int fractions[][2] = {{1,3}, {2,5}, {3,7}, {4,9}, {2,3}, {3,5}, {1,5}};
    int n_frac = sizeof(fractions) / sizeof(fractions[0]);

    for (int i = 0; i < n_frac; i++) {
        int p = fractions[i][0];
        int q = fractions[i][1];
        fqhe_state_t state;
        fqhe_state_init(p, q, B, &state);

        double gap_meV = state.gap_energy * 6.242e21;
        double qp_e = state.quasi_hole_charge / QH_E_CHARGE;

        printf("  %d/%d       %.4f  %.3f         %.4f\n",
               p, q, state.nu, gap_meV, qp_e);
    }

    /* Composite Fermion Theory */
    printf("\n--- Jain Composite Fermion Sequence (m=1) ---\n\n");
    printf("  CF filling p    Electron filling nu\n");
    printf("  -------------   -------------------\n");
    for (int p = 1; p <= 6; p++) {
        double nu_cf = composite_fermion_filling(p, 1);
        printf("  p=%d             nu = %.4f\n", p, nu_cf);
    }

    /* CF effective field */
    printf("\n--- CF Effective Field ---\n");
    for (int p = 1; p <= 4; p++) {
        double nu_cf = composite_fermion_filling(p, 1);
        double B_eff = composite_fermion_effective_field(B, nu_cf, 1);
        printf("  nu=%.4f: B_eff = %.3f T (B_phys = %.1f T)\n", nu_cf, B_eff, B);
    }
    printf("  At nu=1/2: B_eff = 0 -> CF Fermi sea (HLR theory)\n");

    /* Hierarchy */
    printf("\n--- FQHE Hierarchy ---\n");
    int par_p, par_q;
    fqhe_hierarchy_parent(2.0/5.0, &par_p, &par_q);
    printf("Parent of nu=2/5 is nu=%d/%d\n", par_p, par_q);
    printf("Hierarchy level of nu=1/3: %d (Laughlin)\n", hierarchy_level(1,3));
    printf("Hierarchy level of nu=2/5: %d (Jain primary)\n", hierarchy_level(2,5));

    /* Phase diagram point */
    printf("\n--- Phase Diagram at B=10T, n_e=2.4e15 m^-2 ---\n");
    int phase = fqhe_phase_diagram_point(B, 2.4e15, 0.1, 0.001*1.602e-22);
    const char *phase_names[] = {
        "Insulating", "IQHE", "FQHE", "CF Fermi liquid", "Wigner crystal"
    };
    printf("Phase: %s\n", phase_names[phase]);

    /* Laughlin wavefunction illustration */
    printf("\n--- Laughlin Wavefunction (conceptual) ---\n");
    printf("Psi_L(z1,...,zN) = Prod_{j<k} (z_j - z_k)^m * exp(-Sum|z_j|^2/(4*l_B^2))\n");
    printf("For nu=1/3 (m=3): the wavefunction vanishes as |z_i-z_j|^3\n");
    printf("when two electrons approach each other.\n");
    printf("This Jastrow factor encodes the incompressibility.\n");

    printf("\nExample complete.\n");
    return 0;
}
