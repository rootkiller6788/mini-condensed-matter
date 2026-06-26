/**
 * example_kitaev_majorana.c — Kitaev Chain Majorana Zero Modes
 *
 * Demonstrates the emergence of Majorana zero modes in the Kitaev
 * p-wave superconducting chain. Shows the phase diagram, zero-mode
 * wavefunctions, and the Majorana polarization invariant.
 *
 * L6 Canonical Problem: Topological superconductor with MZMs.
 *
 * Kitaev's 2001 paper showed that a simple 1D p-wave superconductor
 * can host unpaired Majorana fermions at its ends, providing the
 * theoretical foundation for topological quantum computation.
 *
 * Reference: Kitaev, Phys. Usp. 44, 131 (2001)
 */

#include "topological_phase.h"
#include "models.h"
#include "majorana.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== Kitaev Chain: Majorana Zero Modes ===\n");
    printf("A.Yu. Kitaev, Phys. Usp. 44, 131 (2001)\n\n");

    /* ================================================================
     * Part 1: Phase Diagram
     * ================================================================ */
    printf("--- Phase Diagram: Topological Invariant vs mu/t ---\n\n");
    printf("  mu/t    Invariant    Gap      Phase\n");
    printf("  --------------------------------------\n");

    double t = 1.0, Delta = 0.5;
    for (int i = 0; i <= 20; i++) {
        double mu = -3.0 + (double)i * 0.3;
        int topo = tp_kitaev_topological_invariant(t, Delta, mu);
        double gap = tp_kitaev_gap(t, mu);
        const char *phase_str = topo ? "Topological (MZMs)" : "Trivial";
        printf("  %+5.2f      %d        %.4f    %s\n", mu, topo, gap, phase_str);
    }

    printf("\nTopological phase: |mu| < 2|t| = 2.0\n");
    printf("Phase transitions at mu = +/- 2.0 (gap closing)\n\n");

    /* ================================================================
     * Part 2: Zero Mode Wavefunctions
     * ================================================================ */
    printf("--- Majorana Zero Mode Wavefunctions ---\n\n");

    size_t N = 30; /* chain length */
    double *evals = malloc(2 * N * sizeof(double));
    double *zero_L = malloc(2 * N * sizeof(double));
    double *zero_R = malloc(2 * N * sizeof(double));
    int n_zero;

    /* Topological phase: mu = 0.5, t = 1.0 */
    int result = tp_kitaev_chain_diagonalize(N, 1.0, 0.5, 0.5,
                                              evals, zero_L, zero_R, &n_zero);
    if (result == 0 && n_zero == 2) {
        printf("Topological phase (mu=0.5, t=1.0, Delta=0.5):\n");
        printf("Found %d Majorana zero modes.\n\n", n_zero);

        printf("Left MZM wavefunction |psi(n)|^2:\n");
        printf("  site    |u_n|^2     |v_n|^2      PH check(u_n - v_n)\n");
        for (size_t n = 0; n < N && n < 10; n++) {
            double u2 = zero_L[n] * zero_L[n];
            double v2 = zero_L[N + n] * zero_L[N + n];
            double ph_diff = zero_L[n] - zero_L[N + n];
            printf("  %4zu    %.6f   %.6f    %.6f\n", n, u2, v2, ph_diff);
        }
        printf("  ... (exponentially decaying)\n\n");

        printf("Right MZM wavefunction |psi(n)|^2:\n");
        printf("  site    |u_n|^2     |v_n|^2      PH check(u_n + v_n)\n");
        for (size_t n = N - 5; n < N; n++) {
            double u2 = zero_R[n] * zero_R[n];
            double v2 = zero_R[N + n] * zero_R[N + n];
            double ph_sum = zero_R[n] + zero_R[N + n];
            printf("  %4zu    %.6f   %.6f    %.6f\n", n, u2, v2, ph_sum);
        }
    }

    free(evals);
    free(zero_L);
    free(zero_R);

    /* ================================================================
     * Part 3: Majorana Polarization
     * ================================================================ */
    printf("\n--- Majorana Polarization (Bulk Invariant) ---\n\n");

    tp_bz_mesh_1d *mesh = tp_bz_mesh_1d_alloc(200);

    printf("  mu     Polarization P    Phase\n");
    printf("  ---------------------------------\n");
    for (int i = 0; i <= 20; i++) {
        double mu = -3.0 + (double)i * 0.3;
        double P = tp_majorana_polarization(mesh, 1.0, 0.5, mu);
        /* Normalize to [0,1) */
        if (P > 0.5) P -= 1.0;
        const char *phase_str = (fabs(fabs(P) - 0.5) < 0.1) ? "Topological" : "Trivial";
        printf("  %+5.2f    %+8.4f          %s\n", mu, P, phase_str);
    }

    tp_bz_mesh_1d_free(mesh);

    printf("\nSummary:\n");
    printf("  Polarization P = 0   -> Trivial insulator\n");
    printf("  Polarization P = 1/2 -> Topological (MZM at ends)\n");
    printf("  P changes by 1/2 at each topological phase transition.\n");

    return 0;
}
