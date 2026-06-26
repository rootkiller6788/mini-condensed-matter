/**
 * example_bhz_qshe.c — BHZ Model: Quantum Spin Hall Effect
 *
 * Demonstrates the BHZ model for HgTe/CdTe quantum wells, computing
 * the Z2 topological invariant and helical edge state dispersion.
 *
 * L6 Canonical Problem: Quantum spin Hall effect in HgTe.
 *
 * The QSHE was first predicted by Bernevig, Hughes, and Zhang (Science
 * 314, 1757, 2006) and experimentally confirmed by Konig et al.
 * (Science 318, 766, 2007) in HgTe quantum wells.
 *
 * This is the 2D topological insulator with helical (spin-filtered)
 * edge states — the "topological transistor" concept.
 */

#include "topological_phase.h"
#include "models.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("=== BHZ Model: Quantum Spin Hall Effect ===\n");
    printf("Bernevig, Hughes, Zhang, Science 314, 1757 (2006)\n\n");

    /* ================================================================
     * Part 1: Band structure
     * ================================================================ */
    printf("--- BHZ Model Band Structure ---\n\n");

    /* HgTe parameters (inverted band structure) */
    double A = 3.65;   /* eV*Ang */
    double B = -68.6;  /* eV*Ang^2 */
    double D = -51.2;  /* eV*Ang^2 */
    double M = -0.010; /* eV (negative => inverted => topological) */

    printf("HgTe quantum well parameters:\n");
    printf("  A = %.2f eV.Ang\n", A);
    printf("  B = %.1f eV.Ang^2\n", B);
    printf("  D = %.1f eV.Ang^2\n", D);
    printf("  M = %.3f eV\n\n", M);

    /* Z2 invariant */
    int Z2_HgTe = tp_bhz_z2(M, B);
    printf("  M*B = %.3f > 0 => Z2 = %d (TOPOLOGICAL)\n", M*B, Z2_HgTe);
    printf("  Band inversion: M and B have same sign.\n\n");

    /* CdTe parameters (normal band structure) */
    double M_CdTe = 0.010; /* eV (positive => normal => trivial) */
    int Z2_CdTe = tp_bhz_z2(M_CdTe, B);
    printf("CdTe quantum well:\n");
    printf("  M = +%.3f eV => M*B = %.3f < 0 => Z2 = %d (TRIVIAL)\n",
           M_CdTe, M_CdTe*B, Z2_CdTe);
    printf("  No band inversion.\n\n");

    /* ================================================================
     * Part 2: Energy spectrum at Gamma point (k=0)
     * ================================================================ */
    printf("--- Energy Spectrum at k=0 ---\n");

    tp_herm_4x4 H0 = tp_bhz_hamiltonian(0.0, 0.0, A, B, 0.0, D, M);
    double evals[4];
    tp_herm_4x4_eigensystem(&H0, evals, NULL);

    printf("\n  Band  Energy (eV)\n");
    printf("  ------------------\n");
    for (int i = 0; i < 4; i++) {
        printf("  %d     %+8.4f\n", i, evals[i]);
    }

    double gap = evals[2] - evals[1]; /* gap between valence and conduction */
    printf("\n  Bulk gap at Gamma: %.4f eV\n", gap);

    /* ================================================================
     * Part 3: Helical edge state dispersion
     * ================================================================ */
    printf("\n--- Helical Edge State Dispersion ---\n\n");

    double velocity = A * sqrt(1.0 - (D*D) / (B*B));
    printf("  Edge state velocity: v_F = %.2f eV.Ang = %.2e m/s\n",
           velocity, velocity * 1.0e-10 / 6.582e-16);

    printf("\n  k (1/Ang)   E_up (eV)    E_dn (eV)\n");
    printf("  ----------------------------------------\n");

    for (int i = -10; i <= 10; i++) {
        double k = (double)i * 0.01; /* 1/Ang */
        double E = tp_bhz_edge_dispersion(k, A, B, D);
        printf("  %+6.3f     %+8.4f     %+8.4f\n", k, E, -E);
    }

    printf("\n  Spin-momentum locking:\n");
    printf("    Spin up:   E(k) = +v_F * k (right-moving)\n");
    printf("    Spin down: E(k) = -v_F * k (left-moving)\n");
    printf("  These helical edge states are protected by time-reversal\n");
    printf("  symmetry and cannot be backscattered by non-magnetic\n");
    printf("  impurities (no U-turn without spin flip).\n");

    /* ================================================================
     * Part 4: Phase diagram scan
     * ================================================================ */
    printf("\n--- Phase Diagram: Z2 vs M (B=-68.6) ---\n\n");

    printf("  M (eV)      M*B sign    Z2      Phase\n");
    printf("  --------------------------------------------\n");
    double M_vals[] = {-0.020, -0.010, 0.0, 0.010, 0.020};
    for (int i = 0; i < 5; i++) {
        int z2 = tp_bhz_z2(M_vals[i], B);
        const char *phase_str = z2 ? "Topological (QSHE)" : "Trivial";
        printf("  %+6.3f       %+d          %d       %s\n",
               M_vals[i], (M_vals[i]*B > 0) ? 1 : -1, z2, phase_str);
    }

    printf("\nThe topological phase transition occurs at M=0\n");
    printf("(band gap closing at the Gamma point). This corresponds\n");
    printf("to the critical well thickness d_c in HgTe quantum wells.\n");

    return 0;
}
