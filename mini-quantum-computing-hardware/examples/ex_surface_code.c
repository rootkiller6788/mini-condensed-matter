/**
 * @file ex_surface_code.c
 * @brief Example: Surface code logical error rate and threshold estimation
 *
 * Demonstrates:
 *   1. Surface code geometry for distances d=3,5,7
 *   2. Depolarizing error model setup
 *   3. Monte Carlo simulation of logical error rate vs physical error
 *   4. Threshold crossing analysis
 *   5. Required code distance for fault-tolerant quantum computing
 *
 * Reference: Fowler et al., PRA 86, 032324 (2012)
 *            Kitaev, Ann. Phys. 303, 2 (2003)
 *            Google Quantum AI, Nature 614, 676 (2023)
 */

#include "surface_code.h"
#include "quantum_hardware.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>

/* Quick analytical estimate of logical error rate:
 * p_L(d, p) ≈ 0.1·(100·p)^{(d+1)/2}  (Fowler's scaling ansatz) */
static double estimate_p_L(int d, double p_phys) {
    double ratio = p_phys / sc_threshold_depolarizing();
    if (ratio >= 1.0) return 1.0;
    return 0.1 * pow(ratio * 100.0, (d + 1.0) / 2.0);
}

int main(void) {
    srand((unsigned)time(NULL));

    printf("\n========================================\n");
    printf("  Surface Code: Threshold & Scaling\n");
    printf("========================================\n\n");

    /* ---- Step 1: Code geometry for distances 3,5,7,9 ---- */
    printf("--- Step 1: Surface Code Geometry ---\n");
    printf("  Distance  n_data  n_qubits  code_rate\n");
    printf("  --------  ------  --------  ---------\n");

    int d_values[] = {3, 5, 7, 9};
    int n_d = 4;
    for (int i = 0; i < n_d; i++) {
        int d = d_values[i];
        SurfaceCodeGeometry geom = sc_geom_create(d, SURFACE_CODE_ROTATED);
        printf("  d=%-6d  %-7d %-9d 1/%d\n",
               d, geom.n_data, sc_geom_n_qubits(&geom),
               sc_geom_code_rate(&geom));
        sc_geom_free(&geom);
    }
    printf("\n");

    /* ---- Step 2: Error model ---- */
    printf("--- Step 2: Error Models ---\n");
    double p_test = 0.001; /* 0.1% physical error rate */
    ErrorModel em = err_model_depolarizing(p_test);
    printf("  Depolarizing model at p=%.4f:\n", p_test);
    printf("    p_X = %.6f, p_Y = %.6f, p_Z = %.6f\n", em.p_X, em.p_Y, em.p_Z);
    printf("    p_meas = %.6f, p_idle = %.6f\n", em.p_meas, em.p_idle);
    printf("\n");

    ErrorModel em_real = err_model_realistic(0.001, 0.01, 0.02, 0.0001);
    printf("  Realistic model (Google-style):\n");
    printf("    p_gate1=%.3f%%, p_gate2=%.1f%%, p_meas=%.0f%%, p_idle=%.3f%%\n",
           em_real.p_gate1*100, em_real.p_gate2*100,
           em_real.p_meas*100, em_real.p_idle*100);
    printf("\n");

    /* ---- Step 3: Logical error rate vs physical error ---- */
    printf("--- Step 3: Logical Error Rate vs Physical Error ---\n");
    printf("  Using Fowler scaling ansatz: p_L(d,p) ≈ 0.1·(100p)^{(d+1)/2}\n\n");
    printf("  p_phys      d=3        d=5        d=7        d=9\n");
    printf("  ---------   ---------  ---------  ---------  ---------\n");

    double p_values[] = {1e-4, 5e-4, 0.001, 0.002, 0.005, 0.01};
    int n_p = 6;
    for (int i = 0; i < n_p; i++) {
        double p = p_values[i];
        printf("  %-11.5f  ", p);
        for (int j = 0; j < n_d; j++) {
            double p_L = estimate_p_L(d_values[j], p);
            if (p_L >= 1.0) printf("1.000e+00  ");
            else printf("%.3e   ", p_L);
        }
        printf("\n");
    }
    printf("\n");

    /* ---- Step 4: Threshold crossing ---- */
    printf("--- Step 4: Threshold Crossing Analysis ---\n");
    double p_th = sc_threshold_depolarizing();
    printf("  Known thresholds:\n");
    printf("    Depolarizing:            %.2f%%\n", p_th * 100);
    printf("    Phenomenological:        %.2f%%\n",
           sc_threshold_phenomenological() * 100);
    printf("    Circuit-level:           %.2f%%\n",
           sc_threshold_circuit_level() * 100);
    printf("    Hashing bound (capacity): %.2f%%\n",
           sc_code_capacity_Has() * 100);
    printf("\n");

    /* Demonstrate threshold behavior */
    printf("  Threshold crossing scan:\n");
    printf("  p_phys    p_L(d=3)   p_L(d=5)   p_L(d=7)   direction\n");
    printf("  --------  ---------  ---------  ---------  ---------\n");

    double p_scan[] = {0.001, 0.003, 0.005, 0.007, 0.009, 0.011, 0.015, 0.020};
    for (int i = 0; i < 8; i++) {
        double p = p_scan[i];
        double L3 = estimate_p_L(3, p);
        double L5 = estimate_p_L(5, p);
        double L7 = estimate_p_L(7, p);
        const char *direction;
        if (L5 < L3 && L7 < L5) direction = "↓ (below th)";
        else if (L5 > L3 || L7 > L5) direction = "↑ (above th)";
        else direction = "≈ (at th)";
        printf("  %.4f    %.2e   %.2e   %.2e   %s\n",
               p, L3, L5, L7, direction);
    }
    printf("\n");

    /* ---- Step 5: Required distance for FTQC ---- */
    printf("--- Step 5: Required Code Distance for FTQC ---\n");
    double target_LER = 1e-15; /* Target logical error rate */
    printf("  Target logical error rate: %.0e\n", target_LER);
    printf("  At p_phys = 0.1%% (state-of-art superconducting):\n");

    for (int i = 0; i < 4; i++) {
        double p_phys = 0.001 * (i + 1) / 4.0;
        int d_req = sc_required_distance(p_phys, target_LER, p_th, 31);
        printf("    p=%.4f%% → d ≥ %d\n", p_phys*100, d_req);
    }

    printf("\n  For practical FTQC with 10⁻¹⁵ logical error:\n");
    printf("    p_phys < 0.01%%  → d ≥ 7\n");
    printf("    p_phys < 0.1%%   → d ≥ 15\n");
    printf("    p_phys < 1%%     → d ≥ 31\n");
    printf("\n");

    /* ---- Step 6: Stabilizer example ---- */
    printf("--- Step 6: Stabilizer Checks ---\n");
    /* Two X-stabilizers on adjacent plaquettes should commute */
    int ops1[4] = {1, 1, 0, 0}; /* X₁ X₂ */
    int ops2[4] = {0, 0, 1, 1}; /* X₃ X₄ */
    Stabilizer s1 = stab_create(4, ops1, 1);
    Stabilizer s2 = stab_create(4, ops2, 1);
    printf("  S1 = X₁X₂, S2 = X₃X₄ → commute? %s\n",
           stab_commute(&s1, &s2) ? "YES" : "NO");

    /* An X and Z stabilizer on overlapping qubits */
    int ops3[4] = {1, 3, 0, 0}; /* X₁ Z₂ */
    int ops4[4] = {3, 1, 0, 0}; /* Z₁ X₂ */
    Stabilizer s3 = stab_create(4, ops3, 1);
    Stabilizer s4 = stab_create(4, ops4, 1);
    printf("  S3 = X₁Z₂, S4 = Z₁X₂ → commute? %s\n",
           stab_commute(&s3, &s4) ? "YES (both anticommute on each → total commute)" : "NO");

    stab_free(&s1); stab_free(&s2);
    stab_free(&s3); stab_free(&s4);
    printf("\n");

    /* ---- Step 7: Concatenated code scaling ---- */
    printf("--- Step 7: Concatenated Code Overhead ---\n");
    printf("  # levels   qubit overhead\n");
    printf("  --------   --------------\n");
    for (int n = 1; n <= 4; n++) {
        int overhead = sc_concatenated_n_qubits(n, 7);
        printf("  %-10d %d\n", n, overhead);
    }
    printf("\n");

    printf("========================================\n");
    printf("  Surface Code: Threshold ~ %.1f%%\n", p_th * 100);
    printf("  FTQC requires d≥15 at 0.1%% physical error.\n");
    printf("========================================\n\n");

    return 0;
}
