/**
 * @file ex_josephson_dynamics.c
 * @brief Example: Josephson junction RCSJ dynamics and Shapiro steps
 *
 * Demonstrates:
 *   1. RCSJ model simulation (phase dynamics under dc bias)
 *   2. dc I-V characteristics (switching from zero-voltage to finite-voltage state)
 *   3. Shapiro steps under microwave irradiation
 *   4. Thermal escape from washboard potential
 *   5. dc SQUID flux modulation
 *
 * Reference: Josephson, Phys. Lett. 1, 251 (1962)
 *            Stewart (1968), McCumber (1968)
 *            Likharev, Dynamics of Josephson Junctions and Circuits (1986)
 */

#include "josephson.h"
#include "quantum_hardware.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("\n========================================\n");
    printf("  Josephson Junction Dynamics\n");
    printf("========================================\n\n");

    /* ---- Step 1: Josephson Junction Parameters ---- */
    printf("--- Step 1: JJ Parameters (Typical Al/AlOx/Al) ---\n");
    double I_c = 1e-6;         /* 1 µA critical current */
    double C_J = 1e-15;        /* 1 fF junction capacitance */
    double R_N = 1000.0;       /* 1 kΩ normal resistance */
    double gap = 2e-22;        /* Al gap ≈ 0.36 meV = 2e-22 J */
    JosephsonJunction jj = jj_init(I_c, C_J, R_N, gap, 1);

    printf("  I_c:               %.2f µA\n", jj.I_c * 1e6);
    printf("  C_J:               %.2f fF\n", jj.C_J * 1e15);
    printf("  R_N:               %.0f Ω\n", jj.R_N);
    printf("  Gap energy Δ:     %.2f meV\n", jj.gap_energy * 6.242e21);
    printf("  I_c·R_N product:   %.2f mV\n", jj.I_cR_N * 1e3);
    printf("  Plasma freq ω_p/2π: %.1f GHz\n", jj.plasma_freq / (2e9*M_PI));
    printf("  McCumber β_c:      %.2f\n", jj.McCumber);
    printf("  Ambegaokar-Baratoff: I_c·R_N = πΔ/(2e) = %.2f mV (expected)\n",
           (M_PI * jj.gap_energy / (2.0 * QHW_E)) * 1e3);
    printf("\n");

    /* ---- Step 2: dc Josephson effect ---- */
    printf("--- Step 2: dc Josephson Effect ---\n");
    printf("  I = I_c sin(φ)\n");
    printf("  φ (rad)     I (µA)\n");
    printf("  --------    -------\n");
    for (int i = 0; i <= 8; i++) {
        double phi = i * M_PI / 4.0;
        double Ival = jj_dc_current(&jj, phi) * 1e6;
        printf("  %-11.4f %-7.4f\n", phi, Ival);
    }
    printf("\n");

    /* ---- Step 3: RCSJ I-V simulation ---- */
    printf("--- Step 3: RCSJ dc I-V Curve ---\n");
    RCSJModel rcsj = rcsj_init(I_c, R_N, C_J);
    printf("  Model: I_c=%.1f µA, R_N=%.0f Ω, C_J=%.1f fF\n",
           rcsj.I_c*1e6, rcsj.R_N, rcsj.C_J*1e15);
    printf("  β_c=%.2f (%s)\n", rcsj.beta_c,
           rcsj.beta_c > 1.0 ? "underdamped (hysteretic)" : "overdamped");
    printf("\n");

    /* Simulate a short I-V sweep */
    int n_IV = 20;
    double *I_arr = (double*)malloc(n_IV * sizeof(double));
    double *V_arr = (double*)malloc(n_IV * sizeof(double));
    RCSJState state;
    rcsj_reset(&state);

    rcsj_simulate_IV(&state, &rcsj, 0.0, 1.5 * I_c, n_IV,
                     0.5e-12, 2000, I_arr, V_arr);

    printf("  I_bias (µA)    V_dc (µV)\n");
    printf("  -----------    ---------\n");
    for (int i = 0; i < n_IV; i++) {
        printf("  %-14.4f %-10.4f\n", I_arr[i]*1e6, V_arr[i]*1e6);
    }
    free(I_arr); free(V_arr);
    printf("\n");

    /* ---- Step 4: Shapiro Steps ---- */
    printf("--- Step 4: Shapiro Steps (f_rf = 20 GHz) ---\n");
    double f_rf = 20e9;
    double I_rf = 0.3 * I_c;
    ShapiroStep shapiro = shapiro_init(&rcsj, f_rf, I_rf);
    printf("  Step voltage V₁ = Φ₀·f_rf = %.2f µV\n",
           shapiro.step_voltage * 1e6);
    printf("  V₁ = (h/2e)·f_rf ≈ %.2f µV\n", 2.07e-15 * 20e9 * 1e6);
    printf("  Width ≈ 2·I_rf·|J₁(x)| ≈ %.2f µA\n",
           shapiro.step_width * 1e6);
    printf("\n");

    /* Simulate few points around first step */
    double *I_step = (double*)malloc(50 * sizeof(double));
    double *V_step = (double*)malloc(50 * sizeof(double));
    shapiro_simulate(&rcsj, &shapiro, 0.5*I_c, 1.5*I_c, 50,
                     3000, 0.2e-12, I_step, V_step);

    /* Detect steps */
    ShapiroStep steps_found[10];
    int n_steps = shapiro_detect_steps(I_step, V_step, 50, 0.01, steps_found, 10);
    printf("  Detected %d Shapiro steps:\n", n_steps);
    for (int i = 0; i < n_steps; i++) {
        printf("    n=%d: V=%.2f µV, width=%.2f µA\n",
               steps_found[i].step_order, steps_found[i].step_voltage*1e6,
               steps_found[i].step_width*1e6);
    }
    free(I_step); free(V_step);
    printf("\n");

    /* ---- Step 5: Thermal Escape ---- */
    printf("--- Step 5: Thermal & Quantum Escape ---\n");
    double T = 0.05; /* 50 mK */
    double I_bias = 0.9 * I_c;
    double Gamma_th = jj_thermal_escape_rate(&rcsj, T, I_bias);
    double Gamma_q  = jj_quantum_escape_rate(&rcsj, I_bias, 5);
    double T_cr     = jj_crossover_temperature(&rcsj, I_bias);

    printf("  At T=%.0f mK, I_bias=0.9·I_c:\n", T*1e3);
    printf("    Washboard barrier:  %.2e J (%.2f K)\n",
           jj_well_depth(&jj, I_bias),
           jj_well_depth(&jj, I_bias) / QHW_KB);
    printf("    Thermal escape rate: %.2e Hz\n", Gamma_th);
    printf("    Quantum escape rate: %.2e Hz\n", Gamma_q);
    printf("    Crossover temp T_cr: %.0f mK\n", T_cr * 1e3);
    printf("    Dominant mechanism:  %s\n",
           T > T_cr ? "THERMAL" : "QUANTUM TUNNELING");
    printf("\n");

    /* ---- Step 6: Critical Current Temperature Dependence ---- */
    printf("--- Step 6: I_c(T) Depression (Ambegaokar-Baratoff) ---\n");
    double T_c = 1.2; /* Al T_c ≈ 1.2 K */
    printf("  T (K)        I_c(T)/I_c(0)\n");
    printf("  -------      ------------\n");
    for (int i = 0; i <= 10; i++) {
        double Ti = T_c * i / 10.0;
        double I_c_T = jj_critical_current_depression(&jj, Ti, T_c);
        printf("  %-12.3f  %.4f\n", Ti, I_c_T / jj.I_c);
    }
    printf("\n");

    /* ---- Step 7: dc SQUID ---- */
    printf("--- Step 7: dc SQUID Flux Modulation ---\n");
    JosephsonJunction jj_a = jj_init(0.5e-6, 0.5e-15, 2000, gap, 1);
    JosephsonJunction jj_b = jj_init(0.5e-6, 0.5e-15, 2000, gap, 1);
    DCSQUID squid = dc_squid_init(&jj_a, &jj_b, 10e-12);

    printf("  Symmetric SQUID, L_loop=10 pH\n");
    printf("  Φ_ext/Φ₀    I_c(Φ) (µA)\n");
    printf("  ---------   -------------\n");
    for (int i = 0; i <= 10; i++) {
        double Phi = QHW_PHI_0 * i / 10.0;
        double Ic = dc_squid_critical_current(&squid, Phi);
        printf("  %-11.2f  %.4f\n", Phi / QHW_PHI_0, Ic * 1e6);
    }
    printf("  (Double JJ in parallel → I_c modulates as |cos(πΦ/Φ₀)|)\n");
    printf("\n");

    printf("========================================\n");
    printf("  JJ Dynamics: Complete.\n");
    printf("  I_c=%.1f µA, ω_p/2π=%.1f GHz, β_c=%.2f\n",
           I_c*1e6, rcsj.omega_p/(2e9*M_PI), rcsj.beta_c);
    printf("========================================\n\n");

    return 0;
}
