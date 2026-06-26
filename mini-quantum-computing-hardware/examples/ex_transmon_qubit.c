/**
 * @file ex_transmon_qubit.c
 * @brief Example: Transmon qubit characterization and gate simulation
 *
 * Demonstrates:
 *   1. Setting up a transmon qubit with realistic parameters
 *   2. Computing energy levels, anharmonicity, charge dispersion
 *   3. Simulating a Rabi experiment to find π-pulse
 *   4. Simulating a Ramsey experiment to measure T2*
 *   5. Applying gates and computing fidelity loss from decoherence
 *
 * Reference: Koch et al., PRA 76, 042319 (2007)
 *            Barends et al., Nature 508, 500 (2014)
 */

#include "quantum_hardware.h"
#include "readout_control.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

int main(void) {
    printf("\n========================================\n");
    printf("  Transmon Qubit Characterization\n");
    printf("========================================\n\n");

    /* ---- Step 1: Create a transmon with typical Xmon parameters ---- */
    printf("--- Step 1: Qubit Setup ---\n");

    /* Typical Google/Schoelkopf Xmon: E_J/h = 12 GHz, E_C/h = 0.22 GHz */
    double E_J = 12e9 * QHW_HBAR;  /* 12 GHz → Joules */
    double E_C = 0.22e9 * QHW_HBAR; /* 220 MHz → Joules */
    double temp = 0.015;           /* 15 mK base temperature */

    SuperconductingQubit qubit = transmon_init(E_J, E_C, temp);

    printf("  Type:              %d (Transmon)\n", qubit.type);
    printf("  E_J/h:             %.2f GHz\n", qubit.E_J / (QHW_HBAR * 1e9));
    printf("  E_C/h:             %.2f GHz\n", qubit.E_C / (QHW_HBAR * 1e9));
    printf("  E_J/E_C:           %.1f\n", transmon_EJ_EC_ratio(&qubit));
    printf("  ω₀₁/2π:            %.3f GHz\n", qubit.omega_01 / (2e9*M_PI));
    printf("  anharmonicity α/2π: %.1f MHz\n",
           qubit.anharmonicity / (2e6*M_PI));
    printf("  Capacitance:       %.2f fF\n", qubit.qubit_capacitance * 1e15);
    printf("  Critical current:  %.2f nA\n", qubit.I_c * 1e9);
    printf("  Josephson L_J:     %.2f nH\n", qubit.L_J * 1e9);
    printf("\n");

    /* ---- Step 2: Charge dispersion ---- */
    printf("--- Step 2: Charge Dispersion ---\n");
    for (int m = 0; m < 4; m++) {
        double eps = qubit_charge_dispersion(&qubit, m);
        printf("  Level %d: ε_m = %.2e Hz\n", m, eps / QHW_HBAR);
    }
    printf("  (Transmon charge dispersion is exponentially suppressed)\n\n");

    /* ---- Step 3: Rabi experiment to find π-pulse ---- */
    printf("--- Step 3: Rabi Calibration ---\n");
    double Omega_Rabi = 2.0 * M_PI * 25e6; /* 25 MHz Rabi frequency */
    int n_points = 200;
    double t_max = 100e-9; /* 100 ns */
    RabiExperiment rabi = rabi_init(n_points, t_max);
    rabi_simulate(&rabi, Omega_Rabi, 0.0);

    rabi_fit(&rabi);
    printf("  Rabi frequency:    %.1f MHz\n", rabi.Omega_R_fitted / (2e6*M_PI));
    printf("  π-pulse length:    %.2f ns\n", rabi.pi_pulse_time * 1e9);
    printf("  π/2-pulse length:  %.2f ns\n", rabi.pi_half_pulse_time * 1e9);

    /* Show first few Rabi points */
    printf("  Rabi data (first 6 points):\n");
    for (int i = 0; i < 6 && i < n_points; i++) {
        printf("    t=%.1f ns  P(|1⟩)=%.4f\n",
               rabi.pulse_lengths[i] * 1e9, rabi.P_excited[i]);
    }
    rabi_free(&rabi);
    printf("\n");

    /* ---- Step 4: Ramsey experiment ---- */
    printf("--- Step 4: Ramsey Interferometry ---\n");
    double T2_star = 2.0e-6;  /* 2 µs */
    double detuning = 2.0 * M_PI * 1e6; /* 1 MHz off-resonance */
    RamseyExperiment ramsey = ramsey_init(200, 5e-6);
    ramsey_simulate(&ramsey, detuning, T2_star);

    ramsey_fit(&ramsey);
    printf("  Fitted detuning/2π: %.2f MHz\n",
           ramsey.delta_fitted / (2e6*M_PI));
    printf("  Fitted T₂*:         %.2f µs\n",
           ramsey.T2_star_fitted * 1e6);
    printf("  Fringe contrast:    %.3f\n", ramsey.contrast);
    ramsey_free(&ramsey);
    printf("\n");

    /* ---- Step 5: Gate fidelity estimation ---- */
    printf("--- Step 5: Gate Fidelity ---\n");
    printf("  Assuming T1=50µs, T2=70µs (state-of-art transmon):\n");
    double T1 = 50e-6, T2 = 70e-6;
    printf("  Gate       Duration    Fidelity (estimated)\n");
    printf("  ---------  ---------   ---------------------\n");

    SingleQubitGate gates[] = {
        sqgate_create(GATE_X, M_PI),
        sqgate_hadamard(),
        sqgate_create(GATE_RX, M_PI/2),
        sqgate_create(GATE_RY, M_PI/2),
        sqgate_create(GATE_RZ, M_PI/4),
        sqgate_sx(),
    };
    const char *gname[] = {"X(π)", "H", "Rx(π/2)", "Ry(π/2)", "Rz(π/4)", "√X"};

    for (int i = 0; i < 6; i++) {
        double fid = sqgate_fidelity_estimate(&gates[i], T1, T2);
        printf("  %-10s  %.1f ns     %.6f\n",
               gname[i], gates[i].gate_time * 1e9, fid);
    }
    printf("\n");

    /* ---- Step 6: Circuit QED readout parameters ---- */
    printf("--- Step 6: Circuit QED Readout ---\n");
    double omega_r = 2.0 * M_PI * 7.5e9;
    double omega_q = qubit.omega_01;
    double g       = 2.0 * M_PI * 120e6;  /* 120 MHz coupling */
    double kappa   = 2.0 * M_PI * 2e6;    /* 2 MHz linewidth */
    double gamma   = 2.0 * M_PI * 20e3;   /* 20 kHz qubit decay */
    CircuitQEDParams cqed = cqed_init(omega_r, omega_q, g, kappa, gamma);

    printf("  Cavity freq ω_r/2π: %.1f GHz\n", omega_r/(2e9*M_PI));
    printf("  Qubit freq ω_q/2π:  %.2f GHz\n", omega_q/(2e9*M_PI));
    printf("  Coupling g/2π:      %.0f MHz\n", g/(2e6*M_PI));
    printf("  Detuning Δ/2π:      %.1f GHz\n", cqed.Delta/(2e9*M_PI));
    printf("  Dispersive shift χ/2π: %.1f MHz\n", cqed.chi/(2e6*M_PI));
    printf("  Critical photons n_crit: %d\n", cqed.n_crit);
    printf("  Dispersive regime: %s\n",
           cqed_is_dispersive(&cqed) ? "YES" : "NO");
    printf("  Purcell limit T1:   %.0f µs\n",
           qubit_purcell_limit(&qubit, &cqed) * 1e6);
    printf("\n");

    /* ---- Step 7: DiVincenzo check ---- */
    printf("--- Step 7: DiVincenzo Criteria ---\n");
    DiVincenzoCriteria crit = di_vincenzo_evaluate(&qubit, 20e-9, 100, 1, 0);
    printf("  C1 Scalable qubits:        %s\n",
           crit.scalable_qubits ? "✓" : "✗");
    printf("  C2 Initialization:         %s\n",
           crit.qubit_initialization ? "✓" : "✗");
    printf("  C3 Long coherence:         %s\n",
           crit.long_coherence ? "✓" : "✗");
    printf("  C4 Universal gates:        %s\n",
           crit.universal_gate_set ? "✓" : "✗");
    printf("  C5 Qubit measurement:      %s\n",
           crit.qubit_specific_measurement ? "✓" : "✗");
    printf("  C6 Flying qubits:          %s\n",
           crit.flying_qubits ? "✓" : "✗");
    printf("  C7 Faithful transmission:  %s\n",
           crit.faithful_transmission ? "✓" : "✗");
    printf("  Total score:               %d/7\n", di_vincenzo_score(&crit));
    printf("\n");

    printf("========================================\n");
    printf("  Transmon Qubit: READY for quantum computation.\n");
    printf("========================================\n\n");

    return 0;
}
