/**
 * example_landau.c -- Landau Level and IQHE Example
 *
 * Demonstrates Landau level quantization, IQHE plateaus,
 * and the von Klitzing resistance standard.
 *
 * Based on MIT 8.511 course material.
 */
#include "quantum_hall_types.h"
#include "quantum_hall_models.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("========================================\n");
    printf("  Quantum Hall Effect: Landau Levels\n");
    printf("  Reference: von Klitzing (1980), Laughlin (1981)\n");
    printf("========================================\n\n");

    double B = 10.0;  /* 10 Tesla */
    double mstar = 0.067 * QH_E_MASS;  /* GaAs effective mass */
    double n_e = 2.4e15;  /* electron density m^-2 */

    printf("Magnetic field:   B = %.1f T\n", B);
    printf("Effective mass:   m* = %.3f m_e\n", mstar / QH_E_MASS);
    printf("Electron density: n_e = %.2e m^-2\n\n", n_e);

    /* Landau levels */
    printf("--- Landau Level Spectrum ---\n");
    printf("Magnetic length:  ell_B = %.3f nm\n", landau_magnetic_length(B) * 1e9);
    printf("Cyclotron freq:   omega_c = %.3e rad/s\n", QH_CYCLOTRON_FREQ(B));
    printf("LL degeneracy:    N_phi = %.3e states/m^2\n", landau_level_degeneracy(B));
    printf("\n");

    for (int n = 0; n < 5; n++) {
        double E = landau_level_energy(n, B, mstar);
        printf("  n=%d: E = %.6e J = %.3f meV\n", n, E, E * 6.242e21);
    }

    /* Filling factor */
    double nu = filling_factor_compute(n_e, B);
    printf("\n--- Filling Factor ---\n");
    printf("nu = n_e*h/(eB) = %.4f\n", nu);
    printf("(Interpretation: nu ~ 1 means LLL is fully filled)\n");

    /* IQHE conductance plateaus */
    printf("\n--- IQHE Conductance Plateaus ---\n");
    printf("von Klitzing constant: R_K = %.6f Ohm\n", QH_VON_KLITZING);
    printf("\n");
    printf("  nu    sigma_xy (S)     R_xy (Ohm)\n");
    printf("  ---   -------------    -----------\n");
    for (int i = 1; i <= 6; i++) {
        double sigma = iqhe_hall_conductance(i);
        double R_xy = QH_VON_KLITZING / i;
        printf("  %d     %.4e      %.4f\n", i, sigma, R_xy);
    }

    /* Show plateau transition */
    printf("\n--- IQHE State at nu=2 ---\n");
    iqhe_state_t state;
    iqhe_state_init(2, B, 1.5, &state);
    printf("Hall conductance:  %.4e S\n", state.hall_conductance);
    printf("Activation energy: %.3f meV\n", state.activation_energy * 6.242e21);
    printf("(Thermal activation of plateau at finite T)\n");

    /* Laughlin flux argument */
    printf("\n--- Laughlin Flux Threading ---\n");
    double transported = laughlin_flux_threading(B, 1e-10, 2.0);
    printf("Electrons transported per Phi_0 at nu=2: %.1f\n", transported);
    printf("=> sigma_xy = 2 * e^2/h (quantized)\n");

    /* Resistance standards */
    printf("\n--- Resistance Metrology ---\n");
    printf("The QHE provides the SI resistance standard:\n");
    printf("  R_K-90 = 25812.807 Ohm (conventional value)\n");
    printf("This is used to calibrate resistance standards worldwide\n");
    printf("with accuracy better than 1 part in 10^9.\n");

    printf("\nExample complete.\n");
    return 0;
}
