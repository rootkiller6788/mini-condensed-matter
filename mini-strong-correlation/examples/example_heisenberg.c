#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include "heisenberg.h"

int main(void) {
    printf("=== Heisenberg Model & Quantum Magnetism ===\n\n");

    /* S=1/2 AFM chain (Bethe ansatz exact: E0/N = -ln2 + 1/4 = -0.4431J) */
    heisenberg_params_t hp = heisenberg_params_create(8,1.0,SPIN_HALF,HEISENBERG_LATTICE_CHAIN);
    printf("S=1/2 AFM Chain (N=%d):\n", hp.n_sites);
    double E0 = heisenberg_lanczos_gs_energy(&hp,20,NULL);
    printf("  E0/N = %.4f J (Bethe exact: -0.4431 J)\n", E0/hp.n_sites);

    /* Spin gap: half-integer → gapless, integer → Haldane gap */
    printf("\nSpin gaps (Haldane conjecture):\n");
    heisenberg_params_t h1 = heisenberg_params_create(10,1.0,SPIN_HALF,HEISENBERG_LATTICE_CHAIN);
    printf("  S=1/2: Gap = %.4f J (gapless in thermodynamic limit)\n",heisenberg_spin_gap(&h1,10));
    heisenberg_params_t h2 = heisenberg_params_create(10,1.0,SPIN_ONE,HEISENBERG_LATTICE_CHAIN);
    printf("  S=1:   Gap = %.4f J (Haldane gap ~ 0.41J)\n",heisenberg_spin_gap(&h2,10));

    /* Spin wave dispersion */
    printf("\n--- Spin Wave Dispersion (1D AFM) ---\n");
    int nk = 20;
    double *k_path = malloc(nk * sizeof(double));
    for (int i = 0; i < nk; i++) k_path[i] = -M_PI + 2.0*M_PI*i/(nk-1);

    heisenberg_spin_wave_t sw;
    heisenberg_spin_wave_dispersion(&hp,k_path,nk,&sw);
    printf("  v_s = %.4f J*a\n",sw.spin_wave_velocity);
    printf("  Spin stiffness rho_s = %.4f J\n",sw.spin_stiffness);

    /* Néel temperature */
    heisenberg_params_t hp2 = heisenberg_params_create(16,1.0,SPIN_HALF,HEISENBERG_LATTICE_SQUARE);
    hp2.dim_x=4;hp2.dim_y=4;
    printf("\n--- Néel Temperature (2D Square, S=1/2) ---\n");
    printf("  MFT:   T_N = %.3f J\n",heisenberg_neel_temperature_mean_field(&hp2));
    printf("  RPA:   T_N = %.3f J\n",heisenberg_neel_temperature_rpa(&hp2,200));
    printf("  QMC estimate: T_N ~ 0.57 J\n");

    /* Frustration */
    printf("\n--- Geometric Frustration ---\n");
    printf("  Chain:      frustrated=%d\n",heisenberg_is_frustrated(HEISENBERG_LATTICE_CHAIN));
    printf("  Square:     frustrated=%d\n",heisenberg_is_frustrated(HEISENBERG_LATTICE_SQUARE));
    printf("  Triangular: frustrated=%d\n",heisenberg_is_frustrated(HEISENBERG_LATTICE_TRIANGULAR));
    printf("  Kagome:     frustrated=%d\n",heisenberg_is_frustrated(HEISENBERG_LATTICE_KAGOME));

    free(k_path); free(sw.k_path); free(sw.omega_magnon);
    return 0;
}