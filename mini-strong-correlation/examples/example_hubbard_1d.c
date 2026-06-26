#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include "hubbard.h"

int main(void) {
    printf("=== Hubbard Model: 4-site chain Exact Diagonalization ===\n\n");
    /* 4 sites, half-filling (2 up, 2 down) */
    hubbard_params_t p = hubbard_params_create(4,1.0,4.0,
        HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    p.n_electrons = 4; p.mu = p.U_int/2.0;

    unsigned long dim = hubbard_basis_dimension(4,2,2);
    printf("Basis dimension: %lu (N=4, Nup=2, Ndown=2)\n", dim);

    hubbard_basis_state_t *basis = malloc(dim * sizeof(hubbard_basis_state_t));
    hubbard_generate_basis(4,2,2,basis);

    double complex *gs = malloc(dim * sizeof(double complex));
    int n_lanczos = 10;
    double E0 = hubbard_lanczos_ground_state(&p,basis,(int)dim,n_lanczos,gs);
    printf("Ground state energy E0 = %.6f (per site: %.6f)\n", E0, E0/4.0);

    hubbard_observables_t obs = hubbard_compute_observables(&p,gs,basis,(int)dim,n_lanczos);
    printf("\n--- Observables ---\n");
    printf("Double occupancy D = %.6f\n", obs.double_occupancy);
    printf("Spin correlation (NN) = %.6f\n", obs.spin_correlation_nn);
    printf("Kinetic energy = %.6f\n", obs.kinetic_energy);
    printf("Potential energy = %.6f\n", obs.potential_energy);
    printf("Quasiparticle weight Z = %.6f\n", obs.quasiparticle_weight);
    printf("Charge gap = %.6f\n", obs.charge_gap);
    double W = hubbard_bandwidth(&p);
    printf("Bandwidth W = %.3f, U/W = %.3f\n", W, p.U_int/W);

    hubbard_phase_t phase = hubbard_classify_phase(&p,&obs);
    const char *phases[] = {"Metal","Mott Insulator","Band Insulator","AFM","d-wave SC","Charge Order"};
    printf("Phase: %s\n", phases[phase]);

    /* Compare different U values */
    printf("\n--- U dependence (half-filling) ---\n");
    printf("%8s %12s %12s %12s %12s\n","U/t","E0/N","D","Z","Gap");
    for (int u = 0; u <= 12; u += 2) {
        p.U_int = (u==0)?0.01:u; p.mu = p.U_int/2.0;
        E0 = hubbard_lanczos_ground_state(&p,basis,(int)dim,n_lanczos,gs);
        obs = hubbard_compute_observables(&p,gs,basis,(int)dim,n_lanczos);
        printf("%8.1f %12.6f %12.6f %12.6f %12.6f\n",
            p.U_int, E0/4.0, obs.double_occupancy, obs.quasiparticle_weight, obs.charge_gap);
    }

    hubbard_free_basis(basis,(int)dim); free(basis); free(gs);
    return 0;
}