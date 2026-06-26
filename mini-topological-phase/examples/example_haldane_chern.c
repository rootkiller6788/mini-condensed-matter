/**
 * example_haldane_chern.c — Haldane Model Chern Number Calculation
 *
 * Demonstrates Chern number computation for the Haldane model on a
 * honeycomb lattice. Shows both the Fukui-Hatsugai-Suzuki lattice
 * gauge method and the d-vector winding (skyrmion) method.
 *
 * L6 Canonical Problem: Chern insulator phase diagram.
 *
 * The Haldane model (PRL 61, 2015, 1988) was the first theoretical
 * demonstration that a Chern insulator can exist without net magnetic
 * flux, using complex NNN hoppings to break time-reversal symmetry.
 */

#include "topological_phase.h"
#include "chern_number.h"
#include "models.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

typedef struct {
    double t1, t2, phi, M;
} hal_ctx;

static tp_herm_2x2 haldane_H(double kx, double ky, void *ctx) {
    hal_ctx *c = (hal_ctx *)ctx;
    return tp_haldane_hamiltonian(kx, ky, c->t1, c->t2, c->phi, c->M);
}

static tp_pauli_vector haldane_d(double kx, double ky, void *ctx) {
    hal_ctx *c = (hal_ctx *)ctx;
    return tp_haldane_d_vector(kx, ky, c->t1, c->t2, c->phi, c->M);
}

int main(void)
{
    printf("=== Haldane Model: Chern Number Phase Diagram ===\n");
    printf("F.D.M. Haldane, PRL 61, 2015 (1988)\n\n");

    tp_bz_mesh_2d *mesh = tp_bz_mesh_2d_alloc(30, 30);
    if (!mesh) {
        printf("Error: cannot allocate BZ mesh\n");
        return 1;
    }

    printf("Parameters: t1=1.0, t2=0.3, phi=pi/2\n\n");
    printf("Map Chern number C(M):\n");
    printf("  M         C(FHS)    C(skyrm)   Hall(sigma_xy)  Phase\n");
    printf("  -------------------------------------------------------\n");

    double Ms[] = {-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0};
    int nM = sizeof(Ms) / sizeof(Ms[0]);

    for (int i = 0; i < nM; i++) {
        hal_ctx ctx = {1.0, 0.3, 1.57079632679, Ms[i]};

        int C_fhs = tp_chern_number_fhs(mesh, haldane_H, &ctx);
        int C_sky = tp_chern_number_winding(mesh, haldane_d, &ctx);
        double sigma = tp_hall_conductance(C_fhs);

        const char *phase = "Trivial  ";
        if (C_fhs != 0) phase = "Topological";

        printf("  %+5.2f      %+2d         %+2d         %+6.2f        %s\n",
               Ms[i], C_fhs, C_sky, sigma, phase);
    }

    printf("\nPhase transition threshold: M_c = +/- 3*sqrt(3)*t2*sin(phi)\n");
    double M_c = 3.0 * 1.7320508075688772 * 0.3;
    printf("  M_c = +/- %.4f\n\n", M_c);

    printf("The Chern number changes from 0 to +/-1 when |M| < |M_c|.\n");
    printf("This is a topological phase transition where the bulk gap\n");
    printf("closes at one of the Dirac points K or K'.\n");

    tp_bz_mesh_2d_free(mesh);

    /* Also demonstrate Berry curvature distribution */
    printf("\n=== Berry Curvature Distribution ===\n");
    tp_bz_mesh_2d *mesh2 = tp_bz_mesh_2d_alloc(20, 20);
    hal_ctx ctx_top = {1.0, 0.3, 1.57079632679, 0.0};

    /* Compute Berry curvature at selected k-points using skyrmion density */
    printf("Omega(kx,ky) [skyrmion density] at selected points:\n");
    double kpts[][2] = {{0.0, 0.0}, {1.0, 0.5}, {2.0, 1.2}, {-2.0, -1.2}};
    for (int i = 0; i < 4; i++) {
        double omega = tp_skyrme_density(haldane_d, kpts[i][0], kpts[i][1],
                                          0.01, &ctx_top);
        printf("  Omega(%+5.2f, %+5.2f) = %+8.4f\n", kpts[i][0], kpts[i][1], omega);
    }

    tp_bz_mesh_2d_free(mesh2);

    return 0;
}
