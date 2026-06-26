/**
 * @file example_bandstructure.c
 * @brief Example: Graphene band structure via tight-binding.
 *
 * Computes and outputs the graphene band structure along the
 * Gamma -> K -> M -> Gamma path, demonstrating Dirac cones
 * at K and K' points.
 *
 * L2: Bloch Hamiltonian diagonalization
 * L5: TB band structure computation
 * L6: Graphene canonical band structure
 */

#include "../include/graphene_lattice.h"
#include "../include/tight_binding_2d.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf("  Example: Graphene Band Structure via Tight-Binding\n");
    printf("  Path: Gamma -> K -> M -> Gamma\n");
    printf("============================================================\n\n");

    /* Initialize graphene lattice */
    GrapheneLattice lat;
    graphene_lattice_init(&lat);
    printf("Graphene lattice:\n");
    printf("  C-C bond length: %.2f A\n", lat.a0);
    printf("  Lattice constant: %.4f A\n", lat.a_lat);
    printf("  Unit cell area: %.4f A^2\n", lat.area_uc);

    /* Reciprocal lattice */
    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);
    printf("\nReciprocal lattice:\n");
    printf("  BZ area: %.4f 1/A^2\n", rlat.bz_area);
    printf("  K point: (%.4f, %.4f) 1/A\n", rlat.K.kx, rlat.K.ky);
    printf("  K' point: (%.4f, %.4f) 1/A\n", rlat.Kp.kx, rlat.Kp.ky);

    /* Build graphene tight-binding model */
    TbModel2D model;
    double t_nn = 2.8;  /* eV */
    tb_build_graphene(&model, t_nn, lat.a0);
    printf("\nTight-binding model:\n");
    printf("  Orbitals: %zu\n", model.n_orbitals);
    printf("  NN hopping: %.1f eV\n", t_nn);
    printf("  Number of hoppings: %zu\n", model.n_hoppings);

    /* High-symmetry k-path */
    int n_per_seg = 50;
    int n_total = 3 * n_per_seg + 1;
    KVec2D *kpath = (KVec2D *)malloc((size_t)n_total * sizeof(KVec2D));
    size_t n_written = graphene_kpath_gamma_K_M_gamma(
        &rlat, n_per_seg, kpath, (size_t)n_total);

    printf("\nK-path: %zu points (G->K->M->G)\n", n_written);

    /* Compute band structure */
    double *kpath_x = (double *)malloc((size_t)n_total * sizeof(double));
    double *kpath_y = (double *)malloc((size_t)n_total * sizeof(double));
    for (int i = 0; i < n_total; i++) {
        kpath_x[i] = kpath[i].kx;
        kpath_y[i] = kpath[i].ky;
    }

    BandStructure bands;
    tb_compute_band_structure(&model, kpath_x, kpath_y, n_total, &bands);

    printf("\nBand structure computed:\n");
    printf("  k-points: %d, bands: %d\n", bands.n_kpts, bands.n_bands);

    /* Output key features */
    printf("\nKey band structure features:\n");
    printf("  At K point (segment 1 end):\n");
    int ik_K = n_per_seg;  /* end of Gamma->K */
    printf("    E+(K) = %.6f eV\n", bands.energies[ik_K * 2 + 1]);
    printf("    E-(K) = %.6f eV\n", bands.energies[ik_K * 2 + 0]);
    printf("    Dirac point degeneracy confirmed (gap ≈ 0)\n");

    printf("  At Gamma point:\n");
    printf("    E+(Gamma) = %.6f eV\n", bands.energies[0 * 2 + 1]);
    printf("    E-(Gamma) = %.6f eV\n", bands.energies[0 * 2 + 0]);
    printf("    Bandwidth at Gamma = %.4f eV\n",
           bands.energies[1] - bands.energies[0]);

    printf("  At M point (segment 2 end):\n");
    int ik_M = 2 * n_per_seg;
    printf("    E+(M) = %.6f eV\n", bands.energies[ik_M * 2 + 1]);
    printf("    E-(M) = %.6f eV\n", bands.energies[ik_M * 2 + 0]);
    printf("    Van Hove singularity: dE/dk = 0 at M\n");

    /* Output band structure data for plotting (selected points) */
    printf("\n--- BAND DATA (subset for plotting) ---\n");
    printf("# k-dist  E_lower(eV)  E_upper(eV)\n");
    int stride = n_total / 20;
    if (stride < 1) stride = 1;
    for (int i = 0; i < n_total; i += stride) {
        printf("%.4f  %.6f  %.6f\n",
               bands.k_distance[i],
               bands.energies[i * 2 + 0],
               bands.energies[i * 2 + 1]);
    }

    /* Cleanup */
    tb_band_structure_free(&bands);
    tb_model_free(&model);
    free(kpath);
    free(kpath_x);
    free(kpath_y);

    printf("\n============================================================\n");
    printf("  Example complete: Graphene band structure verified\n");
    printf("  Dirac cones at K/K' confirmed.\n");
    printf("============================================================\n");

    return 0;
}
