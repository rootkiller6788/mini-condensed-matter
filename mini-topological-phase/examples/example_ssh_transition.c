/**
 * example_ssh_phase_transition.c — SSH Model Topological Phase Transition
 *
 * Demonstrates the topological phase transition in the SSH model
 * by scanning the ratio v/w and computing the winding number,
 * Zak phase, and energy gap.
 *
 * L6 Canonical Problem: SSH model edge states and phase diagram.
 *
 * This example produces a table showing the transition from
 * trivial (v > w) to topological (v < w) phase.
 */

#include "topological_phase.h"
#include "models.h"
#include "berry_phase.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Callback for Zak phase computation */
typedef struct {
    double v, w;
} ssh_params;

static tp_herm_2x2 ssh_H_cb(double k, void *ctx) {
    ssh_params *p = (ssh_params *)ctx;
    return tp_ssh_hamiltonian(k, p->v, p->w);
}

int main(void)
{
    printf("=== SSH Model Topological Phase Transition ===\n");
    printf("Reference: Su, Schrieffer, Heeger, PRL 42, 1698 (1979)\n\n");
    printf("Scanning v/w ratio to map phase diagram...\n\n");

    printf("  v/w      v       w      Winding   Zak_Phase/pi   Gap\n");
    printf("  -------------------------------------------------------\n");

    tp_bz_mesh_1d *mesh = tp_bz_mesh_1d_alloc(200);

    double w = 1.0; /* fix inter-cell hopping */
    for (int i = 0; i <= 20; i++) {
        double ratio = 0.0 + (double)i * 0.1; /* v/w from 0 to 2 */
        double v = ratio * w;

        ssh_params ctx = {v, w};

        int winding = tp_ssh_winding_number(v, w);
        double zak = tp_zak_phase(mesh, ssh_H_cb, &ctx);
        double gap = tp_ssh_gap(v, w);

        printf("  %.2f   %6.3f  %6.3f     %d        %+6.3f       %.4f\n",
               ratio, v, w, winding, zak / TP_PI, gap);
    }

    tp_bz_mesh_1d_free(mesh);

    printf("\nPhase diagram summary:\n");
    printf("  v/w < 1: Topological phase (winding = 1, Zak phase = pi)\n");
    printf("  v/w > 1: Trivial phase (winding = 0, Zak phase = 0)\n");
    printf("  v/w = 1: Critical point (gap closes, phase transition)\n");
    printf("\nThe topological invariant changes at v=w,\n");
    printf("where the bulk gap closes at k=pi (or k=0 for v=-w).\n");

    return 0;
}
