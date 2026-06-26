#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "hubbard.h"
#include "mott.h"

int main(void) {
    printf("=== Mott Metal-Insulator Transition Analysis ===\n\n");

    /* Scan U/t and compute Mott criterion */
    printf("%8s %12s %12s %12s %12s\n","U/t","W/t","U/W","Gap","Metal?");
    for (double U = 0.0; U <= 12.0; U += 1.0) {
        hubbard_params_t p = hubbard_params_create(4,1.0,(U<0.01?0.01:U),
            HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
        p.mu = p.U_int/2.0;
        double W = hubbard_bandwidth(&p);
        double ratio = mott_criterion_ratio(&p);
        double gap = mott_charge_gap_exact(&p,50);
        printf("%8.1f %12.3f %12.3f %12.3f %12s\n",p.U_int,W,ratio,gap,(gap<0.01?"Yes":"No"));
    }

    printf("\n--- Brinkman-Rice Analysis ---\n");
    hubbard_params_t p = hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_2D_SQUARE,HUBBARD_BC_PERIODIC);
    p.dim_x=2; p.dim_y=2;
    double Uc = mott_brinkman_rice_Uc(&p,500);
    printf("U_c (Brinkman-Rice) = %.3f t\n",Uc);
    printf("Quasiparticle weight Z = max(0, 1-(U/U_c)^2)\n");

    printf("\n--- Zaanen-Sawatzky-Allen Classification ---\n");
    printf("Cuprate (U_dd=8, Delta_ct=3): ");
    zsa_classification_t z1 = mott_zsa_classify(8.0,3.0,1.0);
    printf("%s\n", z1.type==CHARGE_TRANSFER?"Charge-Transfer Insulator":"Mott-Hubbard Insulator");
    printf("Vanadate (U_dd=4, Delta_ct=6): ");
    zsa_classification_t z2 = mott_zsa_classify(4.0,6.0,1.0);
    printf("%s\n", z2.type==CHARGE_TRANSFER?"Charge-Transfer Insulator":"Mott-Hubbard Insulator");

    return 0;
}