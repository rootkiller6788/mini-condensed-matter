/**
 * @file example_gmr_sensor.c
 * @brief Example: GMR spin valve sensor response
 *
 * Demonstrates L6: angular GMR response in a spin valve,
 * showing how GMR sensors detect magnetic fields by measuring
 * resistance changes as the free layer rotates.
 *
 * Reference: Baibich et al., PRL 61, 2472 (1988)
 *            Dieny et al., PRB 43, 1297 (1991)
 */

#include <stdio.h>
#include <math.h>
#include "spin_transport.h"
#include "spin_interactions.h"

int main(void) {
    printf("=== GMR Spin Valve Sensor Response ===\n\n");

    /* Construct a Co/Cu/Co spin valve */
    /* Co: rho_up = 5e-8, rho_down = 15e-8 ohm·m (typical values) */
    double rho_co_up = 5e-8;
    double rho_co_down = 15e-8;
    double rho_cu = 1.7e-8;  /* Cu spacer */

    GMRStack sv = gmr_stack_make_spin_valve(
        10e-9,    /* 10 nm Co */
        2.5e-9,   /* 2.5 nm Cu */
        rho_co_up, rho_co_down, rho_cu);

    /* Set reference layer (FM1) fixed at 0 deg and free layer (FM2) angle */
    sv.magnetization_angle[0] = 0.0;  /* reference: pinned by AFM */

    printf("GMR Spin Valve Structure:\n");
    printf("  Layer 1: Co (pinned) 10 nm — rho_up=%.1e, rho_down=%.1e ohm·m\n",
           rho_co_up, rho_co_down);
    printf("  Layer 2: Cu (spacer) 2.5 nm — rho=%.1e ohm·m\n", rho_cu);
    printf("  Layer 3: Co (free)   10 nm — rho_up=%.1e, rho_down=%.1e ohm·m\n\n",
           rho_co_up, rho_co_down);

    /* Compute parallel and antiparallel resistances */
    double Rp  = gmr_resistance(&sv, 1);
    double Rap = gmr_resistance(&sv, 0);
    double GMR = gmr_ratio_from_resistances(Rp, Rap);

    printf("Parallel resistance R_P = %.4f ohm\n", Rp);
    printf("Antiparallel resistance R_AP = %.4f ohm\n", Rap);
    printf("GMR ratio = (R_AP - R_P) / R_P = %.2f%%\n\n", GMR * 100.0);

    /* Angular dependence */
    printf("Angular Dependence of Resistance:\n");
    printf("  theta [deg]    R(theta) [ohm]    Delta_R/R [%%]\n");
    printf("  -----------    --------------    --------------\n");

    for (int deg = 0; deg <= 180; deg += 15) {
        double theta = deg * M_PI / 180.0;
        double R = gmr_angular_resistance(Rp, Rap, theta);
        double delta = (R - Rp) / Rp * 100.0;
        printf("     %3d           %.4f           %.2f%%\n", deg, R, delta);
    }

    printf("\nGMR sensor sensitivity dR/dtheta:\n");
    double sens = (Rap - Rp) / M_PI;  /* average over 180 deg */
    printf("  ~ %.4f ohm/rad ~ %.4f ohm/deg\n", sens, sens * M_PI / 180.0);

    /* Free layer response to external field (Stoner-Wohlfarth) */
    printf("\n=== Free Layer Response to External Field ===\n\n");
    double Hk = 8000.0;  /* A/m (~100 Oe), typical for soft Co */
    double Ms = 1.4e6;
    (void)(Hk * MU_0 * Ms / 2.0);  /* Ku = Hk * mu0 * Ms / 2 — reference value */

    printf("Anisotropy field H_k = %.0f A/m (%.1f Oe)\n", Hk, Hk * 4e-3 * M_PI * 1e4);
    printf("\nField [Oe]    m·m_ref    R [ohm]\n");
    printf("---------    -------    --------\n");

    for (int H_oe = -200; H_oe <= 200; H_oe += 20) {
        double H_ext = H_oe / (4e-3 * M_PI * 1e4);  /* Oe -> A/m */

        /* Simplified: cos(theta) = H_ext / H_k for |H| < Hk */
        double cos_theta;
        if (fabs(H_ext) > Hk) {
            cos_theta = (H_ext > 0) ? 1.0 : -1.0;
        } else {
            cos_theta = H_ext / Hk;
        }
        double theta = acos(cos_theta);
        double R = gmr_angular_resistance(Rp, Rap, theta);

        printf("  %+5d       %+6.3f     %.4f\n", H_oe, cos_theta, R);
    }

    gmr_stack_free(&sv);
    printf("\n=== GMR Sensor Analysis Complete ===\n");
    return 0;
}
