/**
 * @file liquidcrystal_display.c
 * @brief Example: Nematic liquid crystal display physics.
 *
 * Computes the Fredericks transition in a TN (twisted nematic) cell,
 * optical transmission (Gooch-Tarry), and response times.
 * Demonstrates the principles behind LCD technology.
 *
 * Reference: de Gennes & Prost "The Physics of Liquid Crystals" (1993)
 */
#include <stdio.h>
#include <math.h>
#include "softmatter_common.h"
#include "softmatter_liquidcrystal.h"

int main(void)
{
    printf("=== Liquid Crystal Display Physics ===\n\n");

    /* 5CB (4-cyano-4'-pentylbiphenyl) at room temperature */
    SMFrankConstants K;
    K.K11 = 6.4e-12;  /* splay */
    K.K22 = 3.0e-12;  /* twist */
    K.K33 = 10.0e-12; /* bend */
    K.K24 = 0.0;

    SMDielectricAnisotropy dielec;
    dielec.eps_parallel = 19.0;
    dielec.eps_perp = 7.0;
    dielec.delta_eps = dielec.eps_parallel - dielec.eps_perp;

    printf("5CB material parameters:\n");
    printf("  Frank constants: K11=%.1f, K22=%.1f, K33=%.1f pN\n",
           K.K11 * 1e12, K.K22 * 1e12, K.K33 * 1e12);
    printf("  Dielectric anisotropy: delta_eps = %.1f\n", dielec.delta_eps);

    /* Fredericks threshold voltages */
    double V_th_splay = sm_fredericks_threshold_voltage(&K, &dielec, 0);
    double V_th_twist = sm_fredericks_threshold_voltage(&K, &dielec, 1);
    double V_th_bend  = sm_fredericks_threshold_voltage(&K, &dielec, 2);

    printf("\nFredericks threshold voltages:\n");
    printf("  Splay (K11):  V_th = %.2f V\n", V_th_splay);
    printf("  Twist (K22):  V_th = %.2f V\n", V_th_twist);
    printf("  Bend  (K33):  V_th = %.2f V\n", V_th_bend);

    /* Tilt angle vs applied voltage */
    printf("\nSplay cell: tilt angle vs voltage\n");
    printf("%12s %16s %16s\n", "V_app (V)", "V/V_th", "theta_m (deg)");
    printf("-------------------------------------------\n");
    for (double V = V_th_splay * 1.01; V < V_th_splay * 3.0; V += V_th_splay * 0.2) {
        double tilt = sm_fredericks_tilt_angle(V, V_th_splay);
        printf("%12.2f %16.3f %16.1f\n", V, V / V_th_splay, tilt * 180.0 / SM_PI);
    }

    /* Optical transmission (Gooch-Tarry) */
    printf("\n=== TN Cell Optical Transmission ===\n\n");
    double d = 5.0e-6;       /* 5 μm cell gap */
    double lambda = 0.55e-6; /* green light */
    double n_o = 1.53;       /* ordinary index */
    double n_e = 1.72;       /* extraordinary index */
    double delta_n = n_e - n_o;

    printf("Cell gap d = %.1f μm\n", d * 1e6);
    printf("Birefringence delta_n = %.3f\n", delta_n);
    printf("Mauguin parameter u = 2*d*delta_n/lambda = %.2f\n",
           2.0 * d * delta_n / lambda);
    printf("First Gooch-Tarry minimum at u = sqrt(3) ≈ 1.732\n");

    printf("\nTransmission at %d nm:\n", (int)(lambda * 1e9));
    double T = sm_lcd_tn_transmission(d, delta_n, lambda);
    printf("  T = %.4f (%.1f%%)\n", T, T * 100.0);

    /* Transmission vs wavelength */
    printf("\n%12s %16s %16s\n", "wavelength", "u (Mauguin)", "T");
    printf("-------------------------------------------\n");
    for (double lam = 0.40e-6; lam <= 0.70e-6; lam += 0.02e-6) {
        double u = 2.0 * d * delta_n / lam;
        double Tx = sm_lcd_tn_transmission(d, delta_n, lam);
        printf("%10.0f nm %14.2f %16.4f\n", lam * 1e9, u, Tx);
    }

    /* Response times */
    printf("\n=== LCD Response Times ===\n\n");
    double gamma1 = 0.08; /* rotational viscosity, Pa·s for 5CB */
    double V_drive = 5.0; /* driving voltage */

    double tau_on = sm_lc_response_time_on(gamma1, d, dielec.delta_eps,
                                            V_drive, V_th_splay);
    double tau_off = sm_lc_response_time_off(gamma1, d, K.K11);

    printf("Rotational viscosity gamma1 = %.2f Pa·s\n", gamma1);
    printf("Driving voltage = %.1f V\n", V_drive);
    printf("Turn-on time  (0→90%%): tau_on  = %.2f ms\n", tau_on * 1e3);
    printf("Turn-off time (90→10%%): tau_off = %.2f ms\n", tau_off * 1e3);

    /* Maier-Saupe theory: NI transition */
    printf("\n=== Maier-Saupe Nematic-Isotropic Transition ===\n\n");
    double U = 5.0e-21; /* interaction strength */
    double T_NI = sm_maier_saupe_T_NI(U);
    printf("Interaction strength U = %.2e J\n", U);
    printf("T_NI = %.1f K (%.1f °C)\n", T_NI, T_NI - 273.15);

    printf("\n%12s %16s %16s\n", "T (K)", "T/T_NI", "S");
    printf("-------------------------------------------\n");
    for (int i = 0; i <= 10; i++) {
        double T_i = T_NI * (0.8 + 0.04 * (double)i);
        double S = sm_maier_saupe_S(T_i, U, 1e-6);
        printf("%12.1f %16.3f %16.4f\n", T_i, T_i / T_NI, S);
    }

    /* Defect energies */
    printf("\n=== Disclination Energies ===\n\n");
    double R_sys = 10e-6;
    double r_core = 10e-9;
    printf("System size R = %.0f μm, core radius = %.0f nm\n",
           R_sys * 1e6, r_core * 1e9);

    double K_avg = (K.K11 + K.K22 + K.K33) / 3.0;
    for (double s = 0.5; s <= 2.0; s += 0.5) {
        double W = sm_disclination_energy(K_avg, s, R_sys, r_core);
        printf("  s = %+.1f: W = %.2e J/m = %.1f kT/μm\n",
               s, W, W / (SM_KB * 300.0) * 1e-6);
    }

    return 0;
}
