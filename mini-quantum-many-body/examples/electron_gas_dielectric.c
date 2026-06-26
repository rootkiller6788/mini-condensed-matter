/**
 * @example electron_gas_dielectric.c
 * @brief End-to-end: Compute RPA dielectric function and plasmon spectrum
 *        of the 3D homogeneous electron gas.
 *
 * This example demonstrates:
 *   - Lindhard function evaluation on a (q, omega) grid
 *   - RPA dielectric function and loss function
 *   - Plasmon dispersion identification via EELS peaks
 *   - Thomas-Fermi static screening
 *
 * Reference: Pines & Nozieres, Chapter 3-4
 *            Giuliani & Vignale, Chapter 4
 *
 * Usage: ./electron_gas_dielectric
 */
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/response_theory.h"
#include "../include/green_functions.h"
#include "../include/hamiltonians.h"

int main(void) {
    printf("========================================\n");
    printf(" 3D Electron Gas -- RPA Dielectric Function\n");
    printf("========================================\n\n");

    double rs = 3.0;
    double n = 3.0 / (4.0 * M_PI * rs * rs * rs);
    double kF = pow(9.0 * M_PI / 4.0, 1.0/3.0) / rs;
    double N0 = kF / (M_PI * M_PI);
    double e2 = 1.0;
    double eta = 0.01;

    printf("rs = %.3f a0\n", rs);
    printf("n  = %.6f a0^{-3}\n", n);
    printf("kF = %.6f a0^{-1}\n", kF);
    printf("N(0) = %.6f (per spin)\n\n", N0);

    int N_q = 20;
    double q_min = 0.05 * kF, q_max = 2.5 * kF;

    printf("--- Static Screening ---\n");
    printf("q/kF    chi0(q,0)/N0    eps_RPA(q,0)    1/eps_RPA\n");

    for (int iq = 0; iq < N_q; iq++) {
        double q = q_min + (q_max - q_min) * iq / (N_q - 1);
        double chi0 = lindhard_static_3d(q, kF, N0, eta);
        double vq = coulomb_potential_3d(q, e2);
        double complex eps = rpa_dielectric(chi0, vq);
        double inv_eps = 1.0 / creal(eps);

        if (iq % 3 == 0 || iq == N_q - 1) {
            printf("%.3f   %+.4f         %+.4f         %.4f\n",
                   q/kF, chi0/N0, creal(eps), inv_eps);
        }
    }

    double a0 = 1.0;
    double qTF = thomas_fermi_wavevector_3d(kF, a0);
    printf("\nThomas-Fermi: qTF = %.4f a0^{-1}\n", qTF);
    printf("TF screening length = 1/qTF = %.4f a0\n\n", 1.0/qTF);

    double omega_p = sqrt(4.0 * M_PI * n * e2);
    double EF = kF * kF / 2.0;
    printf("Classical plasma frequency omega_p = %.4f\n", omega_p);
    printf("Fermi energy EF = %.4f\n\n", EF);

    printf("--- Plasmon Dispersion ---\n");
    printf("q/kF    omega_pl/EF    omega_RPA/EF\n");

    int N_omega = 200;
    double omega_max = 2.0 * EF;
    for (int iq = 0; iq < N_q; iq += 2) {
        double q = q_min + (q_max - q_min) * iq / (N_q - 1);
        double vq = coulomb_potential_3d(q, e2);
        double max_loss = 0.0;
        double omega_peak = 0.0;

        for (int iw = 0; iw < N_omega; iw++) {
            double omega = omega_max * iw / (N_omega - 1);
            if (omega < 1e-6) continue;
            double complex chi0 = lindhard_3d_T0(q, omega, kF, N0, eta);
            double complex eps = rpa_dielectric(chi0, vq);
            double loss = eels_loss_function(eps);
            if (loss > max_loss) { max_loss = loss; omega_peak = omega; }
        }

        double omega_rpa = plasmon_dispersion_3d(q, omega_p, kF);
        printf("%.3f   %.4f          %.4f\n",
               q/kF, omega_peak/EF, omega_rpa/EF);
    }

    printf("\n--- Correlation Energy ---\n");
    double ec = electron_gas_correlation_energy(rs);
    printf("eps_c(rs=%.1f) = %.6f Ry\n\n", rs, ec);

    printf("--- Optical Conductivity (Drude) ---\n");
    double tau = 1.0;
    printf("omega/EF   Re[sigma]    Im[sigma]\n");
    for (int i = 0; i <= 10; i++) {
        double omega = EF * i / 5.0;
        double complex sigma = optical_conductivity_drude(omega, n, e2, 1.0, tau);
        printf("%.3f      %.4f       %.4f\n", omega/EF, creal(sigma), cimag(sigma));
    }

    printf("\nDone.\n");
    return 0;
}
