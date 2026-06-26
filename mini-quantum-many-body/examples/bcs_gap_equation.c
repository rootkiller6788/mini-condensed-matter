/**
 * @example bcs_gap_equation.c
 * @brief End-to-end: Solve the BCS gap equation at finite temperature
 *        and demonstrate the superconducting phase transition.
 *
 * This example demonstrates:
 *   - Self-consistent solution of the BCS gap equation
 *   - Temperature dependence of the gap ?(T)
 *   - Comparison with BCS universal ratio 2?(0)/kB?Tc ? 3.53
 *   - Specific heat jump at Tc
 *
 * Reference: Bardeen, Cooper, Schrieffer (1957)
 *            Tinkham "Introduction to Superconductivity" (1996)
 *
 * Usage: ./bcs_gap_equation
 */
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/hamiltonians.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("========================================\n");
    printf(" BCS Gap Equation ? Superconductivity\n");
    printf("========================================\n\n");

    /* Physical parameters */
    double N0 = 1.0;        /* DOS at Fermi level */
    double V = -0.3;        /* attractive interaction */
    double omegaD = 100.0;  /* Debye frequency (meV) */
    double Delta0 = bcs_gap_zero_temperature(N0, V, omegaD);
    double Tc = bcs_critical_temperature(N0, V, omegaD);

    printf("Parameters:\n");
    printf("  N(0)    = %.3f eV^{-1}\n", N0);
    printf("  V       = %.3f eV (attractive)\n", V);
    printf("  ???_D   = %.1f meV\n", omegaD);
    printf("  ? = N(0)?|V| = %.3f\n", N0 * fabs(V));
    printf("\n");
    printf("T=0 gap:  ?(0)  = %.6f meV\n", Delta0);
    printf("Critical: T_c   = %.6f K (kB=1)\n", Tc);
    printf("BCS ratio:  2?(0)/T_c = %.4f (universal: 3.53)\n",
           2.0 * Delta0 / Tc);
    printf("\n");

    /* === Temperature dependence of the gap === */
    printf("--- Temperature Dependence ?(T) ---\n");
    printf("T/Tc      ?(T)/?(0)      ?(T) [meV]\n");
    printf("-------------------------------------\n");

    int N_T = 30;
    for (int i = 0; i <= N_T; i++) {
        double T = Tc * (double)i / (double)N_T;
        double Delta;

        if (i == 0) {
            Delta = Delta0;
        } else if (T >= Tc) {
            Delta = 0.0;
        } else {
            /* Initial guess: approximate ?(T) ? ?(0) * sqrt(1 - T/Tc) */
            double guess = Delta0 * sqrt(1.0 - T/Tc);
            if (guess < 1e-6) guess = 0.01 * Delta0;
            Delta = bcs_gap_equation(N0, V, omegaD, T, guess, 1e-6, 100);
        }

        printf("%.4f    %.6f        %.6f\n",
               T/Tc, (Delta0 > 0 ? Delta/Delta0 : 0.0), Delta);
    }

    /* === Condensation energy === */
    printf("\n--- Thermodynamics ---\n");
    double E_cond = bcs_condensation_energy(N0, Delta0);
    printf("Condensation energy: %.6f meV\n", E_cond);
    printf("This is the energy gained by forming Cooper pairs.\n");

    /* === Specific heat jump at Tc === */
    /* ?C/(??Tc) = 1.43 in BCS theory (? = 2???N(0)?kB?/3) */
    printf("Specific heat jump at Tc: ?C/(??Tc) = 1.43 (BCS universal)\n");

    printf("\n--- Verification ---\n");
    /* Verify: gap equation at T=0 self-consistency */
    double Delta_check = bcs_gap_equation(N0, V, omegaD, 0.0, Delta0, 1e-8, 50);
    printf("Self-consistency at T=0: ?_iter = %.6f, ?_analytic = %.6f\n",
           Delta_check, Delta0);
    printf("Relative error: %.2e\n", fabs(Delta_check - Delta0)/Delta0);

    printf("\nDone.\n");
    return 0;
}
