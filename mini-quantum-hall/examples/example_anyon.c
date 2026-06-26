/**
 * example_anyon.c -- Anyon Statistics and Topological Quantum Computing
 *
 * Demonstrates anyon braiding statistics, fusion rules,
 * Ising and Fibonacci anyon models, and TQC concepts.
 *
 * Reference: Nayak et al. (RMP 2008), Kitaev (Ann Phys 2006)
 */
#include "quantum_hall_types.h"
#include "quantum_hall_anyons.h"
#include <stdio.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("========================================\n");
    printf("  Anyon Statistics and Braiding\n");
    printf("  From FQHE to Topological Quantum Computing\n");
    printf("========================================\n\n");

    /* Abelian anyons (Laughlin FQHE) */
    printf("--- Abelian Anyons (Laughlin FQHE) ---\n\n");
    printf("Fraction   nu     theta    theta/pi   e*/e\n");
    printf("--------   ---    -----    --------   ----\n");

    double nu_vals[] = {1.0/3.0, 2.0/5.0, 3.0/7.0, 1.0/5.0};
    for (int i = 0; i < 4; i++) {
        double nu = nu_vals[i];
        double theta = anyon_statistical_phase(nu);
        printf("1/%d        %.3f  %.3f   %.3f     %.3f\n",
               (int)(1.0/nu + 0.5), nu, theta, theta/M_PI, nu);
    }

    /* Braiding operations */
    printf("\n--- Braiding Phases ---\n");
    printf("Counterclockwise braid of two nu=1/3 quasiparticles:\n");
    printf("  Phase = 2*pi*nu = 2*pi/3 = %.3f rad\n", 2.0*M_PI/3.0);

    printf("\nThree braids = 2*pi:\n");
    printf("  3 * (2*pi/3) = 2*pi -> full circle\n");
    printf("  This is why 3 quasiparticles at nu=1/3 fuse to an electron!\n");

    /* Non-Abelian anyons: Ising (Moore-Read) */
    printf("\n--- Non-Abelian Anyons: Ising (Moore-Read, nu=5/2) ---\n\n");

    printf("Particle types: {1 (I), sigma, psi (fermion)}\n");
    printf("Quantum dimensions: d_I=1, d_sigma=sqrt(2)~%.3f, d_psi=1\n", sqrt(2.0));
    printf("Total quantum dimension: D = sqrt(1+2+1) = 2\n\n");

    printf("Fusion rules:\n");
    printf("  sigma x sigma = I + psi  (2 channels -> non-Abelian!)\n");
    printf("  sigma x psi   = sigma\n");
    printf("  psi   x psi   = I\n\n");

    /* R-matrices */
    printf("Braiding matrices:\n");
    double complex R_ss_I;
    ising_braiding_matrix_R(1, 1, 0, &R_ss_I);
    printf("  R^{sigma,sigma}_I = exp(-i*pi/8) = %.3f %+.3fi\n",
           creal(R_ss_I), cimag(R_ss_I));

    double complex R_ss_psi;
    ising_braiding_matrix_R(1, 1, 2, &R_ss_psi);
    printf("  R^{sigma,sigma}_psi = exp(i*3*pi/8) = %.3f %+.3fi\n",
           creal(R_ss_psi), cimag(R_ss_psi));

    /* F-matrix */
    printf("\nF-matrix (sigma,sigma,sigma):\n");
    double complex F00 = ising_F_matrix(1,1,1,1,0,0);
    double complex F01 = ising_F_matrix(1,1,1,1,0,2);
    double complex F10 = ising_F_matrix(1,1,1,1,2,0);
    double complex F11 = ising_F_matrix(1,1,1,1,2,2);
    printf("  F = (1/sqrt(2)) * [[1,  1],\n");
    printf("                      [1, -1]]\n");
    printf("  F[0][0] = %.4f, F[0][1] = %.4f\n", creal(F00), creal(F01));
    printf("  F[1][0] = %.4f, F[1][1] = %.4f\n", creal(F10), creal(F11));

    /* Non-Abelian: Fibonacci */
    printf("\n--- Non-Abelian Anyons: Fibonacci ---\n\n");
    printf("Particle types: {1, tau}\n");
    double phi = (1.0 + sqrt(5.0)) / 2.0;
    printf("Quantum dimension of tau: d_tau = phi = %.4f (golden ratio)\n", phi);
    printf("Total quantum dimension: D = sqrt(3+phi) = %.4f\n\n", sqrt(3.0+phi));

    printf("Fusion rules:\n");
    printf("  tau x tau = 1 + tau  (2 channels)\n");
    printf("  tau x 1   = tau\n\n");

    printf("Fibonacci anyons are UNIVERSAL for topological quantum computing:\n");
    printf("Braiding alone can approximate any unitary gate (dense in SU(2)).\n\n");

    double complex R_tau_1;
    fibonacci_braiding_matrix_R(1, 1, 0, &R_tau_1);
    printf("R^{tau,tau}_1 = exp(-4*pi*i/5) = %.3f %+.3fi\n",
           creal(R_tau_1), cimag(R_tau_1));

    /* Topological entanglement entropy */
    printf("\n--- Topological Entanglement Entropy ---\n");
    double gamma_13 = topological_entanglement_entropy(sqrt(3.0));
    double gamma_MR = topological_entanglement_entropy(4.0);
    printf("  Laughlin nu=1/3: gamma = log(sqrt(3)) = %.4f\n", gamma_13);
    printf("  Moore-Read nu=5/2: gamma = log(4) = %.4f\n", gamma_MR);

    /* Interferometry */
    printf("\n--- Anyon Interferometry ---\n");
    double signal = anyon_interferometer_signal(1.0/3.0, 1, 0, 10.0, 1e-12);
    printf("FP interferometer at nu=1/3 with 1 trapped qp:\n");
    printf("  signal = cos(2*pi*B*A/Phi_0 + 2*pi/3) = %.4f\n", signal);
    printf("  (Each trapped qp contributes 2*pi/3 phase shift)\n");

    /* Shot noise */
    printf("\n--- Fractional Shot Noise ---\n");
    double F = anyon_shot_noise_fano(1.0/3.0, 1.0);
    printf("Fano factor at nu=1/3: F = %.4f\n", F);
    printf("  (Direct evidence for fractional charge e/3)\n");

    printf("\nExample complete.\n");
    return 0;
}
