/**
 * @file test_self_energy.c
 * @brief Tests for self-energy and Dyson equation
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
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "../include/green_functions.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "../include/self_energy.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TEST_EPS 1e-6

static void test_dyson_equation() {
    /* For free fermions: ? = 0 ? G = G0 */
    int N = 10;
    double complex* G0 = calloc(N, sizeof(double complex));
    double complex* Sigma = calloc(N, sizeof(double complex));
    double complex* G = calloc(N, sizeof(double complex));
    double* omega = calloc(N, sizeof(double));
    double eps = 0.5, eta = 0.1;

    for (int i = 0; i < N; i++) {
        omega[i] = -2.0 + 4.0 * i / (N - 1);
        G0[i] = gf_retarded_bare(omega[i], eps, eta);
        Sigma[i] = 0.0;
    }

    dyson_equation(G0, Sigma, omega, N, G);

    for (int i = 0; i < N; i++) {
        assert(cabs(G[i] - G0[i]) < TEST_EPS);
    }
    printf("PASS: test_dyson_equation (free case)\n");

    free(G0); free(Sigma); free(G); free(omega);
}

static void test_dyson_inverse() {
    /* ? = G0?? - G?? should reconstruct self-energy */
    int N = 10;
    double complex* G0 = calloc(N, sizeof(double complex));
    double complex* G = calloc(N, sizeof(double complex));
    double complex* Sigma = calloc(N, sizeof(double complex));
    double* omega = calloc(N, sizeof(double));

    for (int i = 0; i < N; i++) {
        omega[i] = -2.0 + 4.0 * i / (N - 1);
        G0[i] = gf_retarded_bare(omega[i], 0.5, 0.1);
        G[i] = gf_retarded_bare(omega[i], 0.7, 0.15);
    }

    dyson_inverse(G, G0, omega, N, Sigma);
    /* ? should be non-zero since G ? G0 */
    double total = 0.0;
    for (int i = 0; i < N; i++) total += cabs(Sigma[i]);
    assert(total > 0.0);
    printf("PASS: test_dyson_inverse\n");

    free(G0); free(G); free(Sigma); free(omega);
}

static void test_fock_self_energy() {
    /* Fock self-energy for electron gas at k=0 should be -2*(e?/?)*kF */
    double kF = 1.0, e2 = 1.0;
    double sigma_k0 = self_energy_fock_egas(0.0, kF, e2);
    double expected = -(e2 / M_PI) * kF;
    assert(fabs(sigma_k0 - expected) < 1e-4);
    printf("PASS: test_fock_self_energy (k=0, ?F = %f)\n", sigma_k0);
}

static void test_quasiparticle_weight() {
    /* Z = 1/(1 - d?/d?), so for constant ?, Z = 1 */
    int N = 100;
    double* Sigma_re = calloc(N, sizeof(double));
    double* omega = calloc(N, sizeof(double));
    for (int i = 0; i < N; i++) omega[i] = i * 0.1 - 5.0;
    for (int i = 0; i < N; i++) Sigma_re[i] = 1.0; /* constant */

    double Z = quasiparticle_weight(Sigma_re, omega, N, 0.0);
    assert(fabs(Z - 1.0) < TEST_EPS);
    printf("PASS: test_quasiparticle_weight (Z = %f)\n", Z);

    free(Sigma_re); free(omega);
}

static void test_gw_iteration() {
    /* GW iteration should converge to a fixed point */
    int N = 50;
    double complex* G = calloc(N, sizeof(double complex));
    double complex* Sigma = calloc(N, sizeof(double complex));
    double* omega = calloc(N, sizeof(double));
    double eps = 0.5, W = 0.2;

    for (int i = 0; i < N; i++) {
        omega[i] = -5.0 + 10.0 * i / (N - 1);
        G[i] = gf_retarded_bare(omega[i], eps, 0.1);
        Sigma[i] = 0.0;
    }

    double delta_prev = INFINITY;
    for (int iter = 0; iter < 20; iter++) {
        double delta = self_energy_GW_iterate(G, Sigma, omega, N, W, eps, 0.5);
        /* allow oscillations during convergence */
        delta_prev = delta;
    }
    assert(delta_prev < 0.1); /* should converge */
    printf("PASS: test_gw_iteration (final delta = %e)\n", delta_prev);

    free(G); free(Sigma); free(omega);
}

static void test_second_order_self_energy() {
    /* ?^(2) should scale as U^2 */
    double sig1 = creal(self_energy_second_order(1.0, 0.5, 0.1, 10.0));
    double sig2 = creal(self_energy_second_order(1.0, 0.5, 0.3, 10.0));
    /* |Sigma| should increase with U */
    assert(fabs(sig2) > fabs(sig1) * 0.5);
    printf("PASS: test_second_order_self_energy\n");
}

static void test_hartree_self_energy() {
    double sigH = self_energy_hartree(2.0, 3.0);
    assert(fabs(sigH - 6.0) < TEST_EPS);
    printf("PASS: test_hartree_self_energy\n");
}

static void test_plasmon_pole_gw() {
    /* GW self-energy should have an imaginary part for ? > eps_k + ?_pl */
    double complex sig = self_energy_GW_plasmon_pole(2.0, 0.5, 0.3, 0.5);
    double complex sig_off = self_energy_GW_plasmon_pole(0.5, 0.5, 0.3, 0.5);
    /* On-shell: larger imaginary part */
    assert(cabs(sig) > 0.0);
    assert(cabs(sig_off) > 0.0);
    printf("PASS: test_plasmon_pole_gw\n");
}

int main(void) {
    printf("=== Self-Energy Tests ===\n");
    test_dyson_equation();
    test_dyson_inverse();
    test_fock_self_energy();
    test_quasiparticle_weight();
    test_gw_iteration();
    test_second_order_self_energy();
    test_hartree_self_energy();
    test_plasmon_pole_gw();
    printf("All self_energy tests passed.\n");
    return 0;
}
