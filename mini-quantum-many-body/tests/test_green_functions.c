#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include <stdlib.h>
#include "../include/green_functions.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define TEST_EPS 1e-6

static void test_retarded_green() {
    double eps = 1.0, eta = 0.1;
    double complex G = gf_retarded_bare(1.0, eps, eta);
    assert(fabs(creal(G)) < 1e-6);
    assert(fabs(cimag(G) + 1.0/eta) < 1e-6);
    printf("PASS: test_retarded_green\n");
}

static void test_advanced_green() {
    double complex GR = gf_retarded_bare(2.0, 0.5, 0.2);
    double complex GA = gf_advanced_bare(2.0, 0.5, 0.2);
    assert(fabs(creal(GR) - creal(GA)) < TEST_EPS);
    assert(fabs(cimag(GR) + cimag(GA)) < TEST_EPS);
    printf("PASS: test_advanced_green\n");
}

static void test_matsubara_green() {
    double beta = 10.0, eps = 0.5;
    double complex G = gf_matsubara_bare(0, beta, eps, true);
    double omega0 = M_PI / beta;
    double denom = omega0 * omega0 + eps * eps;
    double complex expected = (-eps - omega0 * I) / denom;
    assert(cabs(G - expected) < TEST_EPS);
    printf("PASS: test_matsubara_green\n");
}

static void test_fermi_dirac() {
    double beta = 100.0, mu = 0.0;
    assert(fabs(fermi_dirac(-5.0, beta, mu) - 1.0) < 0.01);
    assert(fabs(fermi_dirac(5.0, beta, mu) - 0.0) < 0.01);
    assert(fabs(fermi_dirac(0.0, beta, mu) - 0.5) < 1e-6);
    printf("PASS: test_fermi_dirac\n");
}

static void test_bose_einstein() {
    double beta = 1.0;
    double n = bose_einstein(1.0, beta);
    assert(n > 0.0 && n < INFINITY);
    printf("PASS: test_bose_einstein\n");
}

static void test_spectral_weight() {
    double eps = 0.0, eta = 0.01;
    double complex G = gf_retarded_bare(0.0, eps, eta);
    double A = spectral_weight_from_GR(G);
    assert(A > 0.0);
    double expected = 1.0 / (M_PI * eta);
    assert(fabs(A - expected) < 1e-4);
    printf("PASS: test_spectral_weight\n");
}

static void test_spectral_sum_rule() {
    int N = 1001;
    double* A = calloc(N, sizeof(double));
    double* omega = calloc(N, sizeof(double));
    double wmax = 10.0, eta = 0.1, eps = 0.0;
    for (int i = 0; i < N; i++) {
        omega[i] = -wmax + 2.0 * wmax * i / (N - 1);
        double complex G = gf_retarded_bare(omega[i], eps, eta);
        A[i] = spectral_weight_from_GR(G);
    }
    double total = spectral_sum_rule(A, omega, N);
    assert(fabs(total - 1.0) < 0.05);
    printf("PASS: test_spectral_sum_rule (total = %f)\n", total);
    free(A); free(omega);
}

static void test_kramers_kronig() {
    int N = 501;
    double* ImG = calloc(N, sizeof(double));
    double* omega = calloc(N, sizeof(double));
    double wmax = 20.0, eta = 0.2, eps = 1.0;
    for (int i = 0; i < N; i++) {
        omega[i] = -wmax + 2.0 * wmax * i / (N - 1);
        double complex G = gf_retarded_bare(omega[i], eps, eta);
        ImG[i] = cimag(G);
    }
    double Re_KK = kramers_kronig_real(ImG, omega, N, 0.0);
    double complex G_direct = gf_retarded_bare(0.0, eps, eta);
    double Re_direct = creal(G_direct);
    double rel_err = fabs(Re_KK - Re_direct) / (fabs(Re_direct) + 1e-10);
    assert(rel_err < 0.2);
    printf("PASS: test_kramers_kronig (KK=%f, direct=%f)\n", Re_KK, Re_direct);
    free(ImG); free(omega);
}

static void test_matsubara_sum() {
    double beta = 10.0, eps = 0.5;
    double sum = matsubara_sum_single_pole(eps, beta, true);
    double f = fermi_dirac(eps, beta, 0.0);
    assert(fabs(sum - f) < TEST_EPS);
    printf("PASS: test_matsubara_sum\n");
}

static void test_time_ordered_green() {
    double G_below = cimag(gf_time_ordered_bare(0.5, 0.0, 0.1, 1.0));
    double G_above = cimag(gf_time_ordered_bare(1.5, 0.0, 0.1, 1.0));
    assert(G_below > 0.0);
    assert(G_above > 0.0);
    double G_part = cimag(gf_time_ordered_bare(1.5, 2.0, 0.1, 1.0));
    assert(G_part < 0.0);
    printf("PASS: test_time_ordered_green\n");
}

static void test_lesser_greater_green() {
    double omega = 0.5, A = 1.0, beta = 10.0, mu = 0.0;
    double complex Gless = gf_lesser_from_spectral(omega, A, beta, mu);
    double complex Ggreater = gf_greater_from_spectral(omega, A, beta, mu);
    double complex diff = Ggreater - Gless;
    assert(fabs(cimag(diff) + A) < TEST_EPS);
    printf("PASS: test_lesser_greater_green\n");
}

static void test_lehmann_representation() {
    int N = 501;
    double* A = calloc(N, sizeof(double));
    double* omega = calloc(N, sizeof(double));
    double wmax = 15.0, small_eta = 0.05, eps = 0.5;
    for (int i = 0; i < N; i++) {
        omega[i] = -wmax + 2.0 * wmax * i / (N - 1);
        double complex G = gf_retarded_bare(omega[i], eps, small_eta);
        A[i] = spectral_weight_from_GR(G);
    }
    double complex G_lehmann = lehmann_GR_from_spectral(A, omega, N, 1.0, small_eta);
    double complex G_direct = gf_retarded_bare(1.0, eps, small_eta);
    assert(cimag(G_lehmann) < 0.0);
    assert(cimag(G_direct) < 0.0);
    printf("PASS: test_lehmann_representation (Im[lehmann]=%.4f, Im[direct]=%.4f)\n",
           cimag(G_lehmann), cimag(G_direct));
    free(A); free(omega);
}

static void test_matsubara_frequencies() {
    double beta = 20.0;
    assert(fabs(matsubara_fermion(0, beta) - M_PI/beta) < TEST_EPS);
    assert(fabs(matsubara_fermion(1, beta) - 3.0*M_PI/beta) < TEST_EPS);
    assert(fabs(matsubara_boson(0, beta) - 0.0) < TEST_EPS);
    assert(fabs(matsubara_boson(1, beta) - 2.0*M_PI/beta) < TEST_EPS);
    printf("PASS: test_matsubara_frequencies\n");
}

int main(void) {
    printf("=== Green Functions Tests ===\n");
    test_retarded_green();
    test_advanced_green();
    test_matsubara_green();
    test_fermi_dirac();
    test_bose_einstein();
    test_spectral_weight();
    test_spectral_sum_rule();
    test_kramers_kronig();
    test_matsubara_sum();
    test_time_ordered_green();
    test_lesser_greater_green();
    test_lehmann_representation();
    test_matsubara_frequencies();
    printf("All green_functions tests passed.\n");
    return 0;
}
