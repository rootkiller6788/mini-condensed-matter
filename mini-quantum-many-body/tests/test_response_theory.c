/**
 * @file test_response_theory.c
 * @brief Tests for response theory: Lindhard, RPA, plasmons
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

#include "../include/response_theory.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TEST_EPS 1e-4

static void test_lindhard_static() {
    /* Static Lindhard function at q ? 0 should approach -N(0) */
    double kF = 1.0, N0 = 1.0;
    double chi = lindhard_static_3d(0.001, kF, N0, 0.001);
    assert(chi < 0.0); /* chi_0 is negative */
    printf("PASS: test_lindhard_static (chi(0.001) = %f)\n", chi);
}

static void test_lindhard_2d_static() {
    double kF = 1.0, N0_2d = 0.5;
    /* For q < 2kF: chi = -N0_2d (constant) */
    double chi = lindhard_static_2d(1.5, kF, N0_2d);
    assert(fabs(chi + N0_2d) < TEST_EPS);
    /* For q > 2kF: |chi| < N0_2d */
    double chi2 = lindhard_static_2d(3.0, kF, N0_2d);
    assert(fabs(chi2) < N0_2d + TEST_EPS);
    printf("PASS: test_lindhard_2d_static\n");
}

static void test_rpa_dielectric() {
    /* epsilon_RPA = 1 - v_q * chi_0 */
    double complex chi0 = -1.0 + 0.1 * I;
    double vq = 0.5;
    double complex eps = rpa_dielectric(chi0, vq);
    double complex expected = 1.0 - vq * chi0;
    assert(cabs(eps - expected) < TEST_EPS);
    printf("PASS: test_rpa_dielectric\n");
}

static void test_rpa_response() {
    /* chi_RPA = chi_0 / (1 - v_q * chi_0) */
    double complex chi0 = -0.5;
    double vq = 1.0;
    double complex chi_rpa = rpa_response(chi0, vq);
    /* chi_RPA = -0.5 / (1 + 0.5) = -0.5/1.5 = -0.333 */
    assert(fabs(creal(chi_rpa) + 0.33333) < 0.01);
    printf("PASS: test_rpa_response\n");
}

static void test_coulomb_potentials() {
    double v3d = coulomb_potential_3d(1.0, 1.0);
    assert(fabs(v3d - 4.0 * M_PI) < TEST_EPS);
    double v2d = coulomb_potential_2d(1.0, 1.0);
    assert(fabs(v2d - 2.0 * M_PI) < TEST_EPS);
    printf("PASS: test_coulomb_potentials\n");
}

static void test_plasmon_dispersion() {
    /* 3D plasmon dispersion at q=0 should equal omega_p */
    double omega_p = 1.0, vF = 1.0;
    double wpl = plasmon_dispersion_3d(0.0, omega_p, vF);
    assert(fabs(wpl - omega_p) < TEST_EPS);
    /* For q > 0, omega_pl > omega_p */
    double wpl_q = plasmon_dispersion_3d(0.5, omega_p, vF);
    assert(wpl_q > omega_p);
    printf("PASS: test_plasmon_dispersion\n");
}

static void test_optical_conductivity() {
    /* Drude: Re[?(?=0)] = n*e^2*?/m (DC conductivity) */
    double sigma_dc = creal(optical_conductivity_drude(0.0, 1.0, 1.0, 1.0, 1.0));
    assert(fabs(sigma_dc - 1.0) < TEST_EPS);
    /* At high ?: ? ~ i * n*e^2/(m*?) */
    double complex sigma_hf = optical_conductivity_drude(100.0, 1.0, 1.0, 1.0, 1.0);
    assert(fabs(creal(sigma_hf)) < 1e-4);
    printf("PASS: test_optical_conductivity\n");
}

static void test_thomas_fermi() {
    double qTF = thomas_fermi_wavevector_3d(1.0, 1.0);
    assert(qTF > 0.0);
    double v_scr = thomas_fermi_screened_potential(1.0, 1.0, qTF);
    assert(v_scr > 0.0);
    /* Screened potential decays faster than bare 1/r */
    double v_bare = 1.0 / 1.0;
    assert(v_scr < v_bare);
    printf("PASS: test_thomas_fermi\n");
}

static void test_friedel_oscillation() {
    double osc = friedel_oscillation_3d(10.0, 1.0, 1.0);
    assert(fabs(osc) <= 1.0 / 1000.0); /* ~1/r^3 decay */
    printf("PASS: test_friedel_oscillation\n");
}

static void test_eels() {
    /* EELS: -Im[1/?], should be positive for positive Im[?] */
    double complex eps = 1.0 + 0.5 * I;
    double loss = eels_loss_function(eps);
    assert(loss > 0.0);
    printf("PASS: test_eels_loss\n");
}

static void test_lindhard_dynamic() {
    /* Dynamic Lindhard at q?0, ?=0: Re[chi] = -N(0) */
    double complex chi = lindhard_3d_T0(0.01, 0.0, 1.0, 1.0, 0.01);
    double chi_re = creal(chi);
    assert(chi_re < 0.0);
    printf("PASS: test_lindhard_dynamic\n");
}

int main(void) {
    printf("=== Response Theory Tests ===\n");
    test_lindhard_static();
    test_lindhard_2d_static();
    test_rpa_dielectric();
    test_rpa_response();
    test_coulomb_potentials();
    test_plasmon_dispersion();
    test_optical_conductivity();
    test_thomas_fermi();
    test_friedel_oscillation();
    test_eels();
    test_lindhard_dynamic();
    printf("All response_theory tests passed.\n");
    return 0;
}
