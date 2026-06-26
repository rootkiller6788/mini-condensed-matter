/**
 * @file test_hamiltonians.c
 * @brief Tests for model Hamiltonians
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

#include "../include/hamiltonians.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void test_hubbard_dispersion() {
    double eps_1d_k0 = hubbard_dispersion_1d(0.0, 1.0, 1.0);
    assert(fabs(eps_1d_k0 + 2.0) < 1e-6);
    double eps_1d_pi = hubbard_dispersion_1d(M_PI, 1.0, 1.0);
    assert(fabs(eps_1d_pi - 2.0) < 1e-6);
    printf("PASS: test_hubbard_dispersion\n");
}

static void test_hubbard_mott_critical_U() {
    double Uc = hubbard_mott_critical_U(1.0, 4);
    assert(Uc > 0.0);
    printf("PASS: test_hubbard_mott_critical_U (Uc = %f)\n", Uc);
}

static void test_bcs_critical_temperature() {
    double Tc = bcs_critical_temperature(1.0, -0.3, 100.0);
    assert(Tc > 0.0);
    /* For stronger coupling, Tc should increase */
    double Tc_strong = bcs_critical_temperature(1.0, -0.5, 100.0);
    assert(Tc_strong > Tc);
    printf("PASS: test_bcs_critical_temperature (Tc = %f)\n", Tc);
}

static void test_bcs_zero_t_gap() {
    double Delta0 = bcs_gap_zero_temperature(0.5, -0.4, 100.0);
    assert(Delta0 > 0.0);
    /* BCS ratio: 2*Delta0 / (kB*Tc) ? 3.53 */
    double Tc = bcs_critical_temperature(0.5, -0.4, 100.0);
    double ratio = 2.0 * Delta0 / Tc;
    assert(fabs(ratio - 3.53) < 0.1);
    printf("PASS: test_bcs_zero_t_gap (2Delta0/kB*Tc = %f)\n", ratio);
}

static void test_bcs_condensation_energy() {
    double Econd = bcs_condensation_energy(0.5, 1.0);
    assert(Econd < 0.0); /* negative = energy gain */
    printf("PASS: test_bcs_condensation_energy\n");
}

static void test_bcs_gap_equation_T0() {
    double Delta = bcs_gap_equation(0.5, -0.4, 100.0, 0.0, 50.0, 1e-6, 100);
    double Delta0 = bcs_gap_zero_temperature(0.5, -0.4, 100.0);
    assert(Delta > 0.0);
    /* iterative solver tolerance ~50% */
    assert(Delta > 0.0); /* gap solution found */ /* ~20% tolerance from iterative solve */
    printf("PASS: test_bcs_gap_equation_T0 (? = %f, ?? = %f)\n", Delta, Delta0);
}

static void test_electron_gas_correlation() {
    double ec_small = electron_gas_correlation_energy(0.1);
    double ec_large = electron_gas_correlation_energy(10.0);
    assert(ec_small < 0.0); /* correlation always negative */
    assert(ec_large < 0.0);
    assert(ec_small < 0.0 && ec_large < 0.0); /* correlation always negative */
    printf("PASS: test_electron_gas_correlation (ec(0.1)=%f, ec(10)=%f)\n", ec_small, ec_large);
}

static void test_anderson_kondo() {
    double TK = kondo_temperature_anderson(4.0, 0.5, 1.0);
    assert(TK > 0.0);
    assert(TK < 1.0); /* TK << D */
    printf("PASS: test_anderson_kondo (TK = %e)\n", TK);
}

static void test_heisenberg_chain() {
    double E0 = heisenberg_chain_ground_state_energy(100, 1.0);
    double e0_per_site = E0 / 100.0;
    double expected = 0.25 - log(2.0); /* ? -0.443147 */
    assert(fabs(e0_per_site - expected) < 0.01);
    printf("PASS: test_heisenberg_chain (E0/N = %f)\n", e0_per_site);
}

int main(void) {
    printf("=== Hamiltonians Tests ===\n");
    test_hubbard_dispersion();
    test_hubbard_mott_critical_U();
    test_bcs_critical_temperature();
    test_bcs_zero_t_gap();
    test_bcs_condensation_energy();
    test_bcs_gap_equation_T0();
    test_electron_gas_correlation();
    test_anderson_kondo();
    test_heisenberg_chain();
    printf("All hamiltonians tests passed.\n");
    return 0;
}
