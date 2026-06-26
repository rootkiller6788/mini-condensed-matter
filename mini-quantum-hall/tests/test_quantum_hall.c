/**
 * test_quantum_hall.c -- assert-based tests for quantum hall module
 *
 * Covers L1-L6, L8 functionality
 */
#include "quantum_hall_types.h"
#include "quantum_hall_models.h"
#include "quantum_hall_topology.h"
#include "quantum_hall_wavefunctions.h"
#include "quantum_hall_edges.h"
#include "quantum_hall_anyons.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name, expr) do { \
    if (expr) { tests_passed++; } \
    else { \
        tests_failed++; \
        fprintf(stderr, "FAIL: %s (%s:%d)\n", name, __FILE__, __LINE__); \
    } \
} while(0)

#define TEST_NEAR(name, val, expected, tol) do { \
    if (fabs((val)-(expected)) < (tol)) { tests_passed++; } \
    else { \
        tests_failed++; \
        fprintf(stderr, "FAIL: %s: got %.6e, expected %.6e (tol=%.1e)\n", \
                name, val, expected, tol); \
    } \
} while(0)

/* ---- L1: Landau Level Tests ---- */
static void test_landau_levels(void) {
    landau_level_t level;

    TEST("landau_level_init valid", landau_level_init(0, 10.0, QH_E_MASS, &level) == 0);
    TEST_NEAR("landau_level_energy n=0 B=10T", level.energy,
              QH_HBAR * (QH_E_CHARGE*10.0/QH_E_MASS) * 0.5, 1e-25);
    TEST("landau_level_init invalid B", landau_level_init(0, 0.0, QH_E_MASS, &level) == -1);
    TEST("landau_level_init invalid n", landau_level_init(-1, 10.0, QH_E_MASS, &level) == -1);

    double E0 = landau_level_energy(0, 10.0, QH_E_MASS);
    double E1 = landau_level_energy(1, 10.0, QH_E_MASS);
    TEST_NEAR("E_1 - E_0 = hbar*omega_c", E1 - E0,
              QH_HBAR * QH_E_CHARGE * 10.0 / QH_E_MASS, 1e-25);

    double deg = landau_level_degeneracy(10.0);
    TEST("degeneracy > 0", deg > 0.0);

    double ell = landau_magnetic_length(10.0);
    TEST_NEAR("ell_B^2 * eB = hbar", ell*ell * QH_E_CHARGE * 10.0, QH_HBAR, 1e-30);
    TEST("magnetic length invalid B", landau_magnetic_length(0.0) < 0.0);
}

/* ---- L2: Filling Factor Tests ---- */
static void test_filling_factor(void) {
    double nu = filling_factor_compute(2.4e15, 10.0);
    TEST("nu ~ 1 at typical GaAs params", fabs(nu - 1.0) < 1.0);

    double B_for_nu1 = magnetic_field_for_filling(2.4e15, 1.0);
    double nu_back = filling_factor_compute(2.4e15, B_for_nu1);
    TEST_NEAR("inverse consistency", nu_back, 1.0, 1e-9);

    filling_factor_t ff;
    filling_factor_populate(2.4e15, 10.0, &ff);
    TEST("filling_factor_populate sets nu", ff.nu > 0.0);
    TEST("filling_factor_populate sets electron_density", ff.electron_density > 0.0);
}

/* ---- L2: IQHE Tests ---- */
static void test_iqhe(void) {
    double sigma = iqhe_hall_conductance(1);
    TEST_NEAR("sigma_xy(nu=1) = e^2/h", sigma, QH_CONDUCTANCE_QUANTUM, 1e-20);

    double sigma2 = iqhe_hall_conductance(3);
    TEST_NEAR("sigma_xy(nu=3) = 3*e^2/h", sigma2, 3.0*QH_CONDUCTANCE_QUANTUM, 1e-20);

    resistivity_tensor_t rho;
    iqhe_resistivity(1, 0.0, &rho);
    TEST_NEAR("rho_xy = h/e^2 at nu=1", rho.rho_xy, 1.0/QH_CONDUCTANCE_QUANTUM, 0.1);
    TEST_NEAR("rho_xx = 0 at ideal nu=1", rho.rho_xx, 0.0, 1e-15);

    iqhe_state_t state;
    iqhe_state_init(2, 10.0, 1.0, &state);
    TEST("iqhe_state nu", state.nu_integer == 2);
    TEST("iqhe_state hall conductance", state.hall_conductance > 0.0);

    double E_act = iqhe_activation_energy(10.0, QH_E_MASS, 0.0);
    TEST("activation energy > 0", E_act > 0.0);
}

/* ---- L2: FQHE Tests ---- */
static void test_fqhe(void) {
    fqhe_state_t state;
    fqhe_state_init(1, 3, 10.0, &state);
    TEST_NEAR("fqhe nu=1/3", state.nu, 1.0/3.0, 1e-9);
    TEST("fqhe gap > 0 at nu=1/3", state.gap_energy > 0.0);
    TEST("fqhe qp charge > 0", state.quasi_hole_charge > 0.0);

    double gap = fqhe_gap_energy(1.0/3.0, 10.0, 12.9);
    TEST("gap energy > 0", gap > 0.0);

    double qp_charge = fqhe_quasiparticle_charge(1.0/3.0);
    TEST_NEAR("qp charge = e/3", qp_charge/QH_E_CHARGE, 1.0/3.0, 1e-9);

    /* CF theory tests */
    double nu_cf = composite_fermion_filling(1, 1);
    TEST_NEAR("CF: nu(p=1,m=1) = 1/3", nu_cf, 1.0/3.0, 1e-9);

    double nu_cf2 = composite_fermion_filling(2, 1);
    TEST_NEAR("CF: nu(p=2,m=1) = 2/5", nu_cf2, 2.0/5.0, 1e-9);
}

/* ---- L3: Wavefunction Tests ---- */
static void test_wavefunctions(void) {
    /* Associated Laguerre */
    double L = associated_laguerre(0, 0.0, 0.0);
    TEST_NEAR("L_0^0(0) = 1", L, 1.0, 1e-15);

    double L1 = associated_laguerre(1, 0.0, 0.0);
    TEST_NEAR("L_1^0(0) = 1", L1, 1.0, 1e-15);

    /* Hermite */
    double H0 = hermite_polynomial(0, 0.0);
    TEST_NEAR("H_0(0) = 1", H0, 1.0, 1e-15);

    double H1 = hermite_polynomial(1, 0.0);
    TEST_NEAR("H_1(0) = 0", H1, 0.0, 1e-15);

    double H2 = hermite_polynomial(2, 0.0);
    TEST_NEAR("H_2(0) = -2", H2, -2.0, 1e-15);

    /* Landau wavefunction */
    double complex psi = landau_wavefunction_symmetric(0, 0, 1e-8, 0.0, 10.0);
    TEST("wavefunction non-zero", cabs(psi) > 0.0);

    double complex psi_lll = landau_wavefunction_lowest(0, 1.0 + I*0.0);
    TEST("LLL m=0 non-zero", cabs(psi_lll) > 0.0);

    /* Laughlin wavefunction (N=2, m=3) */
    double complex z_test[2] = {1.0+I*0.0, -1.0+I*0.0};
    double complex psi_L = laughlin_wavefunction_value(2, z_test, 3, 1.0);
    /* For nu=1/3, psi should vanish when particles coincide -> antisymmetric^3 */
    TEST("Laughlin N=2 non-zero", cabs(psi_L) > 0.0);

    /* Pfaffian test */
    double complex A[4] = {0, 1.0, -1.0, 0};
    double complex pf = pfaffian_compute(A, 2);
    TEST_NEAR("Pf([[0,1],[-1,0]]) = 1", cabs(pf - 1.0), 0.0, 1e-15);

    /* Moore-Read (N=2) */
    double complex psi_MR = moore_read_wavefunction_value(2, z_test, 1.0);
    TEST("Moore-Read N=2 non-zero", cabs(psi_MR) > 0.0);
}

/* ---- L3-L4: Topology Tests ---- */
static void test_topology(void) {
    /* Berry curvature - Haldane model */
    berry_curvature_t bc;
    berry_curvature_haldane(0.5, 0.5, 1.0, 0.3, 0.5, M_PI/2.0, &bc);
    TEST("Berry curvature non-zero for topological phase", fabs(bc.curvature) > 1e-10);

    /* Berry curvature generic */
    double omega = berry_curvature_generic_2band(
        0.0, 0.0, 1.0,  1.0, 0.0, 0.0,  0.0, 1.0, 0.0);
    /* For d=(0,0,1), dkx=(1,0,0), dky=(0,1,0):
     * d_hat = (0,0,1), dkx d_hat = (1,0,0), dky d_hat = (0,1,0)
     * cross = (0,0,1), dot = 1, omega = 1/2 */
    TEST_NEAR("Berry curvature sphere", omega, 0.5, 1e-10);

    /* TKNN */
    double sigma_tknn = tknn_hall_conductance(1);
    TEST_NEAR("TKNN sigma_xy = e^2/h for C=1", sigma_tknn, QH_CONDUCTANCE_QUANTUM, 1e-20);

    /* Edge-bulk correspondence */
    TEST("edge-bulk: C=1 -> 1 edge mode", edge_bulk_correspondence_verify(1, 1) == 1);
    TEST("edge-bulk: C=0 -> 0 edge modes", edge_bulk_correspondence_verify(0, 0) == 1);
    TEST("edge-bulk mismatch detected", edge_bulk_correspondence_verify(1, 2) == 0);

    /* Diophantine equation */
    int t_r, s_r;
    hofstadter_gap_labels(1, 3, 1, &t_r, &s_r);
    TEST("Diophantine: r=1, p=1, q=3 => t_r defined", t_r != -999);

    /* Streda formula */
    double sigma_streda = streda_formula(QH_E_CHARGE/QH_PLANCK);
    TEST_NEAR("Streda: sigma_xy=e^2/h when dn/dB=e/h", sigma_streda, QH_CONDUCTANCE_QUANTUM, 1e-12);
}

/* ---- L4: Laughlin Gauge Argument Tests ---- */
static void test_laughlin_gauge(void) {
    double transported = laughlin_flux_threading(10.0, 1e-10, 1.0);
    TEST_NEAR("Laughlin: 1 e- transported per Phi_0 at nu=1", transported, 1.0, 1e-9);

    double transported_frac = laughlin_flux_threading(10.0, 1e-10, 1.0/3.0);
    TEST_NEAR("Laughlin: nu=1/3 transports 1/3 e-", transported_frac, 1.0/3.0, 1e-9);

    TEST("Laughlin gauge argument integer", laughlin_gauge_argument_integer(1) == 1);
}

/* ---- L4: Edge State Tests ---- */
static void test_edge_states(void) {
    /* Edge mode count */
    TEST("edge_mode_count(1)=1", edge_mode_count(1) == 1);
    TEST("edge_mode_count(3)=3", edge_mode_count(3) == 3);

    /* Edge conductance */
    double G = edge_conductance_landauer(1);
    TEST_NEAR("G_1 = e^2/h", G, QH_CONDUCTANCE_QUANTUM, 1e-20);

    /* Luttinger parameter */
    double g = luttinger_parameter_fqhe(1.0/3.0);
    TEST_NEAR("g = nu", g, 1.0/3.0, 1e-9);

    /* Tunneling DOS */
    double alpha = edge_tunneling_dos(1.0/3.0);
    TEST_NEAR("alpha(1/3) = 2", alpha, 2.0, 1e-9);

    /* K-matrix Hall conductance */
    int K_33_1[] = {3, 1, 1, 3};
    int t_11[] = {1, 1};
    double sigma_K = kmatrix_hall_conductance(K_33_1, t_11, 2);
    TEST_NEAR("K-matrix (3,3,1): sigma_xy = 1/2", sigma_K, 0.5, 1e-6);
}

/* ---- L8: Anyon Tests ---- */
static void test_anyons(void) {
    /* Statistical phase */
    double theta = anyon_statistical_phase(1.0/3.0);
    TEST_NEAR("theta(nu=1/3) = pi/3", theta, M_PI/3.0, 1e-9);

    double theta_braid = anyon_braid_phase_abelian(1.0/3.0, 1);
    TEST_NEAR("braid phase = 2*pi/3", theta_braid, 2.0*M_PI/3.0, 1e-9);

    /* Anyon initialization */
    anyon_t a;
    anyon_init(ANYON_LAUGHLIN_1_3, 1.0/3.0, &a);
    TEST_NEAR("Laughlin qp charge = e/3", a.charge/QH_E_CHARGE, 1.0/3.0, 1e-9);
    TEST_NEAR("Laughlin qp spin = 1/6", a.topological_spin, 1.0/6.0, 1e-9);

    /* Ising fusion */
    int result[4], n_ch;
    ising_fusion_rules(1, 1, result, &n_ch);
    TEST("sigma x sigma has 2 channels", n_ch == 2);

    /* Ising braiding */
    double complex R;
    ising_braiding_matrix_R(1, 1, 0, &R);
    TEST("R_{sigma,sigma}^I non-zero", cabs(R) > 0.99);

    /* Fibonacci fusion */
    int fib_res[4], fib_n;
    fibonacci_fusion_rules(1, 1, fib_res, &fib_n);
    TEST("tau x tau has 2 channels", fib_n == 2);

    /* F-matrix */
    double complex F_ising = ising_F_matrix(1, 1, 1, 1, 0, 0);
    TEST_NEAR("F^{sigma,sigma,sigma}_{sigma}[I,I] = 1/sqrt(2)",
              creal(F_ising), 1.0/sqrt(2.0), 1e-9);

    /* Topological entanglement entropy */
    double gamma = topological_entanglement_entropy(sqrt(3.0));
    TEST_NEAR("TEE: gamma(1/3) = 0.5*log(3)", gamma, 0.5*log(3.0), 1e-9);

    /* Quantum dimensions */
    double d_a[3], D;
    quantum_dimension_laughlin(3, d_a, &D);
    TEST_NEAR("D = sqrt(3) for nu=1/3", D, sqrt(3.0), 1e-9);

    /* Shot noise Fano factor */
    double fano = anyon_shot_noise_fano(1.0/3.0, 1.0);
    TEST_NEAR("Fano = 1/3 at nu=1/3", fano, 1.0/3.0, 1e-9);
}

int main(void) {
    printf("=== mini-quantum-hall Test Suite ===\n\n");

    test_landau_levels();
    test_filling_factor();
    test_iqhe();
    test_fqhe();
    test_wavefunctions();
    test_topology();
    test_laughlin_gauge();
    test_edge_states();
    test_anyons();

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);

    if (tests_failed > 0) {
        printf("SOME TESTS FAILED!\n");
        return 1;
    }
    printf("All tests passed.\n");
    return 0;
}
