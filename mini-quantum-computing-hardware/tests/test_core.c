/**
 * @file test_core.c
 * @brief Core tests for quantum computing hardware physics
 *
 * Tests cover: L1 definitions, L2 concepts, L4 laws, L5 algorithms
 *
 * Each test verifies a physically meaningful assertion.
 * No placeholder/stub tests — every test validates real knowledge.
 */

#include "quantum_hardware.h"
#include "josephson.h"
#include "surface_code.h"
#include "readout_control.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <complex.h>

#define EPS 1e-10
#define EPS_C 1e-6

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)

/* ==========================================================================
 * L1 — Qubit State Tests
 * ========================================================================== */
static void test_qubit_basis_states(void) {
    TEST("qubit_zero has alpha=1, beta=0");
    QubitState s = qubit_zero();
    CHECK(cabs(s.alpha - 1.0) < EPS && cabs(s.beta) < EPS,
          "qubit_zero should be |0⟩");

    TEST("qubit_one has alpha=0, beta=1");
    s = qubit_one();
    CHECK(cabs(s.alpha) < EPS && cabs(s.beta - 1.0) < EPS,
          "qubit_one should be |1⟩");

    TEST("qubit_plus is equal superposition");
    s = qubit_plus();
    double r = 1.0 / sqrt(2.0);
    CHECK(cabs(s.alpha - r) < EPS && cabs(s.beta - r) < EPS,
          "qubit_plus should be (|0⟩+|1⟩)/√2");
}

static void test_qubit_normalization(void) {
    TEST("qubit_is_normalized returns 1 for pure state");
    QubitState s = qubit_zero();
    CHECK(qubit_is_normalized(&s, EPS), "|0⟩ should be normalized");

    TEST("qubit_normalize fixes unnormalized state");
    s.alpha = 3.0;
    s.beta  = 4.0;
    qubit_normalize(&s);
    CHECK(qubit_is_normalized(&s, EPS), "Normalized state should have norm 1");
}

static void test_qubit_fidelity(void) {
    TEST("fidelity of identical states is 1");
    QubitState a = qubit_zero();
    double f = qubit_fidelity(&a, &a);
    CHECK(fabs(f - 1.0) < EPS, "Fidelity of state with itself should be 1");

    TEST("fidelity of orthogonal states is 0");
    QubitState b = qubit_one();
    f = qubit_fidelity(&a, &b);
    CHECK(fabs(f) < EPS, "Fidelity of |0⟩ and |1⟩ should be 0");
}

/* ==========================================================================
 * L1 — Bloch Sphere Tests
 * ========================================================================== */
static void test_bloch_sphere(void) {
    TEST("Bloch vector of |0⟩ is (0,0,1)");
    QubitState s = qubit_zero();
    BlochVector v = bloch_from_state(&s);
    CHECK(fabs(v.rx) < EPS && fabs(v.ry) < EPS && fabs(v.rz - 1.0) < EPS,
          "|0⟩ should map to north pole");

    TEST("Bloch vector of |1⟩ is (0,0,−1)");
    s = qubit_one();
    v = bloch_from_state(&s);
    CHECK(fabs(v.rx) < EPS && fabs(v.ry) < EPS && fabs(v.rz + 1.0) < EPS,
          "|1⟩ should map to south pole");

    TEST("Bloch vector of |+⟩ is (1,0,0)");
    s = qubit_plus();
    v = bloch_from_state(&s);
    CHECK(fabs(v.rx - 1.0) < EPS && fabs(v.ry) < EPS && fabs(v.rz) < EPS,
          "|+⟩ should map to +x axis");

    TEST("Bloch vector round-trip");
    s = qubit_init(0.6 + 0.3*I, -0.5 + 0.7*I);
    v = bloch_from_state(&s);
    QubitState s2 = bloch_to_state(&v);
    double f = qubit_fidelity(&s, &s2);
    CHECK(fabs(f - 1.0) < EPS_C, "Round-trip should recover state");
}

static void test_bloch_rotation(void) {
    TEST("π rotation around X maps |0⟩→|1⟩");
    BlochVector v = {0, 0, 1};
    v = bloch_rotate(&v, M_PI, 1, 0, 0);
    CHECK(fabs(v.rz + 1.0) < EPS_C, "X-π on |0⟩ should give |1⟩");

    TEST("π/2 rotation around Y maps |0⟩→|+⟩");
    v.rz = 1; v.rx = v.ry = 0;
    v = bloch_rotate(&v, M_PI/2, 0, 1, 0);
    CHECK(fabs(v.rx - 1.0) < EPS_C && fabs(v.rz) < EPS_C,
          "Y-π/2 on |0⟩ should give |+⟩");
}

/* ==========================================================================
 * L1 — Pauli Matrices
 * ========================================================================== */
static void test_pauli_matrices(void) {
    TEST("σ_x² = I");
    PauliMatrix X = pauli_x();
    PauliMatrix XX = {0};
    /* Matrix multiply X·X */
    XX.xx = X.xx*X.xx + X.xy*X.yx;
    XX.xy = X.xx*X.xy + X.xy*X.yy;
    XX.yx = X.yx*X.xx + X.yy*X.yx;
    XX.yy = X.yx*X.xy + X.yy*X.yy;
    CHECK(cabs(XX.xx - 1.0) < EPS && cabs(XX.xy) < EPS &&
          cabs(XX.yx) < EPS && cabs(XX.yy - 1.0) < EPS,
          "σ_x² should equal I₂");

    TEST("σ_x expectation on |+⟩ is +1");
    QubitState plus = qubit_plus();
    double ex = pauli_expectation(&X, &plus);
    CHECK(fabs(ex - 1.0) < EPS_C, "⟨+|σ_x|+⟩ = 1");

    TEST("σ_z expectation on |0⟩ is +1");
    PauliMatrix Z = pauli_z();
    QubitState zero = qubit_zero();
    double ez = pauli_expectation(&Z, &zero);
    CHECK(fabs(ez - 1.0) < EPS_C, "⟨0|σ_z|0⟩ = 1");

    TEST("Commutator [σ_x, σ_y] = 2i σ_z");
    PauliMatrix Y = pauli_y();
    PauliMatrix comm = pauli_commutator(&X, &Y);
    /* [σ_x, σ_y] = 2i σ_z = [[2i,0],[0,−2i]] */
    CHECK(cabs(comm.xx - 2.0*I) < EPS_C && cabs(comm.yy + 2.0*I) < EPS_C,
          "[σ_x, σ_y] should equal 2i σ_z");
}

/* ==========================================================================
 * L1 — Density Matrix
 * ========================================================================== */
static void test_density_matrix(void) {
    TEST("Density matrix of pure state has purity 1");
    QubitState psi = qubit_plus();
    DensityMatrix1Q rho = density_from_state(&psi);
    double p = density_purity(&rho);
    CHECK(fabs(p - 1.0) < EPS, "Pure state purity should be 1");

    TEST("Maximally mixed state has purity 0.5");
    rho = density_mixed(0.5);
    p = density_purity(&rho);
    CHECK(fabs(p - 0.5) < EPS_C, "Mixed state purity should be 0.5");

    TEST("von Neumann entropy of pure state is 0");
    rho = density_from_state(&psi);
    double S = density_von_neumann_entropy(&rho);
    CHECK(fabs(S) < EPS, "Pure state entropy should be 0");

    TEST("von Neumann entropy of maximally mixed is ln(2) ≈ 0.693");
    rho = density_mixed(0.5);
    S = density_von_neumann_entropy(&rho);
    CHECK(fabs(S - log(2.0)) < EPS_C, "Maximally mixed entropy should be ln(2)");
}

/* ==========================================================================
 * L2 — Transmon Qubit
 * ========================================================================== */
static void test_transmon_physics(void) {
    TEST("Transmon anharmonicity is negative");
    /* Typical: E_J/h = 20 GHz, E_C/h = 0.3 GHz */
    double E_J = 20e9 * QHW_HBAR;
    double E_C = 0.3e9 * QHW_HBAR;
    SuperconductingQubit q = transmon_init(E_J, E_C, 0.015);
    double alpha = qubit_anharmonicity(&q);
    CHECK(alpha < 0.0, "Transmon anharmonicity must be negative");

    TEST("ω₀₁ is real and positive GHz-scale");
    double omega = qubit_omega_01(&q);
    CHECK(omega > 1e9 && omega < 1e12, "Transmon ω₀₁ should be ~5-10 GHz");

    TEST("E_J/E_C ratio for transmon is > 20");
    double ratio = transmon_EJ_EC_ratio(&q);
    CHECK(ratio > 20.0, "Transmon needs E_J ≫ E_C");

    TEST("Charge dispersion is exponentially small");
    double eps0 = qubit_charge_dispersion(&q, 0);
    double eps1 = qubit_charge_dispersion(&q, 1);
    CHECK(eps0 < 1e-24 && eps1 < 1e-24, "Charge dispersion should be tiny for transmon");
}

/* ==========================================================================
 * L4 — Gate Operations
 * ========================================================================== */
static void test_gate_operations(void) {
    TEST("Hadamard maps |0⟩ to |+⟩");
    SingleQubitGate H = sqgate_hadamard();
    QubitState zero = qubit_zero();
    QubitState plus = qubit_plus();
    QubitState res = sqgate_apply(&H, &zero);
    double f = qubit_fidelity(&res, &plus);
    CHECK(fabs(f - 1.0) < EPS_C, "H|0⟩ should equal |+⟩");

    TEST("Pauli-X maps |0⟩ to |1⟩");
    SingleQubitGate X = sqgate_create(GATE_X, 0.0);
    QubitState one = qubit_one();
    res = sqgate_apply(&X, &zero);
    f = qubit_fidelity(&res, &one);
    CHECK(fabs(f - 1.0) < EPS_C, "X|0⟩ should equal |1⟩");

    TEST("Two Hadamards return identity");
    QubitState inter = sqgate_apply(&H, &zero);
    res = sqgate_apply(&H, &inter);
    f = qubit_fidelity(&res, &zero);
    CHECK(fabs(f - 1.0) < EPS_C, "H²|0⟩ should equal |0⟩");

    TEST("CNOT|00⟩ = |00⟩");
    TwoQubitState tqs = {1.0, 0.0, 0.0, 0.0};
    TwoQubitGate CNOT = tqgate_cnot();
    TwoQubitState tres = tqgate_apply(&CNOT, &tqs);
    CHECK(cabs(tres.c00 - 1.0) < EPS && cabs(tres.c01) < EPS &&
          cabs(tres.c10) < EPS && cabs(tres.c11) < EPS,
          "CNOT|00⟩ should equal |00⟩");
}

/* ==========================================================================
 * L4 — DiVincenzo Criteria
 * ========================================================================== */
static void test_di_vincenzo(void) {
    TEST("Transmon satisfies DiVincenzo criteria at 5 mK");
    double E_J = 30e9 * QHW_HBAR;  /* Higher frequency for lower thermal population */
    double E_C = 0.3e9 * QHW_HBAR;
    SuperconductingQubit q = transmon_init(E_J, E_C, 0.005);
    q.T1 = 100e-6;
    q.T2 = 150e-6;
    DiVincenzoCriteria crit = di_vincenzo_evaluate(&q, 20e-9, 100, 1, 0);
    int score = di_vincenzo_score(&crit);
    CHECK(score >= 5, "Transmon should pass at least 5 criteria");
}

/* ==========================================================================
 * L5 — Rabi Oscillations
 * ========================================================================== */
static void test_rabi_oscillations(void) {
    TEST("Resonant Rabi: P(|1⟩) = sin²(Ωt/2)");
    double Omega = 2.0 * M_PI * 10e6; /* 10 MHz Rabi */
    double t_pi = M_PI / Omega;
    double P = rabi_population_excited(Omega, t_pi, 0.0);
    CHECK(fabs(P - 1.0) < EPS_C, "At π-pulse time, P_excited should be 1");

    TEST("Off-resonant Rabi amplitude is reduced");
    double det = Omega;
    P = rabi_population_excited(Omega, t_pi, det);
    CHECK(P < 1.0, "Off-resonant drive should have reduced amplitude");
}

/* ==========================================================================
 * L4 — Josephson Physics
 * ========================================================================== */
static void test_josephson_physics(void) {
    TEST("JJ dc current: I = I_c sin(φ)");
    JosephsonJunction jj = jj_init(1e-6, 1e-15, 100.0, 2e-22, 1);
    double Ival = jj_dc_current(&jj, M_PI / 2.0);
    CHECK(fabs(Ival - 1e-6) < EPS_C, "I(pi/2) should equal I_c");

    TEST("Josephson energy is E_J = Phi0*Ic/(2*pi)");
    double E_J = jj_energy(&jj, 0.0);
    double E_J_expected = -QHW_PHI_0 * 1e-6 / (2.0 * M_PI);
    CHECK(fabs(E_J - E_J_expected) < 1e-30, "E_J calculation should match");

    TEST("ac Josephson: V = 1 µV → f ≈ 483.6 MHz");
    double V = 1e-6;
    double f = jj_ac_voltage_to_frequency(V);
    CHECK(fabs(f - 483.6e6) < 1e6, "1 µV should give ~483.6 MHz");
}

/* ==========================================================================
 * L6 — Surface Code
 * ========================================================================== */
static void test_surface_code(void) {
    TEST("Surface code distance d=3 → n_data = 9");
    SurfaceCodeGeometry geom = sc_geom_create(3, SURFACE_CODE_ROTATED);
    CHECK(geom.n_data == 9, "d=3 rotated surface code should have 9 data qubits");
    sc_geom_free(&geom);

    TEST("Depolarizing threshold ≈ 1%");
    double p_th = sc_threshold_depolarizing();
    CHECK(p_th > 0.005 && p_th < 0.02, "Surface code threshold should be ~1%");
}

/* ==========================================================================
 * L7 — Readout
 * ========================================================================== */
static void test_readout_snr(void) {
    TEST("Readout SNR increases with probe power");
    CircuitQEDParams cqed = cqed_init(2.0*M_PI*7e9, 2.0*M_PI*5e9,
                                       2.0*M_PI*100e6, 1e6, 1e5);
    double SNR1 = readout_SNR(&cqed, 1e-18, 1e-6);
    double SNR2 = readout_SNR(&cqed, 1e-17, 1e-6);
    CHECK(SNR2 > SNR1, "Higher probe power should give higher SNR");
}

/* ==========================================================================
 * L5 — Ramsey Experiment
 * ========================================================================== */
static void test_ramsey_experiment(void) {
    TEST("Ramsey: T2* decay reduces fringe contrast");
    RamseyExperiment rexp = ramsey_init(100, 1e-6);
    /* With detuning=0 and short T2*, the envelope should decay */
    ramsey_simulate(&rexp, 0.0, 0.5e-6);  /* 0.5 us T2*, faster than tau_max */
    /* At tau=0, Ramsey P(|1>) starts at 1.0, decays to 0.5 at long tau */
    CHECK(rexp.P_excited[0] > rexp.P_excited[rexp.n_points-1],
          "Ramsey envelope should decay with finite T2*");
    ramsey_free(&rexp);
}

/* ==========================================================================
 * L3 — RCSJ Model
 * ========================================================================== */
static void test_rcsj_model(void) {
    TEST("RCSJ plasma frequency is in GHz range");
    RCSJModel m = rcsj_init(1e-6, 100, 1e-15);
    double omega_p = m.omega_p;
    CHECK(omega_p > 1e9 && omega_p < 1e13, "JJ plasma frequency should be GHz-THz");

    TEST("RSJ model: V=0 below I_c in overdamped limit");
    /* Use RSJ model (neglect capacitance): V = R_N * sqrt(I^2 - I_c^2) for I > I_c */
    JosephsonJunction jj_rsj = jj_init(1e-6, 1e-15, 100.0, 2e-22, 1);
    double V_below = jj_rsj_voltage(&jj_rsj, 0.5e-6, 1e-12);
    double V_above = jj_rsj_voltage(&jj_rsj, 1.5e-6, 1e-12);
    CHECK(fabs(V_below) < EPS && V_above > 0.0,
          "RSJ: V=0 below I_c, V>0 above I_c");
}

/* ==========================================================================
 * L2 — Circuit QED
 * ========================================================================== */
static void test_circuit_qed(void) {
    TEST("Dispersive shift chi = g^2/Delta");
    double g_hz = 100e6;
    double Delta_hz = 5e9 - 7e9;
    CircuitQEDParams cqed = cqed_init(2.0*M_PI*7e9, 2.0*M_PI*5e9,
                                       2.0*M_PI*g_hz, 1e6, 1e5);
    double chi_hz = cqed_dispersive_shift(&cqed) / (2.0*M_PI); /* Convert to Hz */
    double expected_hz = (g_hz*g_hz) / Delta_hz;
    CHECK(fabs(chi_hz - expected_hz) < 1e6, "Dispersive shift should follow g^2/Delta");

    TEST("Dispersive regime: |Delta| >> g");
    CHECK(cqed_is_dispersive(&cqed), "Should be in dispersive regime");
}

/* ==========================================================================
 * L5 — State Tomography
 * ========================================================================== */
static void test_state_tomography(void) {
    TEST("Linear reconstruction of |0⟩ yields correct ρ");
    StateTomography st = state_tomo_init();
    state_tomo_add_measurement(&st, 0, 1.0); /* ⟨Z⟩ = +1 */
    state_tomo_add_measurement(&st, 1, 0.0); /* ⟨X⟩ = 0 */
    state_tomo_add_measurement(&st, 2, 0.0); /* ⟨Y⟩ = 0 */
    state_tomo_reconstruct_linear(&st);
    CHECK(fabs(creal(st.reconstructed.rho00) - 1.0) < EPS_C &&
          fabs(creal(st.reconstructed.rho11)) < EPS_C,
          "Reconstructed ρ should be |0⟩⟨0|");
    CHECK(state_tomo_is_valid(&st), "Physical state should be valid");
}

/* ==========================================================================
 * L8 — DRAG Pulse
 * ========================================================================== */
static void test_drag_pulse(void) {
    TEST("DRAG pulse has non-zero Q component");
    DRAGPulse drag = drag_create(100, 20e-9, -2.0*M_PI*300e6);
    drag_set_gaussian(&drag, 3e-9);
    double sum_Q = 0.0;
    for (int i = 0; i < 100; i++) sum_Q += fabs(drag.Q_waveform[i]);
    CHECK(sum_Q > 0.0, "DRAG pulse should have non-zero quadrature");
    drag_free(&drag);
}

/* ==========================================================================
 * L5 — Lindblad Master Equation
 * ========================================================================== */
static void test_lindblad(void) {
    TEST("Lindblad: |1⟩ decays to |0⟩");
    DensityMatrix1Q rho = density_mixed(0.0); /* |1⟩ */
    lindblad_evolve(&rho, 5e9, 1e-6, 1e-3, 1e-9, 1000);
    double p0 = creal(rho.rho00);
    CHECK(p0 > 0.3, "After T1 evolution, |1⟩ should partially decay to |0⟩");
}

/* ==========================================================================
 * L7 — Randomized Benchmarking
 * ========================================================================== */
static void test_rb(void) {
    TEST("RB depolarizing parameter 0 ≤ p ≤ 1");
    RBResult rb = rb_init(10, 20);
    for (int i = 0; i < 10; i++) {
        rb.fidelities[i] = 0.5 + 0.5 * exp(-0.01 * (i + 1));
    }
    rb_fit_exponential(&rb);
    CHECK(rb.p >= 0.0 && rb.p <= 1.0, "p should be between 0 and 1");
    CHECK(rb.avg_gate_fidelity >= 0.5, "Average fidelity should be ≥ 0.5");
    rb_free(&rb);
}

/* ==========================================================================
 * Main
 * ========================================================================== */
int main(void) {
    printf("\n=== mini-quantum-computing-hardware Test Suite ===\n");
    printf("Physical constants:\n");
    printf("  ħ    = %.6e J·s\n", QHW_HBAR);
    printf("  Φ₀   = %.6e Wb\n", QHW_PHI_0);
    printf("  k_B  = %.6e J/K\n", QHW_KB);
    printf("  K_J  = %.6e Hz/V\n", QHW_KJ);
    printf("\n");

    /* L1 — Definitions */
    test_qubit_basis_states();
    test_qubit_normalization();
    test_qubit_fidelity();
    test_bloch_sphere();
    test_bloch_rotation();
    test_pauli_matrices();
    test_density_matrix();

    /* L2 — Core concepts */
    test_transmon_physics();
    test_circuit_qed();
    test_josephson_physics();

    /* L3 — Math structures */
    test_rcsj_model();

    /* L4 — Fundamental laws */
    test_gate_operations();
    test_di_vincenzo();

    /* L5 — Computational methods */
    test_rabi_oscillations();
    test_ramsey_experiment();
    test_state_tomography();
    test_lindblad();
    test_rb();

    /* L6 — Canonical systems */
    test_surface_code();

    /* L7 — Applications */
    test_readout_snr();

    /* L8 — Advanced */
    test_drag_pulse();

    printf("\n=== Results: %d PASS, %d FAIL ===\n",
           tests_passed, tests_failed);
    return tests_failed > 0 ? 1 : 0;
}
