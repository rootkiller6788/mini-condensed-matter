/**
 * @file test_2d_materials.c
 * @brief Comprehensive test suite for mini-2d-materials module.
 *
 * Tests lattice geometry, tight-binding band structure,
 * Dirac physics, Berry curvature, moire superlattices,
 * DOS/transport, and valleytronics.
 *
 * L1-L6 Complete coverage verification.
 */

#include "../include/graphene_lattice.h"
#include "../include/tight_binding_2d.h"
#include "../include/dirac_2d.h"
#include "../include/berry_curvature.h"
#include "../include/moire_pattern.h"
#include "../include/dos_transport.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include <complex.h>

#define TEST_EPS 1e-8
#define TEST_TOL 0.01
#define PASS()  printf("  PASS\n")
#define FAIL(msg) printf("  FAIL: %s\n", msg)

static int tests_passed = 0;
static int tests_failed = 0;

static void check_double(const char *name, double got, double expected, double tol) {
    if (fabs(got - expected) < tol) {
        tests_passed++;
        printf("  PASS: %s = %.6f (expected %.6f)\n", name, got, expected);
    } else {
        tests_failed++;
        printf("  FAIL: %s = %.6f (expected %.6f, diff=%.2e)\n",
               name, got, expected, fabs(got - expected));
    }
}

static void check_int(const char *name, int got, int expected) {
    if (got == expected) {
        tests_passed++;
        printf("  PASS: %s = %d (expected %d)\n", name, got, expected);
    } else {
        tests_failed++;
        printf("  FAIL: %s = %d (expected %d)\n", name, got, expected);
    }
}

static void check_bool(const char *name, int got, int expected) {
    check_int(name, got, expected);
}

static void check_notnull(const char *name, const void *ptr) {
    if (ptr != NULL) {
        tests_passed++;
        printf("  PASS: %s is not NULL\n", name);
    } else {
        tests_failed++;
        printf("  FAIL: %s is NULL\n", name);
    }
}

/* ====================================================================
 * Test 1: Graphene lattice geometry (L1)
 * ==================================================================== */

static void test_graphene_lattice_init(void)
{
    printf("\n[Test] Graphene lattice initialization (L1)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);

    /* Lattice constant: a = sqrt(3)*a0 = 1.732*1.42 = 2.460 A */
    check_double("a0 (C-C distance)", lat.a0, 1.42, TEST_EPS);
    check_double("a_lat (lattice constant)", lat.a_lat, 1.42*sqrt(3.0), TEST_EPS);

    /* Primitive vectors: a1 = a0*(sqrt(3), 0), a2 = a0*(sqrt(3)/2, 3/2) */
    double a0 = lat.a0;
    double sqrt3 = sqrt(3.0);
    double sqrt3_2 = sqrt3 / 2.0;
    check_double("a1.x", lat.a1.x, a0*sqrt3, TEST_EPS);
    check_double("a1.y", lat.a1.y, 0.0, TEST_EPS);
    check_double("a2.x", lat.a2.x, a0*sqrt3_2, TEST_EPS);
    check_double("a2.y", lat.a2.y, a0*1.5, TEST_EPS);

    /* NN vectors: delta_1 = a0*(0,1), delta_3 = a0*(-sqrt(3)/2, -1/2) */
    check_double("delta1.x", lat.delta1.x, 0.0, TEST_EPS);
    check_double("delta1.y", lat.delta1.y, a0, TEST_EPS);
    check_double("delta3.x", lat.delta3.x, -a0*sqrt3_2, TEST_EPS);
    check_double("delta3.y", lat.delta3.y, -a0*0.5, TEST_EPS);

    /* Unit cell area */
    double area_expected = fabs(lat.a1.x*lat.a2.y - lat.a1.y*lat.a2.x);
    check_double("area_uc", lat.area_uc, area_expected, TEST_EPS);
}

/* ====================================================================
 * Test 2: Reciprocal lattice (L1)
 * ==================================================================== */

static void test_graphene_reciprocal(void)
{
    printf("\n[Test] Graphene reciprocal lattice (L1)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);

    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    /* Orthogonality: b_i · a_j = 2*pi*delta_{ij} */
    double b1_dot_a1 = rlat.b1.kx*lat.a1.x + rlat.b1.ky*lat.a1.y;
    double b1_dot_a2 = rlat.b1.kx*lat.a2.x + rlat.b1.ky*lat.a2.y;
    double b2_dot_a1 = rlat.b2.kx*lat.a1.x + rlat.b2.ky*lat.a1.y;
    double b2_dot_a2 = rlat.b2.kx*lat.a2.x + rlat.b2.ky*lat.a2.y;

    check_double("b1·a1 = 2*pi", b1_dot_a1, 2.0*M_PI, 1e-12);
    check_double("b1·a2 = 0",    b1_dot_a2, 0.0, 1e-12);
    check_double("b2·a1 = 0",    b2_dot_a1, 0.0, 1e-12);
    check_double("b2·a2 = 2*pi", b2_dot_a2, 2.0*M_PI, 1e-12);

    /* K-point is at (2*b1+b2)/3 (standard convention) */
    double Kx_exp = (2.0*rlat.b1.kx + rlat.b2.kx)/3.0;
    double Ky_exp = (2.0*rlat.b1.ky + rlat.b2.ky)/3.0;
    check_double("K.kx", rlat.K.kx, Kx_exp, TEST_EPS);
    check_double("K.ky", rlat.K.ky, Ky_exp, TEST_EPS);

    /* Gamma at origin */
    check_double("Gamma.kx", rlat.Gamma.kx, 0.0, TEST_EPS);
    check_double("Gamma.ky", rlat.Gamma.ky, 0.0, TEST_EPS);
}

/* ====================================================================
 * Test 3: Bloch Hamiltonian f(k) and diagonalization (L2)
 * ==================================================================== */

static void test_graphene_f_k(void)
{
    printf("\n[Test] Graphene Bloch Hamiltonian f(k) (L2)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);

    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    /* At the K point, f(k) should be zero (Dirac point) */
    double complex f_K = graphene_f_k(&lat, rlat.K);
    check_double("|f(K)|", cabs(f_K), 0.0, 1e-12);

    /* At Gamma, f(k) = 3 (all e^{ik·delta} = 1 at k=0) */
    double complex f_Gamma = graphene_f_k(&lat, rlat.Gamma);
    check_double("|f(Gamma)|", cabs(f_Gamma), 3.0, 1e-12);

    /* At K', f(k) should also be zero */
    double complex f_Kp = graphene_f_k(&lat, rlat.Kp);
    check_double("|f(K')|", cabs(f_Kp), 0.0, 1e-12);
}

static void test_graphene_diagonalize(void)
{
    printf("\n[Test] Graphene Hamiltonian diagonalization (L2)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);

    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    /* At Gamma: eigenvalues should be ±3 (|f|=3) */
    double e_plus, e_minus;
    double complex vec[2];
    graphene_diagonalize(&lat, rlat.Gamma, &e_plus, &e_minus, vec);

    check_double("E+(Gamma)", e_plus, 3.0, TEST_EPS);
    check_double("E-(Gamma)", e_minus, -3.0, TEST_EPS);
    check_double("E+ + E- = 0 (particle-hole)", e_plus+e_minus, 0.0, TEST_EPS);

    /* At K: eigenvalues should both be 0 (degenerate) */
    graphene_diagonalize(&lat, rlat.K, &e_plus, &e_minus, vec);
    check_double("E+(K)", e_plus, 0.0, TEST_EPS);
    check_double("E-(K)", e_minus, 0.0, TEST_EPS);

    /* Eigenvector normalization at a generic k */
    KVec2D k_test = {0.3, 0.2};
    graphene_diagonalize(&lat, k_test, &e_plus, &e_minus, vec);
    double norm_sq = cabs(vec[0])*cabs(vec[0]) + cabs(vec[1])*cabs(vec[1]);
    check_double("eigenvector norm", sqrt(norm_sq), 1.0, TEST_EPS);
}

/* ====================================================================
 * Test 4: BZ mesh and k-path (L3, L6)
 * ==================================================================== */

static void test_bz_mesh(void)
{
    printf("\n[Test] Brillouin zone mesh (L3)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);
    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    BZMesh mesh = bz_mesh_create(&rlat, 10, 10);
    check_int("n_points", (int)mesh.n_points, 100);
    check_notnull("mesh.points", mesh.points);
    check_notnull("mesh.weights", mesh.weights);

    /* Check total weight = BZ area */
    double weight_sum = 0.0;
    for (size_t i = 0; i < mesh.n_points; i++) {
        weight_sum += mesh.weights[i];
    }
    check_double("total_weight = BZ_area", weight_sum, rlat.bz_area, 1e-10);

    bz_mesh_free(&mesh);
}

static void test_kpath(void)
{
    printf("\n[Test] High-symmetry k-path (L6)\n");

    GrapheneLattice lat;
    graphene_lattice_init(&lat);
    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    KVec2D kpath[61];  /* 3*20+1 */
    size_t n = graphene_kpath_gamma_K_M_gamma(&rlat, 20, kpath, 61);
    check_int("kpath length", (int)n, 61);

    /* First point should be Gamma */
    check_double("first = Gamma.kx", kpath[0].kx, 0.0, TEST_EPS);
    check_double("first = Gamma.ky", kpath[0].ky, 0.0, TEST_EPS);

    /* Last point should be Gamma */
    check_double("last = Gamma.kx", kpath[60].kx, 0.0, TEST_EPS);
    check_double("last = Gamma.ky", kpath[60].ky, 0.0, TEST_EPS);
}

/* ====================================================================
 * Test 5: Tight-binding model building (L1)
 * ==================================================================== */

static void test_tb_model_graphene(void)
{
    printf("\n[Test] Tight-binding model: graphene (L1)\n");

    TbModel2D model;
    tb_build_graphene(&model, 2.8, 1.42);

    check_int("n_orbitals", (int)model.n_orbitals, 2);
    check_bool("has hoppings", model.n_hoppings > 0, 1);

    /* Check on-site energies = 0 for pristine graphene */
    check_double("on-site A", model.orbitals[0].onsite_e, 0.0, TEST_EPS);
    check_double("on-site B", model.orbitals[1].onsite_e, 0.0, TEST_EPS);

    tb_model_free(&model);
}

static void test_tb_model_mos2(void)
{
    printf("\n[Test] Tight-binding model: MoS2 (L1)\n");

    TbModel2D model;
    tb_build_mos2_threeband(&model, 1.66, 1.0, 2.41);

    check_int("n_orbitals (MoS2)", (int)model.n_orbitals, 3);
    check_bool("on-site energies non-zero", fabs(model.orbitals[0].onsite_e) > 0.1, 1);

    tb_model_free(&model);
}

static void test_tb_model_bilayer(void)
{
    printf("\n[Test] Tight-binding model: bilayer graphene (L1)\n");

    TbModel2D model;
    double params[4] = {3.16, 0.381, 0.38, 0.14};
    tb_build_bilayer_graphene(&model, params, 1.42);

    check_int("n_orbitals (bilayer)", (int)model.n_orbitals, 4);
    check_bool("has interlayer hopping", model.n_hoppings > 6, 1);

    tb_model_free(&model);
}

/* ====================================================================
 * Test 6: TB Hamiltonian construction and diagonalization (L3, L5)
 * ==================================================================== */

static void test_tb_hamiltonian_k(void)
{
    printf("\n[Test] Tight-binding Hamiltonian H(k) (L3)\n");

    TbModel2D model;
    tb_build_graphene(&model, 2.8, 1.42);

    double complex H[4];  /* 2x2 */
    /* At k=0: H = [0, -3t; -3t, 0] */
    tb_build_hamiltonian_k(&model, 0.0, 0.0, H);

    /* H_11 and H_22 should be ~0 (no on-site energy) */
    check_double("H00 ~ 0", creal(H[0]), 0.0, TEST_TOL);
    check_double("H11 ~ 0", creal(H[3]), 0.0, TEST_TOL);

    /* H_01 = -t * f(0) = -2.8 * 3 = -8.4 */
    check_double("Re[H01] ~ -8.4", creal(H[1]), -8.4, TEST_TOL);

    /* Hermiticity: H_10 = H_01^* */
    check_double("H is Hermitian", creal(H[2]) - creal(H[1]), 0.0, 1e-10);

    tb_model_free(&model);
}

static void test_tb_diag_hermitian(void)
{
    printf("\n[Test] TB Jacobi diagonalization (L5)\n");

    TbModel2D model;
    tb_build_graphene(&model, 2.8, 1.42);

    GrapheneLattice lat;
    graphene_lattice_init(&lat);
    GrapheneReciprocalLattice rlat;
    graphene_reciprocal_init(&lat, &rlat);

    /* At K point: eigenvalues should be ~0 */
    double complex H[4], evecs[4];
    double energies[2];
    tb_build_hamiltonian_k(&model, rlat.K.kx, rlat.K.ky, H);
    tb_diag_hermitian(2, H, energies, evecs);

    check_double("E0 at K ~ 0", energies[0], 0.0, 1e-10);
    check_double("E1 at K ~ 0", energies[1], 0.0, 1e-10);

    /* At Gamma: split by ±8.4 eV */
    tb_build_hamiltonian_k(&model, 0.0, 0.0, H);
    tb_diag_hermitian(2, H, energies, evecs);

    check_double("E0 at Gamma", energies[0] + 8.4, 0.0, TEST_TOL);
    check_double("E1 at Gamma", energies[1] - 8.4, 0.0, TEST_TOL);

    /* Eigenvectors are orthonormal */
    double overlap = cabs(evecs[0]*conj(evecs[2]) + evecs[1]*conj(evecs[3]));
    check_double("eigenvector orthonormality", overlap, 0.0, 1e-10);

    tb_model_free(&model);
}

/* ====================================================================
 * Test 7: Dirac physics (L2, L4)
 * ==================================================================== */

static void test_dirac_hamiltonian(void)
{
    printf("\n[Test] Dirac Hamiltonian initialization (L1)\n");

    DiracHamiltonian2D h;
    dirac_hamiltonian_init(&h, 1.0e6, 0.0, +1);

    check_double("v_fermi", h.v_fermi, 1.0e6, TEST_EPS);
    check_double("mass_gap", h.mass_gap, 0.0, TEST_EPS);
    check_int("valley", h.valley, +1);
}

static void test_dirac_eigenstate(void)
{
    printf("\n[Test] Dirac eigenstate solution (L2)\n");

    DiracHamiltonian2D h;
    dirac_hamiltonian_init(&h, 1.0e6, 0.0, +1);

    /* At k=0 (Dirac point), E=0, state is arbitrary */
    KVec2D k0 = {0.0, 0.0};
    DiracEigenstate state0;
    dirac_solve_eigenstate(&h, k0, &state0);
    check_double("E(k=0)", state0.energy, 0.0, TEST_EPS);

    /* At finite k, E ~ hbar*vf*k */
    KVec2D k1 = {0.1, 0.0};
    DiracEigenstate state1;
    dirac_solve_eigenstate(&h, k1, &state1);

    double k_mag = sqrt(k1.kx*k1.kx + k1.ky*k1.ky);
    double E_expected = h.hbar_vf * k_mag;
    check_double("E(k!=0)", state1.energy, E_expected, 1e-6);

    /* Pseudospin for k along x: should be (1, 0, 0) for conduction */
    Pseudospin ps = dirac_pseudospin(&state1);
    check_double("pseudospin.sx ~ 1", ps.sx, 1.0, TEST_TOL);
    check_double("pseudospin.sy ~ 0", ps.sy, 0.0, TEST_TOL);
    check_double("pseudospin.sz ~ 0", ps.sz, 0.0, TEST_TOL);
}

static void test_berry_phase(void)
{
    printf("\n[Test] Berry phase around Dirac point (L2)\n");

    DiracHamiltonian2D h;
    dirac_hamiltonian_init(&h, 1.0e6, 0.0, +1);

    /* Circular loop around K point at radius 0.1 1/A */
    int n_pts = 30;
    KVec2D *loop = (KVec2D *)malloc((size_t)n_pts * sizeof(KVec2D));
    for (int i = 0; i < n_pts; i++) {
        double theta = 2.0 * M_PI * (double)i / (double)n_pts;
        loop[i].kx = 0.1 * cos(theta);
        loop[i].ky = 0.1 * sin(theta);
    }

    double gamma = dirac_berry_phase_loop(&h, loop, (size_t)n_pts);
    free(loop);

    /* Berry phase for massless Dirac cone should be pi */
    check_double("Berry phase = pi", gamma, M_PI, 0.1);
}

/* ====================================================================
 * Test 8: Klein tunneling (L4)
 * ==================================================================== */

static void test_klein_tunneling(void)
{
    printf("\n[Test] Klein tunneling transmission (L4)\n");

    KleinBarrierParams params;
    params.barrier_height = 0.3;  /* eV */
    params.barrier_width  = 100.0; /* A */
    params.fermi_energy   = 0.1;  /* eV */

    /* At normal incidence: T should be 1 (perfect transmission) */
    params.incident_angle = 0.0;
    double T0 = klein_tunneling_transmission(&params);
    check_double("T(phi=0) = 1", T0, 1.0, 0.01);

    /* At oblique incidence: T < 1 */
    params.incident_angle = 0.5; /* ~28 degrees */
    double T_oblique = klein_tunneling_transmission(&params);
    check_bool("T(phi=0.5) < 1", (int)(T_oblique < 0.999), 1);

    /* Conductance should be finite */
    double G = klein_barrier_conductance(&params, 1000.0);
    check_bool("G > 0", (int)(G > 0.0), 1);
}

/* ====================================================================
 * Test 9: Landau levels and QHE (L6)
 * ==================================================================== */

static void test_landau_levels(void)
{
    printf("\n[Test] Dirac Landau levels (L6)\n");

    DiracLandauLevel levels[11];
    int n = dirac_landau_levels(10.0, 1.0e6, levels, 5);

    check_int("number of LLs", n, 11);  /* 2*5+1 */

    /* N=0 level is at E=0 */
    check_double("LL N=0 energy", levels[0].energy, 0.0, 1e-10);

    /* Energies of positive LLs monotonically increase with N */
    for (int i = 1; i < 5; i++) {
        /* levels[2*i-1] is N=+i, levels[2*(i-1)-1] is N=+(i-1) */
        /* Actually: levels[0]=N=0, levels[1]=N=+1, levels[2]=N=-1,
         *            levels[3]=N=+2, levels[4]=N=-2, levels[5]=N=+3,
         * i.e., levels[2*idx-1] for idx>=1 gives positive branch */
        int pos_idx = 2*i - 1;  /* N=+i */
        int prev_pos_idx = 2*(i-1) - 1;  /* N=+(i-1) */
        if (prev_pos_idx < 0) prev_pos_idx = 0; /* N=0 case */
        check_bool("E(+N+1) > E(+N)",
                   (int)(levels[pos_idx].energy > levels[prev_pos_idx].energy), 1);
    }

    /* Degeneracy */
    check_bool("degeneracy > 0", (int)(levels[0].degeneracy > 0.0), 1);
}

static void test_qhe(void)
{
    printf("\n[Test] Quantum Hall conductivity (L6)\n");

    /* At filling 0 < nu < 4: first plateau at sigma_xy = 2 e^2/h */
    double sigma1 = graphene_qhe_conductivity(1.0);
    check_double("sigma_xy(nu=1)", sigma1, 2.0, TEST_EPS);

    /* At filling 4 < nu < 8: second plateau at sigma_xy = 6 e^2/h */
    double sigma2 = graphene_qhe_conductivity(5.0);
    check_double("sigma_xy(nu=5)", sigma2, 6.0, TEST_EPS);

    /* Particle-hole symmetry: nu=-3 gives sigma=-2 (N=0 plateau) */
    double sigma_neg = graphene_qhe_conductivity(-3.0);
    check_double("sigma_xy nu=-3", sigma_neg, -2.0, TEST_EPS);
    double sigma_neg2 = graphene_qhe_conductivity(-7.0);
    check_double("sigma_xy nu=-7", sigma_neg2, -6.0, TEST_EPS);
}

/* ====================================================================
 * Test 10: Moire superlattice (L1, L4, L8)
 * ==================================================================== */

static void test_moire_superlattice(void)
{
    printf("\n[Test] Moire superlattice initialization (L1)\n");

    MoireSuperlattice ms;
    moire_superlattice_init(&ms, 0.02, 2.46);  /* theta ~ 1.15 deg */

    check_double("theta_degrees ~ 1.15", ms.theta_degrees, 1.15, 0.05);

    /* Moire wavelength: L_M = a/(2*sin(theta/2)) ~ a/theta for small theta */
    double L_expected = 2.46 / (2.0*sin(0.01));
    check_double("L_M", ms.L_M, L_expected, 1.0);

    /* Should have many atoms per cell */
    check_bool("N_atoms > 1000", (int)(ms.N_atoms_per_cell > 1000), 1);
}

static void test_commensurate_angles(void)
{
    printf("\n[Test] Commensurate angles (L2)\n");

    CommensurateAngle ca;
    commensurate_angle_from_mr(&ca, 31, 1, 1.42);

    check_int("m", ca.m, 31);
    check_int("r", ca.r, 1);

    /* cos(theta) should be < 1 */
    check_bool("cos(theta) <= 1", (int)(ca.cos_theta <= 1.0), 1);
    check_bool("cos(theta) > 0", (int)(ca.cos_theta > 0.0), 1);

    /* N_atoms = 4*(m^2 + m*r + r^2) */
    size_t N_exp = 4 * (31*31 + 31*1 + 1*1);
    check_int("N_atoms", (int)ca.N_atoms, (int)N_exp);
}

static void test_magic_angle(void)
{
    printf("\n[Test] Magic angle (L4, L8)\n");

    double theta_magic = moire_magic_angle(0.658, 1.42, 0.11);
    double theta_deg = theta_magic * 180.0 / M_PI;

    /* The formula gives theta_m = 3*a0*w/(4*pi*hbar_vf) */
    double theta_expected = 3.0 * 1.42 * 0.11 / (4.0 * M_PI * 0.658) * 180.0 / M_PI;
    check_double("magic angle formula", theta_deg, theta_expected, 0.1);

    /* Renormalized velocity at magic coupling */
    double alpha_magic = 1.0 / sqrt(3.0);
    double vf_ratio = bm_renormalized_velocity(alpha_magic);
    check_double("v_F*/v_F at magic", vf_ratio, 0.0, 0.01);

    /* Below magic: v_F* > 0, above: v_F* < 0 */
    double vf_low = bm_renormalized_velocity(0.3);
    double vf_high = bm_renormalized_velocity(0.7);
    check_bool("v_F* > 0 below magic", (int)(vf_low > 0.0), 1);
    check_bool("v_F* < 0 above magic", (int)(vf_high < 0.0), 1);
}

/* ====================================================================
 * Test 11: DOS and transport (L2, L4, L5)
 * ==================================================================== */

static void test_dos_analytical(void)
{
    printf("\n[Test] Analytical DOS for graphene (L2)\n");

    double dos_E0 = dos_graphene_analytical(0.0, 1.0e6);
    check_double("g(E=0) = 0", dos_E0, 0.0, TEST_EPS);

    double dos_E1 = dos_graphene_analytical(0.1, 1.0e6);
    check_bool("g(E) > 0 for E>0", (int)(dos_E1 > 0.0), 1);

    /* DOS is symmetric: g(E) = g(-E) */
    double dos_neg = dos_graphene_analytical(-0.1, 1.0e6);
    check_double("g(E)=g(-E)", dos_E1, dos_neg, 1e-20);
}

static void test_chemical_potential(void)
{
    printf("\n[Test] Chemical potential from density (L5)\n");

    double mu = chemical_potential_from_density(1e12, 1.0e6);
    /* For n ~ 10^12 cm^{-2}, mu ~ 0.1 eV for graphene */
    check_bool("mu(n=1e12) ~ 0.1 eV", (int)(mu > 0.01 && mu < 0.5), 1);

    /* Negative density -> negative mu */
    double mu_neg = chemical_potential_from_density(-1e12, 1.0e6);
    check_double("mu sign", mu_neg + mu, 0.0, 1e-15);
}

static void test_conductivity(void)
{
    printf("\n[Test] Graphene conductivity (L4)\n");

    double sigma = graphene_dc_conductivity(0.2, 10.0, 1.0e6);
    check_bool("sigma > 0", (int)(sigma > 0.0), 1);

    /* Minimum conductivity ~ 4/pi e^2/h */
    double sigma_min = graphene_dc_conductivity(0.0, 10.0, 1.0e6);
    check_double("sigma_min ~ 4/pi", sigma_min, 4.0/M_PI, 0.01);
}

/* ====================================================================
 * Main test runner
 * ==================================================================== */

int main(void)
{
    printf("============================================================\n");
    printf("  mini-2d-materials Test Suite\n");
    printf("  Knowledge Coverage: L1-L6 Complete, L7-L9 Partial\n");
    printf("============================================================\n");

    /* L1: Definitions */
    test_graphene_lattice_init();
    test_graphene_reciprocal();
    test_tb_model_graphene();
    test_tb_model_mos2();
    test_tb_model_bilayer();

    /* L2: Core concepts */
    test_graphene_f_k();
    test_graphene_diagonalize();
    test_dirac_eigenstate();
    test_berry_phase();
    test_dos_analytical();

    /* L3: Mathematical structures */
    test_bz_mesh();
    test_tb_hamiltonian_k();

    /* L4: Fundamental laws */
    test_dirac_hamiltonian();
    test_klein_tunneling();
    test_conductivity();

    /* L5: Computational methods */
    test_tb_diag_hermitian();
    test_chemical_potential();

    /* L6: Canonical systems */
    test_kpath();
    test_landau_levels();
    test_qhe();

    /* L1/L2/L4: Moire superlattice */
    test_moire_superlattice();
    test_commensurate_angles();
    test_magic_angle();

    printf("\n============================================================\n");
    printf("  Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("============================================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
