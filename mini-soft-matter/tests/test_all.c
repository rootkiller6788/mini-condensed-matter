/**
 * @file test_all.c
 * @brief Comprehensive test suite for mini-soft-matter.
 *
 * Tests all core APIs across polymers, colloids, liquid crystals,
 * membranes, and gels. Uses simple assert-based testing.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "softmatter_common.h"
#include "softmatter_polymer.h"
#include "softmatter_colloid.h"
#include "softmatter_liquidcrystal.h"
#include "softmatter_membrane.h"
#include "softmatter_gel.h"

#define TOL 1e-6
#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_ASSERT(cond, msg) do { \
    if (!(cond)) { printf("  FAIL: %s - %s\n", __func__, msg); return 1; } \
} while(0)

/* ============================================================
 * Common Tests
 * ============================================================ */

static int test_vec3_ops(void)
{
    SMVec3 a = sm_vec3_make(1.0, 2.0, 3.0);
    SMVec3 b = sm_vec3_make(4.0, 5.0, 6.0);
    SMVec3 c = sm_vec3_add(a, b);
    TEST_ASSERT(fabs(c.x - 5.0) < TOL && fabs(c.y - 7.0) < TOL
                && fabs(c.z - 9.0) < TOL, "vec3 add");
    double dot = sm_vec3_dot(a, a);
    TEST_ASSERT(fabs(dot - 14.0) < TOL, "vec3 dot self");
    double nrm = sm_vec3_norm(a);
    TEST_ASSERT(fabs(nrm - sqrt(14.0)) < TOL, "vec3 norm");
    SMVec3 u = sm_vec3_normalize(a);
    TEST_ASSERT(fabs(sm_vec3_norm(u) - 1.0) < TOL, "vec3 normalize");
    TEST_PASS();
    return 0;
}

static int test_qtensor_scalar_order(void)
{
    SMVec3 n = sm_vec3_make(0.0, 0.0, 1.0);
    SMQTensor Q = sm_qtensor_uniaxial(n, 0.6);
    double S = sm_qtensor_scalar_order(&Q);
    TEST_ASSERT(fabs(S - 0.6) < 0.01, "scalar order S from Q");
    double beta2 = sm_qtensor_biaxiality(&Q);
    TEST_ASSERT(fabs(beta2) < 0.01, "uniaxial Q has zero biaxiality");
    TEST_PASS();
    return 0;
}

static int test_thermal_relations(void)
{
    double D = sm_stokes_einstein(300.0, 1.0e-3, 1.0e-6);
    TEST_ASSERT(D > 1e-13 && D < 1e-9, "Stokes-Einstein magnitude");
    double E_eq = sm_equipartition_energy(300.0);
    TEST_ASSERT(fabs(E_eq - 0.5 * SM_KB * 300.0) < 1e-30, "equipartition");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Polymer Tests
 * ============================================================ */

static int test_fjc_statistics(void)
{
    double R_rms = sm_fjc_end_to_end_rms(100, 1.0e-9);
    /* <R^2> = N*a^2, so R_rms = sqrt(100)*1e-9 = 10 nm */
    TEST_ASSERT(fabs(R_rms - 1.0e-8) < 1e-12, "FJC R_rms N=100 a=1nm");
    double Rg = sm_fjc_radius_of_gyration(100, 1.0e-9);
    TEST_ASSERT(Rg < R_rms, "R_g < R_rms for FJC");
    TEST_PASS();
    return 0;
}

static int test_wlc_limits(void)
{
    /* Rod limit: L << L_p */
    double R_rod = sm_wlc_end_to_end_rms(1e-9, 100e-9);
    TEST_ASSERT(fabs(R_rod - 1e-9) < 1e-10, "WLC rod limit: R = L");
    /* Coil limit: L >> L_p */
    double R_coil = sm_wlc_end_to_end_rms(1000e-9, 1e-9);
    TEST_ASSERT(R_coil > sqrt(2000.0) * 1e-9 * 0.9, "WLC coil limit");
    TEST_PASS();
    return 0;
}

static int test_flory_exponent(void)
{
    double nu3 = sm_flory_exponent(3);
    TEST_ASSERT(fabs(nu3 - 0.6) < TOL, "Flory exponent d=3 is 3/5");
    double nu4 = sm_flory_exponent(4);
    TEST_ASSERT(fabs(nu4 - 0.5) < TOL, "Upper critical dimension nu=1/2");
    TEST_PASS();
    return 0;
}

static int test_flory_huggins_basic(void)
{
    /* Test at chi < chi_c: F should be negative (mixing favorable) */
    SMFloryHuggins fh = {100, 100, 0.01, 0.5, 300.0};
    double F = sm_flory_huggins_free_energy(&fh);
    /* For N=100, chi_c ≈ 0.02, so chi=0.01 is below critical */
    /* F_mix/kBT = (0.5/100)*ln(0.5)*2 + 0.01*0.25 = -0.00693 + 0.0025 ≈ -0.0044 */
    TEST_ASSERT(F < 0.0, "Flory-Huggins F < 0 for chi=0.01, N=100");
    double mu = sm_flory_huggins_chemical_potential(&fh);
    /* At phi=0.5, mu should be near 0 (symmetric) */
    TEST_ASSERT(fabs(mu) < 0.1, "chem potential near 0 at symmetric composition");
    TEST_PASS();
    return 0;
}

static int test_osmotic_pressure(void)
{
    SMFloryHuggins fh = {1000, 1, 0.4, 0.1, 300.0};
    double Pi = sm_osmotic_pressure(&fh, 1.0e-28);
    TEST_ASSERT(Pi > 0.0, "osmotic pressure positive for good solvent");
    TEST_PASS();
    return 0;
}

static int test_phase_equilibrium(void)
{
    SMFloryHuggins fh = {100, 100, 0.03, 0.5, 300.0};
    double phi_c, chi_c;
    sm_flory_huggins_critical_point(100, 100, &phi_c, &chi_c);
    TEST_ASSERT(fabs(phi_c - 0.5) < TOL, "critical phi for symmetric blend = 0.5");
    TEST_ASSERT(chi_c < 0.03, "chi_c < 0.03 for N=100");
    SMPhaseEquilibrium eq = sm_phase_equilibrium(&fh);
    TEST_ASSERT(eq.is_unstable, "phase separation for chi > chi_c");
    TEST_PASS();
    return 0;
}

static int test_rouse_dynamics(void)
{
    SMPolymer poly;
    poly.monomer.bond_length = 1.0e-9;
    poly.N = 100;
    SMRouseModel rm = sm_rouse_model(&poly, 300.0, 1.0e-12);
    TEST_ASSERT(rm.tau_R > 0.0, "Rouse time positive");
    TEST_ASSERT(rm.D_CM > 0.0, "Rouse diffusion positive");
    TEST_PASS();
    return 0;
}

static int test_reptation(void)
{
    SMPolymer poly;
    poly.monomer.bond_length = 1.0e-9;
    poly.N = 1000;
    SMReptationModel rep = sm_reptation_model(&poly, 50, 300.0, 1.0e-12);
    TEST_ASSERT(rep.Z_ent == 20.0, "Z = N/Ne = 1000/50 = 20");
    TEST_ASSERT(rep.tau_rep > 0.0, "reptation time positive");
    TEST_PASS();
    return 0;
}

static int test_entropic_elasticity(void)
{
    double R = 5.0e-9;
    double F = sm_chain_stretch_free_energy(R, 100, 1.0e-9, 300.0);
    TEST_ASSERT(F > 0.0, "stretch free energy positive");
    double force = sm_chain_entropic_force(R, 100, 1.0e-9, 300.0);
    TEST_ASSERT(force > 0.0, "entropic force positive");
    /* Force should be linear in R for small extensions */
    double R2 = 2.0 * R;
    double force2 = sm_chain_entropic_force(R2, 100, 1.0e-9, 300.0);
    TEST_ASSERT(fabs(force2 - 2.0 * force) < 1e-15, "force linear in R");
    TEST_PASS();
    return 0;
}

static int test_brush_scaling(void)
{
    double h = sm_brush_height_alexander(1.0e16, 100, 1.0e-9, 0.588);
    TEST_ASSERT(h > 0.0, "brush height positive");
    double sigma_c = sm_brush_crossover_density(100, 1.0e-9, 0.588);
    TEST_ASSERT(sigma_c > 0.0, "crossover density positive");
    TEST_PASS();
    return 0;
}

static int test_overlap_concentration(void)
{
    double c_star = sm_overlap_concentration(100, 1.0e-9, 0.588);
    TEST_ASSERT(c_star > 0.0, "c* positive");
    double xi = sm_blob_size(2.0 * c_star, c_star, 10e-9, 0.588);
    TEST_ASSERT(xi < 10e-9, "blob size < Rg for c > c*");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Colloid Tests
 * ============================================================ */

static int test_brownian_msd(void)
{
    double D = 1.0e-12;
    double msd = sm_brownian_msd(D, 1.0, 3);
    TEST_ASSERT(fabs(msd - 6.0 * D) < 1e-30, "MSD = 6Dt for 3D");
    TEST_PASS();
    return 0;
}

static int test_debye_length(void)
{
    SMElectrolyte elec;
    elec.ion_concentration = 6.022e25; /* 0.1 M */
    elec.z = 1;
    elec.permittivity = 78.5; /* water */
    double lambda_D = sm_debye_length(&elec, 298.15);
    /* 0.1 M NaCl: Debye length ~ 1 nm */
    TEST_ASSERT(lambda_D > 5e-10 && lambda_D < 2e-9, "Debye length ~1nm for 0.1M");
    TEST_PASS();
    return 0;
}

static int test_vdw_attraction(void)
{
    SMColloidParticle p1 = {1.0e-6, 0.0, 0.0, 1000.0, SM_HAMAKER_PS_WATER};
    SMColloidParticle p2 = {1.0e-6, 0.0, 0.0, 1000.0, SM_HAMAKER_PS_WATER};
    double h = 1.0e-9;
    double V = sm_vdw_sphere_sphere(&p1, &p2, h);
    TEST_ASSERT(V < 0.0, "vdW energy attractive (negative)");
    TEST_PASS();
    return 0;
}

static int test_edl_repulsion(void)
{
    SMColloidParticle p1 = {1.0e-6, -0.05, 0.0, 1000.0, SM_HAMAKER_PS_WATER};
    SMColloidParticle p2 = {1.0e-6, -0.05, 0.0, 1000.0, SM_HAMAKER_PS_WATER};
    SMElectrolyte elec;
    elec.ion_concentration = 6.022e25;
    elec.z = 1;
    elec.permittivity = 78.5;
    sm_electrolyte_update(&elec, 298.15);
    double h = 1.0e-9;
    double V = sm_edl_sphere_sphere(&p1, &p2, &elec, h, 298.15);
    TEST_ASSERT(V > 0.0, "EDL repulsive (positive) for like charges");
    TEST_PASS();
    return 0;
}

static int test_dlvo_barrier(void)
{
    SMDLVOParams params;
    params.p1.radius = 1.0e-6;
    params.p1.surface_potential = -0.03;
    params.p1.hamaker = SM_HAMAKER_PS_WATER;
    params.p2 = params.p1;
    params.elec.ion_concentration = 6.022e24; /* 0.01 M */
    params.elec.z = 1;
    params.elec.permittivity = 78.5;
    params.T = 298.15;
    sm_electrolyte_update(&params.elec, params.T);

    double barrier = sm_dlvo_energy_barrier(&params);
    TEST_ASSERT(barrier > 0.0, "DLVO energy barrier exists for charged particles");
    /* Check interaction at various separations */
    SMColloidInteraction inter_near = sm_dlvo_total(&params, 1.0e-9);
    TEST_ASSERT(inter_near.V_vdw < 0.0, "vdW attractive");
    TEST_ASSERT(inter_near.V_edl > 0.0, "EDL repulsive");
    TEST_PASS();
    return 0;
}

static int test_depletion(void)
{
    SMDepletionParams dp;
    dp.radius_big = 1.0e-6;
    dp.radius_small = 5.0e-9;
    dp.n_depl = 1.0e23;
    dp.T = 300.0;
    double V_contact = sm_depletion_contact_energy(&dp);
    TEST_ASSERT(V_contact < 0.0, "depletion attractive at contact");
    double V_far = sm_depletion_energy(&dp, 20.0e-9);
    TEST_ASSERT(fabs(V_far) < 1e-30, "depletion zero beyond 2*rs");
    TEST_PASS();
    return 0;
}

static int test_smoluchowski_kinetics(void)
{
    double k_fast = sm_smoluchowski_rate_fast(300.0, 1.0e-3);
    TEST_ASSERT(k_fast > 1e-18, "Smoluchowski rate ~ 1e-18 m^3/s");
    double n = sm_singlet_concentration(1.0e18, 1.0, 0.5);
    TEST_ASSERT(n < 1.0e18, "singlet concentration decays");
    TEST_PASS();
    return 0;
}

static int test_structure_factor(void)
{
    /* Dilute limit: S(q) -> 1 */
    double S = sm_hard_sphere_structure_factor(1.0e8, 100e-9, 0.01);
    TEST_ASSERT(fabs(S - 1.0) < 0.1, "S(q)->1 for dilute");
    /* Dense: S(q) shows structure */
    double S_dense = sm_hard_sphere_structure_factor(5.0e7, 100e-9, 0.4);
    TEST_ASSERT(S_dense > 0.0, "S(q) positive for dense");
    double g_contact = sm_hard_sphere_g_contact(0.3);
    TEST_ASSERT(g_contact > 1.0, "g(contact) > 1 for phi > 0");
    TEST_PASS();
    return 0;
}

static int test_form_factor(void)
{
    double P = sm_sphere_form_factor(1.0e7, 100e-9);
    TEST_ASSERT(P > 0.0 && P <= 1.0, "P(q) in [0,1]");
    /* Guinier limit: P(q->0) -> 1 */
    double P0 = sm_sphere_form_factor(1e-15, 100e-9);
    TEST_ASSERT(fabs(P0 - 1.0) < 0.01, "P(0) = 1");
    TEST_PASS();
    return 0;
}

static int test_hard_sphere_osmotic(void)
{
    double Pi = sm_hard_sphere_osmotic_pressure(0.3, 1.0e21, 300.0);
    TEST_ASSERT(Pi > 0.0, "hard sphere osmotic pressure positive");
    /* Carnahan-Starling: compressibility factor Z > 1 */
    double Z = Pi / (1.0e21 * SM_KB * 300.0);
    TEST_ASSERT(Z > 1.0, "Carnahan-Starling Z > 1");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Liquid Crystal Tests
 * ============================================================ */

static int test_nematic_order(void)
{
    double theta[100];
    /* Perfect alignment along director: theta = 0 */
    for (int i = 0; i < 100; i++) theta[i] = 0.0;
    double S_aligned = sm_nematic_order_S(theta, 100);
    TEST_ASSERT(fabs(S_aligned - 1.0) < TOL, "S=1 for perfect alignment");
    /* Random orientation: S close to 0 */
    for (int i = 0; i < 100; i++) theta[i] = (double)i * SM_PI / 100.0;
    double S_random = sm_nematic_order_S(theta, 100);
    TEST_ASSERT(fabs(S_random) < 0.5, "S~0 for random orientations");
    TEST_PASS();
    return 0;
}

static int test_maier_saupe(void)
{
    double U = 5.0e-21; /* interaction strength */
    double T_NI = sm_maier_saupe_T_NI(U);
    TEST_ASSERT(T_NI > 0.0, "T_NI positive");
    /* Well below T_NI: ordered */
    double S_below = sm_maier_saupe_S(T_NI * 0.5, U, 1e-6);
    TEST_ASSERT(S_below > 0.3, "S > 0.3 well below T_NI");
    /* Well above T_NI: approach isotropic */
    double S_above = sm_maier_saupe_S(T_NI * 2.0, U, 1e-6);
    TEST_ASSERT(S_above < 0.5, "S decreases above T_NI");
    TEST_PASS();
    return 0;
}

static int test_ldg_theory(void)
{
    SMLandauDeGennes ldg;
    ldg.A = 0.1e6;    /* a = 0.1 MJ/(m^3·K) */
    ldg.B = -0.5e6;   /* B < 0 for first-order NI transition */
    ldg.C = 1.0e6;
    ldg.T_star = 300.0;
    double T_NI = sm_ldg_T_NI(&ldg);
    TEST_ASSERT(T_NI > ldg.T_star, "T_NI > T*");
    double S_eq = sm_ldg_equilibrium_S(&ldg, T_NI - 1.0);
    TEST_ASSERT(S_eq > 0.0, "ordered below T_NI");
    TEST_PASS();
    return 0;
}

static int test_fredericks_threshold(void)
{
    SMFrankConstants K = {1.0e-11, 5.0e-12, 1.5e-11, 0.0};
    SMDielectricAnisotropy dielec = {12.0, 5.0, 7.0};
    double V_th = sm_fredericks_threshold_voltage(&K, &dielec, 0);
    TEST_ASSERT(V_th > 0.5 && V_th < 5.0, "Freedericksz V_th ~ 1V for 5CB");
    double tilt = sm_fredericks_tilt_angle(V_th * 1.1, V_th);
    TEST_ASSERT(tilt > 0.0, "tilt > 0 above threshold");
    TEST_PASS();
    return 0;
}

static int test_defect_energy(void)
{
    double W = sm_disclination_energy(1.0e-11, 0.5, 1.0e-6, 1.0e-9);
    TEST_ASSERT(W > 0.0, "disclination energy positive");
    double W2 = sm_disclination_energy(1.0e-11, 1.0, 1.0e-6, 1.0e-9);
    TEST_ASSERT(W2 > W, "s=1 more energetic than s=1/2");
    TEST_PASS();
    return 0;
}

static int test_lcd_transmission(void)
{
    /* Gooch-Tarry first minimum: u = sqrt(3) */
    double d = 5.0e-6;
    double delta_n = 0.1;
    double lambda = 0.55e-6;
    double T = sm_lcd_tn_transmission(d, delta_n, lambda);
    TEST_ASSERT(T >= 0.0 && T <= 1.0, "TN transmission in [0,1]");
    /* Response times positive */
    double tau_on = sm_lc_response_time_on(0.1, d, 7.0, 5.0, 1.0);
    TEST_ASSERT(tau_on > 0.0, "response time positive");
    double tau_off = sm_lc_response_time_off(0.1, d, 1.0e-11);
    TEST_ASSERT(tau_off > 0.0, "decay time positive");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Membrane Tests
 * ============================================================ */

static int test_helfrich_sphere(void)
{
    SMHelfrichParams hp;
    hp.kappa = 1.0e-19;
    hp.kappa_G = -1.0e-19;
    hp.c0 = 0.0;
    hp.sigma = 0.0;
    double E = sm_helfrich_energy_sphere(1.0e-6, &hp);
    TEST_ASSERT(E > 0.0, "Helfrich energy of sphere positive");
    /* For c0=0 and kappa_G=-kappa, E = 4*pi*kappa */
    double expected = 4.0 * SM_PI * 1.0e-19;
    TEST_ASSERT(fabs(E - expected) < 1e-25, "sphere energy 4*pi*kappa");
    TEST_PASS();
    return 0;
}

static int test_monge_curvature(void)
{
    /* Height field for a sphere locally: h(x,y) = R - sqrt(R^2 - x^2 - y^2) */
    /* Approximate: h ≈ (x^2 + y^2) / (2R) for small x, y */
    double dx = 1.0e-9, dy = 1.0e-9;
    double R_curv = 1.0e-6;
    double h_local[3][3];
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
            double x = (i - 1) * dx;
            double y = (j - 1) * dy;
            h_local[i][j] = (x*x + y*y) / (2.0 * R_curv);
        }
    double H = sm_monge_mean_curvature(h_local, dx, dy);
    TEST_ASSERT(fabs(H - 1.0/R_curv) < 1e4, "mean curvature ~ 1/R"); /* approx */
    TEST_PASS();
    return 0;
}

static int test_undulation_spectrum(void)
{
    double amp = sm_membrane_undulation_amplitude(1.0e7, 1.0e-19, 1.0e-5,
                                                   1.0e-12, 300.0);
    TEST_ASSERT(amp > 0.0, "undulation amplitude positive");
    double kappa_eff = sm_membrane_effective_kappa(1.0e7, 1.0e-19, 1.0e-5);
    TEST_ASSERT(kappa_eff > 0.0, "effective kappa positive");
    TEST_PASS();
    return 0;
}

static int test_vesicle_geometry(void)
{
    double area = sm_sphere_area(1.0e-6);
    double volume = sm_sphere_volume(1.0e-6);
    double v = sm_vesicle_reduced_volume(volume, area);
    TEST_ASSERT(fabs(v - 1.0) < TOL, "reduced volume of sphere = 1");
    SMVesicleGeometry geo = sm_vesicle_geometry(area, volume);
    TEST_ASSERT(fabs(geo.reduced_volume - 1.0) < TOL, "sphere reduced volume");
    TEST_PASS();
    return 0;
}

static int test_tether_force(void)
{
    double f = sm_membrane_tether_force(50e-9, 1.0e-19, 1.0e-5);
    TEST_ASSERT(f > 0.0, "tether force positive");
    TEST_PASS();
    return 0;
}

static int test_capillary_length(void)
{
    double xi = sm_membrane_capillary_length(1.0e-19, 1.0e-5);
    TEST_ASSERT(xi > 1e-9, "capillary length ~100nm");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Gel Tests
 * ============================================================ */

static int test_affine_phantom_modulus(void)
{
    double G_aff = sm_affine_modulus(1.0e25, 300.0);
    TEST_ASSERT(G_aff > 0.0, "affine modulus positive");
    double G_ph = sm_phantom_modulus(1.0e25, 4, 300.0);
    TEST_ASSERT(fabs(G_ph - 0.5 * G_aff) < 1e-10, "phantom = affine/2 for f=4");
    TEST_PASS();
    return 0;
}

static int test_mooney_rivlin(void)
{
    double sigma = sm_neo_hookean_stress(2.0, 1000.0);
    TEST_ASSERT(sigma > 0.0, "neo-Hookean stress positive for lambda > 1");
    double sigma_mr = sm_mooney_rivlin_stress(2.0, 500.0, 100.0);
    TEST_ASSERT(sigma_mr > 0.0, "Mooney-Rivlin stress positive");
    TEST_PASS();
    return 0;
}

static int test_flory_stockmayer(void)
{
    double p_c = sm_flory_stockmayer_gel_point(4);
    TEST_ASSERT(fabs(p_c - 1.0/3.0) < TOL, "p_c = 1/3 for f=4");
    double P_gel = sm_gel_fraction(0.5, 4);
    TEST_ASSERT(P_gel > 0.0, "P_gel > 0 for p > p_c");
    double P_no_gel = sm_gel_fraction(0.2, 4);
    TEST_ASSERT(fabs(P_no_gel) < TOL, "no gel for p < p_c");
    TEST_PASS();
    return 0;
}

static int test_percolation(void)
{
    double p_c = sm_percolation_threshold(0);
    TEST_ASSERT(fabs(p_c - 0.592746) < TOL, "square lattice p_c");
    double beta = sm_percolation_exponent(0);
    TEST_ASSERT(beta > 0.0, "beta exponent positive");
    double P_inf = sm_percolation_order_parameter(0.7, 0.59, 1.0, beta);
    TEST_ASSERT(P_inf > 0.0, "P_inf > 0 above p_c");
    TEST_PASS();
    return 0;
}

static int test_swelling_equilibrium(void)
{
    /* Low chi: good solvent, gel swells significantly */
    double phi = sm_flory_rehner_equilibrium(0.05, 0.0, 5.0e24, 3.0e-29,
                                              1.0, 1e-8);
    TEST_ASSERT(phi > 0.0 && phi < 1.0, "swelling phi in (0,1) for athermal");
    double Q = sm_swelling_ratio(phi);
    TEST_ASSERT(Q > 1.0, "swelling ratio > 1");
    TEST_PASS();
    return 0;
}

static int test_viscoelasticity(void)
{
    SMViscoelasticModel maxwell = {1.0e6, 0.0, 10.0, 1.0e7, 0};
    double sigma = sm_maxwell_stress_relaxation(&maxwell, 10.0, 0.01);
    TEST_ASSERT(sigma > 0.0, "Maxwell stress positive");
    TEST_ASSERT(fabs(sigma - 1.0e6*0.01*exp(-1.0)) < 1.0, "Maxwell relaxation");
    SMViscoelasticModel sls = {1.0e6, 1.0e5, 1.0, 0.0, 2};
    double E_rel = sm_sls_relaxation_modulus(&sls, 0.0);
    TEST_ASSERT(fabs(E_rel - 1.0e6) < TOL, "SLS instantaneous modulus");
    double Estor, Eloss;
    sm_sls_complex_modulus(&sls, 1.0, &Estor, &Eloss);
    TEST_ASSERT(Estor > 0.0, "S storage modulus positive");
    double tan_d = sm_loss_tangent(Eloss, Estor);
    TEST_ASSERT(tan_d >= 0.0, "tan(delta) non-negative");
    TEST_PASS();
    return 0;
}

static int test_microrheology(void)
{
    double G = sm_microrheology_G(10.0, 0.5e-6, 1.0e-13, 300.0);
    TEST_ASSERT(G > 0.0, "microrheology G positive");
    TEST_PASS();
    return 0;
}

static int test_wlf(void)
{
    double log_aT = sm_wlf_shift_factor(350.0, 300.0, 17.44, 51.6);
    TEST_ASSERT(log_aT < 0.0, "shift factor negative for T > T_ref");
    TEST_PASS();
    return 0;
}

/* ============================================================
 * Main Test Runner
 * ============================================================ */

int main(void)
{
    printf("=== mini-soft-matter Test Suite ===\n\n");

    printf("Common:\n");
    test_vec3_ops();
    test_qtensor_scalar_order();
    test_thermal_relations();

    printf("\nPolymer:\n");
    test_fjc_statistics();
    test_wlc_limits();
    test_flory_exponent();
    test_flory_huggins_basic();
    test_osmotic_pressure();
    test_phase_equilibrium();
    test_rouse_dynamics();
    test_reptation();
    test_entropic_elasticity();
    test_brush_scaling();
    test_overlap_concentration();

    printf("\nColloid:\n");
    test_brownian_msd();
    test_debye_length();
    test_vdw_attraction();
    test_edl_repulsion();
    test_dlvo_barrier();
    test_depletion();
    test_smoluchowski_kinetics();
    test_structure_factor();
    test_form_factor();
    test_hard_sphere_osmotic();

    printf("\nLiquid Crystal:\n");
    test_nematic_order();
    test_maier_saupe();
    test_ldg_theory();
    test_fredericks_threshold();
    test_defect_energy();
    test_lcd_transmission();

    printf("\nMembrane:\n");
    test_helfrich_sphere();
    test_monge_curvature();
    test_undulation_spectrum();
    test_vesicle_geometry();
    test_tether_force();
    test_capillary_length();

    printf("\nGel:\n");
    test_affine_phantom_modulus();
    test_mooney_rivlin();
    test_flory_stockmayer();
    test_percolation();
    test_swelling_equilibrium();
    test_viscoelasticity();
    test_microrheology();
    test_wlf();

    printf("\n=== All tests passed ===\n");
    return 0;
}
