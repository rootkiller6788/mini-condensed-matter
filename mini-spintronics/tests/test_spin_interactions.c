/**
 * @file test_spin_interactions.c
 * @brief Tests for exchange, DMI, RKKY, anisotropy, and demag interactions
 *
 * L1: Exchange energy sign convention, anisotropy energy
 * L4: Heisenberg model, DMI chirality, RKKY oscillations
 * L6: Domain wall width, Stoner-Wohlfarth field
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "spin_interactions.h"
#include "spin_skyrmion.h"

static int passed = 0, failed = 0;
#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASS\n");passed++;}else{printf("FAIL %s:%d\n",__FILE__,__LINE__);failed++;} } while(0)
#define CF(a,b,t) CHECK(fabs((a)-(b))<(t))

int main(void) {
    printf("=== test_spin_interactions ===\n");

    /* L1/L4: Heisenberg exchange */
    TEST("Heisenberg exchange — FM (J>0), parallel spins");
    {
        Spin3 S1 = spin3_make(1.0, 0.0, 0.0);
        Spin3 S2 = spin3_make(1.0, 0.0, 0.0);
        double E = exchange_heisenberg_energy(1.0, S1, S2);
        CHECK(E < 0.0);  /* FM coupling favors parallel, E = -J < 0 */
    }

    TEST("Heisenberg exchange — AFM (J<0), parallel spins");
    {
        Spin3 S1 = spin3_make(1.0, 0.0, 0.0);
        Spin3 S2 = spin3_make(1.0, 0.0, 0.0);
        double E = exchange_heisenberg_energy(-1.0, S1, S2);
        CHECK(E > 0.0);  /* AFM: parallel costs positive energy */
    }

    TEST("Exchange energy — antiparallel spins, FM coupling");
    {
        Spin3 S1 = spin3_make(1.0, 0.0, 0.0);
        Spin3 S2 = spin3_make(-1.0, 0.0, 0.0);
        double E = exchange_heisenberg_energy(1.0, S1, S2);
        CHECK(E > 0.0);  /* Antiparallel costs energy for FM */
    }

    TEST("Continuum exchange energy density — uniform state");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 nn[6];
        for (int i = 0; i < 6; i++) nn[i] = m;
        double w = exchange_continuum_energy_density(1e-11, m, nn, 1e-9);
        CF(w, 0.0, 1e-10);  /* Uniform m -> zero exchange energy */
    }

    /* L1/L4: DMI */
    TEST("DMI energy — orthogonal spins");
    {
        Spin3 S1 = spin3_make(1.0, 0.0, 0.0);
        Spin3 S2 = spin3_make(0.0, 1.0, 0.0);
        DMIVector dmi;
        dmi.D = 1.0;
        dmi.type = 0;
        dmi.r_ij = spin3_make(0.0, 0.0, 1.0);

        double E = dmi_energy(&dmi, S1, S2);
        /* D_ij = (0,0,1), S1xS2 = (0,0,1), dot = 1 */
        CF(E, 1.0, 1e-10);
    }

    /* L4/L8: RKKY */
    TEST("RKKY coupling — oscillatory nature");
    {
        RKKYParams params;
        params.J0 = 1e-3;
        params.kF = 1e10;     /* typical Cu: kF ~ 1.36e10 /m */
        params.lambda = 20e-9;

        double d1 = 1e-9;
        double d2 = 2e-9;
        double J1 = rkky_coupling(&params, d1);
        double J2 = rkky_coupling(&params, d2);
        /* Should be different (oscillatory) */
        CHECK(fabs(J1 - J2) > 1e-20);
    }

    TEST("RKKY transition thickness — finds next zero");
    {
        RKKYParams params;
        params.J0 = 1e-3;
        params.kF = 1e10;
        params.lambda = 20e-9;

        double d_next = rkky_transition_thickness(&params, 0.5e-9);
        CHECK(d_next > 0.5e-9);
    }

    /* L1/L4: Anisotropy */
    TEST("Uniaxial anisotropy — m along easy axis (minimum energy)");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 e = spin3_make(0.0, 0.0, 1.0);
        double E = anisotropy_uniaxial_energy(1e6, m, e);
        CF(E, 0.0, 1e-10);  /* sin^2(0) = 0 */
    }

    TEST("Uniaxial anisotropy — m perpendicular to easy axis");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        Spin3 e = spin3_make(0.0, 0.0, 1.0);
        double E = anisotropy_uniaxial_energy(1e6, m, e);
        CF(E, 1e6, 1e-10);  /* sin^2(pi/2) = 1 */
    }

    TEST("Anisotropy field direction");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        Spin3 e = spin3_make(0.0, 0.0, 1.0);
        Spin3 H = anisotropy_uniaxial_field(1e6, m, e, 1e6);
        /* m·e = 0, so H = 0 */
        CF(spin3_norm(H), 0.0, 1e-10);
    }

    TEST("Cubic anisotropy — m along [100]");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        double E = anisotropy_cubic_energy(1e4, 0.0, m);
        CF(E, 0.0, 1e-10);
    }

    TEST("Stoner-Wohlfarth switching field — theta=0");
    {
        double H_sw = anisotropy_stoner_wohlfarth_field(1e6, 1e6, 0.0);
        double H_k = 2.0 * 1e6 / (MU_0 * 1e6);
        CF(H_sw, H_k, H_k * 1e-6);
    }

    /* L2/L4: Demagnetizing */
    TEST("Demag factors thin film");
    {
        DemagFactors N = demag_factors_thin_film();
        CF(N.Nx + N.Ny + N.Nz, 1.0, 1e-10);
        CF(N.Nz, 1.0, 1e-10);
    }

    TEST("Demag field — thin film, M along z");
    {
        Spin3 M = spin3_make(0.0, 0.0, 1e6);
        DemagFactors N = demag_factors_thin_film();
        Spin3 H = demag_field(M, &N);
        CHECK(H.z < 0.0);  /* Demag opposes M */
    }

    TEST("Domain wall width positive");
    {
        double dw = domain_wall_width(1e-11, 1e6);
        CHECK(dw > 0.0);
        CHECK(dw < 1e-6);
    }

    TEST("Domain wall energy density positive");
    {
        double sigma = domain_wall_energy_density(1e-11, 1e6);
        CHECK(sigma > 0.0);
    }

    printf("\nResults: %d passed, %d failed\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
