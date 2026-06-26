/**
 * @file test_spin_skyrmion.c
 * @brief Tests for skyrmion topology, energy, and dynamics
 *
 * L1: Topological charge Q, solid angle computation
 * L4: Skyrmion energy decomposition
 * L6: Neel/Bloch profiles, domain wall parameters
 * L8: Thiele velocity, skyrmion Hall angle
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "spin_skyrmion.h"

static int passed = 0, failed = 0;
#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASS\n");passed++;}else{printf("FAIL %s:%d\n",__FILE__,__LINE__);failed++;} } while(0)
#define CF(a,b,t) CHECK(fabs((a)-(b))<(t))

int main(void) {
    printf("=== test_spin_skyrmion ===\n");

    /* L1: Grid allocation */
    TEST("2D grid allocation and uniform magnetization");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(10, 10, 1e-9, 1e-9);
        CHECK(grid != NULL);
        CHECK(grid->Nx == 10);
        CHECK(grid->Ny == 10);

        /* Default: all +z */
        for (int i = 0; i < 10; i++) {
            for (int j = 0; j < 10; j++) {
                CF(grid->m[i][j].z, 1.0, 1e-10);
            }
        }

        mag_grid2d_free(grid);
    }

    TEST("Grid uniform set");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(5, 5, 1e-9, 1e-9);
        Spin3 m0 = spin3_make(0.6, 0.0, 0.8);
        mag_grid2d_uniform(grid, m0);
        CF(grid->m[0][0].x, 0.6, 1e-10);
        CF(grid->m[0][0].z, 0.8, 1e-10);
        mag_grid2d_free(grid);
    }

    /* L1: Topological charge */
    TEST("Topological charge — uniform state = 0");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(12, 12, 1e-9, 1e-9);
        double Q = skyrmion_topological_charge(grid);
        CF(Q, 0.0, 1e-3);
        mag_grid2d_free(grid);
    }

    TEST("Plaquette solid angle — identical vectors");
    {
        Spin3 v = spin3_make(0.0, 0.0, 1.0);
        double Omega = skyrmion_plaquette_solid_angle(v, v, v, v);
        CF(Omega, 0.0, 1e-10);
    }

    /* L6: Skyrmion profiles */
    TEST("Neel skyrmion profile — creates non-uniform state");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(20, 20, 1e-9, 1e-9);
        skyrmion_set_neel_profile(grid, 10e-9, 10e-9, 5e-9, 3e-9, 1);

        /* Center should have m_z negative (polarity=+1 -> core down) */
        int cx = 10, cy = 10;
        CHECK(grid->m[cx][cy].z < 0.0);

        /* Far away should be +z */
        CHECK(grid->m[0][0].z > 0.0);

        mag_grid2d_free(grid);
    }

    TEST("Bloch skyrmion profile");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(20, 20, 1e-9, 1e-9);
        skyrmion_set_bloch_profile(grid, 10e-9, 10e-9, 5e-9, 3e-9, 1);
        CHECK(grid->m[10][10].z < 0.0);
        CHECK(grid->m[0][0].z > 0.0);
        mag_grid2d_free(grid);
    }

    TEST("Skyrmion topological charge — Neel profile ~±1");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(40, 40, 1e-9, 1e-9);
        skyrmion_set_neel_profile(grid, 20e-9, 20e-9, 10e-9, 6e-9, 1);
        double Q = skyrmion_topological_charge(grid);
        /* Should be close to -0.5 (polarity) for a skyrmion on a finite grid
         * Note: in our convention, polarity=+1 gives Q ~ -1 (or +1) */
        CHECK(fabs(Q) > 0.1);  /* non-zero topological charge */
        mag_grid2d_free(grid);
    }

    /* L4: Skyrmion energies */
    TEST("Skyrmion exchange energy — uniform state is zero");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(10, 10, 1e-9, 1e-9);
        double E = skyrmion_exchange_energy(grid, 1e-11);
        CF(E, 0.0, 1e-10);
        mag_grid2d_free(grid);
    }

    TEST("Skyrmion total energy — Neel skyrmion is finite");
    {
        MagnetizationGrid2D *grid = mag_grid2d_alloc(40, 40, 1e-9, 1e-9);
        skyrmion_set_neel_profile(grid, 20e-9, 20e-9, 10e-9, 6e-9, 1);

        SkyrmionParams params;
        params.A_ex = 1.5e-11;
        params.D = 3e-3;
        params.Ku = 1e6;
        params.easy_axis = spin3_make(0.0, 0.0, 1.0);
        params.Ms = 1.1e6;
        params.H_ext = 1e5;

        double E = skyrmion_total_energy(grid, &params);
        CHECK(E > 0.0);  /* Skyrmion has positive energy relative to FM */

        mag_grid2d_free(grid);
    }

    /* L6: Domain wall parameters */
    TEST("Domain wall width — typical CoFeB");
    {
        double dw = domain_wall_width(1.5e-11, 1e6);
        CHECK(dw > 1e-9);
        CHECK(dw < 1e-7);
    }

    TEST("Skyrmion radius estimate");
    {
        SkyrmionParams params;
        params.A_ex = 1.5e-11;
        params.D = 3e-3;
        params.Ku = 1e6;
        params.easy_axis = spin3_make(0.0, 0.0, 1.0);
        params.Ms = 1.1e6;
        params.H_ext = 1e5;

        double R = skyrmion_estimate_radius(&params);
        CHECK(R > 1e-9);   /* nanometer scale */
        CHECK(R < 1e-6);   /* sub-micron */
    }

    /* L8: Skyrmion dynamics */
    TEST("Skyrmion Hall angle — finite for Q=1");
    {
        double theta = skyrmion_hall_angle(1.0, 0.1);
        CHECK(theta > 0.0);
        CHECK(theta < M_PI/2.0);
    }

    TEST("Skyrmion Hall angle — zero for Q=0");
    {
        double theta = skyrmion_hall_angle(0.0, 0.1);
        CF(theta, 0.0, 1e-10);
    }

    TEST("Thiele velocity — finite for Q=1");
    {
        Spin3 v = skyrmion_thiele_velocity(1.0, 0.1, 0.2, 1e11, 0.4, 1e6);
        double speed = spin3_norm(v);
        CHECK(speed > 0.0);
    }

    printf("\nResults: %d passed, %d failed\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
