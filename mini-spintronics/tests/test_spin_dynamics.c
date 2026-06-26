/**
 * @file test_spin_dynamics.c
 * @brief Tests for LLG equation, STT, spin wave dispersion
 *
 * L1: LLG precession and damping terms
 * L4: LLG equation, Slonczewski torque, Kittel FMR
 * L6: Spin wave dispersion, STT switching threshold
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "spin_dynamics.h"

static int passed = 0, failed = 0;
#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASS\n");passed++;}else{printf("FAIL %s:%d\n",__FILE__,__LINE__);failed++;} } while(0)
#define CF(a,b,t) CHECK(fabs((a)-(b))<(t))

/* A trivial effective field function for testing */
static Spin3 constant_field(Spin3 m, void *ctx) {
    (void)m;
    Spin3 *H = (Spin3 *)ctx;
    return *H;
}

int main(void) {
    printf("=== test_spin_dynamics ===\n");

    /* L1: LLG precession */
    TEST("LLG precession term — m along z, H along x");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 H = spin3_make(1.0, 0.0, 0.0);
        Spin3 precess = llg_precession_term(m, H, GYROMAGNETIC_RATIO);
        /* m x H = (0,0,1) x (1,0,0) = (0,1,0)
         * precession = -gamma * (0,1,0) = (0, -gamma, 0) */
        CHECK(precess.x == 0.0);
        CHECK(precess.y < 0.0);
        CHECK(precess.z == 0.0);
    }

    TEST("LLG damping term — drives m toward H");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 H = spin3_make(0.0, 0.0, 1.0);
        Spin3 damp = llg_damping_term(m, H, 0.1, GYROMAGNETIC_RATIO);
        /* m parallel to H -> damping should be zero */
        CF(damp.x, 0.0, 1e-10);
        CF(damp.y, 0.0, 1e-10);
        CF(damp.z, 0.0, 1e-10);
    }

    TEST("LLG dmdt — energy dissipation (mz decreases when m perpendicular to H)");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        Spin3 H = spin3_make(0.0, 0.0, 1.0);
        LLGParams params;
        params.gamma = GYROMAGNETIC_RATIO;
        params.alpha = 0.1;
        params.Ms = 1.0e6;
        Spin3 dm = llg_dmdt(m, H, &params);
        /* m should move toward +z (H direction) */
        CHECK(dm.z > 0.0);
    }

    TEST("Larmor frequency");
    {
        Spin3 H = spin3_make(0.0, 0.0, 1.0);
        double omega = llg_larmor_frequency(H, GYROMAGNETIC_RATIO);
        CF(omega, GYROMAGNETIC_RATIO, 1.0);
    }

    /* L6: FMR frequency */
    TEST("FMR frequency — in-plane Kittel formula");
    {
        double f = llg_fmr_frequency(1e5, 1e6, GYROMAGNETIC_RATIO, 1);
        /* f ~ gamma/(2pi) * sqrt(1e5 * 1.1e6) */
        double expected = GYROMAGNETIC_RATIO / (2.0*M_PI)
                        * sqrt(1e5 * 1.1e6);
        CF(f, expected, expected * 0.01);
        CHECK(f > 0.0);
    }

    TEST("FMR frequency — perpendicular (H > Ms)");
    {
        double f = llg_fmr_frequency(3e6, 1e6, GYROMAGNETIC_RATIO, 0);
        CHECK(f > 0.0);
    }

    /* L4: STT terms */
    TEST("STT damping-like torque magnitude");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        Spin3 mf = spin3_make(0.0, 0.0, 1.0);
        Spin3 tau = stt_damping_like_torque(m, mf);
        /* m x m_fixed = (1,0,0) x (0,0,1) = (0,-1,0)
         * m x (m x mf) = (1,0,0) x (0,-1,0) = (0,0,-1) */
        CF(tau.z, -1.0, 1e-10);
    }

    TEST("STT field-like torque");
    {
        Spin3 m = spin3_make(1.0, 0.0, 0.0);
        Spin3 mf = spin3_make(0.0, 0.0, 1.0);
        Spin3 tau = stt_field_like_torque(m, mf, 1.0);
        /* m x mf = (0, -1, 0), scaled by epsilon' = 1 */
        CF(tau.x, 0.0, 1e-10);
        CF(tau.y, -1.0, 1e-10);
        CF(tau.z, 0.0, 1e-10);
    }

    TEST("STT efficiency factor — parallel alignment");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 mf = spin3_make(0.0, 0.0, 1.0);
        double eps = stt_efficiency_factor(m, mf, 1.0);
        /* Lambda=1 -> eps = 1/(2+0) = 0.5 */
        CF(eps, 0.5, 1e-10);
    }

    TEST("STT efficiency factor — antiparallel alignment");
    {
        Spin3 m = spin3_make(0.0, 0.0, 1.0);
        Spin3 mf = spin3_make(0.0, 0.0, -1.0);
        double eps = stt_efficiency_factor(m, mf, 1.0);
        /* Lambda=1 -> eps = 1/(2-0) = 0.5 (still 0.5 for Lambda=1) */
        CF(eps, 0.5, 1e-10);
    }

    /* L6: Spin wave dispersion */
    TEST("Spin wave dispersion — k=0");
    {
        double omega = spin_wave_dispersion(0.0, 1e5, 1e6, 1e-17, GYROMAGNETIC_RATIO);
        CHECK(omega > 0.0);
    }

    TEST("Spin wave group velocity — small k");
    {
        double vg = spin_wave_group_velocity(1e6, 1e5, 1e6, 1e-17, GYROMAGNETIC_RATIO);
        CHECK(vg >= 0.0);
    }

    /* L5: RK4 integration */
    TEST("RK4 step preserves magnetization norm");
    {
        Spin3 m0 = spin3_make(1.0, 0.0, 0.0);
        Spin3 H = spin3_make(0.0, 0.0, 1e6);
        LLGParams p;
        p.gamma = GYROMAGNETIC_RATIO;
        p.alpha = 0.01;
        p.Ms = 1e6;

        Spin3 m1 = llg_rk4_step(m0, &p, 1e-12, constant_field, &H);
        double norm = spin3_norm(m1);
        CF(norm, 1.0, 1e-10);
    }

    TEST("LLG evolution trajectory length");
    {
        Spin3 m0 = spin3_make(0.0, 0.0, 1.0);
        Spin3 mf = spin3_make(0.0, 0.0, -1.0);
        Spin3 H = spin3_make(0.0, 0.0, 1e6);
        LLGParams p;
        p.gamma = GYROMAGNETIC_RATIO;
        p.alpha = 0.1;
        p.Ms = 1e6;

        int n_steps = 10;
        Spin3 *traj = (Spin3 *)malloc((n_steps+1) * sizeof(Spin3));
        llg_evolve(m0, mf, NULL, &p, 1e-13, n_steps, constant_field, &H, traj);

        /* Check that trajectory[0] = m0 and trajectory[n_steps] is valid */
        CF(traj[0].z, 1.0, 1e-10);
        CHECK(spin3_norm(traj[n_steps]) > 0.0);

        free(traj);
    }

    printf("\nResults: %d passed, %d failed\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
