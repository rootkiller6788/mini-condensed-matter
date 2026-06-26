/**
 * @file test_spin_transport.c
 * @brief Tests for GMR, TMR, and spin Hall effect transport models
 *
 * L1: GMR ratio, TMR ratio definitions
 * L2: Two-current model, angular dependence
 * L4: Julliere formula, Mott model
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "spin_transport.h"

static int passed = 0, failed = 0;
#define TEST(n) printf("  TEST: %s ... ", n)
#define CHECK(c) do { if(c){printf("PASS\n");passed++;}else{printf("FAIL %s:%d\n",__FILE__,__LINE__);failed++;} } while(0)
#define CF(a,b,t) CHECK(fabs((a)-(b))<(t))

int main(void) {
    printf("=== test_spin_transport ===\n");

    /* L1/L2: GMR spin valve */
    TEST("GMR spin valve construction and free");
    {
        GMRStack sv = gmr_stack_make_spin_valve(5e-9, 2e-9,
            1e-7, 3e-7, 1e-8);
        CHECK(sv.n_layers == 3);
        CHECK(sv.magnetic[0] == 1);
        CHECK(sv.magnetic[1] == 0);
        CHECK(sv.magnetic[2] == 1);
        gmr_stack_free(&sv);
    }

    TEST("GMR ratio from resistances");
    {
        double gmr = gmr_ratio_from_resistances(10.0, 15.0);
        CF(gmr, 0.5, 1e-10);  /* (15-10)/10 = 0.5 */
    }

    TEST("GMR ratio zero when Rp = 0");
    {
        double gmr = gmr_ratio_from_resistances(0.0, 10.0);
        CF(gmr, 0.0, 1e-10);
    }

    TEST("GMR angular resistance — parallel (theta=0)");
    {
        double R = gmr_angular_resistance(10.0, 15.0, 0.0);
        CF(R, 10.0, 1e-10);  /* cos(0)=1 -> R = Rp */
    }

    TEST("GMR angular resistance — antiparallel (theta=pi)");
    {
        double R = gmr_angular_resistance(10.0, 15.0, M_PI);
        CF(R, 15.0, 1e-10);  /* cos(pi)=-1 -> R = Rap */
    }

    TEST("GMR angular resistance — perpendicular (theta=pi/2)");
    {
        double R = gmr_angular_resistance(10.0, 20.0, M_PI/2.0);
        CF(R, 15.0, 1e-10);  /* cos(pi/2)=0 -> R = (Rp+Rap)/2 */
    }

    /* L1/L2: TMR — Julliere model */
    TEST("Julliere TMR — zero polarization");
    {
        double tmr = tmr_julliere_ratio(0.0, 0.0);
        CF(tmr, 0.0, 1e-10);
    }

    TEST("Julliere TMR — symmetric P=0.6");
    {
        double tmr = tmr_julliere_ratio(0.6, 0.6);
        /* TMR = 2*0.36/(1-0.36) = 0.72/0.64 = 1.125 */
        CF(tmr, 1.125, 1e-10);
    }

    TEST("Julliere TMR — P1=0.8, P2=0.6");
    {
        double tmr = tmr_julliere_ratio(0.8, 0.6);
        /* TMR = 2*0.48/(1-0.48) = 0.96/0.52 = 1.846... */
        CF(tmr, 2.0*0.48/(1.0-0.48), 1e-10);
    }

    TEST("TMR angular — zero angle gives zero TMR");
    {
        double tmr = tmr_angular(0.6, 0.6, 0.0);
        CF(tmr, 0.0, 1e-10);
    }

    TEST("TMR angular — pi angle gives full TMR");
    {
        double tmr_full = tmr_julliere_ratio(0.6, 0.6);
        double tmr_pi = tmr_angular(0.6, 0.6, M_PI);
        CF(tmr_pi, tmr_full, 1e-10);
    }

    TEST("Estimate polarization from TMR measurement");
    {
        /* TMR = 2 -> P^2 = 2/4 = 0.5 -> P ~ 0.707 */
        double P = tmr_estimate_polarization(2.0);
        CF(P, sqrt(0.5), 1e-6);
    }

    /* L1/L2: Spin Hall Effect */
    TEST("SHE material make");
    {
        Spin3 pol = spin3_make(0.0, 0.0, 1.0);
        SpinHallMaterial mat = she_material_make(0.1, 1e7, 10e-9, pol);
        CF(mat.theta_SH, 0.1, 1e-10);
        CF(mat.sigma, 1e7, 1e-10);
        CF(mat.lambda_sf, 10e-9, 1e-15);
    }

    TEST("SHE spin current — Jc along x, spin along z");
    {
        Spin3 pol = spin3_make(0.0, 0.0, 1.0);
        SpinHallMaterial mat = she_material_make(0.1, 1e7, 10e-9, pol);
        Spin3 Jc = spin3_make(1e11, 0.0, 0.0);
        Spin3 Js = she_spin_current(&mat, Jc);
        /* J_s = theta_SH * (hbar/2e) * J_c x spin_orientation
         * = 0.1 * (hbar/2e) * (1e11,0,0) x (0,0,1)
         * = 0.1 * (hbar/2e) * (0, -1e11, 0) */
        CF(Js.x, 0.0, 1e-10);
        CHECK(Js.y < 0.0);  /* negative y direction */
        CF(Js.z, 0.0, 1e-10);
    }

    TEST("Spin Hall magnetoresistance");
    {
        Spin3 m = spin3_make(0.0, 1.0, 0.0);
        double R = she_spin_hall_magnetoresistance(100.0, 2.0, m);
        /* R = 100 + 2*(1-1) = 100 */
        CF(R, 100.0, 1e-10);

        Spin3 m2 = spin3_make(1.0, 0.0, 0.0);
        R = she_spin_hall_magnetoresistance(100.0, 2.0, m2);
        /* R = 100 + 2*(1-0) = 102 */
        CF(R, 102.0, 1e-10);
    }

    /* L2: Spin current tensor */
    TEST("Spin current tensor create and trace");
    {
        SpinCurrentTensor J = spin_current_make(1.0, 2, 0);
        CF(J.tensor[2][0], 1.0, 1e-10);
        CF(J.tensor[0][0], 0.0, 1e-10);
    }

    printf("\nResults: %d passed, %d failed\n", passed, failed);
    return (failed > 0) ? 1 : 0;
}
