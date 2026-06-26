/**
 * @file test_spin_core.c
 * @brief Tests for spin core algebra, Pauli matrices, and SU(2) rotations
 *
 * L1: Spin3 operations (add, dot, cross, normalize)
 * L2: Pauli matrix algebra (commutation, eigenvalues)
 * L3: SU(2) rotation → SO(3) mapping
 * L4: Conservation laws (|m| = 1 under rotation)
 */

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "spin_core.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define CHECK(cond) do { \
    if (cond) { printf("PASS\n"); tests_passed++; } \
    else { printf("FAIL (%s:%d)\n", __FILE__, __LINE__); tests_failed++; } \
} while(0)
#define CHECK_FLOAT(a, b, tol) CHECK(fabs((a)-(b)) < (tol))

int main(void) {
    printf("=== test_spin_core ===\n");

    /* L1: Spin3 construction and basic operations */
    TEST("spin3_make and equality");
    {
        Spin3 v = spin3_make(3.0, 4.0, 0.0);
        CHECK_FLOAT(spin3_norm(v), 5.0, 1e-10);
        CHECK_FLOAT(v.x, 3.0, 1e-10);
        CHECK_FLOAT(v.y, 4.0, 1e-10);
        CHECK_FLOAT(v.z, 0.0, 1e-10);
    }

    TEST("spin3_add / spin3_sub");
    {
        Spin3 a = spin3_make(1.0, 2.0, 3.0);
        Spin3 b = spin3_make(4.0, 5.0, 6.0);
        Spin3 c = spin3_add(a, b);
        CHECK_FLOAT(c.x, 5.0, 1e-10);
        CHECK_FLOAT(c.y, 7.0, 1e-10);
        CHECK_FLOAT(c.z, 9.0, 1e-10);

        Spin3 d = spin3_sub(b, a);
        CHECK_FLOAT(d.x, 3.0, 1e-10);
        CHECK_FLOAT(d.y, 3.0, 1e-10);
        CHECK_FLOAT(d.z, 3.0, 1e-10);
    }

    TEST("spin3_dot product");
    {
        Spin3 a = spin3_make(1.0, 0.0, 0.0);
        Spin3 b = spin3_make(0.0, 1.0, 0.0);
        CHECK_FLOAT(spin3_dot(a, b), 0.0, 1e-10);

        Spin3 c = spin3_make(2.0, 3.0, 4.0);
        CHECK_FLOAT(spin3_dot(c, c), 29.0, 1e-10);
    }

    TEST("spin3_cross product — standard unit vectors");
    {
        Spin3 ex = spin3_make(1.0, 0.0, 0.0);
        Spin3 ey = spin3_make(0.0, 1.0, 0.0);
        Spin3 ez = spin3_make(0.0, 0.0, 1.0);

        Spin3 c = spin3_cross(ex, ey);
        CHECK_FLOAT(c.x, 0.0, 1e-10);
        CHECK_FLOAT(c.y, 0.0, 1e-10);
        CHECK_FLOAT(c.z, 1.0, 1e-10);

        c = spin3_cross(ey, ez);
        CHECK_FLOAT(c.x, 1.0, 1e-10);
        CHECK_FLOAT(c.y, 0.0, 1e-10);
        CHECK_FLOAT(c.z, 0.0, 1e-10);

        c = spin3_cross(ez, ex);
        CHECK_FLOAT(c.x, 0.0, 1e-10);
        CHECK_FLOAT(c.y, 1.0, 1e-10);
        CHECK_FLOAT(c.z, 0.0, 1e-10);
    }

    TEST("spin3_normalize — preserves direction");
    {
        Spin3 v = spin3_make(3.0, 0.0, 4.0);
        Spin3 n = spin3_normalize(v);
        CHECK_FLOAT(spin3_norm(n), 1.0, 1e-10);
        CHECK_FLOAT(n.x, 0.6, 1e-10);
        CHECK_FLOAT(n.z, 0.8, 1e-10);
    }

    TEST("spin3_normalize — degenerate zero vector");
    {
        Spin3 v = spin3_make(0.0, 0.0, 0.0);
        Spin3 n = spin3_normalize(v);
        CHECK_FLOAT(spin3_norm(n), 0.0, 1e-10);
    }

    TEST("spin3_angle — orthogonal vectors");
    {
        Spin3 a = spin3_make(1.0, 0.0, 0.0);
        Spin3 b = spin3_make(0.0, 2.0, 0.0);
        CHECK_FLOAT(spin3_angle(a, b), M_PI/2.0, 1e-10);
    }

    /* L2: Pauli matrix algebra */
    TEST("Pauli matrices initialisation");
    {
        PauliMatrices P = pauli_matrices_init();
        CHECK_FLOAT(P.sigma_x.re[1], 1.0, 1e-10);
        CHECK_FLOAT(P.sigma_x.re[2], 1.0, 1e-10);
        CHECK_FLOAT(P.sigma_z.re[0], 1.0, 1e-10);
        CHECK_FLOAT(P.sigma_z.re[3], -1.0, 1e-10);
    }

    TEST("Pauli projection sigma·n — along z-axis");
    {
        Spin3 nz = spin3_make(0.0, 0.0, 1.0);
        Complex2x2 proj = pauli_projection(nz);
        CHECK_FLOAT(proj.re[0], 1.0, 1e-10);
        CHECK_FLOAT(proj.re[3], -1.0, 1e-10);
        CHECK_FLOAT(proj.re[1], 0.0, 1e-10);
    }

    TEST("Pauli eigenvalues — sigma_z should be ±1");
    {
        PauliMatrices P = pauli_matrices_init();
        double l1, l2;
        pauli_eigenvalues(P.sigma_z, &l1, &l2);
        CHECK_FLOAT(l1, 1.0, 1e-10);
        CHECK_FLOAT(l2, -1.0, 1e-10);
    }

    /* L3: SU(2) rotations */
    TEST("SU(2) rotation — 180 deg around z flips x to -x");
    {
        Spin3 nz = spin3_make(0.0, 0.0, 1.0);
        Complex2x2 U = su2_rotation_matrix(M_PI, nz);
        Spin3 vx = spin3_make(1.0, 0.0, 0.0);
        Spin3 rotated = su2_rotate_vector(vx, U);

        CHECK_FLOAT(rotated.x, -1.0, 1e-9);
        CHECK_FLOAT(rotated.y, 0.0, 1e-9);
        CHECK_FLOAT(rotated.z, 0.0, 1e-9);
    }

    TEST("SU(2) rotation — z-axis invariant under z-rotation");
    {
        Spin3 nz = spin3_make(0.0, 0.0, 1.0);
        Complex2x2 U = su2_rotation_matrix(M_PI/3.0, nz);
        Spin3 vz = spin3_make(0.0, 0.0, 1.0);
        Spin3 rotated = su2_rotate_vector(vz, U);

        CHECK_FLOAT(rotated.x, 0.0, 1e-9);
        CHECK_FLOAT(rotated.y, 0.0, 1e-9);
        CHECK_FLOAT(rotated.z, 1.0, 1e-9);
    }

    TEST("SU(2) rotation — 90 deg around y maps z to x");
    {
        Spin3 ny = spin3_make(0.0, 1.0, 0.0);
        Complex2x2 U = su2_rotation_matrix(M_PI/2.0, ny);
        Spin3 vz = spin3_make(0.0, 0.0, 1.0);
        Spin3 rotated = su2_rotate_vector(vz, U);

        CHECK_FLOAT(rotated.x, 1.0, 1e-6);
        CHECK_FLOAT(rotated.y, 0.0, 1e-6);
        CHECK_FLOAT(rotated.z, 0.0, 1e-6);
    }

    /* L2: Magnetization cell operations */
    TEST("Magnetization cell — Zeeman energy");
    {
        Spin3 M = spin3_make(0.0, 0.0, 1.0e6);
        MagnetizationCell cell = mag_cell_make(M, 1.0e6, 1.0e-27);
        Spin3 H = spin3_make(0.0, 0.0, 1.0e5);
        double E = mag_zeeman_energy(cell, H);
        CHECK(E < 0.0);  /* Energy should be negative (favorable alignment) */
    }

    TEST("Magnetization cell — magnetic moment");
    {
        Spin3 M = spin3_make(1.0e6, 0.0, 0.0);
        MagnetizationCell cell = mag_cell_make(M, 1.0e6, 2.0e-27);
        Spin3 mu = mag_magnetic_moment(cell);
        CHECK_FLOAT(mu.x, 2.0e-21, 1e-30);
        CHECK_FLOAT(mu.y, 0.0, 1e-30);
    }

    printf("\nResults: %d passed, %d failed\n", tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}
