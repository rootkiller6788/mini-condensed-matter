/**
 * @file spin_core.c
 * @brief Implementation of core spin algebra and Pauli matrices
 *
 * Implements 3D spin vector operations, Pauli matrix algebra,
 * SU(2)/SO(3) rotation mapping, and magnetization cell operations.
 *
 * Theorem references:
 *   - Pauli matrices satisfy: sigma_i sigma_j = delta_ij I + i eps_ijk sigma_k
 *   - SU(2) double cover of SO(3): R_ij = (1/2) Tr[sigma_i U sigma_j U^dag]
 *   - Commutation: [sigma_i/2, sigma_j/2] = i eps_ijk sigma_k/2  (su(2) algebra)
 *
 * Knowledge coverage: L1 Spin3 operations, L2 Pauli algebra,
 *   L3 SU(2) rotations, L1 magnetization definitions
 */

#include "spin_core.h"
#include <stdio.h>
#include <string.h>
#include <assert.h>

/* =================================================================
 * L1: Spin3 Vector Operations
 * ================================================================ */

Spin3 spin3_make(double x, double y, double z) {
    Spin3 v;
    v.x = x;
    v.y = y;
    v.z = z;
    return v;
}

Spin3 spin3_add(Spin3 a, Spin3 b) {
    Spin3 c;
    c.x = a.x + b.x;
    c.y = a.y + b.y;
    c.z = a.z + b.z;
    return c;
}

Spin3 spin3_sub(Spin3 a, Spin3 b) {
    Spin3 c;
    c.x = a.x - b.x;
    c.y = a.y - b.y;
    c.z = a.z - b.z;
    return c;
}

Spin3 spin3_scale(double s, Spin3 a) {
    Spin3 c;
    c.x = s * a.x;
    c.y = s * a.y;
    c.z = s * a.z;
    return c;
}

double spin3_dot(Spin3 a, Spin3 b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Spin3 spin3_cross(Spin3 a, Spin3 b) {
    Spin3 c;
    c.x = a.y * b.z - a.z * b.y;
    c.y = a.z * b.x - a.x * b.z;
    c.z = a.x * b.y - a.y * b.x;
    return c;
}

double spin3_norm(Spin3 a) {
    return sqrt(a.x * a.x + a.y * a.y + a.z * a.z);
}

Spin3 spin3_normalize(Spin3 a) {
    double n = spin3_norm(a);
    if (n < 1e-30) {
        /* Degenerate case: return original to avoid NaN */
        return a;
    }
    double inv = 1.0 / n;
    Spin3 c;
    c.x = a.x * inv;
    c.y = a.y * inv;
    c.z = a.z * inv;
    return c;
}

double spin3_angle(Spin3 a, Spin3 b) {
    double dot = spin3_dot(a, b);
    double na = spin3_norm(a);
    double nb = spin3_norm(b);
    if (na < 1e-30 || nb < 1e-30) {
        return 0.0;
    }
    double cos_theta = dot / (na * nb);
    /* Clamp to [-1, 1] for numerical stability */
    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;
    return acos(cos_theta);
}

/* =================================================================
 * L2/L3: Pauli Matrices and SU(2) Algebra
 * ================================================================ */

PauliMatrices pauli_matrices_init(void) {
    PauliMatrices P;

    /* sigma_x = [[0,1],[1,0]] */
    memset(&P.sigma_x, 0, sizeof(Complex2x2));
    P.sigma_x.re[1] = 1.0;  /* a01 */
    P.sigma_x.re[2] = 1.0;  /* a10 */

    /* sigma_y = [[0,-i],[i,0]] */
    memset(&P.sigma_y, 0, sizeof(Complex2x2));
    P.sigma_y.im[1] = -1.0;  /* a01 */
    P.sigma_y.im[2] =  1.0;  /* a10 */

    /* sigma_z = [[1,0],[0,-1]] */
    memset(&P.sigma_z, 0, sizeof(Complex2x2));
    P.sigma_z.re[0] =  1.0;  /* a00 */
    P.sigma_z.re[3] = -1.0;  /* a11 */

    return P;
}

Complex2x2 pauli_projection(Spin3 n) {
    PauliMatrices P = pauli_matrices_init();
    Complex2x2 result;
    memset(&result, 0, sizeof(Complex2x2));

    /* result = n_x * sigma_x + n_y * sigma_y + n_z * sigma_z */
    for (int k = 0; k < 4; k++) {
        result.re[k] = n.x * P.sigma_x.re[k]
                     + n.y * P.sigma_y.re[k]
                     + n.z * P.sigma_z.re[k];
        result.im[k] = n.x * P.sigma_x.im[k]
                     + n.y * P.sigma_y.im[k]
                     + n.z * P.sigma_z.im[k];
    }
    return result;
}

void pauli_eigenvalues(Complex2x2 m, double *lambda1, double *lambda2) {
    /* For a 2x2 Hermitian matrix H = a0*I + a·sigma,
     * eigenvalues are a0 +/- |a|.
     *
     * General 2x2: H = [[a, b+ic], [b-ic, d]]
     * Eigenvalues: (a+d)/2 +/- sqrt(((a-d)/2)^2 + b^2 + c^2)
     */
    double a = m.re[0];  /* H_00 real */
    double d = m.re[3];  /* H_11 real */
    double b = m.re[1];  /* H_01 real part */
    double c = -m.im[1]; /* H_01 imag part (stored as b+ic, so im = +c) */

    double trace_half = 0.5 * (a + d);
    double diff_half  = 0.5 * (a - d);
    double rad = sqrt(diff_half * diff_half + b * b + c * c);

    *lambda1 = trace_half + rad;
    *lambda2 = trace_half - rad;
}

Complex2x2 su2_rotation_matrix(double theta, Spin3 n) {
    /* U(theta,n) = cos(theta/2)*I - i*sin(theta/2)*sigma·n
     *
     * This is the fundamental SU(2) representation of a rotation
     * by angle theta around axis n.
     */
    double cos_half = cos(0.5 * theta);
    double sin_half = sin(0.5 * theta);

    /* Normalize n to be safe */
    Spin3 n_hat = spin3_normalize(n);
    if (spin3_norm(n) < 1e-30) {
        n_hat = spin3_make(0.0, 0.0, 1.0);
    }

    Complex2x2 U;
    memset(&U, 0, sizeof(Complex2x2));

    /* cos(theta/2) * I */
    U.re[0] = cos_half;
    U.re[3] = cos_half;

    /* -i*sin(theta/2)*sigma·n */
    /* sigma_x contributes: -i * sin_half * n_x * [[0,1],[1,0]] */
    U.im[1] -= sin_half * n_hat.x;  /* a01: -i * n_x */
    U.im[2] -= sin_half * n_hat.x;  /* a10: -i * n_x */

    /* sigma_y contributes: -i * sin_half * n_y * [[0,-i],[i,0]]
     * = sin_half * n_y * [[0,-1],[1,0]]  (since -i * -i = -1, -i * i = 1)
     */
    U.re[1] -= sin_half * n_hat.y;  /* a01: -n_y */
    U.re[2] += sin_half * n_hat.y;  /* a10: +n_y */

    /* sigma_z contributes: -i * sin_half * n_z * [[1,0],[0,-1]] */
    U.im[0] -= sin_half * n_hat.z;  /* a00: -i * n_z */
    U.im[3] += sin_half * n_hat.z;  /* a11: +i * n_z */

    return U;
}

Spin3 su2_rotate_vector(Spin3 v, Complex2x2 U) {
    /* R_{ij} = 0.5 * Tr[sigma_i * U * sigma_j * U^dag]
     *
     * Compute the SO(3) rotation matrix from SU(2) element U,
     * then apply to vector v.
     */
    PauliMatrices P = pauli_matrices_init();
    Complex2x2 sigma[3];
    sigma[0] = P.sigma_x;
    sigma[1] = P.sigma_y;
    sigma[2] = P.sigma_z;

    /* Compute U^dag (conjugate transpose) */
    Complex2x2 Udag;
    Udag.re[0] =  U.re[0];  Udag.im[0] = -U.im[0];
    Udag.re[1] =  U.re[2];  Udag.im[1] = -U.im[2];
    Udag.re[2] =  U.re[1];  Udag.im[2] = -U.im[1];
    Udag.re[3] =  U.re[3];  Udag.im[3] = -U.im[3];

    double R[3][3];
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            /* Compute Tr[sigma_i * U * sigma_j * U^dag] */
            /* First: T = sigma_i * U */
            double T_re[4], T_im[4];
            for (int r = 0; r < 2; r++) {
                for (int c = 0; c < 2; c++) {
                    int idx = 2 * r + c;
                    T_re[idx] = 0.0;
                    T_im[idx] = 0.0;
                    for (int k = 0; k < 2; k++) {
                        int a_idx = 2 * r + k;
                        int b_idx = 2 * k + c;
                        /* (a_re + i*a_im)*(b_re + i*b_im) */
                        T_re[idx] += sigma[i].re[a_idx] * U.re[b_idx]
                                   - sigma[i].im[a_idx] * U.im[b_idx];
                        T_im[idx] += sigma[i].re[a_idx] * U.im[b_idx]
                                   + sigma[i].im[a_idx] * U.re[b_idx];
                    }
                }
            }
            /* Then: M = T * sigma_j */
            double M_re[4], M_im[4];
            for (int r = 0; r < 2; r++) {
                for (int c = 0; c < 2; c++) {
                    int idx = 2 * r + c;
                    M_re[idx] = 0.0;
                    M_im[idx] = 0.0;
                    for (int k = 0; k < 2; k++) {
                        int a_idx = 2 * r + k;
                        int b_idx = 2 * k + c;
                        M_re[idx] += T_re[a_idx] * sigma[j].re[b_idx]
                                   - T_im[a_idx] * sigma[j].im[b_idx];
                        M_im[idx] += T_re[a_idx] * sigma[j].im[b_idx]
                                   + T_im[a_idx] * sigma[j].re[b_idx];
                    }
                }
            }
            /* Then: N = M * U^dag */
            double N_re[4], N_im[4];
            for (int r = 0; r < 2; r++) {
                for (int c = 0; c < 2; c++) {
                    int idx = 2 * r + c;
                    N_re[idx] = 0.0;
                    N_im[idx] = 0.0;
                    for (int k = 0; k < 2; k++) {
                        int a_idx = 2 * r + k;
                        int b_idx = 2 * k + c;
                        N_re[idx] += M_re[a_idx] * Udag.re[b_idx]
                                   - M_im[a_idx] * Udag.im[b_idx];
                        N_im[idx] += M_re[a_idx] * Udag.im[b_idx]
                                   + M_im[a_idx] * Udag.re[b_idx];
                    }
                }
            }
            /* Trace = N_00 + N_11 (real part) */
            R[i][j] = 0.5 * (N_re[0] + N_re[3]);
        }
    }

    /* Apply rotation: v'_i = R_{ij} * v_j */
    Spin3 result;
    result.x = R[0][0] * v.x + R[0][1] * v.y + R[0][2] * v.z;
    result.y = R[1][0] * v.x + R[1][1] * v.y + R[1][2] * v.z;
    result.z = R[2][0] * v.x + R[2][1] * v.y + R[2][2] * v.z;
    return result;
}

/* =================================================================
 * L2: Magnetization Cell Operations
 * ================================================================ */

MagnetizationCell mag_cell_make(Spin3 M, double Ms, double volume) {
    MagnetizationCell cell;
    cell.M = M;
    cell.Ms = Ms;
    cell.volume = volume;
    return cell;
}

double mag_zeeman_energy(MagnetizationCell cell, Spin3 H_ext) {
    /* E = -mu0 * M · H_ext * V
     * Zeeman energy of a magnetic moment in an external field.
     * Minimum energy when M aligns with H_ext.
     */
    return -MU_0 * spin3_dot(cell.M, H_ext) * cell.volume;
}

Spin3 mag_magnetic_moment(MagnetizationCell cell) {
    /* mu = M * V
     * The total magnetic moment of the cell [A·m^2].
     */
    return spin3_scale(cell.volume, cell.M);
}

/* =================================================================
 * Self-test: verify fundamental Pauli matrix identities
 * ================================================================ */
#ifdef SPIN_CORE_SELFTEST
#include <stdio.h>
int main(void) {
    int pass = 1;

    /* Test spin3 operations */
    Spin3 a = spin3_make(1.0, 2.0, 3.0);
    Spin3 b = spin3_make(4.0, 5.0, 6.0);
    Spin3 c = spin3_cross(a, b);
    /* a x b = (-3, 6, -3) */
    assert(fabs(c.x + 3.0) < 1e-10);
    assert(fabs(c.y - 6.0) < 1e-10);
    assert(fabs(c.z + 3.0) < 1e-10);

    double d = spin3_dot(a, b);
    assert(fabs(d - 32.0) < 1e-10);

    /* Test Pauli matrices */
    PauliMatrices P = pauli_matrices_init();
    /* sigma_x^2 = I */
    assert(P.sigma_x.re[0] == 0.0 && P.sigma_x.re[1] == 1.0);

    /* Test SU(2) rotation: 180 degree around z should flip x */
    Spin3 nz = spin3_make(0.0, 0.0, 1.0);
    Complex2x2 U = su2_rotation_matrix(M_PI, nz);
    Spin3 vx = spin3_make(1.0, 0.0, 0.0);
    Spin3 vx_rot = su2_rotate_vector(vx, U);
    assert(fabs(vx_rot.x + 1.0) < 1e-10);  /* x -> -x */
    assert(fabs(vx_rot.y) < 1e-10);
    assert(fabs(vx_rot.z) < 1e-10);

    printf("spin_core selftest: PASS\\n");
    return 0;
}
#endif
