/**
 * @file softmatter_common.c
 * @brief Common utilities: vector/matrix/Q-tensor operations, thermal physics.
 *
 * Knowledge mapping:
 *   L3: SMVec3 vector algebra, SMMat3 matrix operations, SMQTensor operations
 *   L4: Fluctuation-dissipation (Einstein, Stokes-Einstein, equipartition)
 */

#include <stdio.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"

/* ============================================================
 * L3 — SMVec3 Operations
 * ============================================================ */

SMVec3 sm_vec3_zero(void)
{
    SMVec3 v = {0.0, 0.0, 0.0};
    return v;
}

SMVec3 sm_vec3_make(double x, double y, double z)
{
    SMVec3 v = {x, y, z};
    return v;
}

SMVec3 sm_vec3_add(SMVec3 a, SMVec3 b)
{
    SMVec3 r = {a.x + b.x, a.y + b.y, a.z + b.z};
    return r;
}

SMVec3 sm_vec3_sub(SMVec3 a, SMVec3 b)
{
    SMVec3 r = {a.x - b.x, a.y - b.y, a.z - b.z};
    return r;
}

SMVec3 sm_vec3_scale(double s, SMVec3 v)
{
    SMVec3 r = {s * v.x, s * v.y, s * v.z};
    return r;
}

double sm_vec3_dot(SMVec3 a, SMVec3 b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

SMVec3 sm_vec3_cross(SMVec3 a, SMVec3 b)
{
    SMVec3 r;
    r.x = a.y * b.z - a.z * b.y;
    r.y = a.z * b.x - a.x * b.z;
    r.z = a.x * b.y - a.y * b.x;
    return r;
}

double sm_vec3_norm(SMVec3 v)
{
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

SMVec3 sm_vec3_normalize(SMVec3 v)
{
    double n = sm_vec3_norm(v);
    if (n < 1e-15) return sm_vec3_zero();
    return sm_vec3_scale(1.0 / n, v);
}

/* ============================================================
 * L3 — SMQTensor Operations
 * ============================================================ */

double sm_qtensor_scalar_order(const SMQTensor *Q)
{
    /* Scalar order parameter S from Q-tensor.
     * S = (3/2) * lambda_max where lambda_max is the
     * largest eigenvalue of Q (for uniaxial, doubly degenerate).
     * Reference: de Gennes & Prost (1993) §2.1.3 */
    if (!Q) return 0.0;
    double l1, l2, l3;
    sm_qtensor_eigenvalues(Q, &l1, &l2, &l3);
    return 1.5 * l1;
}

double sm_qtensor_biaxiality(const SMQTensor *Q)
{
    /* Biaxiality parameter: 0 ≤ beta^2 ≤ 1
     * beta^2 = 1 - 6*(Tr(Q^3))^2 / (Tr(Q^2))^3
     * beta^2 = 0: uniaxial, beta^2 = 1: maximally biaxial.
     * Reference: Kaiser et al. (1992), Phys. Rev. A 45, 5711 */
    if (!Q) return 0.0;
    double I1, I2, I3;
    sm_qtensor_invariants(Q, &I1, &I2, &I3);
    if (I2 < 1e-30) return 0.0;
    double beta2 = 1.0 - 6.0 * I3 * I3 / (I2 * I2 * I2);
    if (beta2 < 0.0) return 0.0;
    if (beta2 > 1.0) return 1.0;
    return beta2;
}

SMQTensor sm_qtensor_uniaxial(SMVec3 n, double S)
{
    /* Uniaxial Q-tensor:
     * Q_ij = S * (n_i * n_j - delta_ij / 3)
     * The factor 1/3 ensures Tr(Q) = 0.
     * Reference: de Gennes & Prost (1993) §2.1.3 */
    SMQTensor Q;
    Q.xx = S * (n.x * n.x - 1.0/3.0);
    Q.xy = S * (n.x * n.y);
    Q.xz = S * (n.x * n.z);
    Q.yy = S * (n.y * n.y - 1.0/3.0);
    Q.yz = S * (n.y * n.z);
    Q.zz = S * (n.z * n.z - 1.0/3.0);
    return Q;
}

void sm_qtensor_eigenvalues(const SMQTensor *Q, double *lambda1,
                             double *lambda2, double *lambda3)
{
    /* Compute eigenvalues of symmetric Q-tensor.
     * For traceless Q, the characteristic polynomial is:
     * lambda^3 - (I2/2)*lambda - I3/3 = 0
     * Solved via trigonometric method (Cardano for depressed cubic). */
    if (!Q) {
        if (lambda1) *lambda1 = 0.0;
        if (lambda2) *lambda2 = 0.0;
        if (lambda3) *lambda3 = 0.0;
        return;
    }

    /* Characteristic polynomial: lambda^3 + a2*lambda^2 + a1*lambda + a0 */
    double a2 = -(Q->xx + Q->yy + Q->zz); /* = 0 for traceless */
    double a1 = Q->xx*Q->yy + Q->xx*Q->zz + Q->yy*Q->zz
              - Q->xy*Q->xy - Q->xz*Q->xz - Q->yz*Q->yz;
    double a0 = Q->xx*Q->yz*Q->yz + Q->yy*Q->xz*Q->xz + Q->zz*Q->xy*Q->xy
              - Q->xx*Q->yy*Q->zz - 2.0*Q->xy*Q->yz*Q->xz;

    /* Depressed cubic: x^3 + p*x + q = 0 where x = lambda + a2/3 */
    double p = a1 - a2*a2/3.0;
    double q = a0 - a2*a1/3.0 + 2.0*a2*a2*a2/27.0;

    double disc = (q/2.0)*(q/2.0) + (p/3.0)*(p/3.0)*(p/3.0);

    double l1, l2, l3;
    double shift = a2 / 3.0;

    if (disc > 0.0) {
        /* One real root (shouldn't happen for real symmetric matrix) */
        double r = sqrt(disc);
        double u = cbrt(-q/2.0 + r);
        double v = cbrt(-q/2.0 - r);
        l1 = u + v + shift;
        l2 = l1;
        l3 = l1;
    } else if (disc < 0.0) {
        /* Three real roots */
        double r = sqrt(-p*p*p / 27.0);
        double phi = acos(-q / (2.0 * r));
        double cbrt_factor = 2.0 * cbrt(r);
        l1 = cbrt_factor * cos(phi/3.0) + shift;
        l2 = cbrt_factor * cos((phi + 2.0*SM_PI)/3.0) + shift;
        l3 = cbrt_factor * cos((phi + 4.0*SM_PI)/3.0) + shift;
    } else {
        /* Discriminant = 0: degenerate case */
        l1 = 2.0 * cbrt(-q/2.0) + shift;
        l2 = -cbrt(-q/2.0) + shift;
        l3 = l2;
    }

    /* Sort descending */
    double vals[3] = {l1, l2, l3};
    for (int i = 0; i < 2; i++)
        for (int j = i+1; j < 3; j++)
            if (vals[j] > vals[i]) {
                double tmp = vals[i]; vals[i] = vals[j]; vals[j] = tmp;
            }
    if (lambda1) *lambda1 = vals[0];
    if (lambda2) *lambda2 = vals[1];
    if (lambda3) *lambda3 = vals[2];
}

void sm_qtensor_invariants(const SMQTensor *Q, double *I1,
                            double *I2, double *I3)
{
    /* Q-tensor invariants:
     * I1 = Tr(Q) = 0 (traceless by definition)
     * I2 = Tr(Q^2) = Q_ij * Q_ij
     * I3 = Tr(Q^3) = Q_ij * Q_jk * Q_ki
     * Reference: de Gennes & Prost (1993) §2.1.3 */
    if (!Q) {
        if (I1) *I1 = 0.0;
        if (I2) *I2 = 0.0;
        if (I3) *I3 = 0.0;
        return;
    }

    if (I1) *I1 = Q->xx + Q->yy + Q->zz;

    if (I2) {
        double q2 = Q->xx*Q->xx + 2.0*Q->xy*Q->xy + 2.0*Q->xz*Q->xz
                  + Q->yy*Q->yy + 2.0*Q->yz*Q->yz + Q->zz*Q->zz;
        *I2 = q2;
    }

    if (I3) {
        /* Q^3 trace via matrix multiplication */
        double Q2_xx = Q->xx*Q->xx + Q->xy*Q->xy + Q->xz*Q->xz;
        double Q2_xy = Q->xx*Q->xy + Q->xy*Q->yy + Q->xz*Q->yz;
        double Q2_xz = Q->xx*Q->xz + Q->xy*Q->yz + Q->xz*Q->zz;
        double Q2_yy = Q->xy*Q->xy + Q->yy*Q->yy + Q->yz*Q->yz;
        double Q2_yz = Q->xy*Q->xz + Q->yy*Q->yz + Q->yz*Q->zz;
        double Q2_zz = Q->xz*Q->xz + Q->yz*Q->yz + Q->zz*Q->zz;

        double q3 = Q->xx*Q2_xx + Q->xy*Q2_xy + Q->xz*Q2_xz
                  + Q->xy*Q2_xy + Q->yy*Q2_yy + Q->yz*Q2_yz
                  + Q->xz*Q2_xz + Q->yz*Q2_yz + Q->zz*Q2_zz;
        *I3 = q3;
    }
}

/* ============================================================
 * L3 — SMMat3 Operations
 * ============================================================ */

SMMat3 sm_mat3_identity(void)
{
    SMMat3 M = {.m = {
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
    }};
    return M;
}

SMVec3 sm_mat3_vec_mul(const SMMat3 *M, SMVec3 v)
{
    if (!M) return sm_vec3_zero();
    SMVec3 r;
    r.x = M->m[0][0]*v.x + M->m[0][1]*v.y + M->m[0][2]*v.z;
    r.y = M->m[1][0]*v.x + M->m[1][1]*v.y + M->m[1][2]*v.z;
    r.z = M->m[2][0]*v.x + M->m[2][1]*v.y + M->m[2][2]*v.z;
    return r;
}

double sm_mat3_det(const SMMat3 *M)
{
    if (!M) return 0.0;
    return M->m[0][0]*(M->m[1][1]*M->m[2][2] - M->m[1][2]*M->m[2][1])
         - M->m[0][1]*(M->m[1][0]*M->m[2][2] - M->m[1][2]*M->m[2][0])
         + M->m[0][2]*(M->m[1][0]*M->m[2][1] - M->m[1][1]*M->m[2][0]);
}

double sm_mat3_trace(const SMMat3 *M)
{
    if (!M) return 0.0;
    return M->m[0][0] + M->m[1][1] + M->m[2][2];
}

/* ============================================================
 * L4 — Fluctuation-Dissipation / Thermal Relations
 * ============================================================ */

double sm_einstein_relation(double T, double friction_coefficient)
{
    /* Einstein relation: D = k_B T / gamma
     * where gamma is the friction coefficient.
     * Reference: Einstein (1905), Ann. Phys. 17, 549 */
    if (T <= 0.0 || friction_coefficient <= 0.0) return 0.0;
    return SM_KB * T / friction_coefficient;
}

double sm_stokes_einstein(double T, double viscosity, double radius)
{
    /* Stokes-Einstein: D = k_B T / (6 * pi * eta * R)
     * Reference: Einstein (1905), Sutherland (1905) */
    if (T <= 0.0 || viscosity <= 0.0 || radius <= 0.0) return 0.0;
    return SM_KB * T / (6.0 * SM_PI * viscosity * radius);
}

double sm_equipartition_energy(double T)
{
    /* Equipartition theorem: each quadratic degree of freedom
     * contributes (1/2) k_B T to the average energy.
     * Reference: Boltzmann (1871), Maxwell (1879) */
    return 0.5 * SM_KB * T;
}

double sm_thermal_debroglie(double T, double mass)
{
    /* Thermal de Broglie wavelength:
     * lambda = h / sqrt(2 * pi * m * k_B * T)
     * h = 6.62607015e-34 J·s (Planck constant)
     * Reference: de Broglie (1924), Huang (1987) §8.3 */
    if (T <= 0.0 || mass <= 0.0) return 0.0;
    double h = 6.62607015e-34;
    return h / sqrt(2.0 * SM_PI * mass * SM_KB * T);
}
