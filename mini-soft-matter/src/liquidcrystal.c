/**
 * @file liquidcrystal.c
 * @brief Liquid crystal physics: order parameters, Frank-Oseen elasticity,
 *        Maier-Saupe and Landau-de Gennes theories, Fredericks transition.
 *
 * Reference: de Gennes & Prost (1993), Chandrasekhar (1992),
 *            Kleman & Lavrentovich (2003).
 *
 * Knowledge mapping:
 *   L1: SMNematicState, SMFrankConstants, Q-tensor types
 *   L2: Scalar order parameter S, cholesteric pitch, smectic layers
 *   L3: Q-tensor algebra, Frank-Oseen free energy density
 *   L4: Maier-Saupe mean-field theory, Landau-de Gennes free energy
 *   L5: Fredericks transition computation, defect energy
 *   L6: Nematic-isotropic transition, TN display optical response
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"
#include "softmatter_liquidcrystal.h"

/* ============================================================
 * Helper: Modified Bessel function ratio I_{3/2}(x) / I_{1/2}(x)
 * ============================================================ */

/**
 * For x > 0, I_{1/2}(x) = sqrt(2/(pi*x)) * sinh(x)
 *             I_{3/2}(x) = sqrt(2/(pi*x)) * (cosh(x) - sinh(x)/x)
 * Ratio I_{3/2}/I_{1/2} = coth(x) - 1/x
 */
static double bessel_ratio_3half_1half(double x)
{
    if (x < 1e-6) return x / 3.0; /* small-x Taylor: ~ x/3 */
    double exp_2x = exp(2.0 * x);
    double coth = (exp_2x + 1.0) / (exp_2x - 1.0);
    return coth - 1.0 / x;
}

/* ============================================================
 * L2 — Scalar Order Parameter
 * ============================================================ */

double sm_nematic_order_S(const double *theta, int n)
{
    /* S = <P_2(cos theta)> = <(3*cos^2(theta) - 1)/2>
     * Reference: Tsvetkov (1942), Acta Physicochim. URSS 16, 132 */
    if (!theta || n <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        double ct = cos(theta[i]);
        sum += (3.0 * ct * ct - 1.0) / 2.0;
    }
    return sum / (double)n;
}

double sm_maier_saupe_S(double T, double U, double tol)
{
    /* Self-consistent Maier-Saupe equation:
     * S = I_{3/2}(beta * U * S) / I_{1/2}(beta * U * S)
     * where beta = 1/(k_B T).
     * Solved by fixed-point iteration.
     * Reference: Maier & Saupe (1958), Z. Naturforsch. 13a, 564;
     *            Maier & Saupe (1959), Z. Naturforsch. 14a, 882 */
    if (T <= 0.0 || U <= 0.0) return 0.0;
    double beta = 1.0 / (SM_KB * T);
    double S = 0.5; /* initial guess */
    int max_iter = 200;

    for (int iter = 0; iter < max_iter; iter++) {
        double x = beta * U * S;
        if (x > 50.0) x = 50.0; /* avoid overflow */
        double S_new = bessel_ratio_3half_1half(x);
        if (fabs(S_new - S) < tol) return S_new;
        /* Under-relaxation for convergence */
        S = 0.7 * S_new + 0.3 * S;
    }
    return S;
}

double sm_maier_saupe_T_NI(double U)
{
    /* T_NI = 0.22019 * U / k_B
     * This value comes from the numerical solution of the self-consistent eq.
     * at the first-order transition point.
     * Reference: Maier & Saupe (1959), de Gennes & Prost (1993) §2.3.2 */
    return 0.22019 * U / SM_KB;
}

double sm_maier_saupe_free_energy_density(double S, double T, double U, double n0)
{
    /* Free energy density:
     * f = n0 * [k_B T * (single-particle entropy integral)
     *          - (U/2) * S^2]
     * The entropy integral: int f(theta)*ln(4pi*f(theta)) dOmega
     * For Maier-Saupe distribution f(theta) = exp(m*P_2(cos theta))/Z.
     *
     * More directly: f = n0 * [k_B T * (m*S - ln(Z)) - U*S^2/2]
     * where Z = int_0^1 exp(m * (3x^2-1)/2) dx.
     *
     * Simplified free energy using Landau expansion near NI transition:
     * f = n0 * [k_B T * (S^2/2 - S^3/3 + S^4/4) - U*S^2/2]
     * (approximate, valid for small S)
     * Reference: de Gennes & Prost (1993) §2.3 */
    /* Use simple Landau-expansion form for demonstration: */
    double phi_S = 0.5 * S * S - S * S * S / 3.0 + S * S * S * S / 4.0;
    double f_entropy = n0 * SM_KB * T * phi_S;
    double f_interaction = -0.5 * n0 * U * S * S;
    return f_entropy + f_interaction;
}

/* ============================================================
 * L3 — Q-Tensor Algebra (see also softmatter_common.c implementations)
 * ============================================================ */

SMQTensor sm_qtensor_from_eigenvalues(double lambda1, double lambda2,
                                       double lambda3, SMVec3 e1, SMVec3 e2,
                                       SMVec3 e3)
{
    /* Q_ij = sum_k lambda_k * (e_k)_i * (e_k)_j
     * For traceless Q: lambda1 + lambda2 + lambda3 = 0 */
    SMQTensor Q = {0};
    Q.xx = lambda1*e1.x*e1.x + lambda2*e2.x*e2.x + lambda3*e3.x*e3.x;
    Q.xy = lambda1*e1.x*e1.y + lambda2*e2.x*e2.y + lambda3*e3.x*e3.y;
    Q.xz = lambda1*e1.x*e1.z + lambda2*e2.x*e2.z + lambda3*e3.x*e3.z;
    Q.yy = lambda1*e1.y*e1.y + lambda2*e2.y*e2.y + lambda3*e3.y*e3.y;
    Q.yz = lambda1*e1.y*e1.z + lambda2*e2.y*e2.z + lambda3*e3.y*e3.z;
    Q.zz = lambda1*e1.z*e1.z + lambda2*e2.z*e2.z + lambda3*e3.z*e3.z;
    return Q;
}

double sm_qtensor_norm(const SMQTensor *Q)
{
    /* |Q| = sqrt(Q_ij Q_ij) */
    if (!Q) return 0.0;
    return sqrt(Q->xx*Q->xx + 2.0*Q->xy*Q->xy + 2.0*Q->xz*Q->xz
              + Q->yy*Q->yy + 2.0*Q->yz*Q->yz + Q->zz*Q->zz);
}

SMQTensor sm_qtensor_add(const SMQTensor *A, const SMQTensor *B)
{
    SMQTensor C = {0};
    if (!A || !B) return C;
    C.xx = A->xx + B->xx;
    C.xy = A->xy + B->xy;
    C.xz = A->xz + B->xz;
    C.yy = A->yy + B->yy;
    C.yz = A->yz + B->yz;
    C.zz = A->zz + B->zz;
    return C;
}

double sm_ldg_elastic_energy_density(const SMQTensor *Q,
                                      const SMQTensor *gradQ[3],
                                      double L1, double L2, double L3)
{
    /* f_el = (L1/2)*(d_k Q_ij)^2 + (L2/2)*(d_i Q_ij)^2 + (L3/2)*Q_ij*(d_i Q_kl)*(d_j Q_kl)
     * One-constant approximation (L2=L3=0): f_el = (L1/2) * (grad Q)^2
     * Reference: de Gennes (1971), Mol. Cryst. Liq. Cryst. 12, 193 */
    (void)L2; (void)L3; /* reserved for full anisotropic elasticity */
    if (!Q || !gradQ) return 0.0;
    double sum_grad2 = 0.0;
    /* (d_k Q_ij)^2 term */
    if (gradQ[0]) {
        sum_grad2 += gradQ[0]->xx*gradQ[0]->xx + 2.0*gradQ[0]->xy*gradQ[0]->xy
                   + 2.0*gradQ[0]->xz*gradQ[0]->xz + gradQ[0]->yy*gradQ[0]->yy
                   + 2.0*gradQ[0]->yz*gradQ[0]->yz + gradQ[0]->zz*gradQ[0]->zz;
    }
    if (gradQ[1]) {
        sum_grad2 += gradQ[1]->xx*gradQ[1]->xx + 2.0*gradQ[1]->xy*gradQ[1]->xy
                   + 2.0*gradQ[1]->xz*gradQ[1]->xz + gradQ[1]->yy*gradQ[1]->yy
                   + 2.0*gradQ[1]->yz*gradQ[1]->yz + gradQ[1]->zz*gradQ[1]->zz;
    }
    if (gradQ[2]) {
        sum_grad2 += gradQ[2]->xx*gradQ[2]->xx + 2.0*gradQ[2]->xy*gradQ[2]->xy
                   + 2.0*gradQ[2]->xz*gradQ[2]->xz + gradQ[2]->yy*gradQ[2]->yy
                   + 2.0*gradQ[2]->yz*gradQ[2]->yz + gradQ[2]->zz*gradQ[2]->zz;
    }
    return 0.5 * L1 * sum_grad2;
}

/* ============================================================
 * L4 — Frank-Oseen Elastic Free Energy
 * ============================================================ */

double sm_director_divergence(SMVec3 n, const double grad_n[3][3])
{
    /* div n = dn_x/dx + dn_y/dy + dn_z/dz */
    (void)n; /* n is used conceptually; div computed from grad_n */
    return grad_n[0][0] + grad_n[1][1] + grad_n[2][2];
}

SMVec3 sm_director_curl(SMVec3 n, const double grad_n[3][3])
{
    /* curl n = (dn_z/dy - dn_y/dz, dn_x/dz - dn_z/dx, dn_y/dx - dn_x/dy) */
    (void)n; /* curl computed from grad_n; n is for conceptual reference */
    SMVec3 curl;
    curl.x = grad_n[2][1] - grad_n[1][2];
    curl.y = grad_n[0][2] - grad_n[2][0];
    curl.z = grad_n[1][0] - grad_n[0][1];
    return curl;
}

double sm_frank_oseen_energy_density(SMVec3 n, const double grad_n[3][3],
                                      const SMFrankConstants *K, double q0)
{
    /* Frank-Oseen free energy density:
     * f = K11/2*(div n)^2 + K22/2*(n·curl n + q0)^2 + K33/2*|n × curl n|^2
     *    - (K22+K24)/2 * div(n div n + n × curl n)
     *
     * The K24 (saddle-splay) term integrates to a surface term via Gauss theorem.
     *
     * Reference: Frank (1958), Discuss. Faraday Soc. 25, 19;
     *            de Gennes & Prost (1993) §3.2 */
    if (!K) return 0.0;

    double div_n = sm_director_divergence(n, grad_n);
    SMVec3 curl_n = sm_director_curl(n, grad_n);

    /* n · curl n */
    double n_dot_curl = n.x*curl_n.x + n.y*curl_n.y + n.z*curl_n.z;

    /* n × curl n */
    SMVec3 n_cross_curl = sm_vec3_cross(n, curl_n);
    double n_cross_curl_sq = sm_vec3_dot(n_cross_curl, n_cross_curl);

    /* K24 term: -K24 * div(n div n + n × curl n)
     * For simplicity, only compute the bulk terms here
     * (K24 vanishes for fixed boundary conditions with planar alignment). */

    double f_splay  = 0.5 * K->K11 * div_n * div_n;
    double f_twist  = 0.5 * K->K22 * (n_dot_curl + q0) * (n_dot_curl + q0);
    double f_bend   = 0.5 * K->K33 * n_cross_curl_sq;

    return f_splay + f_twist + f_bend;
}

double sm_frank_oseen_one_constant(SMVec3 n, const double grad_n[3][3], double K)
{
    /* One-constant approximation: K11 = K22 = K33 = K, q0 = 0.
     * f = (K/2) * [(div n)^2 + (curl n)^2]
     *
     * Note: for unit n, (div n)^2 + (curl n)^2 = (grad n):(grad n)
     * (identity from vector calculus for a unit vector field) */
    double div_n = sm_director_divergence(n, grad_n);
    SMVec3 curl_n = sm_director_curl(n, grad_n);
    double curl2 = sm_vec3_dot(curl_n, curl_n);
    return 0.5 * K * (div_n * div_n + curl2);
}

/* ============================================================
 * L4 — Landau-de Gennes Free Energy
 * ============================================================ */

double sm_ldg_bulk_free_energy_density(const SMQTensor *Q,
                                        const SMLandauDeGennes *ldg)
{
    /* f_bulk = (A/2)*Tr(Q^2) + (B/3)*Tr(Q^3) + (C/4)*(Tr(Q^2))^2
     * where A = a * (T - T*).
     * The ldg->A field is the prefactor 'a'; the caller
     * should set ldg->A = a such that effective A_eff = a*(T-T*)
     * for their temperature of interest.
     * For simpler usage, caller sets A = a*(T-T*) directly.
     * Reference: de Gennes (1971), Mol. Cryst. Liq. Cryst. 12, 193 */
    if (!Q || !ldg) return 0.0;

    double I1, I2, I3;
    sm_qtensor_invariants(Q, &I1, &I2, &I3);
    /* I2 = Tr(Q^2), I3 = Tr(Q^3) */

    double A_eff = ldg->A; /* A is already a*(T-T*) set by caller */
    double f2 = 0.5 * A_eff * I2;
    double f3 = (ldg->B / 3.0) * I3;
    double f4 = (ldg->C / 4.0) * I2 * I2;

    return f2 + f3 + f4;
}

double sm_ldg_equilibrium_S(const SMLandauDeGennes *ldg, double T)
{
    /* For uniaxial nematic, express Q in terms of S:
     * Q = S * (n ⊗ n - I/3)
     * Tr(Q^2) = 2*S^2/3, Tr(Q^3) = 2*S^3/9
     *
     * f_bulk(S) = (A/2)*(2S^2/3) + (B/3)*(2S^3/9) + (C/4)*(2S^2/3)^2
     *           = (A/3)*S^2 + (2B/27)*S^3 + (C/9)*S^4
     *
     * d f/d S = (2A/3)*S + (2B/9)*S^2 + (4C/9)*S^3 = 0
     * S_eq solves: (4C/9)*S^2 + (2B/9)*S + (2A/3) = 0 (for S != 0)
     *
     * Reference: de Gennes & Prost (1993) §2.3.4 */
    if (!ldg) return 0.0;
    double A = ldg->A * (T - ldg->T_star);

    if (A > 0.0) return 0.0; /* isotropic phase for T > T* */

    double a_coeff = 4.0 * ldg->C / 9.0;
    double b_coeff = 2.0 * ldg->B / 9.0;
    double c_coeff = 2.0 * A / 3.0;

    double disc = b_coeff * b_coeff - 4.0 * a_coeff * c_coeff;
    if (disc < 0.0) return 0.0;

    double S1 = (-b_coeff + sqrt(disc)) / (2.0 * a_coeff);
    double S2 = (-b_coeff - sqrt(disc)) / (2.0 * a_coeff);

    /* Choose S > 0 and minimize free energy */
    double S = (S1 > 0.0) ? S1 : S2;
    if (S < -0.5 || S > 1.0) S = (S2 > 0.0) ? S2 : 0.0;

    return S;
}

double sm_ldg_T_NI(const SMLandauDeGennes *ldg)
{
    /* T_NI = T* + B^2 / (27 * a * C)
     * At T_NI, f_bulk(S_NI) = f_isotropic = 0.
     * S_NI = -2*B / (9*C). Then solving f(S_NI)=0 gives the above T_NI.
     * Reference: de Gennes & Prost (1993) §2.3.4 */
    if (!ldg || ldg->A <= 0.0 || ldg->C <= 0.0) return 0.0;
    return ldg->T_star + ldg->B * ldg->B / (27.0 * ldg->A * ldg->C);
}

double sm_ldg_latent_heat(const SMLandauDeGennes *ldg)
{
    /* Latent heat at NI transition: L = T_NI * Delta_S
     * where Delta_S = -(df/dT)|_isotropic + (df/dT)|_nematic
     * = -(A/2)*Tr(Q^2) at T_NI
     * = a * S_NI^2 / 3  (using Tr(Q^2) = 2S^2/3)
     * Reference: de Gennes & Prost (1993) §2.3.4 */
    if (!ldg) return 0.0;
    double T_NI = sm_ldg_T_NI(ldg);
    if (T_NI <= 0.0) return 0.0;
    double S_NI = -2.0 * ldg->B / (9.0 * ldg->C);
    if (S_NI < 0.0) S_NI = 0.0;
    return ldg->A * T_NI * S_NI * S_NI / 3.0;
}

/* ============================================================
 * L5 — Fredericks Transition
 * ============================================================ */

double sm_fredericks_threshold_voltage(const SMFrankConstants *K,
                                        const SMDielectricAnisotropy *dielec,
                                        int geometry)
{
    /* V_th = pi * sqrt(K_ii / (eps_0 * |delta_eps|))
     * geometry: 0=splay (K11), 1=twist (K22), 2=bend (K33)
     * Reference: Fredericks & Zolina (1933), Trans. Faraday Soc. 29, 919;
     *            de Gennes & Prost (1993) §5.2 */
    if (!K || !dielec) return 0.0;
    double K_ii;
    switch (geometry) {
        case 1: K_ii = K->K22; break;
        case 2: K_ii = K->K33; break;
        default: K_ii = K->K11; break; /* splay */
    }
    double delta_eps = dielec->delta_eps;
    if (fabs(delta_eps) < 1e-15) return DBL_MAX;
    return SM_PI * sqrt(K_ii / (SM_EPS0 * fabs(delta_eps)));
}

double sm_fredericks_tilt_angle(double V_applied, double V_th)
{
    /* Midplane tilt angle for Fredericks transition.
     * For V > V_th, the tilt angle theta_m at the cell center satisfies:
     * V / V_th = (2/pi) * integral_0^{theta_m} sqrt((1+k*sin^2(theta))
     *          / (sin^2(theta_m) - sin^2(theta))) dtheta
     * where k = (K33-K11)/K11 for splay geometry.
     *
     * For small tilt (one-constant, k=0):
     * V/V_th ≈ 1 + theta_m^2/4,  so theta_m ≈ 2*sqrt(V/V_th - 1)
     * Reference: de Gennes & Prost (1993) §5.2.2 */
    if (V_applied <= V_th) return 0.0;
    double ratio = V_applied / V_th;
    /* Small angle approximation */
    double theta_sq = 4.0 * (ratio - 1.0);
    if (theta_sq < 0.0) return 0.0;
    double theta = sqrt(theta_sq);
    if (theta > SM_PI / 2.0) theta = SM_PI / 2.0;
    return theta;
}

double sm_fredericks_retardation(double d, double lambda, double n_o,
                                  double n_e, double theta_avg)
{
    /* Optical retardation (phase difference) of Fredericks cell.
     * delta_phi = (2*pi*d/lambda) * [n_eff(theta) - n_o]
     * n_eff(theta) = n_e*n_o / sqrt(n_e^2*sin^2(theta) + n_o^2*cos^2(theta))
     * Reference: de Gennes & Prost (1993) §5.3 */
    if (d <= 0.0 || lambda <= 0.0) return 0.0;
    double sin_t = sin(theta_avg);
    double cos_t = cos(theta_avg);
    double denom = sqrt(n_e*n_e*sin_t*sin_t + n_o*n_o*cos_t*cos_t);
    if (denom < 1e-15) return 0.0;
    double n_eff = n_e * n_o / denom;
    return 2.0 * SM_PI * d * (n_eff - n_o) / lambda;
}

/* ============================================================
 * L3 — Cholesteric & Smectic Phases
 * ============================================================ */

double sm_cholesteric_pitch_from_dopant(double htp, double concentration)
{
    /* p = 1 / (htp * c)
     * htp = helical twisting power of chiral dopant [1/(m * concentration)]
     * Reference: Solladié & Zimmermann (1984), Angew. Chem. 96, 335 */
    if (htp <= 0.0 || concentration <= 0.0) return 0.0;
    return 1.0 / (htp * concentration);
}

double sm_cholesteric_bragg_wavelength(double n_avg, double p, double theta)
{
    /* Bragg reflection condition for cholesteric liquid crystals.
     * lambda_B = n_avg * p * cos(theta)
     * where n_avg = (n_e + n_o)/2 is the average refractive index,
     * p is the cholesteric pitch, theta is angle from helical axis.
     * Reference: de Vries (1951), Acta Cryst. 4, 219 */
    if (p <= 0.0 || n_avg <= 0.0) return 0.0;
    return n_avg * p * cos(theta);
}

double sm_smectic_compression_energy(double B, double dudz)
{
    /* Smectic A layer compression energy density.
     * f = (B/2) * (du/dz)^2
     * where u is the layer displacement field along z (layer normal).
     * Reference: de Gennes (1972), Solid State Commun. 10, 753 */
    return 0.5 * B * dudz * dudz;
}

/* ============================================================
 * L5 — Defect Energy
 * ============================================================ */

double sm_disclination_energy(double K, double s, double R, double r_core)
{
    /* Energy per unit length of a disclination line.
     * W = pi * K * s^2 * ln(R / r_core)
     * where s is the winding number (strength), R is the outer cutoff,
     * r_core is the defect core radius.
     * Reference: Frank (1958), de Gennes & Prost (1993) §4.2 */
    if (r_core <= 0.0 || R <= r_core) return 0.0;
    return SM_PI * K * s * s * log(R / r_core);
}

double sm_escaped_disclination_energy(double K11, double K33,
                                       double R, double r_core)
{
    /* Energy of escaped radial (s=+1) disclination.
     * Compare with planar splay energy: W = pi * K11 * ln(R/r_core).
     * For K33/K11 < 1, escape in 3rd dimension is favored.
     * Escaped energy: W_esc ~ 3*pi*K11.
     * (simplified, exact depends on K33/K11 ratio)
     * Reference: Cladis & Kleman (1972), J. Physique 33, 591;
     *            Meyer (1973), Phil. Mag. 27, 405 */
    if (r_core <= 0.0 || R <= r_core) return 0.0;
    double planar = SM_PI * K11 * log(R / r_core);
    /* Escaped configuration: roughly constant energy (no singularity) */
    double escaped = 3.0 * SM_PI * K11;
    /* If K33 << K11, escape is easier */
    if (K33 < K11) escaped *= K33 / K11;
    return (escaped < planar) ? escaped : planar;
}

/* ============================================================
 * L7 — LCD Electro-optical Response
 * ============================================================ */

double sm_lcd_tn_transmission(double d, double delta_n, double wavelength)
{
    /* Gooch-Tarry formula for twisted nematic LCD transmission.
     * T = 1 - sin^2((pi/2)*sqrt(1+u^2)) / (1+u^2)
     * where u = 2*d*delta_n / wavelength is the Mauguin parameter.
     * For the first minimum: u = sqrt(3), optimal TN cell.
     * Reference: Gooch & Tarry (1975), J. Phys. D 8, 1575 */
    if (wavelength <= 0.0) return 0.0;
    double u = 2.0 * d * delta_n / wavelength;
    double u2 = u * u;
    double arg = 0.5 * SM_PI * sqrt(1.0 + u2);
    return 1.0 - sin(arg) * sin(arg) / (1.0 + u2);
}

double sm_lc_response_time_on(double gamma1, double d, double delta_eps,
                               double V, double V_th)
{
    /* Turn-on time for Fredericks cell.
     * tau_on = gamma1 * d^2 / (eps_0 * |delta_eps| * (V^2 - V_th^2))
     * Reference: de Gennes & Prost (1993) §5.2.5 */
    if (V <= V_th || d <= 0.0 || gamma1 <= 0.0) return 0.0;
    double denom = SM_EPS0 * fabs(delta_eps) * (V * V - V_th * V_th);
    if (denom <= 0.0) return 0.0;
    return gamma1 * d * d / denom;
}

double sm_lc_response_time_off(double gamma1, double d, double K)
{
    /* Turn-off (decay) time.
     * tau_off = gamma1 * d^2 / (pi^2 * K)
     * Reference: de Gennes & Prost (1993) §5.2.5 */
    if (d <= 0.0 || K <= 0.0 || gamma1 <= 0.0) return 0.0;
    return gamma1 * d * d / (SM_PI * SM_PI * K);
}
