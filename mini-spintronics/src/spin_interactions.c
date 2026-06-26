/**
 * @file spin_interactions.c
 * @brief Implementation of magnetic interactions
 *
 * Implements Heisenberg exchange, Dzyaloshinskii-Moriya interaction,
 * RKKY coupling, magnetic anisotropy, and demagnetizing fields.
 *
 * Theorem references:
 *   - Heisenberg: E_ex = -J sum S_i·S_j, continuum: E = A_ex integral |grad m|^2
 *   - DMI: E_DM = D_ij · (S_i x S_j), favors chiral textures
 *   - RKKY: J(d) ~ sin(2k_F d) / d^2 * exp(-d/lambda)
 *   - Stoner-Wohlfarth: H_sw(theta) = H_k / (sin^{2/3}theta + cos^{2/3}theta)^{3/2}
 *
 * Knowledge coverage: L1 exchange/DMI/anisotropy constants,
 *   L2 FM/AFM/helical ordering, L3 spin Hamiltonian,
 *   L4 Heisenberg/DMI/RKKY, L6 domain walls,
 *   L8 chiral magnetism, frustrated systems
 */

#include "spin_interactions.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

/* =================================================================
 * L1/L4: Heisenberg Exchange Interaction
 * ================================================================ */

double exchange_heisenberg_energy(double J, Spin3 S1, Spin3 S2) {
    /* E_ex = -J * S1 · S2
     *
     * This is the fundamental quantum mechanical exchange energy.
     * J > 0: ferromagnetic (parallel alignment favored)
     * J < 0: antiferromagnetic (antiparallel alignment favored)
     *
     * The Heisenberg model explains the origin of ferromagnetism
     * in terms of Coulomb exchange between electrons.
     */
    return -J * spin3_dot(S1, S2);
}

double exchange_continuum_energy_density(double A_ex, Spin3 m_i,
                                          Spin3 m_neighbors[6], double dx) {
    (void)m_i;  /* m_i not directly used: energy depends on gradients */
    /* Continuum exchange energy density using finite differences.
     *
     * w_ex = A_ex * |grad m|^2
     *      = A_ex * [(dm/dx)^2 + (dm/dy)^2 + (dm/dz)^2]
     *
     * Discretized using central differences on a cubic grid:
     *
     * (dm/dx)^2 ~ |m_{i+1} - m_{i-1}|^2 / (4*dx^2)
     *
     * Neighbor ordering: [xp, xn, yp, yn, zp, zn]
     */

    Spin3 dx_m = spin3_sub(m_neighbors[0], m_neighbors[1]);
    Spin3 dy_m = spin3_sub(m_neighbors[2], m_neighbors[3]);
    Spin3 dz_m = spin3_sub(m_neighbors[4], m_neighbors[5]);

    double grad_sq = (spin3_dot(dx_m, dx_m) + spin3_dot(dy_m, dy_m)
                      + spin3_dot(dz_m, dz_m)) / (4.0 * dx * dx);

    return A_ex * grad_sq;
}

Spin3 exchange_field(double A_ex, double Ms, Spin3 m_i,
                      Spin3 m_neighbors[6], double dx) {
    /* Exchange effective field:
     *
     * H_ex = (2*A_ex / (mu0*Ms)) * Laplacian(m)
     *
     * where Laplacian(m) ~ sum_{nn} (m_nn - m_i) / dx^2
     * (sum over 6 nearest neighbors)
     */

    Spin3 laplacian = spin3_make(0.0, 0.0, 0.0);

    for (int nn = 0; nn < 6; nn++) {
        Spin3 diff = spin3_sub(m_neighbors[nn], m_i);
        laplacian = spin3_add(laplacian, diff);
    }

    laplacian = spin3_scale(1.0 / (dx * dx), laplacian);

    double prefactor = 2.0 * A_ex / (MU_0 * Ms);
    return spin3_scale(prefactor, laplacian);
}

/* =================================================================
 * L1/L4: Dzyaloshinskii-Moriya Interaction (DMI)
 * ================================================================ */

double dmi_energy(DMIVector *dmi, Spin3 S1, Spin3 S2) {
    /* DMI energy: E_DM = D_ij · (S1 x S2)
     *
     * The Dzyaloshinskii-Moriya interaction arises from spin-orbit
     * coupling in systems with broken inversion symmetry.
     *
     * D_ij is the DMI vector: D_ij || (r_i - r_j) x z_hat (interfacial)
     * This favors a specific chirality of spin rotation.
     *
     * The sign of D determines the handedness (right/left).
     */
    Spin3 cross = spin3_cross(S1, S2);
    Spin3 Dvec = spin3_scale(dmi->D, dmi->r_ij);
    return spin3_dot(Dvec, cross);
}

double dmi_interfacial_energy_density(double D, Spin3 m_i,
                                       Spin3 m_xp, Spin3 m_xn,
                                       Spin3 m_yp, Spin3 m_yn, double dx) {
    /* Interfacial DMI energy density (Néel-type):
     *
     * w_DMI = D/d * [m_z * (dm_x/dx + dm_y/dy) - m_x * dm_z/dx - m_y * dm_z/dy]
     *
     * where d is the film thickness (absorbed into D definition).
     *
     * Discrete form:
     * w_DMI = D/(2*dx) * [m_i^z * (m_xp^x - m_xn^x + m_yp^y - m_yn^y)
     *                     - m_i^x * (m_xp^z - m_xn^z)
     *                     - m_i^y * (m_yp^z - m_yn^z)]
     */

    double mx_grad = (m_xp.x - m_xn.x) / (2.0 * dx);
    double my_grad = (m_yp.y - m_yn.y) / (2.0 * dx);
    double mz_grad_x = (m_xp.z - m_xn.z) / (2.0 * dx);
    double mz_grad_y = (m_yp.z - m_yn.z) / (2.0 * dx);

    /* w_DMI = D * [m_z * div(m_xy) - m_xy · grad(m_z)] */
    double div_xy = mx_grad + my_grad;
    double dot_grad = m_i.x * mz_grad_x + m_i.y * mz_grad_y;

    return D * (m_i.z * div_xy - dot_grad);
}

Spin3 dmi_effective_field(double D, double Ms, Spin3 m_i,
                           Spin3 m_xp, Spin3 m_xn,
                           Spin3 m_yp, Spin3 m_yn, double dx) {
    (void)m_i;  /* H_DMI at site i depends on neighbouring spins, not m_i directly */
    /* DMI effective field:
     *
     * H_DMI = -(1/(mu0*Ms)) * d w_DMI / dm
     *
     * For interfacial DMI:
     * H_DMI^x = (D/(mu0*Ms*dx)) * (dm_z/dy)   [simplified]
     * H_DMI^y = -(D/(mu0*Ms*dx)) * (dm_z/dx)
     * H_DMI^z = (D/(mu0*Ms*dx)) * (dm_x/dy - dm_y/dx)
     *
     * Using finite differences for gradients.
     */

    double prefactor = D / (MU_0 * Ms * dx);

    /* x-gradient of m_z */
    double dmz_dx = (m_xp.z - m_xn.z) / 2.0;
    /* y-gradient of m_z */
    double dmz_dy = (m_yp.z - m_yn.z) / 2.0;
    /* x-gradient of m_y */
    double dmy_dx = (m_xp.y - m_xn.y) / 2.0;
    /* y-gradient of m_x */
    double dmx_dy = (m_yp.x - m_yn.x) / 2.0;

    Spin3 H_dmi;
    H_dmi.x =  prefactor * dmz_dy;
    H_dmi.y = -prefactor * dmz_dx;
    H_dmi.z =  prefactor * (dmx_dy - dmy_dx);

    return H_dmi;
}

/* =================================================================
 * L4/L8: RKKY Interaction
 * ================================================================ */

double rkky_coupling(RKKYParams *params, double d) {
    /* RKKY coupling energy:
     *
     * J_RKKY(d) = J0 * sin(2*kF*d) / d^2 * exp(-d/lambda)
     *
     * This oscillatory coupling explains the alternating FM/AFM
     * coupling observed in GMR multilayers as a function of
     * spacer thickness.
     *
     * - J_RKKY > 0: antiferromagnetic coupling
     * - J_RKKY < 0: ferromagnetic coupling (convention dependent)
     *
     * The period is pi/kF, typically ~1 nm for noble metal spacers.
     */

    if (d < 1e-30) return 0.0;

    double osc = sin(2.0 * params->kF * d);
    double decay = exp(-d / params->lambda);
    double d_sq = d * d;

    return params->J0 * osc * decay / d_sq;
}

int rkky_coupling_sign(RKKYParams *params, double d) {
    /* Determine FM (+1) or AFM (-1) coupling at distance d.
     *
     * Since J_RKKY oscillates, the sign follows sin(2*kF*d).
     */
    double J = rkky_coupling(params, d);
    /* Convention: J > 0 (from formula) means AFM coupling */
    if (J > 0.0) return -1;  /* AFM */
    if (J < 0.0) return 1;   /* FM */
    return 0;  /* zero coupling */
}

double rkky_transition_thickness(RKKYParams *params, double d_start) {
    /* Find next thickness where sin(2*kF*d) = 0,
     * i.e., AFM-FM transition points at d = n*pi/(2*kF).
     */

    if (params->kF < 1e-30) return d_start;

    double period = M_PI / (2.0 * params->kF);
    /* Find the smallest multiple of period that is > d_start */
    int n = (int)ceil(d_start / period);
    if (n < 1) n = 1;
    return n * period;
}

/* =================================================================
 * L1/L4: Magnetic Anisotropy
 * ================================================================ */

double anisotropy_uniaxial_energy(double Ku, Spin3 m, Spin3 easy_axis) {
    /* Uniaxial anisotropy energy:
     *
     * E_ani = Ku * sin^2(theta)
     *       = Ku * [1 - (m · e)^2]
     *
     * where theta is the angle between m and the easy axis e.
     * Ku > 0: easy-axis anisotropy (m prefers ±e)
     * Ku < 0: easy-plane anisotropy (m prefers perpendicular to e)
     */
    double cos_theta = spin3_dot(m, easy_axis);
    double sin_sq = 1.0 - cos_theta * cos_theta;
    if (sin_sq < 0.0) sin_sq = 0.0;
    return Ku * sin_sq;
}

Spin3 anisotropy_uniaxial_field(double Ku, Spin3 m, Spin3 easy_axis,
                                 double Ms) {
    /* Uniaxial anisotropy effective field:
     *
     * H_ani = (2*Ku/(mu0*Ms)) * (m · e) * e
     *
     * This field torques m toward the easy axis (for Ku > 0).
     *
     * Derivation: H = -dE/(mu0*dM) = -(1/(mu0*Ms)) * dE/dm
     * E_ani = Ku * (1 - (m·e)^2)
     * dE/dm = -2*Ku*(m·e)*e
     * H_ani = (2*Ku/(mu0*Ms)) * (m·e) * e
     */

    double proj = spin3_dot(m, easy_axis);
    double prefactor = 2.0 * Ku / (MU_0 * Ms);
    return spin3_scale(prefactor * proj, easy_axis);
}

double anisotropy_cubic_energy(double K1, double K2, Spin3 m) {
    /* Cubic anisotropy energy (e.g., Fe, Ni):
     *
     * E_cubic = K1 * (m_x^2*m_y^2 + m_y^2*m_z^2 + m_z^2*m_x^2)
     *         + K2 * m_x^2 * m_y^2 * m_z^2
     *
     * For bcc Fe: K1 > 0, easy axes are <100>
     * For fcc Ni: K1 < 0, easy axes are <111>
     */
    double mx2 = m.x * m.x;
    double my2 = m.y * m.y;
    double mz2 = m.z * m.z;

    double term1 = mx2 * my2 + my2 * mz2 + mz2 * mx2;
    double term2 = mx2 * my2 * mz2;

    return K1 * term1 + K2 * term2;
}

double anisotropy_stoner_wohlfarth_field(double Ku, double Ms, double theta) {
    /* Stoner-Wohlfarth switching field (coherent rotation):
     *
     * For a uniaxial particle with field applied at angle theta
     * from the easy axis, the switching field is:
     *
     * H_sw(theta) = H_k / (sin^{2/3}(theta) + cos^{2/3}(theta))^{3/2}
     *
     * where H_k = 2*Ku/(mu0*Ms) is the anisotropy field.
     *
     * Special cases:
     *   theta = 0: H_sw = H_k (parallel to easy axis)
     *   theta = pi/2: H_sw = H_k (perpendicular to easy axis)
     *   theta = pi/4: H_sw = H_k / 2 (minimum)
     *
     * This is the fundamental model for single-domain particle switching.
     * Reference: Stoner & Wohlfarth, Phil. Trans. R. Soc. A 240, 599 (1948)
     */

    double H_k = 2.0 * Ku / (MU_0 * Ms);

    double sin_th = sin(theta);
    double cos_th = cos(theta);

    /* Handle degenerate cases */
    if (fabs(sin_th) < 1e-15 && fabs(cos_th) < 1e-15) return H_k;

    double sin_23 = pow(fabs(sin_th), 2.0/3.0);
    double cos_23 = pow(fabs(cos_th), 2.0/3.0);
    double denom = pow(sin_23 + cos_23, 1.5);

    if (denom < 1e-30) return H_k;
    return H_k / denom;
}

/* =================================================================
 * L2/L4: Dipolar (Demagnetizing) Interaction
 * ================================================================ */

Spin3 demag_field(Spin3 M, DemagFactors *N) {
    /* Demagnetizing field inside a uniformly magnetized ellipsoid:
     *
     * H_demag = -[Nx*Mx, Ny*My, Nz*Mz]
     *
     * The demagnetizing factors satisfy Nx + Ny + Nz = 1.
     * For a thin film normal to z: N = (0, 0, 1)
     * For a sphere: N = (1/3, 1/3, 1/3)
     * For an infinite cylinder along z: N = (1/2, 1/2, 0)
     */

    Spin3 H;
    H.x = -N->Nx * M.x;
    H.y = -N->Ny * M.y;
    H.z = -N->Nz * M.z;
    return H;
}

double demag_energy_density(Spin3 M, DemagFactors *N) {
    /* Demagnetizing (shape anisotropy) energy density:
     *
     * w_demag = (mu0/2) * (Nx*Mx^2 + Ny*My^2 + Nz*Mz^2)
     *
     * This energy favors magnetization along the longest axis
     * of the sample (shape anisotropy).
     */

    double energy = 0.5 * MU_0 * (N->Nx * M.x * M.x
                                + N->Ny * M.y * M.y
                                + N->Nz * M.z * M.z);
    return energy;
}

DemagFactors demag_factors_thin_film(void) {
    /* Thin film with normal along z:
     * Nx = 0, Ny = 0, Nz = 1
     *
     * The demag field is H_demag = -(0, 0, Mz),
     * which strongly penalizes out-of-plane magnetization.
     */
    DemagFactors N;
    N.Nx = 0.0;
    N.Ny = 0.0;
    N.Nz = 1.0;
    return N;
}

DemagFactors demag_factors_cylinder_z(void) {
    /* Infinite cylinder along z:
     * Nx = Ny = 1/2, Nz = 0
     *
     * Magnetization along z has no demag penalty,
     * while transverse magnetization is penalized.
     */
    DemagFactors N;
    N.Nx = 0.5;
    N.Ny = 0.5;
    N.Nz = 0.0;
    return N;
}
