/**
 * @file spin_transport.c
 * @brief Implementation of spin-dependent transport: GMR, TMR, SHE
 *
 * Implements the Mott two-current model for GMR, Julliere model
 * for TMR, and spin Hall effect transport equations.
 *
 * Theorem references:
 *   - GMR ratio: (R_AP - R_P) / R_P, from two-current series-resistor model
 *   - Julliere (1975): TMR = 2*P1*P2 / (1 - P1*P2)
 *   - SHE: J_s = theta_SH * (hbar/2e) * J_c x sigma
 *
 * Knowledge coverage: L1 GMR/TMR/SHE definitions,
 *   L2 two-current model, L3 spin-resolved transport,
 *   L4 Mott model, Julliere formula, L7 MRAM/GMR sensors
 */

#include "spin_transport.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

/* =================================================================
 * L1/L2: Giant Magnetoresistance (GMR)
 * ================================================================ */

GMRStack gmr_stack_make_spin_valve(double t_fm, double t_nm,
    double rho_fm_up, double rho_fm_down, double rho_nm) {
    GMRStack stack;
    /* Simple spin valve: FM1 / NM / FM2 — 3 layers */
    stack.n_layers = 3;
    stack.layer_thickness = (double *)malloc(3 * sizeof(double));
    stack.magnetic = (int *)malloc(3 * sizeof(int));
    stack.rho = (SpinResistivity *)malloc(3 * sizeof(SpinResistivity));
    stack.magnetization_angle = (double *)malloc(3 * sizeof(double));

    /* FM1 */
    stack.layer_thickness[0] = t_fm;
    stack.magnetic[0] = 1;
    stack.rho[0].rho_up = rho_fm_up;
    stack.rho[0].rho_down = rho_fm_down;
    stack.rho[0].rho_star = 0.0;
    stack.magnetization_angle[0] = 0.0;  /* reference layer */

    /* NM spacer */
    stack.layer_thickness[1] = t_nm;
    stack.magnetic[1] = 0;
    stack.rho[1].rho_up = rho_nm;
    stack.rho[1].rho_down = rho_nm;
    stack.rho[1].rho_star = 0.0;
    stack.magnetization_angle[1] = 0.0;

    /* FM2 */
    stack.layer_thickness[2] = t_fm;
    stack.magnetic[2] = 1;
    stack.rho[2].rho_up = rho_fm_up;
    stack.rho[2].rho_down = rho_fm_down;
    stack.rho[2].rho_star = 0.0;
    stack.magnetization_angle[2] = 0.0;  /* parallel by default */

    return stack;
}

void gmr_stack_free(GMRStack *stack) {
    if (!stack) return;
    free(stack->layer_thickness);
    free(stack->magnetic);
    free(stack->rho);
    free(stack->magnetization_angle);
    stack->n_layers = 0;
}

double gmr_resistance(GMRStack *stack, int parallel) {
    /* For a spin valve (2 FM layers), set the second FM angle */
    if (stack->n_layers < 3) return 0.0;

    double saved_angle = stack->magnetization_angle[2];
    stack->magnetization_angle[2] = parallel ? 0.0 : M_PI;
    double R = gmr_multilayer_resistance(stack);
    stack->magnetization_angle[2] = saved_angle;
    return R;
}

double gmr_ratio_from_resistances(double Rp, double Rap) {
    /* GMR = (R_AP - R_P) / R_P */
    if (Rp < 1e-30) return 0.0;
    return (Rap - Rp) / Rp;
}

double gmr_angular_resistance(double Rp, double Rap, double theta) {
    /* R(theta) = R_P + (R_AP - R_P) * (1 - cos theta) / 2
     *
     * This angular dependence arises because spin-dependent scattering
     * depends on the cosine of the angle between magnetizations.
     */
    return Rp + (Rap - Rp) * 0.5 * (1.0 - cos(theta));
}

double gmr_multilayer_resistance(GMRStack *stack) {
    /* Series-resistor two-current model:
     *
     * Total resistance for spin-up and spin-down channels in parallel:
     *   1/R_total = 1/R_up + 1/R_down
     *
     * For layer k with magnetization at angle theta_k relative to
     * spin quantization axis:
     *   rho_up(k) = rho^0 + delta_rho * cos(theta_k)
     *   rho_down(k) = rho^0 - delta_rho * cos(theta_k)
     *
     * where rho^0 = (rho_up + rho_down)/2, delta_rho = (rho_up - rho_down)/2
     *
     * However, for a proper calculation we need to account for
     * spin mixing at interfaces. Here we use the simplified
     * Valet-Fert model for CIP-GMR.
     */

    double R_up_total = 0.0;
    double R_down_total = 0.0;

    for (int i = 0; i < stack->n_layers; i++) {
        double cos_theta = cos(stack->magnetization_angle[i]);
        double rho0, delta_rho;

        if (stack->magnetic[i]) {
            rho0 = 0.5 * (stack->rho[i].rho_up + stack->rho[i].rho_down);
            delta_rho = 0.5 * (stack->rho[i].rho_down - stack->rho[i].rho_up);
        } else {
            /* Nonmagnetic: no spin asymmetry */
            rho0 = stack->rho[i].rho_up;
            delta_rho = 0.0;
        }

        /* Spin-resolved resistivity: rho_s = rho0 +/- delta_rho * cos(theta) */
        double rho_up_eff   = rho0 + delta_rho * cos_theta;
        double rho_down_eff = rho0 - delta_rho * cos_theta;

        /* Resistivity clamped to positive values */
        if (rho_up_eff < 1e-30) rho_up_eff = 1e-30;
        if (rho_down_eff < 1e-30) rho_down_eff = 1e-30;

        R_up_total   += rho_up_eff * stack->layer_thickness[i];
        R_down_total += rho_down_eff * stack->layer_thickness[i];
    }

    /* Parallel channels: 1/R = 1/R_up + 1/R_down */
    if (R_up_total < 1e-30 || R_down_total < 1e-30) return 0.0;
    return (R_up_total * R_down_total) / (R_up_total + R_down_total);
}

/* =================================================================
 * L1/L2: Tunnel Magnetoresistance (TMR)
 * ================================================================ */

double tmr_julliere_ratio(double P1, double P2) {
    /* Julliere (1975) model:
     * TMR = (R_AP - R_P) / R_P = 2*P1*P2 / (1 - P1*P2)
     *
     * This assumes spin is conserved during tunneling and the
     * conductance for each spin channel is proportional to the
     * product of the densities of states at the Fermi level.
     *
     * For |P| < 1, the denominator is always positive.
     * For P1 = P2 = 0.6 (typical CoFeB), TMR ~ 1.125 (112.5%).
     */
    double denom = 1.0 - P1 * P2;
    if (fabs(denom) < 1e-30) return 0.0;
    return 2.0 * P1 * P2 / denom;
}

double tmr_angular(double P1, double P2, double theta) {
    /* Extension of Julliere model to arbitrary angle:
     * TMR(theta) = TMR_max * (1 - cos theta) / 2
     *
     * Equivalently: the conductance varies as
     * G(theta) = G_P + (G_AP - G_P) * (1 - cos theta) / 2
     */
    double tmr_max = tmr_julliere_ratio(P1, P2);
    return tmr_max * 0.5 * (1.0 - cos(theta));
}

double tmr_conductance(TunnelJunction *jt, int parallel) {
    /* Simmons model for tunnel conductance:
     * G = G0 * exp(-2 * kappa * d)
     *
     * where kappa = sqrt(2 * m_e * phi) / hbar,
     * d = barrier thickness, and phi = barrier height.
     *
     * For parallel/antiparallel, the effective barrier heights
     * differ due to spin-dependent density of states.
     */

    /* Electron mass [kg] */
    const double m_e = 9.1093837015e-31;

    /* Convert barrier height from eV to Joules */
    double phi_J = jt->barrier_height * E_CHARGE;

    /* kappa = sqrt(2*m_e*phi) / hbar */
    double kappa = sqrt(2.0 * m_e * phi_J) / HBAR;

    /* Tunneling decay factor */
    double decay = exp(-2.0 * kappa * jt->thickness);

    /* Base conductance */
    double G0 = jt->area / jt->RA_product;

    if (parallel) {
        /* Parallel: high conductance, effective barrier lowered */
        double P_eff = (jt->P1 + jt->P2) / (1.0 + jt->P1 * jt->P2);
        return G0 * decay * (1.0 + P_eff);
    } else {
        /* Antiparallel: low conductance */
        double P_eff = (jt->P1 - jt->P2) / (1.0 - jt->P1 * jt->P2);
        if (fabs(P_eff) > 1.0) P_eff = (P_eff > 0) ? 1.0 : -1.0;
        return G0 * decay * (1.0 - fabs(P_eff));
    }
}

double tmr_estimate_polarization(double tmr_measured) {
    /* Invert Julliere: TMR = 2*P^2 / (1-P^2)
     * -> TMR*(1-P^2) = 2*P^2
     * -> TMR = P^2*(2 + TMR)
     * -> P^2 = TMR / (TMR + 2)
     * -> P = sqrt(TMR / (TMR + 2))
     */
    if (tmr_measured < 0.0) return 0.0;
    double p_sq = tmr_measured / (tmr_measured + 2.0);
    if (p_sq > 1.0) p_sq = 1.0;
    return sqrt(p_sq);
}

/* =================================================================
 * L1/L2: Spin Hall Effect (SHE)
 * ================================================================ */

SpinHallMaterial she_material_make(double theta_SH, double sigma,
    double lambda_sf, Spin3 pol_dir) {
    SpinHallMaterial mat;
    mat.theta_SH = theta_SH;
    mat.sigma = sigma;
    mat.sigma_SH = theta_SH * sigma;
    mat.lambda_sf = lambda_sf;
    mat.spin_orientation = spin3_normalize(pol_dir);
    return mat;
}

Spin3 she_spin_current(SpinHallMaterial *mat, Spin3 Jc) {
    /* J_s^i = theta_SH * (hbar/(2e)) * eps^{ijk} * J_c^j * sigma^k
     *
     * This is the direct spin Hall effect: a charge current
     * generates a transverse spin current.
     *
     * The spin current flows perpendicular to both the charge current
     * and the spin polarization.
     */
    double prefactor = mat->theta_SH * HBAR / (2.0 * fabs(E_CHARGE));

    /* J_s = prefactor * (J_c x sigma), but sigma is spin_orientation */
    Spin3 cross = spin3_cross(Jc, mat->spin_orientation);
    return spin3_scale(prefactor, cross);
}

Spin3 she_inverse_spin_current(SpinHallMaterial *mat, Spin3 Js) {
    /* J_c^i = theta_SH * (2e/hbar) * eps^{ijk} * J_s^j * sigma^k
     *
     * Inverse spin Hall effect: a spin current generates
     * a transverse charge current (used for spin current detection).
     */
    double prefactor = mat->theta_SH * 2.0 * fabs(E_CHARGE) / HBAR;
    Spin3 cross = spin3_cross(Js, mat->spin_orientation);
    return spin3_scale(prefactor, cross);
}

double she_spin_accumulation(SpinHallMaterial *mat, double E, double x) {
    /* Spin accumulation at distance x from interface:
     *
     * mu_s(x) = mu_s(0) * exp(-x / lambda_sf)
     *
     * where mu_s(0) = theta_SH * lambda_sf * e * E
     * (spin chemical potential at the interface).
     *
     * This exponential decay is characteristic of spin diffusion.
     */
    if (x < 0.0) x = 0.0;
    if (mat->lambda_sf < 1e-30) return 0.0;

    double mu_s0 = mat->theta_SH * mat->lambda_sf * fabs(E_CHARGE) * E;
    /* Convert to eV */
    double mu_s0_eV = mu_s0 / fabs(E_CHARGE);
    return mu_s0_eV * exp(-x / mat->lambda_sf);
}

double she_spin_hall_magnetoresistance(double R0, double deltaR1, Spin3 m) {
    /* Spin Hall magnetoresistance (SMR) in HM/FM bilayers:
     *
     * R = R0 + deltaR1 * (1 - m_y^2)
     *
     * where m_y is the magnetization component along the
     * in-plane direction perpendicular to the current.
     *
     * The physics: the spin accumulation at the HM/FM interface
     * depends on the relative orientation of the spin polarization
     * and the FM magnetization.
     *
     * Reference: Nakayama et al., PRL 110, 206601 (2013)
     */
    return R0 + deltaR1 * (1.0 - m.y * m.y);
}

/* =================================================================
 * L2: Spin Current Tensor Operations
 * ================================================================ */

SpinCurrentTensor spin_current_make(double value, int spin_pol, int flow_dir) {
    SpinCurrentTensor J;
    memset(&J, 0, sizeof(SpinCurrentTensor));
    if (spin_pol >= 0 && spin_pol < 3 && flow_dir >= 0 && flow_dir < 3) {
        J.tensor[spin_pol][flow_dir] = value;
    }
    return J;
}

double spin_current_trace(SpinCurrentTensor *J) {
    /* Trace: sum_i J_s^{i,i}
     * This is the scalar part of the spin current.
     */
    double trace = 0.0;
    for (int i = 0; i < 3; i++) {
        trace += J->tensor[i][i];
    }
    return trace;
}

Spin3 spin_current_divergence(SpinCurrentTensor *J, double dx) {
    /* Approximate divergence for a uniform grid with spacing dx.
     *
     * In a real simulation, this would use J at neighboring cells.
     * Here we compute a simple finite-difference estimate:
     *
     * div J_s^{alpha} = dJ_s^{alpha,x}/dx + dJ_s^{alpha,y}/dy + dJ_s^{alpha,z}/dz
     *
     * For a single-cell estimate with zero boundary conditions,
     * this gives the spin torque density from spin current absorption.
     */
    Spin3 div;
    div.x = (J->tensor[0][0] + J->tensor[0][1] + J->tensor[0][2]) / dx;
    div.y = (J->tensor[1][0] + J->tensor[1][1] + J->tensor[1][2]) / dx;
    div.z = (J->tensor[2][0] + J->tensor[2][1] + J->tensor[2][2]) / dx;
    return div;
}
