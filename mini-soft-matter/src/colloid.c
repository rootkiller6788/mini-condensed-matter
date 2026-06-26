/**
 * @file colloid.c
 * @brief Colloidal physics: DLVO theory, Brownian motion, depletion forces,
 *        structure factors, and aggregation kinetics.
 *
 * Reference: Israelachvili (2011), Hunter (2001), Russel et al. (1989).
 *
 * Knowledge mapping:
 *   L1: SMColloidParticle, SMElectrolyte, SMDLVOParams data types
 *   L2: Brownian motion, Debye screening, depletion force
 *   L3: Poisson-Boltzmann equation solution (linearized/analytic limits)
 *   L4: DLVO total interaction, Stokes-Einstein, Asakura-Oosawa
 *   L5: Smoluchowski aggregation, structure factor S(q), g(r)
 *   L6: Hard-sphere system, charged colloids
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"
#include "softmatter_colloid.h"

/* ============================================================
 * Helper: Box-Muller Gaussian RNG
 * ============================================================ */

/**
 * Generate standard normal random variable from two uniform (0,1) variables.
 * Box-Muller transform: z = sqrt(-2*ln(u1)) * cos(2*pi*u2)
 */
static double box_muller(double u1, double u2)
{
    double r = sqrt(-2.0 * log(u1 > 1e-15 ? u1 : 1e-15));
    return r * cos(2.0 * SM_PI * u2);
}

/* ============================================================
 * L2 — Brownian Motion
 * ============================================================ */

double sm_brownian_msd(double D, double t, int d)
{
    /* <r^2(t)> = 2 * d * D * t
     * Reference: Einstein (1905), Ann. Phys. 17, 549 */
    if (D < 0.0 || t < 0.0) return 0.0;
    return 2.0 * (double)d * D * t;
}

double sm_brownian_step_1d(double D, double dt, double u1, double u2)
{
    /* Displacement in 1D: dx = sqrt(2*D*dt) * N(0,1)
     * Reference: Einstein (1905), Langevin (1908) */
    if (D < 0.0 || dt < 0.0) return 0.0;
    double sigma = sqrt(2.0 * D * dt);
    return sigma * box_muller(u1, u2);
}

SMVec3 sm_brownian_step_3d(double D, double dt, double u1, double u2,
                            double u3, double u4, double u5, double u6)
{
    /* 3D Brownian displacement with independent components. */
    SMVec3 dr;
    dr.x = sm_brownian_step_1d(D, dt, u1, u2);
    dr.y = sm_brownian_step_1d(D, dt, u3, u4);
    dr.z = sm_brownian_step_1d(D, dt, u5, u6);
    return dr;
}

void sm_brownian_update(SMBrownianState *state, double u1, double u2)
{
    /* Overdamped Langevin: r_{t+dt} = r_t + sqrt(2*D*dt) * xi
     * Reference: Ermak & McCammon (1978), J. Chem. Phys. 69, 1352 */
    if (!state || state->dt <= 0.0) return;
    double sigma = sqrt(2.0 * state->D_t * state->dt);
    double gauss = box_muller(u1, u2);
    /* For simplicity, update in 1D via this interface */
    state->position.x += sigma * gauss;
}

double sm_rotational_brownian_step(double D_r, double dt, double u1, double u2)
{
    /* Rotational diffusion: <delta_theta^2> = 2 * D_r * dt
     * Reference: Einstein (1906), Perrin (1934) */
    if (D_r < 0.0 || dt < 0.0) return 0.0;
    double sigma = sqrt(2.0 * D_r * dt);
    return sigma * box_muller(u1, u2);
}

/* ============================================================
 * L4 — Stokes Drag & Hydrodynamic Radius
 * ============================================================ */

double sm_stokes_drag(double viscosity, double radius)
{
    /* gamma = 6 * pi * eta * a (Stokes drag for no-slip sphere)
     * Reference: Stokes (1851), Trans. Camb. Phil. Soc. 9, 8 */
    if (viscosity < 0.0 || radius <= 0.0) return 0.0;
    return 6.0 * SM_PI * viscosity * radius;
}

double sm_hydrodynamic_radius(double D, double T, double viscosity)
{
    /* R_h = k_B T / (6 * pi * eta * D)
     * Inverse Stokes-Einstein relation.
     * Reference: Einstein (1905) */
    if (D <= 0.0 || T <= 0.0 || viscosity <= 0.0) return 0.0;
    return SM_KB * T / (6.0 * SM_PI * viscosity * D);
}

/* ============================================================
 * L2 — Debye Screening Length
 * ============================================================ */

double sm_debye_length(const SMElectrolyte *elec, double T)
{
    /* kappa^{-1} = sqrt(eps_0 * eps_r * k_B T / (2 * e^2 * z^2 * n_0))
     * Reference: Debye & Hückel (1923), Phys. Z. 24, 185 */
    if (!elec || T <= 0.0 || elec->ion_concentration <= 0.0) return 0.0;
    double z = (double)(elec->z > 0 ? elec->z : 1);
    double n0 = elec->ion_concentration;
    double eps = elec->permittivity * SM_EPS0;
    double denom = 2.0 * SM_EC * SM_EC * z * z * n0;
    if (denom <= 0.0) return 0.0;
    double kappa_sq = denom / (eps * SM_KB * T);
    if (kappa_sq <= 0.0) return 0.0;
    return 1.0 / sqrt(kappa_sq);
}

void sm_electrolyte_update(SMElectrolyte *elec, double T)
{
    if (!elec) return;
    elec->debye_length = sm_debye_length(elec, T);
}

/* ============================================================
 * L4 — van der Waals Interaction
 * ============================================================ */

double sm_vdw_sphere_sphere(const SMColloidParticle *p1,
                             const SMColloidParticle *p2, double h)
{
    /* V_vdw = -A/(6h) * (a1*a2)/(a1+a2)  (Derjaguin approximation, valid for h << a)
     * Full Hamaker expression:
     * V = -A/6 * [2*a1*a2/(r^2-(a1+a2)^2) + 2*a1*a2/(r^2-(a1-a2)^2)
     *            + ln((r^2-(a1+a2)^2)/(r^2-(a1-a2)^2))]
     * where r = a1 + a2 + h is the center-to-center distance.
     * Reference: Hamaker (1937), Physica 4, 1058 */
    if (!p1 || !p2 || h < 0.0) return 0.0;
    double a1 = p1->radius;
    double a2 = p2->radius;
    if (a1 <= 0.0 || a2 <= 0.0) return 0.0;
    double r = a1 + a2 + h;
    double r2 = r * r;
    double A = (p1->hamaker + p2->hamaker) * 0.5;
    double term1 = 2.0 * a1 * a2 / (r2 - (a1 + a2) * (a1 + a2));
    double term2 = 2.0 * a1 * a2 / (r2 - (a1 - a2) * (a1 - a2));
    double denom_arg = (r2 - (a1 + a2) * (a1 + a2))
                     / (r2 - (a1 - a2) * (a1 - a2));
    if (denom_arg <= 0.0) return 0.0;
    double term3 = log(denom_arg);
    return -A / 6.0 * (term1 + term2 + term3);
}

double sm_vdw_sphere_plane(const SMColloidParticle *p, double h)
{
    /* V = -A * a / (6 * h) for sphere near flat surface.
     * Reference: Israelachvili (2011) §11.1 */
    if (!p || h <= 0.0 || p->radius <= 0.0) return 0.0;
    return -p->hamaker * p->radius / (6.0 * h);
}

double sm_vdw_retarded_sphere_plane(const SMColloidParticle *p, double h)
{
    /* Retarded van der Waals (electromagnetic retardation, h > ~10 nm).
     * V_ret ≈ -A * a / (6h) * (1/(1 + 14h/lambda)) where lambda ~ 100 nm.
     * Simplified: V_ret ~ -A * a / (h^2) * const for large h.
     * Reference: Casimir & Polder (1948), Gregory (1981) */
    if (!p || h <= 0.0 || p->radius <= 0.0) return 0.0;
    double lambda = 1.0e-7; /* retardation wavelength ~100 nm */
    double correction = 1.0 / (1.0 + 14.0 * h / lambda);
    return -p->hamaker * p->radius / (6.0 * h) * correction;
}

/* ============================================================
 * L4 — Electrostatic Double Layer Interaction
 * ============================================================ */

double sm_edl_sphere_sphere(const SMColloidParticle *p1,
                             const SMColloidParticle *p2,
                             const SMElectrolyte *elec, double h, double T)
{
    /* EDL interaction: Linear Superposition Approximation (LSA).
     * V_edl = 4*pi*eps_r*eps_0*a*psi_0^2 * ln(1 + exp(-kappa*h))
     * for symmetric electrolyte and moderate potentials.
     * More exact (Derjaguin for thin double layers, kappa*a >> 1):
     * V_edl = 2*pi*eps*a*(psi_0^2)*ln(1 + exp(-kappa*h))
     * for a1 = a2 = a.
     * Reference: Bell, Levine, McCartney (1970), J. Colloid Interface Sci. 33, 335 */
    if (!p1 || !p2 || !elec || h < 0.0) return 0.0;
    double kappa_inv = elec->debye_length;
    if (kappa_inv <= 0.0) {
        sm_electrolyte_update((SMElectrolyte *)elec, T);
        kappa_inv = elec->debye_length;
    }
    if (kappa_inv <= 0.0) return 0.0;
    double kappa = 1.0 / kappa_inv;
    double eps = elec->permittivity * SM_EPS0;
    double a_eff = (p1->radius * p2->radius) / (p1->radius + p2->radius);
    double psi_avg = sqrt(p1->surface_potential * p2->surface_potential);
    if (psi_avg < 0.0) psi_avg = -psi_avg;

    double arg = exp(-kappa * h);
    if (arg >= 1.0) arg = 1.0 - 1e-15;
    return 4.0 * SM_PI * eps * a_eff * psi_avg * psi_avg * log(1.0 + arg);
}

double sm_edl_constant_charge(const SMColloidParticle *p1,
                               const SMColloidParticle *p2,
                               const SMElectrolyte *elec, double h, double T)
{
    /* Constant surface charge boundary condition.
     * V_edl^cc = -2*pi*eps*a*psi_0^2 * ln(1 - exp(-2*kappa*h))
     * (approximate, for large kappa*a)
     * Reference: Wiese & Healy (1970), Trans. Faraday Soc. 66, 490 */
    (void)T; /* temperature used for consistency with API */
    if (!p1 || !p2 || !elec || h <= 0.0) return 0.0;
    double kappa = (elec->debye_length > 0.0) ? (1.0 / elec->debye_length) : 0.0;
    if (kappa <= 0.0) return 0.0;
    double eps = elec->permittivity * SM_EPS0;
    double a = (p1->radius * p2->radius) / (p1->radius + p2->radius);
    double psi_0 = sqrt(p1->surface_potential * p2->surface_potential);
    if (psi_0 < 0.0) psi_0 = -psi_0;

    double arg = exp(-2.0 * kappa * h);
    return 2.0 * SM_PI * eps * a * psi_0 * psi_0 * log(1.0 - arg);
}

double sm_edl_constant_potential(const SMColloidParticle *p1,
                                  const SMColloidParticle *p2,
                                  const SMElectrolyte *elec, double h, double T)
{
    /* Constant surface potential.
     * Similar to LSA but with different prefactor for large potentials.
     * Reference: Hogg, Healy & Fuerstenau (1966), Trans. Faraday Soc. 62, 1638 */
    (void)T; /* temperature used for consistency with API */
    if (!p1 || !p2 || !elec || h <= 0.0) return 0.0;
    double kappa = (elec->debye_length > 0.0) ? (1.0 / elec->debye_length) : 0.0;
    if (kappa <= 0.0) return 0.0;
    double eps = elec->permittivity * SM_EPS0;
    double a = (p1->radius * p2->radius) / (p1->radius + p2->radius);
    double psi1 = p1->surface_potential, psi2 = p2->surface_potential;

    /* HHF approximation */
    double factor = SM_PI * eps * a;
    double term1 = 2.0 * psi1 * psi2 * log((1.0 + exp(-kappa * h))
                                         / (1.0 - exp(-kappa * h)));
    double term2 = (psi1 * psi1 + psi2 * psi2) * log(1.0 - exp(-2.0 * kappa * h));
    return factor * (term1 - term2);
}

/* ============================================================
 * L4 — DLVO Total Interaction
 * ============================================================ */

SMColloidInteraction sm_dlvo_total(const SMDLVOParams *params, double h)
{
    /* V_DLVO = V_vdw + V_edl
     * Reference: Derjaguin & Landau (1941), Verwey & Overbeek (1948) */
    SMColloidInteraction inter = {0};
    if (!params) return inter;

    inter.V_vdw = sm_vdw_sphere_sphere(&params->p1, &params->p2, h);
    inter.V_edl = sm_edl_sphere_sphere(&params->p1, &params->p2,
                                        &params->elec, h, params->T);
    inter.V_total = inter.V_vdw + inter.V_edl;
    return inter;
}

int sm_dlvo_secondary_minimum(const SMDLVOParams *params,
                               double *h_min, double *V_min)
{
    /* Find secondary minimum by scanning h from Debye length to large separations.
     * Secondary minimum exists when electrostatic repulsion creates a shallow well
     * at separations larger than the primary minimum.
     *
     * Returns: 1 if secondary minimum found, 0 otherwise. */
    if (!params) return 0;
    double kappa_inv = params->elec.debye_length;
    if (kappa_inv <= 0.0) kappa_inv = sm_debye_length(&params->elec, params->T);
    if (kappa_inv <= 0.0) return 0;

    double h_start = 2.0 * kappa_inv;
    double h_end = 10.0 * kappa_inv;
    int n = 200;
    double dh = (h_end - h_start) / (double)n;
    double h_best = h_start, V_best = 0.0;
    int found = 0;

    double V_prev = sm_dlvo_total(params, h_start).V_total;
    int descending = 1;

    for (int i = 1; i <= n; i++) {
        double h_i = h_start + (double)i * dh;
        double V_i = sm_dlvo_total(params, h_i).V_total;
        if (descending && V_i > V_prev) {
            /* Found a minimum */
            if (V_best > V_prev) {
                V_best = V_prev;
                h_best = h_i - dh * 0.5;
            } else if (!found) {
                V_best = V_prev;
                h_best = h_i - dh * 0.5;
            }
            found = 1;
            descending = 0;
        } else if (V_i < V_prev) {
            descending = 1;
        }
        V_prev = V_i;
    }

    if (found && h_min) *h_min = h_best;
    if (found && V_min) *V_min = V_best;
    return found;
}

double sm_dlvo_energy_barrier(const SMDLVOParams *params)
{
    /* Find the energy barrier by scanning from contact to moderate separation.
     * The barrier is the maximum V_DLVO between the primary and secondary minima. */
    if (!params) return 0.0;
    double kappa_inv = params->elec.debye_length;
    if (kappa_inv <= 0.0) kappa_inv = sm_debye_length(&params->elec, params->T);
    if (kappa_inv <= 0.0) return 0.0;

    double h_min = 1e-10; /* 0.1 nm, near-contact */
    double h_max = 4.0 * kappa_inv;
    int n = 500;
    double dh = (h_max - h_min) / (double)n;
    double V_barrier = -1e100;
    double V_contact = sm_dlvo_total(params, 1e-10).V_total;

    for (int i = 0; i <= n; i++) {
        double h_i = h_min + (double)i * dh;
        double V_i = sm_dlvo_total(params, h_i).V_total;
        if (V_i > V_barrier) V_barrier = V_i;
    }
    /* Return barrier height above contact energy */
    return V_barrier - V_contact;
}

/* ============================================================
 * L2 — Depletion Interaction (Asakura-Oosawa)
 * ============================================================ */

double sm_depletion_overlap_volume(double r_big, double r_small, double h)
{
    /* Overlap volume of excluded-volume shells for two large spheres
     * in a solution of small depletants.
     * When h > 2*r_small: V_overlap = 0
     * When 0 <= h <= 2*r_small:
     * V_overlap = (pi/6) * (2*r_small - h)^2 * (3*r_big + 2*r_small + h/2)
     * (exact for geometric overlap of two spherical shells)
     * Simplified for r_small << r_big:
     * V_overlap ≈ pi*(2*r_s - h)^2*(3*r_b + r_s)/12
     * Reference: Asakura & Oosawa (1958), J. Polym. Sci. 33, 183 */
    if (h >= 2.0 * r_small) return 0.0;
    if (h < 0.0) h = 0.0;
    double d = 2.0 * r_small - h;
    /* Full formula */
    double R = r_big + r_small;
    double term1 = d * d;
    double term2 = 3.0 * R + r_small;
    double term3 = h / 2.0;
    return SM_PI / 6.0 * term1 * (term2 + term3);
}

double sm_depletion_energy(const SMDepletionParams *params, double h)
{
    /* V_dep = -P * V_overlap = -n_depl * k_B T * V_overlap
     * Reference: Asakura & Oosawa (1954, 1958) */
    if (!params) return 0.0;
    if (h > 2.0 * params->radius_small) return 0.0;
    double V_ov = sm_depletion_overlap_volume(params->radius_big,
                                               params->radius_small, h);
    double P = params->n_depl * SM_KB * params->T;
    return -P * V_ov;
}

double sm_depletion_contact_energy(const SMDepletionParams *params)
{
    /* Depletion energy at contact (h = 0).
     * V_dep(0) = -n * k_B T * (pi/6) * 8*r_s^2 * (3*r_b + 3.5*r_s)
     * (for h = 0 in the overlap volume formula) */
    return sm_depletion_energy(params, 0.0);
}

/* ============================================================
 * L5 — Smoluchowski Aggregation Kinetics
 * ============================================================ */

double sm_smoluchowski_rate_fast(double T, double eta)
{
    /* Fast (diffusion-limited) aggregation rate constant.
     * k_fast = 8 * k_B T / (3 * eta)
     * Reference: von Smoluchowski (1917), Z. Phys. Chem. 92, 129 */
    if (T <= 0.0 || eta <= 0.0) return 0.0;
    return 8.0 * SM_KB * T / (3.0 * eta);
}

double sm_stability_ratio(const SMDLVOParams *params, double barrier)
{
    /* Stability ratio W = k_fast / k_slow.
     * Approximate Fuchs formula:
     * W ≈ (1/(2*kappa*a)) * exp(V_barrier / (k_B T))
     * Reference: Fuchs (1934), Z. Phys. 89, 736 */
    if (!params || barrier < 0.0) return 1.0;
    double kappa_inv = params->elec.debye_length;
    if (kappa_inv <= 0.0) kappa_inv = sm_debye_length(&params->elec, params->T);
    if (kappa_inv <= 0.0) return 1.0;
    double a_eff = (params->p1.radius * params->p2.radius)
                 / (params->p1.radius + params->p2.radius);
    double kappa_a = a_eff / kappa_inv;
    if (kappa_a <= 0.0) return 1.0;
    return exp(barrier / (SM_KB * params->T)) / (2.0 * kappa_a);
}

double sm_singlet_concentration(double n_0, double t, double t_half)
{
    /* n_1(t) = n_0 / (1 + t/t_half)
     * Smoluchowski decay of singlet concentration in fast aggregation. */
    if (n_0 < 0.0 || t < 0.0 || t_half <= 0.0) return 0.0;
    return n_0 / (1.0 + t / t_half);
}

SMAggregationKinetics sm_aggregation_kinetics(const SMDLVOParams *params,
                                                double n_0, double eta)
{
    /* Compute aggregation kinetics from DLVO parameters. */
    SMAggregationKinetics kin = {0};
    if (!params || n_0 <= 0.0 || eta <= 0.0) return kin;

    kin.k_fast = sm_smoluchowski_rate_fast(params->T, eta);
    double barrier = sm_dlvo_energy_barrier(params);
    kin.W = sm_stability_ratio(params, barrier);
    if (kin.W > 0.0)
        kin.k_slow = kin.k_fast / kin.W;
    else
        kin.k_slow = kin.k_fast;
    kin.t_half = 3.0 * eta / (4.0 * SM_KB * params->T * n_0);
    return kin;
}

/* ============================================================
 * L5 — Structure Factor S(q) and Form Factor P(q)
 * ============================================================ */

double sm_sphere_form_factor(double q, double a)
{
    /* Form factor of a uniform sphere.
     * P(q) = [3 * (sin(qa) - qa * cos(qa)) / (qa)^3]^2
     * Reference: Rayleigh (1911), Guinier (1939) */
    if (q <= 0.0 || a <= 0.0) return 1.0;
    double qa = q * a;
    if (qa < 1e-6) return 1.0; /* Guinier limit */
    double sin_qa = sin(qa);
    double cos_qa = cos(qa);
    double f = 3.0 * (sin_qa - qa * cos_qa) / (qa * qa * qa);
    return f * f;
}

double sm_hard_sphere_structure_factor(double q, double a, double phi)
{
    /* Percus-Yevick structure factor for hard spheres.
     * S(q) = 1 / (1 - n * c(q))
     * where c(q) is the direct correlation function in Fourier space.
     * Reference: Wertheim (1963), Thiele (1963), Ashcroft-Lekner (1966) */
    if (q <= 0.0 || a <= 0.0 || phi < 0.0 || phi >= 0.74) return 1.0;

    if (phi < 1e-10) return 1.0; /* dilute limit */

    double sigma = 2.0 * a; /* diameter */
    double qs = q * sigma;
    if (qs < 1e-8) qs = 1e-8;

    /* Percus-Yevick structure factor via Ashcroft-Lekner analytic form.
     * Reference: Ashcroft & Lekner (1966), Phys. Rev. 145, 83 */
    double sin_qs = sin(qs), cos_qs = cos(qs);
    double eta = phi;

    double c1 = (1.0 + 2.0 * eta) * (1.0 + 2.0 * eta) / ((1.0 - eta) * (1.0 - eta) * (1.0 - eta) * (1.0 - eta));
    double c2 = -(1.0 + eta / 2.0) * (1.0 + eta / 2.0) * 6.0 * eta
               / ((1.0 - eta) * (1.0 - eta) * (1.0 - eta) * (1.0 - eta));

    double G = (c1 * (sin_qs - qs * cos_qs) / (qs * qs)
              + c2 * (2.0 * qs * sin_qs - (qs * qs - 2.0) * cos_qs - 2.0) / (qs * qs * qs)
              + 0.5 * eta * c1 * (-qs * qs * qs * cos_qs
                  + 4.0 * (3.0 * qs * qs - 6.0) * cos_qs
                  + 4.0 * (qs * qs * qs - 6.0 * qs) * sin_qs + 24.0)
                  / (qs * qs * qs * qs * qs));
    G *= -24.0 * eta / (qs * qs * qs);

    return 1.0 / (1.0 - G);
}

double sm_hard_sphere_g_contact(double phi)
{
    /* Carnahan-Starling equation of state → contact value of g(r).
     * g(sigma^+) = (1 - phi/2) / (1 - phi)^3
     * Reference: Carnahan & Starling (1969), J. Chem. Phys. 51, 635 */
    if (phi < 0.0 || phi >= 0.74) return 0.0;
    return (1.0 - phi / 2.0) / ((1.0 - phi) * (1.0 - phi) * (1.0 - phi));
}

double sm_hard_sphere_osmotic_pressure(double phi, double n, double T)
{
    /* Carnahan-Starling osmotic pressure.
     * Z = PV/(N k_B T) = (1 + phi + phi^2 - phi^3) / (1 - phi)^3
     * Pi = n * k_B * T * Z
     * Reference: Carnahan & Starling (1969) */
    if (phi >= 0.74 || phi < 0.0) return 0.0;
    double Z = (1.0 + phi + phi * phi - phi * phi * phi)
             / ((1.0 - phi) * (1.0 - phi) * (1.0 - phi));
    return n * SM_KB * T * Z;
}

SMPairCorrelation *sm_hard_sphere_pair_correlation(double a, double phi,
                                                    int n_bins, double r_max)
{
    /* Compute hard-sphere pair correlation function g(r) using
     * analytic PY solution (Wertheim-Thiele).
     * For r < sigma: g(r) = 0 (hard core)
     * For r >= sigma: PY g(r) from Wertheim (1963).
     * Simplified: use contact theorem + exponential decay approximation. */
    if (n_bins <= 0 || r_max <= 0.0 || a <= 0.0) return NULL;
    SMPairCorrelation *g = (SMPairCorrelation *)malloc(sizeof(SMPairCorrelation));
    if (!g) return NULL;
    g->n_r = n_bins;
    g->dr = r_max / (double)n_bins;
    g->r = (double *)malloc((size_t)n_bins * sizeof(double));
    g->g = (double *)malloc((size_t)n_bins * sizeof(double));
    if (!g->r || !g->g) {
        free(g->r); free(g->g); free(g); return NULL;
    }

    double sigma = 2.0 * a;
    double g_contact = sm_hard_sphere_g_contact(phi);
    double kappa_D = sqrt(24.0 * phi * g_contact / (sigma * sigma));

    for (int i = 0; i < n_bins; i++) {
        double r = (0.5 + (double)i) * g->dr;
        g->r[i] = r;
        if (r < sigma) {
            g->g[i] = 0.0;
        } else {
            /* Damped oscillatory approximation */
            double dr = r - sigma;
            g->g[i] = 1.0 + (g_contact - 1.0) * exp(-kappa_D * dr)
                          * cos(2.0 * SM_PI * dr / sigma);
            if (g->g[i] < 0.0) g->g[i] = 0.0;
        }
    }
    return g;
}

SMStructureFactor *sm_structure_factor_compute(double a, double phi,
                                                double q_min, double q_max,
                                                int n_q)
{
    /* Compute S(q) at multiple q-points using Percus-Yevick. */
    if (n_q <= 0 || q_min <= 0.0 || q_max <= q_min) return NULL;
    SMStructureFactor *sf = (SMStructureFactor *)malloc(sizeof(SMStructureFactor));
    if (!sf) return NULL;
    sf->n_q = n_q;
    sf->q = (double *)malloc((size_t)n_q * sizeof(double));
    sf->S = (double *)malloc((size_t)n_q * sizeof(double));
    if (!sf->q || !sf->S) {
        free(sf->q); free(sf->S); free(sf); return NULL;
    }

    double dq = (q_max - q_min) / (double)(n_q - 1);
    for (int i = 0; i < n_q; i++) {
        sf->q[i] = q_min + (double)i * dq;
        sf->S[i] = sm_hard_sphere_structure_factor(sf->q[i], a, phi);
    }
    /* S(0) from compressibility: k_B T * (d n / d Pi) */
    /* For hard spheres: S(0) = (1-phi)^4 / (1 + 4*phi + 4*phi^2 - 4*phi^3 + phi^4) */
    double phi2 = phi * phi;
    double phi3 = phi2 * phi;
    double phi4 = phi3 * phi;
    sf->S_0 = (1.0 - phi) * (1.0 - phi) * (1.0 - phi) * (1.0 - phi)
            / (1.0 + 4.0*phi + 4.0*phi2 - 4.0*phi3 + phi4);
    return sf;
}
