/**
 * @file gel.c
 * @brief Gelation physics: Flory-Stockmayer theory, percolation,
 *        rubber elasticity, viscoelasticity, and gel swelling.
 *
 * Reference: Flory (1953), de Gennes (1979), Stauffer & Aharony (1994),
 *            Rubinstein & Colby (2003).
 *
 * Knowledge mapping:
 *   L1: SMCrosslink, SMPolymerNetwork, SMSwellingEquilibrium types
 *   L2: Sol-gel transition, rubber elasticity (affine/phantom), swelling
 *   L3: Graph theory concepts in percolation
 *   L4: Flory-Stockmayer gelation, Flory-Rehner swelling theory
 *   L5: Viscoelasticity (Maxwell, Kelvin-Voigt, SLS), percolation scaling
 *   L6: Microrheology (GSER), WLF superposition
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"
#include "softmatter_gel.h"

/* ============================================================
 * L2 — Rubber Elasticity
 * ============================================================ */

double sm_affine_modulus(double nu_c, double T)
{
    /* G_affine = nu_c * k_B * T
     * Affine network model: crosslinks move affinely with macroscopic
     * deformation. Valid for networks with high crosslink density.
     * Reference: Flory (1953), Treloar (1975) */
    if (nu_c < 0.0 || T <= 0.0) return 0.0;
    return nu_c * SM_KB * T;
}

double sm_phantom_modulus(double nu_c, int f, double T)
{
    /* G_phantom = (1 - 2/f) * nu_c * k_B * T
     * Phantom network model: crosslinks can fluctuate.
     * Correction factor (1-2/f) accounts for fluctuation degree of freedom.
     * For tetrafunctional crosslinks (f=4): G = (1/2) * nu_c * k_B * T
     * Reference: James & Guth (1947), J. Chem. Phys. 15, 669 */
    if (f < 3 || nu_c < 0.0 || T <= 0.0) return 0.0;
    return (1.0 - 2.0 / (double)f) * nu_c * SM_KB * T;
}

double sm_mooney_rivlin_stress(double lambda, double C1, double C2)
{
    /* Mooney-Rivlin constitutive equation for uniaxial extension.
     * sigma_eng = 2*(C1 + C2/lambda)*(lambda - 1/lambda^2)
     * where lambda = L/L_0 is the extension ratio.
     * sigma_eng = force / original cross-sectional area.
     * Reference: Mooney (1940), J. Appl. Phys. 11, 582;
     *            Rivlin (1948), Phil. Trans. R. Soc. A 240, 459 */
    if (lambda <= 0.0) return 0.0;
    double factor = lambda - 1.0 / (lambda * lambda);
    return 2.0 * (C1 + C2 / lambda) * factor;
}

double sm_neo_hookean_stress(double lambda, double G)
{
    /* Neo-Hookean model (C2 = 0 limit of Mooney-Rivlin).
     * sigma_eng = G * (lambda - 1/lambda^2)
     * where G = 2*C1 is the shear modulus.
     * Reference: Treloar (1944), Trans. Faraday Soc. 40, 59 */
    if (lambda <= 0.0) return 0.0;
    return G * (lambda - 1.0 / (lambda * lambda));
}

/* ============================================================
 * L4 — Flory-Stockmayer Gelation Theory
 * ============================================================ */

double sm_flory_stockmayer_gel_point(int f)
{
    /* Gel point for f-functional polycondensation.
     * p_c = 1 / (f - 1)
     * This is the critical extent of reaction at which an infinite
     * (gel) cluster first appears.
     * Reference: Flory (1941), J. Am. Chem. Soc. 63, 3083;
     *            Stockmayer (1943), J. Chem. Phys. 11, 45 */
    if (f < 3) return 2.0; /* no gelation possible for f < 3, p_c > 1 */
    return 1.0 / ((double)f - 1.0);
}

/**
 * Extinction probability phi*: smallest root of
 * phi* = (1 - p + p * phi*)^{f-1}
 *
 * Solved by fixed-point iteration.
 */
static double extinction_probability(double p, int f)
{
    if (p <= 0.0) return 1.0;
    if (p >= 1.0) return 0.0;
    double phi = 0.5; /* initial guess */
    for (int iter = 0; iter < 200; iter++) {
        double phi_new = pow(1.0 - p + p * phi, (double)(f - 1));
        if (phi_new < 1e-15) phi_new = 0.0;
        if (fabs(phi_new - phi) < 1e-12) return phi_new;
        phi = 0.5 * (phi + phi_new); /* under-relaxation */
    }
    return phi;
}

double sm_gel_fraction(double p, int f)
{
    /* Gel fraction P_gel = fraction of monomers belonging to the gel.
     * P_gel = 1 - (1-p+p*phi*)^f
     * where phi* is the extinction probability.
     * For p < p_c: P_gel = 0.
     * Reference: Flory (1953) §IX, Stockmayer (1943) */
    if (f < 3 || p <= 0.0) return 0.0;
    double p_c = sm_flory_stockmayer_gel_point(f);
    if (p <= p_c) return 0.0;
    if (p >= 1.0) return 1.0;

    double phi_star = extinction_probability(p, f);
    double frac = 1.0 - pow(1.0 - p + p * phi_star, (double)f);
    if (frac < 0.0) frac = 0.0;
    if (frac > 1.0) frac = 1.0;
    return frac;
}

double sm_weight_average_MW(double p, double p_c, double m0)
{
    /* Near gel point (p < p_c), the weight-average molecular weight diverges:
     * M_w = m0 * (1 + p) / (1 - (f-1)*p) for f-functional condensation.
     * Near p_c = 1/(f-1): M_w ~ m0 * const / (p_c - p)
     * Reference: Flory (1953) §IX */
    if (p >= p_c || p_c <= 0.0) return 0.0;
    double f = 1.0 / p_c + 1.0; /* recover f from p_c */
    double denom = 1.0 - (f - 1.0) * p;
    if (denom <= 0.0) return DBL_MAX;
    return m0 * (1.0 + p) / denom;
}

SMFloryStockmayer sm_flory_stockmayer_compute(int f, double p)
{
    SMFloryStockmayer fs = {0};
    fs.f = f;
    fs.p = p;
    fs.p_c = sm_flory_stockmayer_gel_point(f);
    fs.P_gel = sm_gel_fraction(p, f);
    double m0 = 1.0; /* monomer unit */
    if (p < fs.p_c) {
        fs.M_w = sm_weight_average_MW(p, fs.p_c, m0);
        fs.M_n = m0 / (1.0 - (double)f * p / 2.0); /* number-average */
    } else {
        fs.M_w = DBL_MAX;
        fs.M_n = DBL_MAX;
    }
    return fs;
}

/* ============================================================
 * L5 — Percolation Theory
 * ============================================================ */

double sm_percolation_threshold(int lattice_type)
{
    /* Percolation thresholds for standard lattices.
     * Values from extensive Monte Carlo studies.
     * Reference: Stauffer & Aharony (1994), §2.2 */
    switch (lattice_type) {
        case 0: return 0.592746;  /* square (site) */
        case 1: return 0.5;       /* triangular (site), exact */
        case 2: return 0.697043;  /* honeycomb (site) */
        case 3: return 0.311608;  /* simple cubic (site) */
        case 4: return 0.180;     /* BCC (site) */
        case 5: return 0.119;     /* FCC (site) */
        default: return 0.5;
    }
}

double sm_percolation_exponent(int index)
{
    /* Universal critical exponents for 3D percolation.
     * Reference: Stauffer & Aharony (1994), Table 2.1;
     *            Ballesteros et al. (1999), J. Phys. A 32, 1 */
    switch (index) {
        case 0: return 0.418;  /* beta (order parameter) */
        case 1: return 1.80;   /* gamma (susceptibility) */
        case 2: return 0.876;  /* nu (correlation length) */
        case 3: return 2.189;  /* tau (cluster size distribution) */
        default: return 0.0;
    }
}

double sm_percolation_order_parameter(double p, double p_c, double A, double beta)
{
    /* P_inf = A * (p - p_c)^beta for p > p_c.
     * P_inf = 0 for p <= p_c.
     * A is a non-universal amplitude. */
    if (p <= p_c) return 0.0;
    return A * pow(p - p_c, beta);
}

double sm_percolation_mean_cluster_size(double p, double p_c, double B, double gamma)
{
    /* S = B * (p_c - p)^{-gamma} for p < p_c.
     * Diverges as p → p_c from below. */
    if (p >= p_c) return DBL_MAX;
    if (p_c - p < 1e-15) return DBL_MAX;
    return B * pow(p_c - p, -gamma);
}

double sm_percolation_correlation_length(double p, double p_c,
                                          double xi_0, double nu)
{
    /* xi = xi_0 * |p - p_c|^{-nu}
     * Diverges at p = p_c. */
    double dp = fabs(p - p_c);
    if (dp < 1e-15) return DBL_MAX;
    return xi_0 * pow(dp, -nu);
}

double sm_percolation_cluster_distribution(int s, double tau, double s_max)
{
    /* n_s = s^{-tau} * exp(-s/s_max) for large s.
     * This is the scaling form where s_max ~ |p-p_c|^{-1/sigma}.
     * For finite systems, exponential cutoff at s_max.
     * Reference: Stauffer & Aharony (1994) §2.4 */
    if (s < 1) return 0.0;
    double n_s = pow((double)s, -tau);
    if (s_max > 0.0 && s_max < 1e308) {
        n_s *= exp(-(double)s / s_max);
    }
    return n_s;
}

/* ============================================================
 * L2 — Swelling Equilibrium (Flory-Rehner)
 * ============================================================ */

double sm_flory_rehner_equilibrium(double phi_guess, double chi,
                                    double nu_c_dry, double v_solvent,
                                    double phi_0, double tol)
{
    /* Flory-Rehner equation for gel swelling equilibrium:
     * ln(1-phi) + phi + chi*phi^2
     *   + nu_c_dry * v_solvent * (phi/phi_0)^{1/3} * (phi_0/phi)^{2/3}
     *   - nu_c_dry * v_solvent * phi / (2*phi_0) = 0
     *
     * More standard form:
     * ln(1-phi) + phi + chi*phi^2 + nu_c*v1*(phi^{1/3}*phi_0^{2/3} - phi/2) = 0
     *
     * Solved by Newton-Raphson for phi.
     * Reference: Flory & Rehner (1943), J. Chem. Phys. 11, 521 */
    if (phi_guess <= 0.0 || phi_guess >= 1.0 || nu_c_dry < 0.0) return 0.0;
    if (tol <= 0.0) tol = 1e-8;

    double phi = phi_guess;
    if (phi > 0.99) phi = 0.5;

    for (int iter = 0; iter < 100; iter++) {
        /* f(phi) = ln(1-phi) + phi + chi*phi^2
         *         + nu_c*v1*(phi^{1/3}*phi_0^{2/3} - phi/2*phi_0^(-1))
         *
         * Actually:
         * f(phi) = ln(1-phi) + phi + chi*phi^2
         *         + nu_c_dry * v_solvent * (phi/phi_0)^{1/3} * phi_0^{2/3}
         *         - nu_c_dry * v_solvent * phi / (2*phi_0)
         *
         * Let's use: f = ln(1-phi) + phi + chi*phi^2
         *              + nu_c*v1 * (phi^{1/3}*phi_0^{2/3} - phi/2)
         * where nu_c is per swollen volume, not dry.
         * Better to use the common form where nu_c is per dry volume
         * and phi_0 = 1: */
        double ln_term = (phi < 0.999) ? log(1.0 - phi) : -7.0;
        double f_val = ln_term + phi + chi * phi * phi
                     + nu_c_dry * v_solvent * (pow(phi, 1.0/3.0)
                         * pow(phi_0, 2.0/3.0) - phi / 2.0);
        /* f'(phi) = -1/(1-phi) + 1 + 2*chi*phi
         *          + nu_c*v1*(1/3*phi^{-2/3}*phi_0^{2/3} - 1/2) */
        double df = -1.0/(1.0 - phi) + 1.0 + 2.0 * chi * phi
                  + nu_c_dry * v_solvent * ((1.0/3.0) * pow(phi, -2.0/3.0)
                      * pow(phi_0, 2.0/3.0) - 0.5);

        if (fabs(df) < 1e-15) break;
        double dphi = -f_val / df;
        /* Limit step size */
        if (dphi > 0.5) dphi = 0.5;
        if (dphi < -0.5) dphi = -0.5;

        phi += dphi;
        if (phi <= 0.0) phi = 1e-6;
        if (phi >= 1.0) phi = 0.999;

        if (fabs(dphi) < tol) break;
    }
    return phi;
}

double sm_swelling_ratio(double phi)
{
    /* Swelling ratio Q = V_swollen / V_dry = 1/phi. */
    if (phi <= 0.0 || phi >= 1.0) return 0.0;
    return 1.0 / phi;
}

SMSwellingEquilibrium sm_swelling_equilibrium_compute(double chi,
    double nu_c_dry, double v_solvent, double phi_0, double T)
{
    SMSwellingEquilibrium eq = {0};
    if (chi >= 1.0 || nu_c_dry <= 0.0) return eq;

    eq.chi = chi;
    double phi_guess = (phi_0 > 0.0) ? phi_0 : 0.1;
    eq.phi_eq = sm_flory_rehner_equilibrium(phi_guess, chi, nu_c_dry,
                                              v_solvent, phi_0, 1e-8);
    eq.Q = sm_swelling_ratio(eq.phi_eq);

    /* Mixing osmotic pressure: Pi_mix = -(k_B T / v_solvent)*[ln(1-phi)+phi+chi*phi^2] */
    double phi = eq.phi_eq;
    if (phi > 0.0 && phi < 1.0) {
        eq.Pi_mix = -SM_KB * T / v_solvent
                   * (log(1.0 - phi) + phi + chi * phi * phi);
        /* Elastic osmotic pressure: Pi_el = nu_c * k_B T * (phi^{1/3}*phi_0^{2/3} - phi/2) */
        double phi_pow = pow(phi, 1.0/3.0) * pow(phi_0, 2.0/3.0);
        eq.Pi_el = nu_c_dry * SM_KB * T * (phi_pow - phi / 2.0);
    }
    return eq;
}

/* ============================================================
 * L5 — Viscoelasticity Models
 * ============================================================ */

double sm_maxwell_stress_relaxation(const SMViscoelasticModel *model,
                                     double t, double strain)
{
    /* Maxwell model: spring (E) and dashpot (eta) in series.
     * Stress relaxation at constant strain epsilon_0:
     * sigma(t) = E * epsilon_0 * exp(-t/tau)
     * tau = eta / E
     * Reference: Maxwell (1867), Phil. Trans. R. Soc. 157, 49 */
    if (!model || model->tau <= 0.0) return 0.0;
    if (t < 0.0) t = 0.0;
    return model->E_inst * strain * exp(-t / model->tau);
}

double sm_kelvin_voigt_creep(const SMViscoelasticModel *model,
                              double t, double stress)
{
    /* Kelvin-Voigt model: spring and dashpot in parallel.
     * Creep compliance under constant stress sigma_0:
     * epsilon(t) = (sigma_0/E) * (1 - exp(-t/tau))
     * tau = eta / E
     * Reference: Voigt (1892), Wied. Ann. 47, 671 */
    if (!model || model->E_inst <= 0.0 || model->tau <= 0.0) return 0.0;
    if (t < 0.0) t = 0.0;
    return (stress / model->E_inst) * (1.0 - exp(-t / model->tau));
}

double sm_sls_relaxation_modulus(const SMViscoelasticModel *model, double t)
{
    /* Standard Linear Solid (Zener model):
     * E(t) = E_eq + (E_inst - E_eq) * exp(-t/tau)
     * Long-time modulus E_eq, instantaneous E_inst.
     * Reference: Zener (1948) "Elasticity and Anelasticity of Metals" */
    if (!model || model->tau <= 0.0) return 0.0;
    if (t < 0.0) t = 0.0;
    return model->E_eq + (model->E_inst - model->E_eq) * exp(-t / model->tau);
}

void sm_sls_complex_modulus(const SMViscoelasticModel *model, double omega,
                             double *E_storage, double *E_loss)
{
    /* SLS complex modulus: E*(omega) = E' + i*E''
     * E'(omega) = E_eq + (E_inst - E_eq) * omega^2 * tau^2 / (1 + omega^2 * tau^2)
     * E''(omega) = (E_inst - E_eq) * omega * tau / (1 + omega^2 * tau^2)
     * Reference: Ferry (1980) "Viscoelastic Properties of Polymers" §4 */
    if (!model) {
        if (E_storage) *E_storage = 0.0;
        if (E_loss) *E_loss = 0.0;
        return;
    }
    double omega_tau = omega * model->tau;
    double denom = 1.0 + omega_tau * omega_tau;
    double dE = model->E_inst - model->E_eq;

    if (E_storage) *E_storage = model->E_eq + dE * omega_tau * omega_tau / denom;
    if (E_loss) *E_loss = dE * omega_tau / denom;
}

double sm_loss_tangent(double E_loss, double E_storage)
{
    /* tan(delta) = E'' / E' */
    if (E_storage <= 0.0) return DBL_MAX;
    return E_loss / E_storage;
}

double sm_wlf_shift_factor(double T, double T_ref, double C1, double C2)
{
    /* Williams-Landel-Ferry time-temperature superposition.
     * log10(a_T) = -C1 * (T - T_ref) / (C2 + T - T_ref)
     * For many polymers near T_g: C1 ≈ 17.44, C2 ≈ 51.6 K.
     * a_T > 1 means faster relaxation (higher T), a_T < 1 means slower.
     * Reference: Williams, Landel & Ferry (1955), J. Am. Chem. Soc. 77, 3701 */
    double dT = T - T_ref;
    double denom = C2 + dT;
    if (denom <= 0.0) return 0.0;
    return -C1 * dT / denom; /* returns log10(a_T) */
}

/* ============================================================
 * L6 — Microrheology (GSER)
 * ============================================================ */

double sm_microrheology_G(double omega, double a, double msd, double T)
{
    /* Generalized Stokes-Einstein relation.
     * |G*(omega)| ≈ k_B T / (pi * a * <Delta_r^2(1/omega)> * i*omega)
     *
     * Approximate magnitude:
     * |G*(omega)| ≈ 2 * k_B T / (3 * pi * a * <Delta_r^2(1/omega)>)
     *
     * Reference: Mason & Weitz (1995), Phys. Rev. Lett. 74, 1250 */
    if (omega <= 0.0 || a <= 0.0 || msd <= 0.0 || T <= 0.0) return 0.0;
    return 2.0 * SM_KB * T / (3.0 * SM_PI * a * msd);
}

double sm_microrheology_msd(double omega, double a, double G_mag, double T)
{
    /* Inverse GSER: estimate MSD from complex modulus.
     * <Delta_r^2(1/omega)> ≈ 2 * k_B T / (3 * pi * a * |G*|) */
    if (omega <= 0.0 || a <= 0.0 || G_mag <= 0.0 || T <= 0.0) return 0.0;
    return 2.0 * SM_KB * T / (3.0 * SM_PI * a * G_mag);
}
