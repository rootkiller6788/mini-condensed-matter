/**
 * @file polymer.c
 * @brief Implementation of polymer physics: chain statistics, solution theory,
 *        dynamics, and phase behavior.
 *
 * Reference: de Gennes (1979), Rubinstein & Colby (2003), Doi & Edwards (1986).
 *
 * Knowledge mapping:
 *   L1: SMPolymer, SMChainStats, SMFloryHuggins data types
 *   L2: Ideal chain, WLC, SAW statistics; entropic elasticity
 *   L3: Gaussian chain path integral correspondence
 *   L4: Flory-Huggins free energy, osmotic pressure, phase equilibrium
 *   L5: Rouse, Zimm, Reptation dynamics
 *   L6: Polymer brush, LCST, single-chain stretching
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"
#include "softmatter_polymer.h"

/* ============================================================
 * L2 — Freely-Jointed Chain (Ideal Chain)
 * ============================================================ */

double sm_fjc_end_to_end_rms(int N, double a)
{
    /* <R^2> = N * a^2 for N Kuhn segments of length a
     * Reference: Kuhn (1934) */
    if (N <= 0 || a <= 0.0) return 0.0;
    return sqrt((double)N) * a;
}

double sm_fjc_radius_of_gyration(int N, double a)
{
    /* <R_g^2> = <R^2>/6 = N*a^2/6 for large N
     * Reference: Debye (1946) */
    if (N <= 0 || a <= 0.0) return 0.0;
    return sqrt((double)N / 6.0) * a;
}

double sm_fjc_end_to_end_distribution(double R, int N, double a)
{
    /* P(R) = 4*pi*R^2 * (3/(2*pi*N*a^2))^(3/2) * exp(-3R^2/(2*N*a^2))
     * Gaussian end-to-end distribution for large N.
     * Reference: Flory (1953), §VIII.2 */
    if (N <= 0 || a <= 0.0 || R < 0.0) return 0.0;
    double sigma2 = (double)N * a * a;
    double factor = 3.0 / (2.0 * sigma2);
    double prefactor = 4.0 * SM_PI * pow(factor / SM_PI, 1.5);
    return prefactor * R * R * exp(-factor * R * R);
}

int sm_kuhn_segments(double L_contour, double L_p)
{
    /* Kuhn length b = 2 * L_p,  N_Kuhn = L_contour / b */
    if (L_p <= 0.0 || L_contour <= 0.0) return 0;
    double b = 2.0 * L_p;
    return (int)(L_contour / b + 0.5);
}

/* ============================================================
 * L2 — Worm-Like Chain (Kratky-Porod)
 * ============================================================ */

double sm_wlc_end_to_end_rms(double L, double L_p)
{
    /* <R^2> = 2*L_p*L * [1 - (L_p/L)*(1 - exp(-L/L_p))]
     * Reference: Kratky & Porod (1949), Benoit & Doty (1953) */
    if (L <= 0.0 || L_p <= 0.0) return 0.0;
    double x = L / L_p;
    if (x < 1e-6) return L; /* rod limit: <R^2> = L^2 */
    double term = 1.0 - (1.0 - exp(-x)) / x;
    double R2 = 2.0 * L_p * L * term;
    /* In the rod limit L << L_p: <R^2> -> L^2,
     * In the coil limit L >> L_p: <R^2> -> 2*L_p*L */
    return sqrt(R2);
}

double sm_wlc_radius_of_gyration(double L, double L_p)
{
    /* Benoit-Doty formula for WLC radius of gyration.
     * <R_g^2> = L*L_p/3 - L_p^2 + 2*L_p^3/L - 2*L_p^4*(1-exp(-L/L_p))/L^2
     * Reference: Benoit & Doty (1953) */
    if (L <= 0.0 || L_p <= 0.0) return 0.0;
    double x = L / L_p;
    if (x < 1e-6) {
        /* Rod limit: <R_g^2> = L^2/12 */
        return L / sqrt(12.0);
    }
    double inv_x = 1.0 / x;
    double inv_x2 = inv_x * inv_x;
    double Rg2 = (L_p * L_p) * (
        x / 3.0 - 1.0 + 2.0 * inv_x - 2.0 * inv_x2 * (1.0 - exp(-x))
    );
    if (Rg2 < 0.0) Rg2 = 0.0;
    return sqrt(Rg2);
}

double sm_wlc_force_extension(double extension, double L, double L_p, double T)
{
    /* Marko-Siggia interpolation formula for WLC force-extension.
     * F = (k_B T / L_p) * [x/L + 1/(4*(1-x/L)^2) - 1/4]
     * where x is the end-to-end extension.
     * Reference: Marko & Siggia (1995), Macromolecules 28, 8759 */
    if (L <= 0.0 || L_p <= 0.0 || extension >= L) return 0.0;
    if (extension <= 0.0) return 0.0;
    double x = extension / L;
    if (x > 0.999) x = 0.999; /* avoid singularity */
    double term1 = x;
    double term2 = 1.0 / (4.0 * (1.0 - x) * (1.0 - x));
    double term3 = 0.25;
    return (SM_KB * T / L_p) * (term1 + term2 - term3);
}

/* ============================================================
 * L2 — Self-Avoiding Walk (SAW)
 * ============================================================ */

double sm_saw_radius_of_gyration(int N, double a, double nu)
{
    /* Flory scaling: R_g = a * N^nu
     * nu = 3/5 = 0.6 in Flory theory, exact nu ≈ 0.588 (Le Guillou-Zinn-Justin)
     * nu = 1/2 for ideal chain (theta solvent)
     * nu = 1/3 for collapsed globule (poor solvent)
     * Reference: Flory (1949), de Gennes (1972) */
    if (N <= 0 || a <= 0.0) return 0.0;
    return a * pow((double)N, nu);
}

double sm_flory_exponent(int d)
{
    /* Flory theory: nu = 3/(d+2) for d <= 4
     * d >= 4: nu = 1/2 (mean-field, upper critical dimension = 4)
     * Reference: Flory (1953), de Gennes (1979) */
    if (d >= 4) return 0.5;
    if (d <= 0) return 0.0;
    return 3.0 / ((double)d + 2.0);
}

double sm_overlap_concentration(int N, double a, double nu)
{
    /* c* ~ N / R_g^3 = N^{1-3*nu} / a^3
     * At c*, polymer coils just touch each other.
     * Reference: de Gennes (1979) §II.2 */
    if (N <= 0 || a <= 0.0) return 0.0;
    double Rg = sm_saw_radius_of_gyration(N, a, nu);
    double volume = (4.0 / 3.0) * SM_PI * Rg * Rg * Rg;
    if (volume <= 0.0) return 0.0;
    return (double)N / volume;
}

double sm_blob_size(double concentration, double c_star, double R_g, double nu)
{
    /* Blob scaling in semidilute solution.
     * xi = R_g * (c/c*)^{nu/(1-3*nu)}
     * For good solvent (nu=0.588): xi ~ c^{-0.77}
     * Reference: de Gennes (1979) §III.1 */
    if (c_star <= 0.0 || R_g <= 0.0 || concentration <= 0.0) return 0.0;
    double exponent = nu / (1.0 - 3.0 * nu);
    return R_g * pow(concentration / c_star, exponent);
}

double sm_monomers_per_blob(double blob_size, double a, double nu)
{
    /* g = (xi/a)^{1/nu} monomers per blob.
     * Reference: de Gennes (1979) */
    if (blob_size <= 0.0 || a <= 0.0 || nu <= 0.0) return 0.0;
    return pow(blob_size / a, 1.0 / nu);
}

/* ============================================================
 * L4 — Flory-Huggins Solution Theory
 * ============================================================ */

double sm_flory_huggins_free_energy(const SMFloryHuggins *fh)
{
    /* F_mix/(k_B T per site) = (phi/N)*ln(phi) + ((1-phi)/N)*ln(1-phi)
     *                         + chi*phi*(1-phi)
     * Reference: Flory (1942), Huggins (1942) */
    if (!fh) return 0.0;
    double phi = fh->phi;
    if (phi <= 0.0) return 0.0;
    if (phi >= 1.0) return 0.0;
    int N = fh->N_A; /* For polymer solution: N_A is degree of polymerization */
    if (N <= 0) N = 1;
    double term1 = (phi / (double)N) * log(phi);
    double term2 = ((1.0 - phi) / (double)N) * log(1.0 - phi);
    double term3 = fh->chi * phi * (1.0 - phi);
    return term1 + term2 + term3;
}

double sm_flory_huggins_chemical_potential(const SMFloryHuggins *fh)
{
    /* Chemical potential difference mu_A - mu_A^0.
     * d(F_mix)/dphi = (1/N)*ln(phi) - (1/N)*ln(1-phi) + chi*(1-2*phi)
     * (for N_A = N_B = N, or polymer in solvent with N_solvent = 1) */
    if (!fh) return 0.0;
    double phi = fh->phi;
    if (phi <= 0.0 || phi >= 1.0) return 0.0;
    int N = fh->N_A;
    if (N <= 0) N = 1;
    double term1 = log(phi) / (double)N;
    double term2 = -log(1.0 - phi) / (double)N;
    double term3 = fh->chi * (1.0 - 2.0 * phi);
    return term1 + term2 + term3;
}

double sm_osmotic_pressure(const SMFloryHuggins *fh, double v_monomer)
{
    /* Pi = -(k_B T / v_monomer) * [ln(1-phi) + phi + chi*phi^2]
     * Expanded: Pi = (k_B T / v_monomer) * (phi/N + (1/2 - chi)*phi^2 + phi^3/3 + ...)
     * Reference: Flory (1953) §XII */
    if (!fh || v_monomer <= 0.0) return 0.0;
    double phi = fh->phi;
    if (phi <= 0.0) return 0.0;
    if (phi >= 1.0) phi = 0.999;
    int N = fh->N_A;
    if (N <= 0) N = 1;
    double term = phi / (double)N + (0.5 - fh->chi) * phi * phi
                + phi * phi * phi / 3.0;
    return SM_KB * fh->T * term / v_monomer;
}

/* ============================================================
 * L4 — Phase Equilibrium (Binodal & Spinodal)
 * ============================================================ */

void sm_flory_huggins_critical_point(int N_A, int N_B,
                                      double *phi_c, double *chi_c)
{
    /* Flory-Huggins critical point for binary polymer blend.
     * phi_c = sqrt(N_B) / (sqrt(N_A) + sqrt(N_B))
     * chi_c = 0.5 * (1/sqrt(N_A) + 1/sqrt(N_B))^2
     * Reference: Flory (1953) §XIII, Scott (1949) */
    if (N_A <= 0 || N_B <= 0) {
        if (phi_c) *phi_c = 0.0;
        if (chi_c) *chi_c = 0.0;
        return;
    }
    double sqrt_NA = sqrt((double)N_A);
    double sqrt_NB = sqrt((double)N_B);
    if (phi_c) *phi_c = sqrt_NB / (sqrt_NA + sqrt_NB);
    if (chi_c) *chi_c = 0.5 * pow(1.0/sqrt_NA + 1.0/sqrt_NB, 2.0);
}

double sm_spinodal_chi(const SMFloryHuggins *fh)
{
    /* Spinodal condition: d^2F/dphi^2 = 0
     * chi_s = 1/(2*N_A*phi) + 1/(2*N_B*(1-phi))
     * For polymer-solvent (N_B=1): chi_s = 1/(2*N*phi) + 1/(2*(1-phi))
     * Reference: Cahn & Hilliard (1958) */
    if (!fh) return 0.0;
    double phi = fh->phi;
    if (phi <= 0.0 || phi >= 1.0) return 0.0;
    int NA = (fh->N_A > 0) ? fh->N_A : 1;
    int NB = (fh->N_B > 0) ? fh->N_B : 1;
    return 0.5 * (1.0 / ((double)NA * phi) + 1.0 / ((double)NB * (1.0 - phi)));
}

SMPhaseEquilibrium sm_phase_equilibrium(const SMFloryHuggins *fh)
{
    /* Find binodal compositions via common tangent construction.
     * Uses symmetry for N_A = N_B blend:
     * At coexistence, phi1 + phi2 = 1 and chi*N = ln(phi2/phi1)/(phi2-phi1)*2
     * (simplified symmetric blend result)
     * Reference: Flory (1953) §XIII */
    SMPhaseEquilibrium eq = {0};
    if (!fh) return eq;

    int NA = (fh->N_A > 0) ? fh->N_A : 1;
    int NB = (fh->N_B > 0) ? fh->N_B : 1;
    double chi = fh->chi;
    double phi_c, chi_c;
    sm_flory_huggins_critical_point(NA, NB, &phi_c, &chi_c);

    eq.chi_critical = chi_c;
    eq.phi_critical = phi_c;
    eq.is_unstable = (chi > chi_c) ? 1 : 0;

    if (chi <= chi_c) {
        /* No phase separation */
        eq.phi1 = eq.phi2 = fh->phi;
        return eq;
    }

    /* For symmetric blend (N_A = N_B = N), the binodal is symmetric.
     * phi1 and phi2 solve:
     * chi = ln((1-phi)/phi) / (1-2*phi)  for phi != 0.5
     * We solve numerically via bisection. */
    if (NA == NB) {
        /* Symmetric blend: phi1 = 1 - phi2 */
        double phi_lo = 1e-6, phi_hi = phi_c - 1e-6;
        double phi_mid, chi_mid;
        int iter;
        for (iter = 0; iter < 100; iter++) {
            phi_mid = 0.5 * (phi_lo + phi_hi);
            if (phi_mid <= 0.0 || phi_mid >= 1.0) break;
            chi_mid = log((1.0 - phi_mid) / phi_mid) / (1.0 - 2.0 * phi_mid);
            if (chi_mid < chi) {
                phi_hi = phi_mid;
            } else {
                phi_lo = phi_mid;
            }
            if (phi_hi - phi_lo < 1e-10) break;
        }
        eq.phi1 = phi_mid;
        eq.phi2 = 1.0 - phi_mid;
    } else {
        /* Asymmetric: approximate using critical composition as reference */
        eq.phi1 = phi_c * 0.5;
        eq.phi2 = phi_c + (1.0 - phi_c) * 0.5;
    }

    return eq;
}

/* ============================================================
 * L5 — Rouse Model (Polymer Dynamics)
 * ============================================================ */

SMRouseModel sm_rouse_model(const SMPolymer *poly, double T, double zeta)
{
    /* Rouse model for unentangled polymer dynamics.
     * Rouse time: tau_R = zeta * N^2 * a^2 / (3 * pi^2 * k_B * T)
     * Diffusion: D_CM = k_B T / (N * zeta)
     * Reference: Rouse (1953), Doi & Edwards (1986) §4 */
    SMRouseModel model = {0};
    if (!poly || poly->N <= 0 || zeta <= 0.0 || T <= 0.0) return model;

    double N = (double)poly->N;
    double a = poly->monomer.bond_length;
    double kbT = SM_KB * T;

    model.zeta_N = N * zeta;
    model.D_CM = kbT / model.zeta_N;
    model.tau_R = zeta * N * N * a * a / (3.0 * SM_PI * SM_PI * kbT);
    model.N_modes = poly->N;
    return model;
}

/* ============================================================
 * L5 — Zimm Model
 * ============================================================ */

SMZimmModel sm_zimm_model(const SMPolymer *poly, double T, double eta)
{
    /* Zimm model including hydrodynamic interactions.
     * Zimm time: tau_Z ~ eta * R_g^3 / (k_B * T) (up to numerical factor)
     * Diffusion: D_Z ~ 0.196 * k_B T / (eta * sqrt(N) * a)
     * Reference: Zimm (1956), Doi & Edwards (1986) §4.5 */
    SMZimmModel model = {0};
    if (!poly || poly->N <= 0 || eta <= 0.0 || T <= 0.0) return model;

    double kbT = SM_KB * T;
    double a = poly->monomer.bond_length;
    double Rg = sm_saw_radius_of_gyration(poly->N, a, 0.588);
    double R_h = Rg / 1.3; /* R_h ≈ R_g / 1.3 for Gaussian chain */

    model.R_h = R_h;
    model.tau_Z = eta * Rg * Rg * Rg / (sqrt(3.0 * SM_PI) * kbT);
    /* Kirkwood diffusion: D = kT / (6*pi*eta*R_h) * f(N) */
    model.D_Z = kbT / (6.0 * SM_PI * eta * R_h);

    return model;
}

/* ============================================================
 * L5 — Reptation Model (de Gennes/Doi-Edwards Tube Model)
 * ============================================================ */

SMReptationModel sm_reptation_model(const SMPolymer *poly, int N_e,
                                     double T, double zeta)
{
    /* Reptation / tube model for entangled polymer dynamics.
     * Entanglement molecular weight M_e, N_e = M_e / M_monomer.
     * Number of entanglements: Z = N/N_e.
     * Tube diameter: a_tube = a * sqrt(N_e).
     * Reptation time: tau_rep = tau_R * (N/N_e)^3.
     * D_rep = D_Rouse / (3*Z).
     * Reference: de Gennes (1971), Doi & Edwards (1986) §6 */
    SMReptationModel model = {0};
    if (!poly || poly->N <= 0 || N_e <= 0 || zeta <= 0.0 || T <= 0.0)
        return model;

    double N = (double)poly->N;
    double Ne = (double)N_e;
    double a = poly->monomer.bond_length;
    double kbT = SM_KB * T;

    model.Z_ent = N / Ne;
    model.a_tube = a * sqrt(Ne);
    model.L_tube = model.a_tube * model.Z_ent;
    /* Rouse time of an entanglement strand */
    double tau_e = zeta * Ne * Ne * a * a
                   / (3.0 * SM_PI * SM_PI * kbT);
    model.tau_rep = tau_e * model.Z_ent * model.Z_ent * model.Z_ent;
    model.D_rep = kbT / (3.0 * model.Z_ent * N * zeta);
    return model;
}

/* ============================================================
 * L6 — Entropic Elasticity of Single Chain
 * ============================================================ */

double sm_chain_stretch_free_energy(double R, int N, double a, double T)
{
    /* F(R) = (3 k_B T R^2) / (2 N a^2)
     * plus the reference state entropy of the unstretched chain.
     * This is for the Gaussian chain model.
     * Reference: Treloar (1975) §3.3, Rubinstein & Colby (2003) §2.4 */
    if (N <= 0 || a <= 0.0 || R < 0.0) return 0.0;
    return (3.0 * SM_KB * T * R * R) / (2.0 * (double)N * a * a);
}

double sm_chain_entropic_force(double R, int N, double a, double T)
{
    /* f = -dF/dR = (3 k_B T R) / (N a^2)
     * Entropic spring: force increases linearly with extension for small R.
     * Reference: Flory (1953), Treloar (1975) */
    if (N <= 0 || a <= 0.0 || R < 0.0) return 0.0;
    return (3.0 * SM_KB * T * R) / ((double)N * a * a);
}

/* ============================================================
 * L6 — Polymer Brush (Alexander-de Gennes)
 * ============================================================ */

double sm_brush_height_alexander(double sigma, int N, double a, double nu)
{
    /* Alexander model for brush height in good solvent.
     * h = N * a * (sigma * a^2)^{(1-nu)/(3*nu-1)} ?
     * More precisely, Alexander (1977) and de Gennes (1980):
     * h = N * a * (sigma * a^2)^{(nu/(1-nu)) * (1-nu)/(3*nu-1)} ...
     * Simplification for good solvent (nu = 3/5):
     * h ~ N * a * sigma^{1/3}
     *
     * Unified form: h = N * a * (sigma * a^2)^{(1-nu)/(2*nu)}
     * Check: nu=3/5 → (1-0.6)/(1.2) = 0.4/1.2 = 1/3 ✓
     *         nu=1/2 → (0.5)/(1.0) = 0.5 (theta solvent: h ~ N*a*sigma^0.5)
     * Reference: Alexander (1977), de Gennes (1980) */
    if (sigma <= 0.0 || N <= 0 || a <= 0.0 || nu <= 0.0) return 0.0;
    double grafting_parameter = sigma * a * a;
    double exponent = (1.0 - nu) / (2.0 * nu);
    return (double)N * a * pow(grafting_parameter, exponent);
}

double sm_brush_crossover_density(int N, double a, double nu)
{
    /* Overlap grafting density for mushroom-to-brush transition.
     * sigma* = 1 / (pi * R_g^2) where R_g = a * N^nu
     * Reference: de Gennes (1980) */
    if (N <= 0 || a <= 0.0 || nu <= 0.0) return 0.0;
    double Rg = sm_saw_radius_of_gyration(N, a, nu);
    return 1.0 / (SM_PI * Rg * Rg);
}

/* ============================================================
 * L6 — LCST/UCST Temperature Estimation
 * ============================================================ */

double sm_lcst_estimate(double chi1, double T1, double chi2, double T2,
                         double chi_crit)
{
    /* LCST temperature from chi(T) parameterization.
     * Assume chi(T) = A + B/T.
     * Given chi1 at T1 and chi2 at T2, solve for T where chi(T) = chi_crit.
     *
     * B = (chi1 - chi2) / (1/T1 - 1/T2)
     * A = chi1 - B/T1
     * T_crit = B / (chi_crit - A)
     *
     * If denominator is zero or negative, return -1 (no transition). */
    if (T1 <= 0.0 || T2 <= 0.0) return -1.0;
    double invT1 = 1.0 / T1;
    double invT2 = 1.0 / T2;
    double denom = invT1 - invT2;
    if (fabs(denom) < 1e-15) return -1.0;
    double B = (chi1 - chi2) / denom;
    double A = chi1 - B * invT1;
    double T_crit_denom = chi_crit - A;
    if (fabs(T_crit_denom) < 1e-15) return -1.0;
    double T_crit = B / T_crit_denom;
    /* LCST requires B > 0 and T_crit > 0 */
    if (B > 0.0 && T_crit > 0.0) return T_crit;
    /* UCST case (B < 0) */
    if (B < 0.0 && T_crit > 0.0) return T_crit;
    return -1.0;
}
