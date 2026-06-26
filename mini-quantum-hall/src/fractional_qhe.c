/**
 * fractional_qhe.c -- Fractional Quantum Hall Effect
 *
 * Reference: Tsui, Stormer, Gossard (PRL 1982) — discovery
 *            Laughlin (PRL 1983) — theory
 *            Jain "Composite Fermions" (2007)
 *            Halperin, Lee, Read (PRB 1993) — CF Fermi liquid
 *
 * L1-L4: FQHE states, composite fermion theory, hierarchy states
 */

#include "quantum_hall_types.h"
#include "quantum_hall_models.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L2: FQHE State Initialization
 * ================================================================ */

void fqhe_state_init(int p, int q, double B, fqhe_state_t *result) {
    if (!result || q <= 0 || B <= 0.0) {
        if (result) {
            memset(result, 0, sizeof(fqhe_state_t));
        }
        return;
    }
    result->numerator = p;
    result->denominator = q;
    result->nu = (double)p / (double)q;
    /* Magnetic length */
    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));

    /* Coulomb energy scale: e^2/(4*pi*epsilon_0*epsilon*ell_B)
     * For GaAs (epsilon=12.9) at B=10T (ell_B ~ 8.1 nm):
     *   e^2/(epsilon*ell_B) ~ 13.7 meV
     */
    double epsilon_0 = 8.8541878128e-12;
    double coulomb_scale = QH_E_CHARGE * QH_E_CHARGE
                           / (4.0 * M_PI * epsilon_0 * ell_B);

    /* Gap energy: phenomenological formula
     * Delta(nu) ~ C(nu) * e^2/(epsilon*ell_B)
     *
     * From exact diagonalization studies (Morf, PRL 1998):
     *   C(1/3) ~ 0.103, C(2/5) ~ 0.065, C(3/7) ~ 0.045
     *   C(2/3) ~ 0.100 (particle-hole conjugate of 1/3)
     */
    double C_nu;
    double nu = result->nu;
    if (fabs(nu - 1.0/3.0) < 1e-9)       C_nu = 0.103;
    else if (fabs(nu - 2.0/5.0) < 1e-9)  C_nu = 0.065;
    else if (fabs(nu - 3.0/7.0) < 1e-9)  C_nu = 0.045;
    else if (fabs(nu - 2.0/3.0) < 1e-9)  C_nu = 0.100;
    else if (fabs(nu - 3.0/5.0) < 1e-9)  C_nu = 0.055;
    else if (fabs(nu - 1.0/5.0) < 1e-9)  C_nu = 0.025;
    else                                   C_nu = 0.05 / (double)q;

    result->gap_energy = C_nu * coulomb_scale;

    /* Quasiparticle charges */
    result->quasi_hole_charge = fqhe_quasiparticle_charge(result->nu);
    result->quasi_e_charge = -result->quasi_hole_charge;

    /* Correlation length: xi ~ ell_B * (e^2/Delta)^{1/2}
     * Near the transition, xi diverges */
    result->correlation_length = ell_B * sqrt(coulomb_scale / result->gap_energy);
}

double fqhe_gap_energy(double nu, double B, double dielectric_const) {
    if (B <= 0.0 || nu <= 0.0 || dielectric_const <= 0.0) return 0.0;

    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));
    double epsilon_0 = 8.8541878128e-12;
    double coulomb_scale = QH_E_CHARGE * QH_E_CHARGE
                           / (4.0 * M_PI * epsilon_0 * dielectric_const * ell_B);

    /* Gap coefficient C(nu) determined from exact diagonalization
     * and composite fermion theory.
     *
     * For the Jain sequence nu = p/(2p+1):
     *   Delta_p ~ (e^2/(epsilon*ell_B)) * C_p
     *   C_p ~ 0.03/p (approximate scaling)
     *
     * Activation gap measured in transport:
     *   Delta_act = Delta/2 (for charged quasiparticle-quasihole pair)
     */
    double p_nu, q_nu;

    /* Find best rational approximation p/q */
    double best_err = 1e10;
    int best_p = 1, best_q = 3;
    for (int q = 3; q <= 15; q += 2) {  /* odd denominators */
        int p = (int)round(nu * q);
        double err = fabs(nu - (double)p/(double)q);
        if (err < best_err && p > 0) {
            best_err = err;
            best_p = p;
            best_q = q;
        }
    }

    /* C(nu) ~ 0.1 / q for primary fractions */
    double C = 0.1 / (double)best_q;
    if (best_err > 0.01) {
        /* Not close to a simple fraction — reduce C */
        C *= 0.1;
    }

    return C * coulomb_scale;
}

double fqhe_quasiparticle_charge(double nu) {
    if (nu <= 0.0) return 0.0;

    /* Quasiparticle charge in FQHE:
     *
     * Laughlin nu = 1/m: e* = e/m for quasihole
     *                      e* = -e/m for quasielectron
     *
     * Jain CF theory nu = p/(2mp+1):
     *   e* = e/(2mp+1) for the fundamental quasiparticle
     *
     * General: for nu = p/q (coprime):
     *   e* = e/q (Abelian anyons in general FQHE)
     *
     * Proof (Su, PRB 1986): Charge of Laughlin quasihole
     *   1. Consider nu=1/m state on sphere with N_phi flux
     *   2. Quasihole at north pole removes one flux quantum
     *   3. Charge at infinity compensates: q*_h = e/m
     */
    double e_star = nu * QH_E_CHARGE;

    /* For Laughlin states nu=1/m, e* = e/m = nu*e
     * More general: e* = e/q where q is denominator */
    return e_star;
}

double fqhe_correlation_length(double nu, double B) {
    if (B <= 0.0 || nu <= 0.0) return 0.0;
    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));
    /* xi ~ ell_B (in the incompressible state)
     * Near phase boundaries, xi diverges as |nu - nu_c|^{-nu_bar} */
    return ell_B;
}

/* ================================================================
 * L3: Composite Fermion Theory (Jain, 1989)
 * ================================================================ */

/**
 * Jain's Composite Fermion (CF) theory:
 *
 * Key insight: FQHE of strongly interacting electrons
 * = IQHE of weakly interacting composite fermions.
 *
 * CF = electron + 2m flux quanta (vortices)
 * CFs see effective field: B* = B - 2m*n*Phi_0
 * or B* = B * (1 - 2m*nu)
 *
 * nu = p/(2mp +- 1) maps to CF filling nu* = p
 */

double composite_fermion_filling(int p, int m) {
    /* Jain sequence: nu = p / (2*m*p + 1)
     *
     * m=1: primary Jain sequence
     *   p=1 -> nu=1/3 (Laughlin)
     *   p=2 -> nu=2/5
     *   p=3 -> nu=3/7
     *   p=4 -> nu=4/9
     *
     * m=2: secondary sequence
     *   p=1 -> nu=1/5
     *   p=2 -> nu=2/9
     *
     * The sign (+1 or -1) depends on the direction of
     * the effective magnetic field. +1 gives standard Jain sequence,
     * -1 gives nu = p/(2mp-1) including nu=2/3, 3/5 etc.
     */
    if (p <= 0 || m <= 0) return 0.0;
    return (double)p / (double)(2*m*p + 1);
}

double composite_fermion_effective_field(double B, double nu, int m) {
    if (B <= 0.0) return 0.0;
    /* B_eff = B * (1 - 2*m*nu)
     *
     * At Jain filling nu = p/(2mp+1):
     *   B_eff = B * (1 - 2m*p/(2mp+1))
     *         = B * ((2mp+1 - 2mp) / (2mp+1))
     *         = B / (2mp+1)
     *
     * CFs see B_eff = B/(2mp+1) which fills p CF Landau levels
     *
     * At nu = 1/2 (m=1): B_eff = B*(1-2*0.5) = 0
     *   -> CFs see zero effective field -> CF Fermi sea
     *   -> Halperin-Lee-Read (HLR) theory of nu=1/2
     */
    return B * (1.0 - 2.0 * m * nu);
}

double cf_effective_cyclotron_energy(double B, double nu, double mstar, int m) {
    if (B <= 0.0 || mstar <= 0.0) return 0.0;
    double B_eff = composite_fermion_effective_field(B, nu, m);
    if (B_eff <= 0.0) return 0.0;
    /* E_c_eff = hbar * e * B_eff / m*
     * This sets the CF cyclotron gap
     *
     * For nu = 1/3 (m=1, B_eff = B/3):
     *   E_c_eff = hbar*omega_c/3 = E_c/3
     *   But the actual FQHE gap is much smaller than E_c_eff
     *   because CF-CF interactions renormalize the gap
     */
    return QH_HBAR * QH_E_CHARGE * B_eff / mstar;
}

/* ================================================================
 * L4: Hierarchy Construction (Haldane, Halperin)
 * ================================================================ */

/**
 * hierarchy_level: Determine hierarchy level of fraction
 * @p, q: Fraction nu = p/q (coprime)
 *
 * Returns: hierarchy level (0=Laughlin, 1=first hierarchy, ...)
 *
 * Haldane-Halperin hierarchy:
 * Level 0: nu = 1/m (Laughlin primary states)
 * Level 1: nu = p/(2p+1) or p/(2p-1) (Jain = 1st hierarchy)
 * Level 2: nu = (2p+1)/(4p+1) etc. (2nd hierarchy)
 */
int hierarchy_level(int p, int q) {
    if (q <= 0 || p <= 0) return -1;
    /* Laughlin: nu = 1/m (p=1, q odd) */
    if (p == 1 && q % 2 == 1) return 0;

    /* Jain primary: nu = p/(2p+1) */
    for (int pp = 1; pp <= 10; pp++) {
        if (p == pp && q == 2*pp + 1) return 1;
        if (p == pp && q == 2*pp - 1) return 1;
    }

    /* Second hierarchy: check if fraction can be derived from level 1 */
    return 2;  /* approximate for higher levels */
}

/**
 * fqhe_hierarchy_parent: Find parent FQHE state in hierarchy
 * @nu_child:  Child fraction
 * @p_parent:  [out] Numerator of parent
 * @q_parent:  [out] Denominator of parent
 *
 * Haldane hierarchy: each FQHE state can be viewed as
 * FQHE of quasiparticles of the parent state.
 *
 * For nu = 2/5: parent is nu = 1/3
 *   (CF of nu=1/3 quasiparticles)
 *
 * For nu = 3/7: parent is nu = 2/5
 */
void fqhe_hierarchy_parent(double nu_child, int *p_parent, int *q_parent) {
    /* Find best parent fraction */
    double best_denom = 1e10;
    int best_p = 1, best_q = 3;

    for (int q = 3; q <= 31; q += 2) {
        for (int p = 1; p < q; p++) {
            double nu_parent = (double)p / (double)q;
            /* Child should be derived from parent via CF or hierarchy */
            /* nu_child = nu_parent + delta */
            double delta = nu_child - nu_parent;
            if (fabs(delta) < 0.2) {
                double score = fabs(delta) + 0.01 * q;
                if (score < best_denom) {
                    best_denom = score;
                    best_p = p;
                    best_q = q;
                }
            }
        }
    }
    *p_parent = best_p;
    *q_parent = best_q;
}

/**
 * fqhe_is_primary: Check if fraction is primary Jain/Laughlin
 * @p, @q: Fraction
 *
 * Returns: 1 if primary (Jain sequence), 0 otherwise
 */
int fqhe_is_primary(int p, int q) {
    if (q <= 0 || p <= 0) return 0;
    /* Check Laughlin: nu = 1/m */
    if (p == 1 && q % 2 == 1) return 1;
    /* Check Jain: nu = p/(2p+1) */
    if (q == 2*p + 1) return 1;
    if (q == 2*p - 1) return 1;
    return 0;
}

/* ================================================================
 * L6: Energy Scales and Phase Diagram
 * ================================================================ */

/**
 * fqhe_phase_diagram_point: Determine phase at given parameters
 * @B:         Magnetic field (T)
 * @n_e:       Electron density (m^-2)
 * @T:         Temperature (K)
 * @W:         Disorder strength (J)
 *
 * Returns: 0=insulating, 1=IQHE, 2=FQHE, 3=CF Fermi liquid, 4=Wigner crystal
 *
 * Phase diagram axes:
 *   x = nu (filling factor)
 *   y = temperature or disorder
 *
 * At low T and low disorder: FQHE at magic fractions
 * At higher T or disorder: FQHE melts to CF Fermi liquid / insulator
 * At very low nu (nu << 1/7): Wigner crystal
 */
int fqhe_phase_diagram_point(double B, double n_e, double T, double W) {
    double nu = (B > 0.0) ? n_e * QH_PLANCK / (QH_E_CHARGE * B) : 0.0;
    if (nu <= 0.0) return 0;  /* insulating */

    double ell_B = sqrt(QH_HBAR / (QH_E_CHARGE * B));
    double epsilon_0 = 8.8541878128e-12;
    double coulomb_scale = QH_E_CHARGE * QH_E_CHARGE
                           / (4.0 * M_PI * epsilon_0 * ell_B);
    double k_B_T = QH_BOLTZMANN * T;

    /* Wigner crystal: nu < nu_c ~ 1/7 (or 1/5 depending on details)
     * The critical filling is determined by comparing Madelung energy
     * of WC vs Laughlin liquid energy */
    if (nu < 1.0/7.0) {
        if (k_B_T < 0.01 * coulomb_scale) return 4;  /* Wigner crystal */
    }

    /* Check for Laughlin/Jain fractions */
    for (int p = 1; p <= 10; p++) {
        double nu_jain = (double)p / (double)(2*p + 1);
        if (fabs(nu - nu_jain) < 0.02) {
            /* Near a Jain fraction — FQHE possible */
            double gap = fqhe_gap_energy(nu_jain, B, 12.9);
            if (k_B_T < 0.1 * gap && W < 0.1 * gap) {
                return 2;  /* FQHE */
            }
        }
    }

    /* Check integer nu */
    int nu_int = (int)round(nu);
    if (fabs(nu - nu_int) < 0.05) {
        return 1;  /* IQHE */
    }

    /* CF Fermi liquid at nu = 1/2 */
    if (fabs(nu - 0.5) < 0.03) {
        if (k_B_T < 0.01 * coulomb_scale) return 3;
    }

    return 0;  /* insulating / weakly localized */
}

/**
 * fqhe_filling_factor_sequence: Generate FQHE fraction sequence
 * @max_denominator: Maximum denominator to include
 * @fractions:       [out] Array of fraction values (must be pre-allocated)
 * @max_fractions:   Max number of fractions
 *
 * Returns: Number of fractions found
 *
 * Generates all FQHE fractions with odd denominators <= max_denominator
 * up to the specified maximum.
 */
int fqhe_filling_factor_sequence(int max_denominator,
    double *fractions, int max_fractions) {
    if (!fractions || max_fractions <= 0) return 0;
    int count = 0;

    /* Generate fractions nu = p/q with q odd, gcd(p,q)=1 */
    for (int q = 3; q <= max_denominator; q += 2) {
        for (int p = 1; p < q; p++) {
            /* Check gcd */
            int a = p, b = q;
            while (b) { int t = b; b = a % b; a = t; }
            if (a != 1) continue;  /* not coprime */

            if (count >= max_fractions) return count;
            fractions[count++] = (double)p / (double)q;

            /* Also include nu = 1 - p/q (particle-hole symmetric) */
            double nu_ph = 1.0 - (double)p / (double)q;
            if (count >= max_fractions) return count;
            fractions[count++] = nu_ph;
        }
    }
    return count;
}

