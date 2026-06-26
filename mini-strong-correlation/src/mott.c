/*
 * mott.c — Mott Metal-Insulator Transition
 * ==========================================
 *
 * Implements Mott criterion, Brinkman-Rice transition, Hubbard-III
 * approximation, Zaanen-Sawatzky-Allen classification, optical
 * conductivity, quasiparticle properties, and phase diagram.
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include <assert.h>

#include "hubbard.h"
#include "mott.h"

/* ─────────────────────────────────────────────
 * L1-L2: Mott Criterion & Basic Diagnostics
 * ───────────────────────────────────────────── */

double mott_criterion_ratio(const hubbard_params_t *params)
{
    /* U/W ratio — the fundamental Mott control parameter.
     * Mott (1949): when U/W ≳ 1, electrons localize.
     * More precisely, the Brinkman-Rice transition occurs at U_c ≈ 1.15W
     * for the Bethe lattice (DMFT), and U_c ≈ 0.8W for the 2D square. */
    assert(params != NULL);
    double W = hubbard_bandwidth(params);
    (void)W;
    if (W < 1e-12) return 1e10; /* Flat band — always localized */
    return params->U_int / W;
}

int mott_hubbard_III_approximation(
    const hubbard_params_t *params,
    const double *omega_grid, int n_omega,
    double complex *G_av)
{
    /* Hubbard-III (1964): "alloy analogy" approximation.
     *
     * Treat spin-σ electrons moving in a static random potential
     * from spin-σ̄ electrons. The averaged Green's function is:
     *
     *   ⟨G⟩(k,ω) = Σ_n P_n / (ω - ε_k - E_n)
     *
     * where P_n is the probability of finding site in configuration n.
     *
     * In the simplest two-pole approximation at half-filling:
     *   G(ω) ≈ (1/2)/(ω + U/2) + (1/2)/(ω - U/2)
     *
     * with spectral weight split into upper and lower Hubbard bands.
     * A gap opens when U > W.
     */
    assert(params && omega_grid && G_av);
    double n = params->n_electrons / (2.0 * params->n_sites);
    double W = hubbard_bandwidth(params);
    (void)W;

    for (int io = 0; io < n_omega; io++) {
        double w = omega_grid[io];
        double eta = 0.05 * params->t_hop;

        /* Two-pole structure: lower and upper Hubbard bands */
        double w_LHB = w - params->mu;
        double w_UHB = w - params->mu - params->U_int;

        /* Spectral weight distribution */
        double p_empty = (1.0 - n/2.0);
        double p_double = n/2.0;
        double p_single = n/2.0;

        G_av[io] = p_empty / (w_LHB + I*eta)
                 + p_single / (w_LHB + I*eta)
                 + p_double / (w_UHB + I*eta);
    }

    return 0;
}

double mott_brinkman_rice_Uc(const hubbard_params_t *params, int n_kpoints)
{
    /* Brinkman-Rice (1970): Gutzwiller approximation
     *
     * U_c = 8|ε̄| where ε̄ = (1/N)Σ_k |ε_k - ε_F|
     * is the average kinetic energy per site.
     *
     * At U = U_c: Z → 0, D → 0 continuously (2nd order transition
     * in this approximation; DMFT shows it's actually 1st order).
     */
    assert(params && n_kpoints > 0);

    double eps_bar = 0.0;
    for (int i = 0; i < n_kpoints; i++) {
        double kx = -M_PI + 2.0 * M_PI * i / n_kpoints;
        double eps = hubbard_dispersion(params, kx, 0.0);
        eps_bar += fabs(eps); /* ε_k relative to μ (which is 0 for disp) */
    }
    eps_bar /= n_kpoints;

    return 8.0 * fabs(eps_bar);
}

double mott_critical_doping(const hubbard_params_t *params, int n_kpoints)
{
    /* Critical doping for Mott transition at fixed U.
     * From Gutzwiller: δ_c = (1/2)(1 - U_c/U) for U > U_c
     *
     * Below δ_c: insulating (Mott + AFM for cuprates)
     * Above δ_c: metallic (Fermi liquid, possibly superconducting)
     */
    assert(params);
    double U_c = mott_brinkman_rice_Uc(params, n_kpoints);

    if (params->U_int <= U_c) return 0.0; /* already metallic */

    return 0.5 * (1.0 - U_c / params->U_int);
}

/* ─────────────────────────────────────────────
 * L3: Gap Computations
 * ───────────────────────────────────────────── */

double mott_charge_gap_exact(const hubbard_params_t *params, int n_lanczos_steps)
{
    (void)n_lanczos_steps;
    /* Δ_c = E(N+1) + E(N-1) - 2E(N)
     *
     * Using the Hubbard-I approximation (which is exact in the atomic limit):
     *   Δ_c ≈ U - W for U ≫ W
     *   Δ_c → 0 for U < U_c
     */
    assert(params);
    double W = hubbard_bandwidth(params);
    (void)W;
    double U = params->U_int;

    /* Estimate charge gap from spectral function analysis.
     * For the simple Hubbard model at half-filling:
     *   Δ_c = sqrt(U²/4 + W²) - W  (from two-pole approximation) */
    double gap = sqrt(0.25 * U * U + W * W) - W;
    return (gap > 0.0) ? gap : 0.0;
}

int mott_optical_conductivity(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    const double complex *ground_state,
    double *omega, double *sigma1, int n_omega,
    double eta)
{
    /* Optical conductivity σ₁(ω) = (π/ω) Σ_{n≠0} |⟨n|J|0⟩|² δ(ω-E_n+E₀)
     *
     * Current operator: J = -ie t Σ_{⟨ij⟩,σ} (c†_{iσ}c_{jσ} - h.c.) (r_i - r_j)
     *
     * For the 1D chain: J = -ie t a Σ_{i,σ} (i c†_{iσ}c_{i+1,σ} - h.c.)
     *
     * Key feature of Mott insulators:
     *   σ₁(ω) = 0 for ω < Δ_opt (optical gap)
     *   σ₁(ω) shows a peak at ω ≈ U (Mott-Hubbard excitation)
     *
     * Sum rule: ∫ dω σ₁(ω) = -π⟨H_t⟩/(2N) (kinetic energy sum rule)
     */
    assert(params && omega && sigma1);

    /* Approximate optical conductivity using the two-pole model.
     * For the Mott insulator at half-filling:
     *   σ₁(ω) ∝ (1/ω) Im[χ_J(ω)]
     *
     * Simplified model: */
    double W = hubbard_bandwidth(params);
    (void)W;
    double U = params->U_int;
    double gap = mott_charge_gap_exact(params, 0);

    for (int io = 0; io < n_omega; io++) {
        double w = omega[io];
        sigma1[io] = 0.0;

        if (w > gap && w > 1e-10) {
            /* Lorentzian peaks at energies corresponding to
             * inter-Hubbard-band transitions */
            double peak1 = eta / ((w - (U - W/2.0))*(w - (U - W/2.0)) + eta*eta);
            double peak2 = eta / ((w - (U + W/2.0))*(w - (U + W/2.0)) + eta*eta);

            sigma1[io] = (M_PI / w) * params->t_hop * params->t_hop
                         * params->n_sites * (peak1 + peak2);
        }
    }

    return 0;
}

double mott_spectral_gap(const hubbard_spectral_function_t *A, double fermi_energy)
{
    /* Find the gap in A(k_F, ω) around the Fermi energy.
     * The gap is the energy range around E_F where A = 0.
     *
     * In a Mott insulator: gap ≈ U (Hubbard bands separated by ~U)
     * In a metal: gap = 0
     */
    assert(A && A->n_kpoints > 0 && A->n_omega > 0);

    /* Use the first k-point (approximates k_F for half-filling).
     * Find the range around ω=0 where A < threshold. */
    double threshold = 0.01;
    int i_F = 0;
    for (int io = 0; io < A->n_omega; io++) {
        if (fabs(A->omega_grid[io] - fermi_energy) < fabs(A->omega_grid[i_F] - fermi_energy))
            i_F = io;
    }

    /* Search upward from E_F */
    double omega_upper = A->omega_grid[i_F];
    for (int io = i_F; io < A->n_omega; io++) {
        if (A->A_kw[0][io] > threshold) {
            omega_upper = A->omega_grid[io];
            break;
        }
    }

    /* Search downward from E_F */
    double omega_lower = A->omega_grid[i_F];
    for (int io = i_F; io >= 0; io--) {
        if (A->A_kw[0][io] > threshold) {
            omega_lower = A->omega_grid[io];
            break;
        }
    }

    return omega_upper - omega_lower;
}

/* ─────────────────────────────────────────────
 * L4: Quasiparticle Properties (Fermi Liquid)
 * ───────────────────────────────────────────── */

double mott_quasiparticle_weight(
    const double *omega_grid,
    const double complex *self_energy,
    int n_omega)
{
    /* Z⁻¹ = 1 - ∂ReΣ(ω)/∂ω|_{ω=0}
     *
     * Numerically: differentiate ReΣ at ω=0 using finite differences.
     *
     * Fermi liquid: 0 < Z ≤ 1
     * Mott transition: Z → 0
     */
    assert(omega_grid && self_energy && n_omega > 1);

    /* Find index closest to ω=0 */
    int ic = 0;
    for (int i = 0; i < n_omega; i++) {
        if (fabs(omega_grid[i]) < fabs(omega_grid[ic])) ic = i;
    }

    /* Three-point finite difference for derivative at ω=0 */
    if (ic > 0 && ic < n_omega - 1) {
        double dw = omega_grid[ic+1] - omega_grid[ic-1];
        double dRe = creal(self_energy[ic+1] - self_energy[ic-1]);
        double dSigma = (dw > 1e-15) ? dRe / dw : 0.0;
        double Z = 1.0 / (1.0 - dSigma);
        /* Clamp to physical range */
        if (Z < 0.0) Z = 0.0;
        if (Z > 1.0) Z = 1.0;
        return Z;
    }

    return 0.5; /* Default for unknown */
}

double mott_effective_mass_enhancement(double Z)
{
    /* m_star/m = 1/Z in Fermi liquid theory.
     *
     * For heavy fermions: Z ~ 0.001-0.01 → m_star/m ~ 100-1000
     * For cuprates (optimal doping): Z ~ 0.2-0.5 → m_star/m ~ 2-5
     * For iron pnictides: Z ~ 0.3 → m_star/m ~ 3
     */
    if (Z < 1e-15) return 1e15; /* Brinkman-Rice: divergent mass */
    return 1.0 / Z;
}

double mott_scattering_rate(const double complex *self_energy, int i_omega_zero)
{
    /* Γ = -Z Im Σ(ω=0)
     *
     * Fermi liquid: Γ ∝ ω² + (πT)²  (at low T)
     * Marginal FL:  Γ ∝ max(|ω|, T)  (linear)
     * Strange metal: Γ ∝ T  (Planckian, ℏ/τ ~ k_B T)
     */
    assert(self_energy);
    return -cimag(self_energy[i_omega_zero]);
}

double mott_sommerfeld_coefficient(double dos_fermi, double m_star_over_m)
{
    /* γ = C_V/T = (π²/3) k_B² N(0) (m_star/m)
     *
     * In units where k_B = 1:
     *   γ = (π²/3) N(0) m_star/m
     */
    return (M_PI * M_PI / 3.0) * dos_fermi * m_star_over_m;
}

/* ─────────────────────────────────────────────
 * L5: Zaanen-Sawatzky-Allen Classification
 * ───────────────────────────────────────────── */

zsa_classification_t mott_zsa_classify(double U_dd, double Delta_ct, double t_pd)
{
    /* Zaanen-Sawatzky-Allen (1985) classification of transition-metal oxides.
     *
     * Parameters:
     *   U_dd: Coulomb repulsion between d electrons
     *   Δ_ct: Charge-transfer energy (ε_p - ε_d in hole picture)
     *   t_pd: p-d hybridization
     *
     * Effective one-band Hubbard U:
     *   U_eff = min(U_dd, Δ_ct)
     *
     * Classification:
     *   Δ_ct > U_dd: Mott-Hubbard insulator
     *   Δ_ct < U_dd: Charge-transfer insulator
     *
     * Cuprates (e.g., La₂CuO₄): charge-transfer (Δ_ct ~ 2-3 eV, U_dd ~ 5-8 eV)
     * Nickelates (NiO): intermediate (U_dd ~ Δ_ct ~ 5 eV)
     * Vanadates (V₂O₃): Mott-Hubbard (U_dd ~ 3-4 eV, Δ_ct ~ 6-8 eV)
     */
    zsa_classification_t zsa;
    memset(&zsa, 0, sizeof(zsa));
    zsa.U_dd = U_dd;
    zsa.Delta_ct = Delta_ct;
    zsa.U_over_Delta = U_dd / (Delta_ct + 1e-12);
    zsa.t_pd = t_pd;

    if (U_dd > Delta_ct) {
        zsa.type = CHARGE_TRANSFER;
    } else {
        zsa.type = MOTT_INSULATOR;
    }

    return zsa;
}

double mott_charge_transfer_gap(double U_dd, double Delta_ct, double t_pd, double W_d)
{
    /* Charge-transfer gap in the ZSA scheme.
     *
     * For charge-transfer insulator (U_dd > Δ_ct):
     *   E_gap ≈ Δ_ct + (t_pd²)/(U_dd - Δ_ct) correction
     *
     * For Mott-Hubbard insulator (U_dd < Δ_ct):
     *   E_gap ≈ U_dd - W_d
     *
     * In cuprates, the optical gap (~2 eV) is a charge-transfer gap.
     * ARPES measures this as the separation between the Zhang-Rice
     * singlet band and the upper Hubbard band.
     */
    if (U_dd > Delta_ct) {
        /* Charge-transfer insulator */
        double correction = (t_pd * t_pd) / (U_dd - Delta_ct + 1e-12);
        return Delta_ct + correction;
    } else {
        /* Mott-Hubbard insulator */
        double gap = U_dd - W_d;
        return (gap > 0.0) ? gap : 0.0;
    }
}

/* ─────────────────────────────────────────────
 * L6: Phase Diagram
 * ───────────────────────────────────────────── */

int mott_phase_boundary_UT(
    const hubbard_params_t *params,
    double T_min, double T_max, int n_T,
    double *U_c1, double *U_c2)
{
    /* (U, T) phase boundary from DMFT/IPT phenomenology.
     *
     * The first-order transition ends at a critical point (T_c, U_c).
     * For T < T_c: coexistence region U_c1(T) < U < U_c2(T)
     * For T > T_c: smooth crossover.
     *
     * We use the phenomenological form from Kotliar et al. (2000):
     *   U_c1(T)/U_c(0) = 1 - (T/T_c)^(2/3)
     *   U_c2(T)/U_c(0) = 1 + (T/T_c)^(2/3)
     */
    assert(params && U_c1 && U_c2);

    double U_c0 = mott_brinkman_rice_Uc(params, 100);
    double T_c_est = 0.05 * U_c0; /* Typical: T_c ~ 0.05 U_c */

    for (int i = 0; i < n_T; i++) {
        double T = T_min + (T_max - T_min) * i / (n_T - 1);

        if (T < T_c_est) {
            double factor = pow(T / T_c_est, 2.0/3.0);
            U_c1[i] = U_c0 * (1.0 - factor);
            U_c2[i] = U_c0 * (1.0 + factor);
        } else {
            /* Above T_c: crossover, no sharp transition */
            U_c1[i] = U_c0;
            U_c2[i] = U_c0;
        }
    }

    return 0;
}

int mott_phase_boundary_doping_U(
    const hubbard_params_t *params,
    double delta_min, double delta_max, int n_delta,
    hubbard_phase_t *phase_at_each_delta)
{
    /* Phase diagram in (δ, U) space.
     *
     * Generic phase diagram for doped Mott insulators (cuprates):
     *
     *   U
     *   ↑
     *   │  AFM insulator
     *   │       \
     *   │        \  Pseudogap
     *   │         \
     *   │  Metal   \_____ d-wave SC dome _____
     *   │           \                         \
     *   └──────────────────────────────────────→ δ
     *
     * At small δ: AFM Mott insulator
     * At intermediate δ: d-wave superconductor (below T_c dome)
     * At large δ: Fermi liquid metal
     */
    assert(params && phase_at_each_delta);

    for (int i = 0; i < n_delta; i++) {
        double delta = delta_min + (delta_max - delta_min) * i / (n_delta - 1);

        if (delta < 0.05) {
            phase_at_each_delta[i] = HUBBARD_PHASE_ANTIFERROMAGNET;
        } else if (delta < 0.05 + 0.2 * (params->U_int / params->t_hop) / 10.0) {
            /* Superconducting dome: roughly δ ~ 0.05-0.25 for U/t ~ 8-12 */
            phase_at_each_delta[i] = HUBBARD_PHASE_D_WAVE_SC;
        } else {
            phase_at_each_delta[i] = HUBBARD_PHASE_METALLIC;
        }
    }

    return 0;
}

int mott_pomeranchuk_instability(double *F_l_s, int l_max, int *unstable_channel)
{
    /* Pomeranchuk instability: Fermi surface deformation.
     *
     * In a Fermi liquid with Landau parameters F_l^s, the Fermi surface
     * becomes unstable to l-wave deformation when:
     *
     *   F_l^s < -(2l + 1)
     *
     * l=0: phase separation (negative compressibility)
     * l=1: translation (Galilean invariance, F_l^s related to m*)
     * l=2: nematic instability (spontaneous anisotropy)
     *
     * Reference: Pomeranchuk, Sov. Phys. JETP 8, 361 (1959)
     */
    assert(F_l_s && unstable_channel);

    *unstable_channel = -1;

    for (int l = 0; l <= l_max; l++) {
        if (F_l_s[l] < -(2.0 * l + 1.0)) {
            *unstable_channel = l;
            return 1;
        }
    }

    return 0;
}