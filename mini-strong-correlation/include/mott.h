/*
 * mott.h — Mott Metal-Insulator Transition
 * =========================================
 *
 * The Mott transition is a correlation-driven metal-insulator transition
 * that occurs when the on-site Coulomb repulsion U overcomes the kinetic
 * energy (bandwidth W), causing electrons to localize despite the absence
 * of any band gap in the non-interacting system.
 *
 * Key Physics:
 *   - Mott criterion: U/W ≳ 1 for the transition
 *   - Mott-Hubbard gap: Δ ≈ U - W (charge excitation gap)
 *   - Brinkman-Rice transition: quasiparticle weight Z → 0 at U = U_c
 *   - Two types: Mott insulator (half-filling) vs charge-transfer insulator
 *
 * References:
 *   N.F. Mott, Proc. Phys. Soc. A 62, 416 (1949)
 *   N.F. Mott, Metal-Insulator Transitions (1974, 1990)
 *   Brinkman & Rice, Phys. Rev. B 2, 4302 (1970)
 *   Imada, Fujimori, Tokura, Rev. Mod. Phys. 70, 1039 (1998)
 *
 * Course Alignment:
 *   MIT 8.511 — Theory of Solids I
 *   Cambridge Part III — Strongly Correlated Systems
 *   ETH 402-0848 — Correlated Electron Systems
 */

#ifndef MOTT_H
#define MOTT_H

#include "hubbard.h"

/* ─────────────────────────────────────────────
 * L1: Core Definitions
 * ───────────────────────────────────────────── */

/** Classification of the insulating state. */
typedef enum {
    MOTT_INSULATOR       = 0,  /* Correlation-driven (Mott-Hubbard) insulator */
    CHARGE_TRANSFER      = 1,  /* p-d gap insulator (Zaanen-Sawatzky-Allen) */
    BAND_INSULATOR       = 2,  /* Conventional band insulator (filled bands) */
    ANDERSON_INSULATOR   = 3,  /* Disorder-driven localization */
    PEIERLS_INSULATOR    = 4,  /* Lattice distortion opens gap */
    SLATER_INSULATOR     = 5   /* Antiferromagnetic order opens gap */
} insulator_type_t;

/** Mott transition characterization.
 *
 *  The transition can be first-order (discontinuous jump in D, Z)
 *  or continuous (critical point at T=0 for 2D, finite T for 3D?).
 *  In infinite dimensions (DMFT), it is first-order at finite T
 *  with a coexistence region (hysteresis).
 */
typedef struct {
    double  U_critical;        /* Critical U for the transition */
    double  W_bandwidth;       /* Non-interacting bandwidth */
    double  U_over_W;          /* Ratio U/W — the Mott control parameter */
    double  charge_gap;        /* Δ_charge = E(N+1) + E(N-1) - 2E(N) */
    double  optical_gap;       /* Optical conductivity gap */
    double  double_occ_metal;  /* D in the metallic phase */
    double  double_occ_insulator; /* D in the insulating phase */
    double  quasiparticle_Z;   /* Quasiparticle spectral weight */
    double  effective_mass;    /* m_star/m = 1/Z */
    int     is_first_order;    /* 1 = first order, 0 = continuous */
    double  coexistence_range; /* Width of hysteresis region (first-order only) */
} mott_transition_t;

/** Zaanen-Sawatzky-Allen (ZSA) classification.
 *
 *  Distinguishes Mott-Hubbard from charge-transfer insulators
 *  based on the relative size of U (d-d Coulomb) vs Δ (p-d charge transfer).
 *
 *  ZSA diagram:
 *    U < Δ:  charge-transfer insulator (e.g., cuprates)
 *    U > Δ:  Mott-Hubbard insulator  (e.g., V₂O₃, NiO)
 */
typedef struct {
    double  U_dd;           /* On-site d-d Coulomb repulsion */
    double  Delta_ct;       /* Charge-transfer energy (p→d excitation) */
    double  U_over_Delta;   /* Ratio determining insulator type */
    double  t_pd;           /* p-d hopping integral */
    insulator_type_t type;  /* Resulting classification */
} zsa_classification_t;

/** Phase diagram point for the Mott system. */
typedef struct {
    double  temperature;    /* T / t */
    double  doping;         /* Hole doping δ = 1 - n */
    double  U;              /* Interaction */
    hubbard_phase_t phase;  /* Thermodynamic phase */
    double  order_parameter;/* e.g., staggered magnetization, SC gap */
} mott_phase_point_t;

/** DMFT-like quasiparticle properties. */
typedef struct {
    double  Z;              /* Quasiparticle weight Z = (1 - ∂ReΣ/∂ω)^{-1} */
    double  m_star;         /* Effective mass m_star/m = 1/Z */
    double  gamma;          /* Scattering rate Γ = -Z ImΣ(0) */
    double  epsilon_F;      /* Renormalized Fermi energy */
    double  specific_heat_coeff; /* γ = C_V/T ∝ m_star/m */
} mott_quasiparticle_t;

/* ─────────────────────────────────────────────
 * L2: Mott Criterion & Diagnostics
 * ───────────────────────────────────────────── */

/** Compute the Mott criterion ratio U/W.
 *
 *  The simplest criterion for the Mott transition:
 *    U/W ≪ 1  →  metallic (Fermi liquid)
 *    U/W ≳ 1  →  Mott insulating
 *
 *  However, this ignores lattice effects (frustration, orbital degeneracy)
 *  and is qualitative. The precise criterion depends on:
 *    - Lattice coordination number z
 *    - Doping level δ
 *    - Temperature
 *    - Orbital degeneracy N (larger N favors metallic state)
 *
 *  Complexity: O(N_k) for bandwidth computation
 *  Reference: Mott (1949), Hubbard (1964)
 */
double mott_criterion_ratio(const hubbard_params_t *params);

/** Compute the Hubbard-III approximation for the Mott gap.
 *
 *  Hubbard's third paper (1964) introduced the "alloy analogy"
 *  approximation: treat spin-σ electrons as moving in a static
 *  random potential from spin-σ̄ electrons.
 *
 *  The resulting Green's function has a two-pole structure:
 *    G(k,ω) ≈ (1 - n/2)/(ω - ε_k) + (n/2)/(ω - ε_k - U)
 *
 *  with a gap opening when U exceeds the bandwidth.
 *
 *  Complexity: O(N_k × N_ω)
 *  Reference: Hubbard, Proc. Roy. Soc. A 281, 401 (1964)
 */
int mott_hubbard_III_approximation(
    const hubbard_params_t *params,
    const double *omega_grid, int n_omega,
    double complex *G_av);

/** Compute the Brinkman-Rice transition point.
 *
 *  In the Gutzwiller approximation, the metallic state at half-filling
 *  undergoes a continuous transition at:
 *
 *    U_c = 8|ε̄| = 8 × (1/N)∑_k |ε_k|/2
 *
 *  where ε̄ is the average kinetic energy per site.
 *  At U = U_c: Z → 0, D → 0, m_star/m → ∞.
 *
 *  Complexity: O(N_k)
 *  Reference: Brinkman & Rice, Phys. Rev. B 2, 4302 (1970)
 */
double mott_brinkman_rice_Uc(const hubbard_params_t *params, int n_kpoints);

/** Compute the critical doping for the Mott transition at fixed U.
 *
 *  For U > U_c(BR), there exists a critical doping δ_c below which
 *  the system is insulating. The Gutzwiller approximation gives:
 *
 *    δ_c ≈ (1/2)(1 - U_c/U)  for U > U_c
 *
 *  Doped Mott insulators are the parent compounds of high-T_c cuprates.
 */
double mott_critical_doping(
    const hubbard_params_t *params, int n_kpoints);

/* ─────────────────────────────────────────────
 * L3: Gap Computations
 * ───────────────────────────────────────────── */

/** Compute the Mott-Hubbard charge gap via exact diagonalization.
 *
 *  Δ_c = E_0(N+1) + E_0(N-1) - 2E_0(N)
 *
 *  This is the energy required to create an electron-hole pair.
 *  In the large-U limit (half-filling): Δ_c ≈ U - W.
 *  In the metallic phase: Δ_c = 0 (in the thermodynamic limit).
 *
 *  Complexity: O(Lanczos) for each of N, N+1, N-1
 */
double mott_charge_gap_exact(
    const hubbard_params_t *params,
    int n_lanczos_steps);

/** Compute the optical gap from the optical conductivity σ₁(ω).
 *
 *  The optical conductivity is computed from the Kubo formula:
 *    σ₁(ω) = π/(ω) ∑_{n≠0} |⟨n|J|0⟩|² δ(ω - (E_n - E_0))
 *
 *  where J = -iet ∑_{⟨ij⟩,σ} (c†_{iσ}c_{jσ} - h.c.) is the current operator.
 *  The optical gap is the threshold for optical absorption.
 *
 *  Complexity: O(Lanczos + N_ω)
 */
int mott_optical_conductivity(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    const double complex *ground_state,
    double *omega, double *sigma1, int n_omega,
    double eta);

/** Compute the single-particle spectral gap from A(k,ω).
 *
 *  The gap in the spectral function A(k,ω) is the energy range
 *  around E_F where A(k,ω) = 0. This corresponds to the gap
 *  measured by ARPES or STM.
 *
 *  Returns: gap value (0 if no gap).
 */
double mott_spectral_gap(
    const hubbard_spectral_function_t *A,
    double fermi_energy);

/* ─────────────────────────────────────────────
 * L4: Quasiparticle Properties (Fermi Liquid Theory)
 * ───────────────────────────────────────────── */

/** Compute the quasiparticle weight Z from the self-energy.
 *
 *  Z⁻¹ = 1 - ∂ReΣ(ω)/∂ω|_{ω=0}
 *
 *  In a Fermi liquid: 0 < Z ≤ 1
 *  At the Mott transition: Z → 0 (Brinkman-Rice)
 *
 *  Z is the overlap between a bare electron and a quasiparticle:
 *    Z = |⟨ψ₀^{N+1}| c_k† |ψ₀^N⟩|²
 *
 *  Complexity: O(N_ω)
 */
double mott_quasiparticle_weight(
    const double *omega_grid,
    const double complex *self_energy,
    int n_omega);

/** Compute the effective mass enhancement m_star/m = 1/Z.
 *
 *  In heavy fermion systems: m_star/m ~ 100-1000
 *  In typical transition metal oxides: m_star/m ~ 2-10
 */
double mott_effective_mass_enhancement(double Z);

/** Compute the quasiparticle scattering rate Γ = -Z ImΣ(ω=0).
 *
 *  In a Fermi liquid at low T: Γ ∝ T² (from e-e scattering)
 *  In a marginal Fermi liquid: Γ ∝ T
 *  In a non-Fermi liquid: Γ ∝ T^α with α ≠ 2
 */
double mott_scattering_rate(
    const double complex *self_energy, int i_omega_zero);

/** Compute the Sommerfeld coefficient γ = C_V/T ∝ m_star/m.
 *
 *  In a Fermi liquid: γ = (π²/3) k_B² N(0) (m_star/m)
 *  where N(0) is the non-interacting DOS at E_F.
 *
 *  Enhanced γ is a hallmark of heavy fermion behavior.
 */
double mott_sommerfeld_coefficient(
    double dos_fermi, double m_star_over_m);

/* ─────────────────────────────────────────────
 * L5: Zaanen-Sawatzky-Allen Classification
 * ───────────────────────────────────────────── */

/** Perform the ZSA classification for a transition metal oxide.
 *
 *  Three-band (d-p) model:
 *    H = ε_d ∑ n_d + ε_p ∑ n_p + U_dd ∑ n_{d↑}n_{d↓}
 *      + t_pd ∑ (d†_σ p_σ + h.c.)
 *
 *  Parameters:
 *    U_dd    : d-orbital Coulomb repulsion
 *    Δ_ct    : ε_d - ε_p (charge-transfer energy)
 *    t_pd    : p-d hybridization
 *
 *  Classification:
 *    U_dd < Δ_ct: charge-transfer insulator
 *    U_dd > Δ_ct: Mott-Hubbard insulator
 *
 *  Reference: Zaanen, Sawatzky, Allen, Phys. Rev. Lett. 55, 418 (1985)
 */
zsa_classification_t mott_zsa_classify(
    double U_dd, double Delta_ct, double t_pd);

/** Compute the charge-transfer gap in the ZSA scheme.
 *
 *  For a charge-transfer insulator:
 *    E_gap ≈ Δ_ct (the p→d excitation energy)
 *
 *  For a Mott-Hubbard insulator:
 *    E_gap ≈ U_dd - W_d (the d→d excitation energy)
 *
 *  In cuprates (charge-transfer insulators), the gap is ~2 eV,
 *  corresponding to the O 2p → Cu 3d charge-transfer excitation.
 */
double mott_charge_transfer_gap(
    double U_dd, double Delta_ct, double t_pd, double W_d);

/* ─────────────────────────────────────────────
 * L6: Phase Diagram
 * ───────────────────────────────────────────── */

/** Compute the Mott transition phase boundary in (U, T) space.
 *
 *  The DMFT phase diagram shows:
 *    - At T=0: continuous transition at U = U_c2 (or first-order at U_c1)
 *    - At finite T: first-order line ending at a critical point (T_c, U_c)
 *    - Coexistence region: U_c1(T) < U < U_c2(T)
 *
 *  This function computes U_c1(T) and U_c2(T) using the iterated
 *  perturbation theory (IPT) solver within DMFT.
 */
int mott_phase_boundary_UT(
    const hubbard_params_t *params,
    double T_min, double T_max, int n_T,
    double *U_c1, double *U_c2);

/** Compute the phase diagram in (δ, U) space at T=0.
 *
 *  At small doping (δ ≪ 1), the system can be a superconductor.
 *  At large doping, it recovers the Fermi liquid.
 *  This is the generic phase diagram for cuprate superconductors.
 */
int mott_phase_boundary_doping_U(
    const hubbard_params_t *params,
    double delta_min, double delta_max, int n_delta,
    hubbard_phase_t *phase_at_each_delta);

/** Compute the Pomeranchuk instability (Fermi surface deformation).
 *
 *  In a Fermi liquid, the Landau parameter F_l^s determines stability.
 *  When F_l^s < -(2l+1), the Fermi surface becomes unstable to deformation.
 *  This can drive a nematic phase transition in correlated materials.
 */
int mott_pomeranchuk_instability(
    double *F_l_s, int l_max,
    int *unstable_channel);

#endif /* MOTT_H */
