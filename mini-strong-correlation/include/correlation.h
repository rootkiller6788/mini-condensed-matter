/*
 * correlation.h — General Strong Correlation Concepts
 * =====================================================
 *
 * This header unifies the concepts spanning multiple strong correlation
 * topics: Green's functions, self-energy, Luttinger liquid theory,
 * heavy fermion physics, density wave instabilities, and the general
 * framework of non-Fermi liquid behavior.
 *
 * References:
 *   Nozières, Theory of Interacting Fermi Systems (1964)
 *   Pines & Nozières, The Theory of Quantum Liquids (1966)
 *   Mahan, Many-Particle Physics (2000)
 *   Coleman, Introduction to Many-Body Physics (2015)
 *
 * Course Alignment:
 *   MIT 8.513 — Many-Body Theory for Condensed Matter
 *   Stanford PHYSICS 372 — Quantum Many-Body Physics
 *   Cambridge Part III — Quantum Condensed Matter
 *   ETH 402-0844 — Quantum Many-Body Theory
 */

#ifndef CORRELATION_H
#define CORRELATION_H

#include <stddef.h>
#include <complex.h>

/* ─────────────────────────────────────────────
 * L1: Fermi Liquid Theory Definitions
 * ───────────────────────────────────────────── */

/** Landau Fermi liquid parameters.
 *
 *  Landau's Fermi liquid theory describes interacting fermions in
 *  terms of weakly interacting quasiparticles. The interaction is
 *  parametrized by the Landau parameters F_l^{s,a}:
 *
 *    f_{pp'} = (1/N(0)) ∑_l [F_l^s + F_l^a σ·σ'] P_l(cos θ_{pp'})
 *
 *  where N(0) is the DOS at the Fermi level.
 *
 *  Key predictions:
 *    m_star/m = 1 + F_1^s/3
 *    χ = (m_star/m) / (1 + F_0^a)  χ_0  (spin susceptibility)
 *    κ = (m_star/m) / (1 + F_0^s)  κ_0  (compressibility)
 *    C_V = (m_star/m) C_V^0             (specific heat)
 */
typedef struct {
    double  F0_s;        /* Compression (density) channel */
    double  F0_a;        /* Spin channel (Stoner) */
    double  F1_s;        /* Effective mass channel */
    double  F1_a;        /* Spin-current channel */
    double  F2_s;        /* Quadrupolar channel */
    double  F2_a;
} landau_parameters_t;

/** Quasiparticle properties in a Fermi liquid. */
typedef struct {
    double  m_star_over_m;     /* Effective mass ratio */
    double  Z;                 /* Quasiparticle weight */
    double  v_F_star;          /* Renormalized Fermi velocity */
    double  chi_over_chi0;     /* Enhanced spin susceptibility */
    double  kappa_over_kappa0; /* Enhanced compressibility */
    double  C_V_over_C_V0;     /* Enhanced specific heat */
    double  F0_s;              /* Landau parameter */
    double  F0_a;              /* Stoner parameter */
    int     is_fermi_liquid;   /* 1 if FL theory valid, 0 if NFL */
} fermi_liquid_properties_t;

/* ─────────────────────────────────────────────
 * L2: Green's Functions & Self-Energy
 * ───────────────────────────────────────────── */

/** Single-particle Green's function G(k, ω) in the complex plane.
 *
 *  The retarded Green's function:
 *    G^R(k, ω) = 1 / (ω - ε_k - Σ^R(k, ω))
 *
 *  The spectral function:
 *    A(k, ω) = -(1/π) Im G^R(k, ω)
 *
 *  satisfies the sum rule: ∫ dω A(k, ω) = 1.
 */
typedef struct {
    int             n_k;
    int             n_omega;
    double         *k_values;      /* Momentum grid */
    double         *omega_values;  /* Frequency grid */
    double complex **G;            /* G(k,ω) [n_k × n_omega] */
    double         **A;            /* A(k,ω) [n_k × n_omega] */
} greens_function_kw_t;

/** Self-energy Σ(k, ω).
 *
 *  The self-energy encodes all interaction effects beyond the
 *  independent-particle picture. Its real part shifts the energy,
 *  its imaginary part gives the lifetime:
 *
 *    Re Σ(k, ω): energy shift (mass renormalization)
 *    Im Σ(k, ω): inverse quasiparticle lifetime τ^{-1}
 *
 *  Fermi liquid at low T, ω:
 *    Im Σ(ω, T) ∝ ω² + (πk_B T)²  (ω² + T² behavior)
 *
 *  Marginal Fermi liquid:
 *    Im Σ(ω, T) ∝ max(|ω|, T)  (linear in energy)
 */
typedef struct {
    int             n_omega;
    double         *omega;
    double complex *Sigma;       /* Σ(ω) */
    double          offset;      /* Re Σ(∞) = Hartree-Fock shift */
} self_energy_t;

/** Compute the free (non-interacting) Green's function.
 *
 *  G₀(k, ω) = 1/(ω + iη sgn(ω) - ε_k)
 *
 *  where η → 0⁺ is the infinitesimal broadening.
 *
 *  Complexity: O(N_k × N_ω)
 */
int correlation_free_greens_function(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double eta,
    greens_function_kw_t *G0);

/** Compute the full Green's function from the self-energy.
 *
 *  G(k, ω) = 1 / (ω + iη - ε_k - Σ(k, ω))
 *
 *  This is the Dyson equation. Given the non-interacting G₀ and
 *  the self-energy Σ, the full G contains all correlation physics.
 *
 *  The spectral function A(k,ω) = -(1/π) Im G(k,ω) is directly
 *  comparable to ARPES experiments.
 */
int correlation_full_greens_function(
    const greens_function_kw_t *G0,
    const self_energy_t *Sigma,
    greens_function_kw_t *G_full);

/** Extract the quasiparticle dispersion from A(k,ω).
 *
 *  The peak position of A(k,ω) as a function of k gives the
 *  renormalized band dispersion E*(k):
 *
 *    E*(k) = ε_k + Re Σ(k, E*(k))
 *
 *  The width of the peak gives the scattering rate Γ_k = -Im Σ(k, E*(k)).
 *
 *  Complexity: O(N_k × N_ω)
 */
int correlation_quasiparticle_dispersion(
    const greens_function_kw_t *A,
    double *E_star, double *width, int n_k);

/* ─────────────────────────────────────────────
 * L3: Luttinger Theorem & Sum Rules
 * ───────────────────────────────────────────── */

/** Verify the Luttinger sum rule (Luttinger theorem).
 *
 *  The volume enclosed by the Fermi surface is determined by the
 *  electron density n, independent of interactions:
 *
 *    V_FS / (2π)^d = n  (spin-1/2 fermions)
 *
 *  This holds for any Fermi liquid and is a topological property
 *  of the Green's function singularity.
 *
 *  The Luttinger theorem is equivalent to:
 *    Im ∫ dω Σ(k, ω) ∂G(k, ω)/∂ω = 0
 *
 *  which means the Fermi surface volume is preserved by interactions.
 *
 *  Complexity: O(N_k × N_ω)
 *  Reference: Luttinger, Phys. Rev. 119, 1153 (1960)
 *            Luttinger & Ward, Phys. Rev. 118, 1417 (1960)
 */
int correlation_luttinger_theorem_check(
    const greens_function_kw_t *G,
    double *fermi_volume, double *density);

/** Check the f-sum rule (particle number conservation).
 *
 *  ∫ dω A(k, ω) = 1   for each k
 *
 *  This is an exact sum rule following from the fermion anticommutation
 *  relations. Any approximation should satisfy it.
 *
 *  The first moment sum rule:
 *    ∫ dω ω A(k, ω) = ε_k + Re Σ_HF(k)
 *
 *  Complexity: O(N_k × N_ω)
 */
double correlation_f_sum_rule_check(
    const greens_function_kw_t *A, int ik);

/** Check the compressibility sum rule.
 *
 *  The charge compressibility κ = ∂n/∂μ determines the
 *  long-wavelength density response:
 *
 *    κ = 2 ∫ dω A(k_F, ω) / ω
 *
 *  Divergent κ signals a phase separation instability.
 */
double correlation_compressibility_sum_rule(
    const greens_function_kw_t *A, int ik_F);

/* ─────────────────────────────────────────────
 * L4: Non-Fermi Liquid & Strange Metal
 * ───────────────────────────────────────────── */

/** Non-Fermi liquid classification.
 *
 *  When Landau's Fermi liquid theory breaks down, the system
 *  enters a non-Fermi liquid (NFL) regime characterized by
 *  anomalous temperature and frequency dependences.
 */
typedef enum {
    NFL_MARGINAL_FL     = 0,  /* Marginal Fermi liquid: Im Σ ∝ max(|ω|, T) */
    NFL_LUTTINGER       = 1,  /* Luttinger liquid (1D): power-law singularities */
    NFL_QUANTUM_CRITICAL = 2, /* Near QCP: ω/T scaling */
    NFL_ANDERSON_LOCALIZED = 3, /* Disorder-driven localization */
    NFL_STRANGE_METAL   = 4,  /* Strange metal: linear-T resistivity */
    NFL_ORBITAL_SELECTIVE = 5 /* Orbital-selective Mott transition */
} nfl_class_t;

/** Strange metal properties.
 *
 *  The strange metal phase, observed in cuprates, heavy fermions,
 *  and iron-based superconductors, is characterized by:
 *    - Linear-T resistivity: ρ(T) = ρ₀ + A T
 *    - Planckian dissipation: ℏ/τ ≈ k_B T
 *    - T-linear specific heat at low T
 *    - Absence of quasiparticle peaks in ARPES
 */
typedef struct {
    double  A_coefficient;      /* ρ(T) = ρ₀ + A T */
    double  planckian_ratio;    /* ℏ/(τ k_B T) */
    double  specific_heat_gamma;/* C_V/T */
    double  hall_angle_cot;     /* cot Θ_H ∝ T² (cuprate scaling) */
    double  resistivity_exponent; /* ρ ∝ T^α */
    nfl_class_t classification;
} strange_metal_properties_t;

/** Check for marginal Fermi liquid behavior.
 *
 *  MFL self-energy (phenomenological, Varma et al. 1989):
 *    Σ(ω, T) ∝ ω ln(x/ω_c) - iπx/2
 *
 *  where x = max(|ω|, πT). This gives:
 *    - Linear-T resistivity
 *    - ω/T scaling in optical conductivity
 *    - T ln T contribution to specific heat
 *
 *  Reference: Varma, Littlewood, Schmitt-Rink, Abrahams, RMP 1989
 */
int correlation_marginal_fl_self_energy(
    double omega, double T,
    double coupling, double cutoff,
    double complex *Sigma);

/** Compute the Planckian dissipation bound.
 *
 *  ℏ/τ ≤ α k_B T   with α ≈ 1 (Planckian bound)
 *
 *  In strange metals, the scattering rate saturates this bound,
 *  suggesting a fundamental limit to quasiparticle lifetimes.
 *  This is related to the Sachdev-Ye-Kitaev (SYK) model where
 *  the bound is exactly saturated.
 *
 *  Reference: Hartnoll, Nature Physics 11, 54 (2015)
 *            Bruin et al., Science 339, 804 (2013)
 */
double correlation_planckian_bound(double T, double tau);

/* ─────────────────────────────────────────────
 * L5: Luttinger Liquid (1D)
 * ───────────────────────────────────────────── */

/** Luttinger liquid parameters.
 *
 *  In 1D, the Fermi liquid breaks down and is replaced by the
 *  Luttinger liquid (Tomonaga-Luttinger model), characterized by
 *  the Luttinger parameter K and the charge/spin velocities.
 *
 *  K < 1: repulsive interactions (enhanced CDW)
 *  K > 1: attractive interactions (enhanced superconducting)
 *  K = 1: non-interacting (Fermi gas)
 *
 *  The Hubbard model at low energy maps to a Luttinger liquid with:
 *    K = π / [2 arccos(-Δ)]  where Δ is the gap parameter from Bethe ansatz
 *
 *  Reference: Haldane, J. Phys. C 14, 2585 (1981)
 *            Giamarchi, Quantum Physics in One Dimension (2004)
 */
typedef struct {
    double  K_rho;       /* Charge Luttinger parameter */
    double  K_sigma;     /* Spin Luttinger parameter (usually 1 for SU(2)) */
    double  v_rho;       /* Charge velocity */
    double  v_sigma;     /* Spin velocity */
    double  v_F;         /* Bare Fermi velocity */
    int     is_spin_gapped; /* 1 if spin gap opens */
} luttinger_liquid_params_t;

/** Compute the Luttinger parameter K from the compressibility.
 *
 *  K = π v_F κ / 2  (where κ = ∂n/∂μ is the compressibility)
 *
 *  Alternatively, from the long-wavelength density correlation:
 *    ⟨ρ(x) ρ(0)⟩ ∝ K/(π² x²)
 */
double correlation_luttinger_K_from_hubbard(
    double U, double t, double filling);

/** Compute the single-particle density of states in a Luttinger liquid.
 *
 *  ρ(ω) ∝ |ω|^α   where α = (K + 1/K - 2)/4
 *
 *  This power-law suppression of the DOS at the Fermi level
 *  (pseudogap) replaces the Fermi liquid's finite DOS.
 *  STM tunneling experiments measure dI/dV ∝ |V|^α.
 */
double correlation_luttinger_dos_exponent(double K);

/** Compute the momentum distribution in a Luttinger liquid.
 *
 *  n(k) ≈ 1/2 - C |k - k_F|^α sgn(k - k_F)
 *
 *  No discontinuity at k_F (unlike Fermi liquid).
 *  The power-law singularity replaces the Fermi step.
 */
int correlation_luttinger_nk(
    double K, double *k, int nk_pts,
    double *nk_data);

/* ─────────────────────────────────────────────
 * L6: Heavy Fermion Systems
 * ───────────────────────────────────────────── */

/** Heavy fermion parameters.
 *
 *  Heavy fermion compounds (e.g., CeCu₆, UBe₁₃, YbRh₂Si₂) exhibit
 *  quasiparticles with effective masses 100-1000 times the bare
 *  electron mass, due to the Kondo effect on a lattice of f-electron
 *  moments (the Kondo lattice).
 */
typedef struct {
    double  T_K;           /* Kondo temperature (single-impurity) */
    double  T_coh;         /* Coherence temperature (lattice) */
    double  T_FL;          /* Fermi liquid crossover temperature */
    double  m_star;        /* Effective mass ratio m_star/m */
    double  gamma;         /* Sommerfeld coefficient (J/mol·K²) */
    double  A;             /* Resistivity coefficient ρ = ρ₀ + AT² */
    double  Kadowaki_Woods; /* A/γ² ratio (universal ~ 10⁻⁵ μΩ cm mol² K²/mJ²) */
    double  chi_0;         /* Pauli susceptibility */
    double  Wilson_ratio;  /* R_W = (π² k_B²)/(3 μ_B²) χ/γ */
} heavy_fermion_params_t;

/** Compute the Kondo temperature from the Anderson model.
 *
 *  T_K ≈ (D U / 2)^{1/2} exp(-π U / (8 Γ) + π Γ / (2 U))
 *
 *  where Γ = π V² ρ(0) is the hybridization width and D is the
 *  half-bandwidth. This is the Haldane scaling formula for the
 *  Anderson impurity model.
 *
 *  Complexity: O(1)
 *  Reference: Haldane, Phys. Rev. Lett. 40, 416 (1978)
 */
double correlation_kondo_temperature(
    double U, double Gamma, double half_bandwidth);

/** Compute the Kadowaki-Woods ratio A/γ².
 *
 *  Kadowaki & Woods (1986) discovered that the ratio of the T²
 *  resistivity coefficient A to the square of the Sommerfeld
 *  coefficient γ is universal across many heavy fermion compounds:
 *
 *    A/γ² ≈ 10⁻⁵ μΩ cm mol² K² / mJ²
 *
 *  This universality reflects the common Fermi liquid origin.
 *  In the periodic Anderson model:
 *    A/γ² = (81/4π²)(ℏ/e²)(k_B^2 a³ / N_A²)
 *
 *  Reference: Kadowaki & Woods, Solid State Commun. 58, 507 (1986)
 */
double correlation_kadowaki_woods_ratio(
    double A_coefficient, double gamma);

/** Compute the Wilson ratio R_W = (π² k_B²/3μ_B²) χ(0)/γ.
 *
 *  For a free Fermi gas: R_W = 1
 *  For heavy fermions:   R_W ≈ 2 (enhanced spin fluctuations)
 *  For nearly-FM systems: R_W ≫ 1 (approaching Stoner instability)
 *
 *  R_W = 1/(1 + F_0^a) measures the spin-enhancement relative
 *  to the mass enhancement.
 */
double correlation_wilson_ratio(
    double chi_spin, double gamma);

/** Compute the coherence temperature for the Kondo lattice.
 *
 *  In the Kondo lattice (periodic array of f-moments), individual
 *  Kondo screening at each site gives way to collective coherence
 *  below T_coh, forming a heavy Fermi liquid:
 *
 *    T_coh ≈ T_K / F   where F ~ 5-10 depends on lattice details
 *
 *  Below T_coh: Fermi liquid with heavy quasiparticles
 *  T_coh < T < T_K: incoherent Kondo scattering (single-impurity-like)
 */
double correlation_coherence_temperature(
    double T_K, double carrier_density, double mass_enhancement);

/* ─────────────────────────────────────────────
 * L7: Charge & Spin Density Waves
 * ───────────────────────────────────────────── */

/** Charge density wave (CDW) order parameter.
 *
 *  A CDW is a periodic modulation of the electron density:
 *    ρ(x) = ρ₀ + Δ cos(Q·x + φ)
 *
 *  where Q = 2k_F is the nesting vector (for 1D, Peierls instability).
 *  The order parameter Δ opens a gap at the Fermi surface.
 *
 *  The Peierls transition temperature in mean-field:
 *    T_P^{MF} ≈ (2e^γ/π) W exp(-1/λ)  where λ is e-ph coupling
 *
 *  For the checkerboard CDW on the square lattice (Q=(π,π)):
 *    Δ_CDW = (1/N) ∑_i (-1)^{x_i+y_i} ⟨n_i⟩
 */
typedef struct {
    double  amplitude;       /* CDW order parameter Δ */
    double  wavevector[3];   /* Ordering wavevector Q */
    double  phase;           /* Sliding phase */
    double  gap;             /* Single-particle gap */
    int     is_commensurate; /* 1 if Q/G ∈ Q (pinned by lattice) */
} cdw_order_parameter_t;

/** Compute the CDW susceptibility χ_CDW(Q, ω).
 *
 *  χ_CDW(Q, ω) = -i ∫ dt e^{iωt} ⟨[ρ_Q(t), ρ_{-Q}(0)]⟩
 *
 *  In RPA (random phase approximation):
 *    χ_CDW(Q, ω) = χ₀(Q, ω) / [1 - U χ₀(Q, ω)]
 *
 *  where χ₀ is the Lindhard function. The CDW instability occurs
 *  when 1 - U χ₀(Q, 0) = 0 (Stoner-like criterion).
 *
 *  Reference: Grüner, Density Waves in Solids (1994)
 */
int correlation_cdw_susceptibility(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double Q, double U,
    double complex *chi_CDW);

/** Compute the spin density wave (SDW) order parameter.
 *
 *  SDW is the magnetic analog of CDW:
 *    S^z(x) = S cos(Q·x + φ)
 *
 *  For the 2D Hubbard model at half-filling, the AFM (Q=(π,π))
 *  is a special case of an SDW with commensurate wavevector.
 *
 *  The SDW instability criterion in RPA:
 *    1 + U χ₀(Q, 0) = 0  (Stoner criterion for magnetism)
 */
int correlation_sdw_susceptibility(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double Q, double U,
    double complex *chi_SDW);

/** Compute the Lindhard function (bare polarization bubble).
 *
 *  χ₀(q, ω) = (1/N) ∑_k (f(ε_k) - f(ε_{k+q})) / (ω + iη + ε_k - ε_{k+q})
 *
 *  This is the fundamental building block for RPA susceptibilities.
 *  In 1D at 2k_F, χ₀ diverges logarithmically at T=0 (Peierls instability).
 *
 *  Complexity: O(N_k × N_ω)
 *  Reference: Lindhard, Kgl. Danske Videnskab. Selskab 28, 8 (1954)
 */
int correlation_lindhard_function(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double q, double T, double mu, double eta,
    double complex *chi0);

/** Compute the nesting function for a given dispersion.
 *
 *  Perfect nesting means ε_k = -ε_{k+Q} for all k, which leads to
 *  a divergence in χ₀(Q, ω=0) and a CDW/SDW instability at T=0
 *  for arbitrarily weak interactions (for 1D) or small U (for 2D
 *  square lattice at half-filling).
 */
double correlation_nesting_quality(
    double *k_dispersion, int n_k,
    double Q);

#endif /* CORRELATION_H */
