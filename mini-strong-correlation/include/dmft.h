/*
 * dmft.h — Dynamical Mean Field Theory (DMFT)
 * ============================================
 *
 * DMFT is the state-of-the-art method for strongly correlated electron
 * systems. It maps the lattice problem onto an effective impurity model
 * subject to a self-consistency condition, becoming exact in the limit
 * of infinite spatial dimensions (d→∞).
 *
 * Key idea:
 *   1. The lattice self-energy Σ(k,ω) → Σ(ω) (local, k-independent)
 *   2. The lattice Green's function determines the impurity bath
 *   3. The impurity model is solved to obtain Σ(ω)
 *   4. Self-consistency: G_imp(ω) = G_loc(ω)
 *
 * Self-consistency equations (Bethe lattice, semi-circular DOS):
 *   G₀^{-1}(ω) = ω + μ - t² G_loc(ω)
 *   G_imp(ω) = impurity_solver(G₀^{-1}(ω))
 *   G_loc(ω) = G_imp(ω)  (self-consistency)
 *
 * References:
 *   Metzner & Vollhardt, Phys. Rev. Lett. 62, 324 (1989)
 *   Georges & Kotliar, Phys. Rev. B 45, 6479 (1992)
 *   Georges, Kotliar, Krauth, Rozenberg, Rev. Mod. Phys. 68, 13 (1996)
 *
 * Course Alignment:
 *   MIT 8.514 — Strongly Correlated Systems
 *   Rutgers — DMFT School (Kotliar, Vollhardt, Lichtenstein)
 *   ETH 402-0848 — Correlated Electron Systems
 */

#ifndef DMFT_H
#define DMFT_H

#include <stddef.h>
#include <complex.h>

/* ─────────────────────────────────────────────
 * L1: Core Data Types
 * ───────────────────────────────────────────── */

/** DMFT self-consistency configuration. */
typedef struct {
    double  U;              /* Hubbard interaction */
    double  mu;             /* Chemical potential (μ = U/2 at half-filling) */
    double  beta;           /* Inverse temperature β = 1/T */
    double  half_bandwidth; /* D = W/2 (half-bandwidth for Bethe lattice) */
    int     n_omega;        /* Number of Matsubara frequencies */
    int     n_tau;          /* Number of imaginary-time points */
    int     max_iter;       /* Maximum DMFT iterations */
    double  tolerance;      /* Convergence tolerance */
    double  mixing;         /* Linear mixing parameter for self-energy */
    int     solver_type;    /* 0=IPT, 1=ED, 2=NCA, 3=CT-QMC */
} dmft_config_t;

/** Impurity solver types. */
typedef enum {
    DMFT_SOLVER_IPT    = 0,  /* Iterated Perturbation Theory */
    DMFT_SOLVER_ED     = 1,  /* Exact Diagonalization (discrete bath) */
    DMFT_SOLVER_NCA    = 2,  /* Non-Crossing Approximation */
    DMFT_SOLVER_CTQMC  = 3   /* Continuous-Time Quantum Monte Carlo */
} dmft_solver_type_t;

/** Green's function on the Matsubara axis.
 *
 *  Matsubara frequencies: ω_n = (2n+1)π/β for fermions
 *
 *  The Matsubara Green's function G(iω_n) is the Fourier transform
 *  of the imaginary-time Green's function G(τ).
 */
typedef struct {
    int             n_omega;
    double         *iomega;        /* Matsubara frequencies ω_n [n_omega] */
    double complex *G;             /* G(iω_n) [n_omega] */
    double          beta;
} dmft_matsubara_gf_t;

/** Self-energy on the imaginary axis. */
typedef struct {
    int             n_omega;
    double complex *Sigma;         /* Σ(iω_n) [n_omega] */
} dmft_self_energy_t;

/** Weiss mean field G₀(iω_n) — the effective medium.
 *
 *  G₀^{-1}(iω_n) = iω_n + μ - Δ(iω_n)
 *  where Δ(iω_n) is the hybridization function describing the
 *  dynamical mean field (electron bath).
 */
typedef struct {
    int             n_omega;
    double complex *G0;            /* Weiss field G₀(iω_n) [n_omega] */
    double complex *Delta;         /* Hybridization Δ(iω_n) [n_omega] */
} dmft_weiss_field_t;

/** Real-frequency spectral function. */
typedef struct {
    int      n_omega;
    double  *omega_real;           /* Real frequency grid [n_omega] */
    double  *A_loc;                /* Local spectral function A(ω) [n_omega] */
    double  *A_imp;                /* Impurity spectral function [n_omega] */
    double   Z;                    /* Quasiparticle weight */
    double   quasiparticle_peak;   /* Height of QP peak at ω=0 */
} dmft_spectral_t;

/** DMFT self-consistency results. */
typedef struct {
    dmft_matsubara_gf_t G_loc;     /* Converged local Green's function */
    dmft_self_energy_t  Sigma;     /* Converged self-energy */
    dmft_weiss_field_t  G0;        /* Converged Weiss field */
    dmft_spectral_t     spectral;  /* Real-frequency spectral function */
    double  double_occupancy;      /* ⟨n_↑ n_↓⟩ */
    double  kinetic_energy;        /* Kinetic energy */
    double  potential_energy;      /* Interaction energy */
    int     n_iterations;          /* Number of iterations to converge */
    int     converged;             /* 1 = converged */
    double  final_error;           /* Final |G_new - G_old| */
} dmft_results_t;

/** Phase diagram data from DMFT. */
typedef struct {
    int      n_U;                  /* Number of U values */
    int      n_T;                  /* Number of T values */
    double  *U_values;
    double  *T_values;
    double **Z_matrix;             /* Z(U,T) — quasiparticle weight */
    double **D_matrix;             /* D(U,T) — double occupancy */
    int    **phase;                /* 0=metal, 1=insulator, 2=coexistence */
    double   U_c1;                 /* Lower critical U (spinodal of metal) */
    double   U_c2;                 /* Upper critical U (spinodal of insulator) */
    double   T_c;                  /* Critical temperature of the first-order line */
} dmft_phase_diagram_t;

/* ─────────────────────────────────────────────
 * L2: DMFT Self-Consistency Loop
 * ───────────────────────────────────────────── */

/** Initialize DMFT with the Bethe lattice (infinite-d) self-consistency.
 *
 *  For the Bethe lattice with semi-circular DOS ρ(ε) = (2/πD)√(1-(ε/D)²):
 *    G₀^{-1}(iω_n) = iω_n + μ - (D²/4) G_loc(iω_n)
 *
 *  This is the simplest DMFT self-consistency and is used as the
 *  standard testbed for impurity solvers.
 */
int dmft_init_bethe(
    dmft_config_t *config,
    dmft_matsubara_gf_t *G_loc,
    dmft_self_energy_t *Sigma);

/** DMFT self-consistency step for the Bethe lattice.
 *
 *  Given Σ(iω_n), compute the new G_loc:
 *    G_loc(iω_n) = ∫ dε ρ(ε) / (iω_n + μ - ε - Σ(iω_n))
 *
 *  For the Bethe lattice (semi-circular DOS):
 *    G_loc(iω_n) = G_bethe(iω_n + μ - Σ(iω_n))
 *
 *  where G_bethe(z) = 2(z - √(z² - D²)) / D².
 *
 *  Complexity: O(N_ω)
 *  Reference: Georges et al., RMP 68, 13 (1996), Eq. (55)
 */
int dmft_self_consistency_bethe(
    const dmft_config_t *config,
    const dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_new);

/** DMFT self-consistency for generic lattice DOS.
 *
 *  G_loc(iω_n) = ∫ dε ρ(ε) / (iω_n + μ - ε - Σ(iω_n))
 *
 *  Uses the Hilbert transform (Kramers-Kronig):
 *    G_loc(iω_n) = ∫_{-∞}^{∞} dω A(ω) / (iω_n - ω)
 *
 *  where A(ω) = -(1/π) Im[∫ dε ρ(ε) / (ω + iη + μ - ε - Σ(ω))]
 *
 *  Complexity: O(N_ω × N_ε)
 */
int dmft_self_consistency_generic(
    const dmft_config_t *config,
    const double *dos_grid, const double *dos_values, int n_dos,
    const dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_new);

/* ─────────────────────────────────────────────
 * L3: IPT Impurity Solver
 * ───────────────────────────────────────────── */

/** Iterated Perturbation Theory (IPT) impurity solver.
 *
 *  IPT is the simplest DMFT impurity solver. It uses second-order
 *  perturbation theory in U for the self-energy:
 *
 *    Σ(iω_n) = U n/2 + A Σ^{(2)}(iω_n) / (1 - B Σ^{(2)}(iω_n))
 *
 *  where Σ^{(2)} is the second-order self-energy diagram:
 *
 *    Σ^{(2)}(τ) = -U² G₀(τ)² G₀(-τ)
 *
 *  The coefficients A, B are fixed by the atomic limit and
 *  the high-frequency expansion (Kajueter-Kotliar interpolation).
 *
 *  IPT is qualitatively correct for the Mott transition at half-filling
 *  and has the correct atomic limit, but fails in the strongly
 *  correlated metallic regime at large doping.
 *
 *  Complexity: O(N_ω log N_ω) per iteration (using FFT for convolution)
 *  Reference: Kajueter & Kotliar, Phys. Rev. Lett. 77, 131 (1996)
 */
int dmft_ipt_solver(
    const dmft_config_t *config,
    const dmft_weiss_field_t *G0,
    dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_imp);

/** Compute second-order self-energy Σ^{(2)}(τ) = -U² G₀(τ)² G₀(-τ).
 *
 *  This is the "skeleton diagram" for the self-energy in terms of
 *  the full Green's function (skeleton expansion).
 *
 *  For the half-filled particle-hole symmetric case:
 *    G₀(τ) = -G₀(β - τ)  (anti-symmetry)
 */
int dmft_second_order_self_energy(
    const dmft_config_t *config,
    const dmft_matsubara_gf_t *G0,
    dmft_self_energy_t *Sigma2);

/** Apply Kajueter-Kotliar interpolation for IPT.
 *
 *  The bare second-order result Σ^{(2)} has the wrong atomic limit.
 *  The interpolation fixes this:
 *
 *    Σ(ω) = U n/2 + A Σ^{(2)}(ω) / (1 - B Σ^{(2)}(ω))
 *
 *  where A = n(1-n/2)/(n₀(1-n₀/2))  ensures correct high-frequency limit
 *    and B = (1-n/2)U + μ - ε_d)/(n₀(1-n₀/2)U²)  ensures correct atomic limit
 *
 *  n₀ = n(U=0) = 1/2 at half-filling (particle-hole symmetric).
 */
int dmft_kajueter_kotliar_interpolation(
    const dmft_config_t *config,
    const dmft_self_energy_t *Sigma2,
    dmft_self_energy_t *Sigma_ipt);

/* ─────────────────────────────────────────────
 * L4: DMFT Self-Consistency Loop
 * ───────────────────────────────────────────── */

/** Run the full DMFT self-consistency loop.
 *
 *  Algorithm:
 *    1. Initialize Σ = 0 (or from previous run)
 *    2. Compute G_loc from Σ via self-consistency
 *    3. Compute G₀^{-1} = G_loc^{-1} + Σ
 *    4. Solve impurity model → new Σ
 *    5. Mix: Σ_new = α Σ_imp + (1-α) Σ_old
 *    6. Check convergence: |Σ_new - Σ_old| < tol
 *    7. Goto 2 if not converged
 *
 *  Returns: converged DMFT solution.
 */
int dmft_run_self_consistency(
    dmft_config_t *config,
    dmft_results_t *results);

/** Compute real-frequency quantities from Matsubara data.
 *
 *  Analytic continuation from imaginary to real axis via Padé approximants
 *  or Maximum Entropy method (MEM).
 *
 *  Here we use a simple Padé approximant for the Green's function.
 *
 *  Complexity: O(N_ω³) for Padé
 */
int dmft_analytic_continuation(
    const dmft_matsubara_gf_t *G_mat,
    dmft_spectral_t *spectral,
    int n_real_omega, double omega_max);

/** Compute double occupancy from the Green's function and self-energy.
 *
 *  D = ⟨n_↑ n_↓⟩ = (1/β) ∑_{n} Σ(iω_n) G(iω_n) / U
 *    = (1/β) ∑_{n} [G(iω_n) - G₀(iω_n)] / (U G₀(iω_n) G(iω_n))
 *
 *  via the Galitskii-Migdal formula:
 *    D = (1/U) [E_pot] = (1/U) (1/β) ∑_n Σ(iω_n) G(iω_n) e^{iω_n 0⁺}
 */
double dmft_double_occupancy(
    const dmft_config_t *config,
    const dmft_matsubara_gf_t *G,
    const dmft_self_energy_t *Sigma);

/** Compute the quasiparticle weight Z from the self-energy.
 *
 *  Z⁻¹ = 1 - Im Σ(iω₀) / ω₀  (at the first Matsubara frequency)
 *
 *  For a Fermi liquid, Z approaches a constant as T → 0.
 *  At the Mott transition, Z → 0.
 */
double dmft_quasiparticle_weight(
    const dmft_self_energy_t *Sigma, double beta);

/* ─────────────────────────────────────────────
 * L5: Hilbert Transform & Kramers-Kronig
 * ───────────────────────────────────────────── */

/** Compute the Hilbert transform of the DOS.
 *
 *  G(z) = ∫ dε ρ(ε) / (z - ε)
 *
 *  This is the non-interacting Green's function in terms of the DOS.
 *  For the Bethe lattice, this has a closed form:
 *    G(z) = 2(z - √(z² - D²)) / D²
 *
 *  For a generic DOS, numerical integration is required.
 *
 *  Complexity: O(N_ω × N_ε)
 */
int dmft_hilbert_transform(
    const double *eps, const double *dos, int n_eps,
    const double complex *z, int n_z,
    double complex *G_z);

/** Compute the semi-circular (Bethe lattice) Green's function.
 *
 *  G_bethe(z) = 2(z - √(z² - D²)) / D²
 *
 *  with the branch cut chosen on the real axis [-D, D].
 *  The imaginary part gives the semi-circular DOS:
 *    A(ω) = (2/πD) √(1 - (ω/D)²)  for |ω| < D
 *
 *  Complexity: O(1) per frequency
 */
double complex dmft_bethe_greens_function(
    double complex z, double half_bandwidth);

/** Compute the DOS from the Green's function (inverse Hilbert).
 *
 *  ρ(ω) = -(1/π) Im G(ω + i0⁺)
 *
 *  This gives the interacting DOS from the local Green's function.
 */
int dmft_greens_to_dos(
    const double complex *G, int n_omega,
    double *dos);

/** Compute the real part from the imaginary part (Kramers-Kronig).
 *
 *  Re G(ω) = (1/π) P ∫ dω' Im G(ω') / (ω' - ω)
 *
 *  This is the standard dispersion relation. The principal value
 *  integral is computed via numerical integration with the singularity
 *  subtraction method.
 */
int dmft_kramers_kronig(
    const double *omega, const double *Im_G, int n_omega,
    double *Re_G);

/* ─────────────────────────────────────────────
 * L6: Impurity Model — Anderson Impurity
 * ───────────────────────────────────────────── */

/** Single-impurity Anderson model (SIAM) parameters.
 *
 *  H_SIAM = ∑_{kσ} ε_k c†_{kσ} c_{kσ} + ∑_σ ε_d d†_σ d_σ
 *         + U n_{d↑} n_{d↓} + ∑_{kσ} (V_k d†_σ c_{kσ} + h.c.)
 *
 *  This is the effective impurity model that DMFT maps the lattice
 *  problem onto. The hybridization function Δ(ω) = π ∑_k |V_k|² δ(ω-ε_k)
 *  encodes the effect of the lattice (the "dynamical mean field").
 *
 *  Reference: Anderson, Phys. Rev. 124, 41 (1961)
 */
typedef struct {
    double  epsilon_d;     /* Impurity level ε_d */
    double  U;             /* Impurity Coulomb repulsion */
    int     n_bath;        /* Number of bath levels (for ED solver) */
    double *bath_energies; /* Bath energies ε_k [n_bath] */
    double *bath_hoppings; /* Hybridization V_k [n_bath] */
} dmft_anderson_model_t;

/** Fit the Anderson impurity model to the Weiss field G₀.
 *
 *  The discrete bath parameters {ε_k, V_k} are determined by
 *  minimizing:
 *    χ² = ∑_n |G₀^{-1}(iω_n) - G_anderson^{-1}(iω_n)|²
 *
 *  For the ED solver, this is the "discretization" step.
 *  Typically n_bath = 4-8 sites give reasonable accuracy.
 *
 *  Reference: Caffarel & Krauth, Phys. Rev. Lett. 72, 1545 (1994)
 */
int dmft_fit_anderson_model(
    const dmft_config_t *config,
    const dmft_weiss_field_t *G0,
    dmft_anderson_model_t *aim);

/** Exact diagonalization solver for the Anderson impurity model.
 *
 *  Diagonalize the finite Anderson Hamiltonian exactly and compute
 *  the impurity Green's function:
 *
 *    G_imp(iω_n) = (1/Z) ∑_{mn} |⟨m|d_σ|n⟩|²
 *                   (e^{-βE_m} + e^{-βE_n}) / (iω_n + E_m - E_n)
 *
 *  Complexity: O(bath_dim³) exponential in n_bath
 *  Reference: Caffarel & Krauth (1994)
 */
int dmft_ed_impurity_solver(
    const dmft_config_t *config,
    const dmft_anderson_model_t *aim,
    dmft_matsubara_gf_t *G_imp,
    dmft_self_energy_t *Sigma);

/* ─────────────────────────────────────────────
 * L7: DMFT Phase Diagram
 * ───────────────────────────────────────────── */

/** Scan the (U, T) phase diagram using DMFT+IPT.
 *
 *  For each (U, T), run the DMFT self-consistency and classify:
 *    Z > 0.1: metallic
 *    Z < 0.01: insulating
 *    hysteresis in Z: coexistence region
 *
 *  The phase diagram shows:
 *    - A first-order metal-insulator transition line ending at (U_c, T_c)
 *    - A crossover at high T
 *
 *  Complexity: O(n_U × n_T × DMFT_iterations × N_ω)
 */
int dmft_phase_diagram(
    dmft_config_t *base_config,
    const double *U_values, int n_U,
    const double *T_values, int n_T,
    dmft_phase_diagram_t *phase_diagram);

/** Compute hysteresis loop by sweeping U up and down at fixed T.
 *
 *  Starting from the metallic (or insulating) solution and
 *  adiabatically changing U reveals the coexistence region:
 *    Increasing U: metallic → insulator at U_c2
 *    Decreasing U: insulator → metal at U_c1
 *    U_c1 < U_c2 → first-order transition
 */
int dmft_hysteresis_sweep(
    dmft_config_t *config,
    double U_start, double U_end, double dU,
    dmft_results_t *results_forward,
    dmft_results_t *results_backward,
    int *n_steps);

#endif /* DMFT_H */
