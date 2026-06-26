/*
 * hubbard.h — Hubbard Model of Correlated Electrons
 * ==================================================
 *
 * The Hubbard model is the fundamental minimal model for strongly
 * correlated electron systems. It captures the competition between
 * kinetic energy (delocalization) and Coulomb repulsion (localization).
 *
 * Hamiltonian:
 *   H = -t ∑_{⟨ij⟩,σ} (c†_{iσ} c_{jσ} + h.c.) + U ∑_i n_{i↑} n_{i↓}
 *
 * First term: hopping (kinetic energy, favors metallic state)
 * Second term: on-site Coulomb repulsion (favors insulating state)
 *
 * References:
 *   J. Hubbard, Proc. Roy. Soc. A 276, 238 (1963)
 *   Lieb & Wu, Phys. Rev. Lett. 20, 1445 (1968) — exact 1D solution
 *   M. Imada, A. Fujimori, Y. Tokura, Rev. Mod. Phys. 70, 1039 (1998)
 *
 * Course Alignment:
 *   MIT 8.511 — Theory of Solids I
 *   Stanford PHYSICS 370 — Condensed Matter Physics
 *   Berkeley PHYS 242 — Strongly Correlated Electrons
 *   Oxford CMT — Quantum Many-Body Theory
 */

#ifndef HUBBARD_H
#define HUBBARD_H

#include <stddef.h>
#include <complex.h>

/* ─────────────────────────────────────────────
 * L1: Core Definitions — Data Types
 * ───────────────────────────────────────────── */

/** Lattice topology for the Hubbard model.
 *
 *  Each lattice defines the connectivity (hopping matrix t_ij) and
 *  single-particle dispersion ε(k). The choice of lattice dramatically
 *  affects the ground state: the 2D square lattice at half-filling
 *  has an antiferromagnetic Mott insulator ground state for any U>0
 *  (perfect nesting), while the triangular lattice may remain metallic
 *  (geometric frustration).
 */
typedef enum {
    HUBBARD_LATTICE_1D_CHAIN      = 0,  /* N sites in a 1D line */
    HUBBARD_LATTICE_2D_SQUARE     = 1,  /* Nx × Ny square lattice */
    HUBBARD_LATTICE_2D_TRIANGULAR = 2,  /* Triangular (geometrically frustrated) */
    HUBBARD_LATTICE_2D_HONEYCOMB = 3,  /* Honeycomb (graphene-like, Dirac points) */
    HUBBARD_LATTICE_BETHE         = 4   /* Bethe lattice (infinite coordination, DMFT exact) */
} hubbard_lattice_t;

/** Boundary conditions for finite clusters. */
typedef enum {
    HUBBARD_BC_OPEN          = 0,  /* Open boundary conditions */
    HUBBARD_BC_PERIODIC      = 1,  /* Periodic (Born–von Karman) */
    HUBBARD_BC_ANTIPERIODIC  = 2   /* Anti-periodic (π-flux through boundary) */
} hubbard_bc_t;

/** Single-site Fock state.
 *
 *  Each site can be in one of four states:
 *    EMPTY:  |0⟩       (no electron)
 *    UP:     |↑⟩       (one spin-up electron)
 *    DOWN:   |↓⟩       (one spin-down electron)
 *    DOUBLE: |↑↓⟩      (two electrons, opposite spins)
 *
 *  The energy cost of DOUBLE relative to singly-occupied states is U.
 */
typedef enum {
    HUBBARD_SITE_EMPTY  = 0,
    HUBBARD_SITE_UP     = 1,
    HUBBARD_SITE_DOWN   = 2,
    HUBBARD_SITE_DOUBLE = 3
} hubbard_site_state_t;

/** Physical parameters of the Hubbard model.
 *
 *  Key dimensionless parameter: U/W (ratio of interaction to bandwidth).
 *  Mott criterion: U/W ≳ 1 for metal-insulator transition at half-filling.
 */
typedef struct {
    int              n_sites;       /* Total number of lattice sites */
    int              n_electrons;   /* Total electron number (n_up + n_down) */
    double           t_hop;         /* Nearest-neighbor hopping t (energy unit) */
    double           U_int;         /* On-site Hubbard repulsion U */
    double           t_prime;       /* Next-nearest-neighbor hopping t' */
    double           t_doubleprime; /* Third-neighbor hopping t'' */
    double           mu;            /* Chemical potential μ */
    hubbard_lattice_t lattice;      /* Lattice topology */
    hubbard_bc_t      bc;           /* Boundary condition */
    int              dim_x;         /* Number of sites in x-direction */
    int              dim_y;         /* Number of sites in y-direction (1 for 1D) */
} hubbard_params_t;

/** A single Fock basis state specified by occupation numbers.
 *
 *  Each site i has occupation encoded as 2 bits:
 *    bits[2*i]   = 1 if spin-up electron present
 *    bits[2*i+1] = 1 if spin-down electron present
 *
 *  So:
 *    00 = empty, 10 = up, 01 = down, 11 = double
 *
 *  The state is normalized by convention.
 */
typedef struct {
    int     n_sites;
    int     n_up;      /* Total number of spin-up electrons */
    int     n_down;    /* Total number of spin-down electrons */
    int    *occ_bits;  /* 2*n_sites bits encoding occupations */
} hubbard_basis_state_t;

/** Sparse matrix element for the Hubbard Hamiltonian.
 *
 *  The Hamiltonian in the occupation-number basis is extremely sparse:
 *  each row has at most O(N_sites) non-zero entries (hopping connects
 *  only states differing by one electron hop; interaction is diagonal).
 */
typedef struct {
    int             row;
    int             col;
    double complex  value;
} hubbard_matrix_element_t;

/** Observables computed from the Hubbard model ground state.
 *
 *  These are the key physical quantities that characterize the
 *  correlated electron state and diagnose the Mott transition.
 */
typedef struct {
    double  total_energy;       /* ⟨H⟩                   — ground state energy */
    double  kinetic_energy;     /* ⟨H_t⟩                 — hopping energy */
    double  potential_energy;   /* ⟨H_U⟩                 — interaction energy */
    double  double_occupancy;   /* ⟨n_{i↑} n_{i↓}⟩      — double occupancy */
    double  spin_correlation_nn;/* ⟨S^z_i S^z_j⟩_nn     — nearest-neighbor spin correlation */
    double  charge_gap;         /* Δ_c = E(N+1)+E(N-1)-2E(N) — Mott gap */
    double  spin_gap;           /* Δ_s = E(S=1) - E(S=0) — spin excitation gap */
    double  compressibility;    /* κ = ∂²E/∂N²          — charge compressibility */
    double  quasiparticle_weight;/* Z — spectral weight at Fermi level */
} hubbard_observables_t;

/** Single-particle Green's function G_ij(ω).
 *
 *  The retarded Green's function is defined as:
 *    G^R_{ij}(ω) = ⟨0| c_i (1/(ω + iη - (H - E_0))) c†_j |0⟩
 *                + ⟨0| c†_i (1/(ω + iη + (H - E_0))) c_j |0⟩
 */
typedef struct {
    int             n_sites;
    int             n_omega;
    double         *omega_grid;    /* Real frequency grid [n_omega] */
    double complex *G_loc;        /* Local Green's function G_ii(ω) [n_omega] */
    double          beta;          /* Inverse temperature β = 1/k_B T */
} hubbard_greens_function_t;

/** Spectral function A(k,ω) = -(1/π) Im G(k,ω).
 *
 *  A(k,ω) gives the probability of adding/removing an electron with
 *  momentum k and energy ω. In a Fermi liquid, A(k,ω) has a sharp
 *  quasiparticle peak of weight Z at ω = E(k), plus incoherent background.
 *  At the Mott transition, the quasiparticle peak vanishes (Z → 0).
 */
typedef struct {
    int      n_kpoints;
    int      n_omega;
    double  *k_grid;       /* Momentum path [n_kpoints] */
    double  *omega_grid;   /* Frequency grid [n_omega] */
    double **A_kw;         /* A(k,ω) = -Im G(k,ω)/π  [n_kpoints][n_omega] */
} hubbard_spectral_function_t;

/** Phase classification for the Hubbard model ground state. */
typedef enum {
    HUBBARD_PHASE_METALLIC        = 0,  /* Fermi liquid metal */
    HUBBARD_PHASE_MOTT_INSULATOR  = 1,  /* Mott insulator (half-filling, large U) */
    HUBBARD_PHASE_BAND_INSULATOR  = 2,  /* Band insulator (away from half-filling) */
    HUBBARD_PHASE_ANTIFERROMAGNET = 3,  /* AFM ordered Mott insulator */
    HUBBARD_PHASE_D_WAVE_SC       = 4,  /* d-wave superconductor (doped Mott insulator) */
    HUBBARD_PHASE_CHARGE_ORDER    = 5   /* Charge-ordered state */
} hubbard_phase_t;

/* ─────────────────────────────────────────────
 * L1: Construction & Dispersion
 * ───────────────────────────────────────────── */

/** Initialize Hubbard model parameters.
 *
 *  Sets up the canonical Hubbard model with hopping t and interaction U.
 *  The ratio U/t (or U/W) is the fundamental control parameter.
 *
 *  Complexity: O(1)
 *  Theorem: Hubbard (1963) — this is the minimal model for correlated electrons.
 */
hubbard_params_t hubbard_params_create(
    int n_sites, double t_hop, double U_int,
    hubbard_lattice_t lattice, hubbard_bc_t bc);

/** Set the chemical potential.
 *
 *  At half-filling on a bipartite lattice with particle-hole symmetry,
 *  μ = U/2 exactly (from the transformation c_{i↑} → (-1)^i c†_{i↑}).
 *
 *  Complexity: O(1)
 */
void hubbard_set_chemical_potential(
    hubbard_params_t *params, double mu);

/** Compute single-particle dispersion ε(k) = -2t ∑_{δ} cos(k·δ).
 *
 *  For the 2D square lattice: ε(kx,ky) = -2t (cos kx + cos ky) + 4t' cos kx cos ky
 *  For the 1D chain:       ε(k)    = -2t cos k
 *  For the Bethe lattice:  ε(ε)    = -2t for |ε| < 2t (semi-circular DOS after transform)
 *
 *  Complexity: O(1)
 *  Reference: Ashcroft & Mermin Ch. 10
 */
double hubbard_dispersion(
    const hubbard_params_t *params,
    double kx, double ky);

/** Compute the non-interacting bandwidth W.
 *
 *  W = max(ε_k) - min(ε_k) is crucial because the Mott criterion
 *  depends on U/W (or more precisely U/D where D = W/2 is half-bandwidth).
 *
 *  For 2D square lattice: W = 8t (at t'=0)
 *  For 1D chain:           W = 4t
 *
 *  Complexity: O(N_k) where N_k is the k-point sampling for the maximum search
 *  Reference: Hubbard (1964), Proc. Roy. Soc. A 281, 401
 */
double hubbard_bandwidth(const hubbard_params_t *params);

/** Compute the non-interacting density of states at the Fermi level.
 *
 *  ρ(0) = (1/N) ∑_k δ(ε_k - μ)
 *  For the 2D square lattice at half-filling: ρ(0) has a van Hove singularity.
 *
 *  Complexity: O(N_k) k-point sampling
 *  Reference: Economou, Green's Functions in Quantum Physics
 */
double hubbard_dos_fermi_level(const hubbard_params_t *params, int n_kpoints);

/** Compute the full non-interacting density of states ρ(ε).
 *
 *  For the Bethe lattice (infinite coordination z→∞):
 *    ρ(ε) = (1/(2π t²)) √(4t² - ε²)    for |ε| < 2t
 *
 *  This semi-circular DOS is the exact DMFT limit and is used as
 *  the default input for DMFT calculations.
 *
 *  Complexity: O(N_ε)
 */
int hubbard_density_of_states(
    const hubbard_params_t *params,
    double *epsilon_grid, double *dos, int n_eps);

/* ─────────────────────────────────────────────
 * L2: Fock Space Construction
 * ───────────────────────────────────────────── */

/** Count the number of basis states for given (N_sites, N_up, N_down).
 *
 *  The dimension of the Fock space sector is:
 *    dim = C(N_sites, N_up) × C(N_sites - N_up, N_down)
 *        = N_sites! / (N_up! N_down! (N_sites - N_up - N_down)!)
 *
 *  For N_sites=8, half-filling (N_up=N_down=4): dim = 4900
 *  For N_sites=12, half-filling: dim = 853776  (near the ED limit)
 *
 *  Complexity: O(1) using precomputed binomial coefficients
 */
unsigned long hubbard_basis_dimension(
    int n_sites, int n_up, int n_down);

/** Generate all basis states with fixed N_up and N_down.
 *
 *  Uses lexicographic generation to enumerate all Fock states.
 *  The basis is stored in a compact integer encoding (2 bits per site).
 *  States are ordered by total spin z-projection S^z = (N_up - N_down)/2.
 *
 *  Complexity: O(dim × N_sites)
 *  Reference: Lin & Gubernatis, Computers in Physics 7, 400 (1993)
 */
int hubbard_generate_basis(
    int n_sites, int n_up, int n_down,
    hubbard_basis_state_t *basis);

/** Find the index of a basis state (reverse lookup).
 *
 *  Given a Fock state, find its position in the sorted basis.
 *  Uses binary search for O(log dim) lookup.
 */
int hubbard_find_state_index(
    const hubbard_basis_state_t *basis,
    int basis_size,
    const hubbard_basis_state_t *target);

/** Encode/decode site state from the 2-bit-per-site representation. */
hubbard_site_state_t hubbard_get_site_state(
    const hubbard_basis_state_t *state, int site);

void hubbard_set_site_state(
    hubbard_basis_state_t *state, int site, hubbard_site_state_t st);

/* ─────────────────────────────────────────────
 * L3: Hamiltonian Construction
 * ───────────────────────────────────────────── */

/** Build the Hubbard Hamiltonian matrix in the occupation-number basis.
 *
 *  H_{mn} = ⟨m| H |n⟩ where |n⟩ are Fock states.
 *  The matrix is extremely sparse:
 *    - Diagonal: U × (number of doubly-occupied sites) - μ × N
 *    - Off-diagonal: -t for states connected by one electron hop
 *
 *  Hamiltonian matrix size = basis_size × basis_size (typically too large
 *  to store densely; use sparse representation or Lanczos directly).
 *
 *  Complexity: O(basis_size × N_sites) for matrix-vector products
 *  Reference: Dagotto, Rev. Mod. Phys. 66, 763 (1994)
 */
int hubbard_hamiltonian_matvec(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    const double complex *vec_in,
    double complex *vec_out);

/** Compute the diagonal part of H: U × n_{i↑} n_{i↓} for each state.
 *
 *  This is exact since n_{i↑} n_{i↓} is diagonal in the occupation basis.
 *
 *  Complexity: O(basis_size × N_sites)
 */
void hubbard_diagonal_energy(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    double *E_diag);

/** Compute the hopping matrix action H_t |ψ⟩.
 *
 *  For each state |n⟩ and each nearest-neighbor pair ⟨i,j⟩:
 *    If site i occupied (spin σ) and site j empty:
 *      Add contribution -t to state with electron hopped i→j
 *
 *  Complexity: O(basis_size × N_bonds)
 */
void hubbard_hopping_matvec(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    const double complex *vec_in,
    double complex *vec_out);

/** Get the neighbor list for a given lattice site.
 *
 *  Returns the number of neighbors and fills the neighbor array.
 *  Depends on lattice type and boundary conditions.
 *
 *  Complexity: O(1) per call
 */
int hubbard_get_neighbors(
    const hubbard_params_t *params,
    int site,
    int *neighbors);

/* ─────────────────────────────────────────────
 * L4: Symmetries & Transformations
 * ───────────────────────────────────────────── */

/** Apply the particle-hole transformation.
 *
 *  For bipartite lattices at half-filling:
 *    c_{iσ} → (-1)^i c†_{iσ}
 *  maps the Hubbard model to itself with
 *    t → t,  U → U,  μ → U - μ
 *
 *  At μ = U/2, the model is particle-hole symmetric.
 *  This symmetry relates the attractive (U < 0) and repulsive (U > 0) models.
 *
 *  Complexity: O(1)
 *  Theorem: Particle-hole symmetry of the Hubbard model (Hubbard 1963)
 */
int hubbard_particle_hole_transform(
    const hubbard_params_t *params,
    hubbard_params_t *transformed);

/** Check whether the system is at half-filling.
 *
 *  Half-filling: n = N_e / (2 × N_sites) = 1
 *  This is the most interesting regime for Mott physics.
 */
int hubbard_is_half_filling(const hubbard_params_t *params);

/** Compute total spin operators expectation values.
 *
 *  S^z = (1/2) ∑_i (n_{i↑} - n_{i↓})
 *  S^+ = ∑_i c†_{i↑} c_{i↓}
 *
 *  The Hubbard Hamiltonian commutes with total S^z and S².
 *  Ground states can be classified by total spin S.
 */
double hubbard_total_Sz(
    const hubbard_basis_state_t *state);

/* ─────────────────────────────────────────────
 * L5: Exact Diagonalization — Lanczos Algorithm
 * ───────────────────────────────────────────── */

/** Compute the ground state via Lanczos iteration.
 *
 *  The Lanczos algorithm constructs a tridiagonal matrix T in the
 *  Krylov subspace K_m = span{|v₀⟩, H|v₀⟩, H²|v₀⟩, ..., H^{m-1}|v₀⟩}.
 *
 *  Algorithm:
 *    |v₀⟩ = random normalized vector
 *    β₀ = 0, |v₋₁⟩ = 0
 *    for j = 0, 1, ..., m-1:
 *      |w⟩ = H|v_j⟩ - β_j|v_{j-1}⟩
 *      α_j = ⟨v_j|w⟩
 *      |w⟩ = |w⟩ - α_j|v_j⟩
 *      β_{j+1} = ‖w‖
 *      |v_{j+1}⟩ = |w⟩ / β_{j+1}
 *
 *  The lowest eigenvalue of T approximates E₀.
 *  Typically m=100-200 iterations suffice for convergence.
 *
 *  Complexity: O(m × basis_size × N_bonds)
 *  Reference: Lanczos, J. Res. Nat. Bur. Stand. 45, 255 (1950)
 *            Dagotto, Rev. Mod. Phys. 66, 763 (1994)
 */
double hubbard_lanczos_ground_state(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    int n_lanczos_steps,
    double complex *ground_state_vec);

/** Compute excited states via the Lanczos method with reorthogonalization.
 *
 *  After finding |ψ₀⟩, the first excited state is obtained by
 *  Lanczos on the subspace orthogonal to |ψ₀⟩.
 *
 *  Complexity: O(m × basis_size × N_bonds)
 */
double hubbard_lanczos_excited_state(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    int n_excited,
    int n_lanczos_steps,
    const double complex *ground_state_vec,
    double complex *excited_state_vec);

/** Compute the full spectrum using dense diagonalization (small clusters only).
 *
 *  For N_sites ≤ 8, full diagonalization via Householder + QR is feasible.
 *  Returns all eigenvalues in ascending order.
 *
 *  Complexity: O(basis_size³)
 */
int hubbard_full_diagonalization(
    const hubbard_params_t *params,
    const hubbard_basis_state_t *basis,
    int basis_size,
    double *eigenvalues);

/* ─────────────────────────────────────────────
 * L6: Physical Observables
 * ───────────────────────────────────────────── */

/** Compute the double occupancy D = (1/N) ∑_i ⟨n_{i↑} n_{i↓}⟩.
 *
 *  Double occupancy is the key observable for diagnosing the Mott transition:
 *    Metal (U≪W):    D ≈ n²/4  (uncorrelated, each site independently occupied)
 *    Mott insulator: D → 0     (electrons localized, no double occupation)
 *
 *  At half-filling, the Brinkman-Rice transition (Gutzwiller approximation)
 *  predicts D ∝ (1 - U/U_c) near the transition, with U_c = 8|ε̄|.
 *
 *  Reference: Brinkman & Rice, Phys. Rev. B 2, 4302 (1970)
 */
double hubbard_double_occupancy(
    const hubbard_params_t *params,
    const double complex *wavefunction,
    const hubbard_basis_state_t *basis,
    int basis_size);

/** Compute nearest-neighbor spin correlation ⟨S^z_i S^z_j⟩.
 *
 *  S^z_i = (1/2)(n_{i↑} - n_{i↓})
 *  For the Heisenberg limit (U ≫ t, half-filling):
 *    ⟨S^z_i S^z_j⟩_nn → -0.4431 (1D chain, Bethe ansatz exact)
 *    ⟨S^z_i S^z_j⟩_nn → -0.3347 (2D square, QMC)
 *
 *  Negative value indicates antiferromagnetic correlations.
 */
double hubbard_spin_correlation_nn(
    const hubbard_params_t *params,
    const double complex *wavefunction,
    const hubbard_basis_state_t *basis,
    int basis_size);

/** Compute momentum distribution n(k) = ⟨c†_{kσ} c_{kσ}⟩.
 *
 *  In a Fermi liquid, n(k) has a discontinuity of size Z at k_F
 *  (Luttinger theorem). In a Mott insulator, the discontinuity vanishes
 *  and n(k) becomes a smooth function.
 *
 *  Reference: Luttinger, Phys. Rev. 119, 1153 (1960)
 */
int hubbard_momentum_distribution(
    const hubbard_params_t *params,
    const double complex *wavefunction,
    const hubbard_basis_state_t *basis,
    int basis_size,
    double *n_k, int n_kpoints);

/** Compute the charge gap Δ_c = E(N+1) + E(N-1) - 2E(N).
 *
 *  In a metal: Δ_c = 0 (gapless charge excitations)
 *  In a Mott insulator: Δ_c ≈ U - W (Mott-Hubbard gap)
 *
 *  Complexity: O(3 × Lanczos cost)
 */
double hubbard_charge_gap(
    const hubbard_params_t *params,
    int n_electrons,
    int n_lanczos_steps);

/** Compute the spin gap Δ_s = E(S=1) - E(S=0) at fixed N.
 *
 *  In a Mott insulator, the spin gap may be zero even when the charge
 *  gap is large — this spin-charge separation is a hallmark of strong
 *  correlations.
 */
double hubbard_spin_gap(
    const hubbard_params_t *params,
    int n_lanczos_steps);

/** Compute all observables in one pass for the ground state. */
hubbard_observables_t hubbard_compute_observables(
    const hubbard_params_t *params,
    const double complex *wavefunction,
    const hubbard_basis_state_t *basis,
    int basis_size,
    int n_lanczos_steps);

/** Classify the ground state phase based on observables. */
hubbard_phase_t hubbard_classify_phase(
    const hubbard_params_t *params,
    const hubbard_observables_t *obs);

/* ─────────────────────────────────────────────
 * L7: Green's Functions & Spectral Properties
 * ───────────────────────────────────────────── */

/** Compute the retarded Green's function using the Lanczos continued-fraction method.
 *
 *  G^R_{ij}(ω) = ⟨ψ₀| c_i 1/(ω + iη - (H - E₀)) c†_j |ψ₀⟩
 *              + ⟨ψ₀| c†_j 1/(ω + iη + (H - E₀)) c_i |ψ₀⟩
 *
 *  This is the electron-addition + electron-removal Green's function
 *  (also called the single-particle Green's function).
 *
 *  Method: For each term, run Lanczos with initial vector c†_j|ψ₀⟩
 *  (or c_i|ψ₀⟩) and express the matrix element as a continued fraction:
 *
 *    G(ω) = ⟨v₀|v₀⟩ / (ω + iη - a₀ - b₁²/(ω + iη - a₁ - b₂²/(...)))
 *
 *  Complexity: O(N_ω × n_lanczos × basis_size × N_bonds)
 *  Reference: Dagotto, Rev. Mod. Phys. 66, 763 (1994), Sec. V
 */
int hubbard_greens_function(
    const hubbard_params_t *params,
    const double complex *ground_state,
    const hubbard_basis_state_t *basis,
    int basis_size,
    int site_i, int site_j,
    const double *omega_grid, int n_omega,
    double eta,
    int n_lanczos_steps,
    double complex *G_ij);

/** Compute the local Green's function G_loc(ω) = G_ii(ω).
 *
 *  This is the key quantity for DMFT: the local Green's function
 *  must equal the impurity Green's function in the self-consistency
 *  condition.
 *
 *  The local Green's function contains all local correlation effects.
 *  Its imaginary part gives the local spectral function:
 *    A_loc(ω) = -(1/π) Im G_loc(ω)
 */
int hubbard_local_greens_function(
    const hubbard_params_t *params,
    const double complex *ground_state,
    const hubbard_basis_state_t *basis,
    int basis_size,
    const double *omega_grid, int n_omega,
    double eta,
    int n_lanczos_steps,
    hubbard_greens_function_t *G_loc);

/** Compute the self-energy from the Dyson equation.
 *
 *  Σ(k,ω) = G₀^{-1}(k,ω) - G^{-1}(k,ω)
 *
 *  where G₀(k,ω) = 1/(ω + iη - ε_k + μ) is the non-interacting
 *  Green's function.
 *
 *  In DMFT, the self-energy is assumed to be local (k-independent):
 *    Σ(k,ω) ≈ Σ(ω)  (DMFT approximation, exact in d→∞)
 *
 *  Reference: Georges, Kotliar, Krauth, Rozenberg, Rev. Mod. Phys. 68, 13 (1996)
 */
int hubbard_self_energy(
    const hubbard_params_t *params,
    const double complex *G_full,
    const double *omega_grid, int n_omega,
    double kx, double ky,
    double complex *Sigma_k);

/** Compute the spectral function A(k,ω) = -(1/π) Im G(k,ω).
 *
 *  This is the quantity measured by angle-resolved photoemission
 *  spectroscopy (ARPES). The spectral function reveals:
 *    - Quasiparticle band dispersion (sharp peaks at ω = E(k))
 *    - Hubbard bands (incoherent features at ω ≈ ±U/2)
 *    - Pseudogap (suppression of spectral weight near E_F)
 */
int hubbard_spectral_function_compute(
    const hubbard_params_t *params,
    const hubbard_greens_function_t *G,
    hubbard_spectral_function_t *A);

/** Check the f-sum rule: ∫ dω A(k,ω) = 1.
 *
 *  This is an exact sum rule that any approximation must satisfy.
 *  It guarantees the total spectral weight is conserved.
 *
 *  Reference: Pines & Nozières, The Theory of Quantum Liquids
 */
double hubbard_f_sum_rule(
    const hubbard_spectral_function_t *A, int ik);

/* ─────────────────────────────────────────────
 * L8: Strong-Coupling Expansion (t/U ≪ 1)
 * ───────────────────────────────────────────── */

/** Compute the effective Heisenberg exchange J = 4t²/U.
 *
 *  At half-filling and large U/t, the Hubbard model maps to the
 *  Heisenberg model via second-order degenerate perturbation theory
 *  (Schrieffer-Wolff transformation):
 *
 *    H_Heis = J ∑_{⟨ij⟩} (S_i · S_j - n_i n_j / 4)
 *
 *  with superexchange J = 4t²/U.
 *
 *  Reference: Anderson, Phys. Rev. 115, 2 (1959)
 *            Schrieffer & Wolff, Phys. Rev. 149, 491 (1966)
 */
double hubbard_superexchange_J(const hubbard_params_t *params);

/** Compute the t-J model parameters from the Hubbard model.
 *
 *  The t-J model is derived by projecting out doubly-occupied states:
 *    H_{tJ} = -t ∑_{⟨ij⟩,σ} P_G (c†_{iσ} c_{jσ} + h.c.) P_G
 *           + J ∑_{⟨ij⟩} (S_i · S_j - n_i n_j / 4)
 *
 *  where P_G = ∏_i (1 - n_{i↑} n_{i↓}) is the Gutzwiller projection operator.
 */
int hubbard_to_tJ_params(
    const hubbard_params_t *params,
    double *t_eff, double *J_eff);

/** Gutzwiller renormalization factors for the t-J model.
 *
 *  In the Gutzwiller approximation, the kinetic energy is renormalized:
 *    g_t = 2δ/(1+δ)    (for doping δ away from half-filling)
 *    g_J = 4/(1+δ)²
 *
 *  These factors capture the main effect of the projection operator.
 */
double hubbard_gutzwiller_g_t(double doping);
double hubbard_gutzwiller_g_J(double doping);

/** Compute the metal-insulator phase boundary in (U, doping) space.
 *
 *  Uses the Brinkman-Rice criterion for the Mott transition within
 *  the Gutzwiller approximation: U_c = 8|ε̄| × 2δ/(1+δ) at doping δ.
 */
int hubbard_mott_transition_boundary(
    const hubbard_params_t *params,
    double *U_c, double *delta_c);

/** Free all basis states allocated by hubbard_generate_basis.
 *  Complexity: O(basis_size) */
void hubbard_free_basis(hubbard_basis_state_t *basis, int basis_size);

#endif /* HUBBARD_H */
