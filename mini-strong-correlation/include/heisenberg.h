/*
 * heisenberg.h — Heisenberg Model & Quantum Magnetism
 * =====================================================
 *
 * The Heisenberg model describes localized spin systems and emerges
 * as the effective low-energy theory of the Hubbard model at half-filling
 * in the large-U limit (superexchange J = 4t²/U).
 *
 * Hamiltonian:
 *   H = J ∑_{⟨ij⟩} S_i · S_j
 *     = J ∑_{⟨ij⟩} [S^z_i S^z_j + (1/2)(S^+_i S^-_j + S^-_i S^+_j)]
 *
 *   J > 0: antiferromagnetic (AFM) — spins anti-align
 *   J < 0: ferromagnetic (FM) — spins align
 *
 * The model is the canonical system for studying:
 *   - Quantum criticality
 *   - Spin liquid physics
 *   - Frustrated magnetism
 *   - High-T_c superconductivity (via RVB theory)
 *
 * References:
 *   W. Heisenberg, Z. Physik 49, 619 (1928)
 *   P.W. Anderson, Phys. Rev. 86, 694 (1952) — superexchange
 *   P.W. Anderson, Science 235, 1196 (1987) — RVB theory
 *   Auerbach, Interacting Electrons and Quantum Magnetism (1994)
 *
 * Course Alignment:
 *   MIT 8.514 — Strongly Correlated Systems
 *   Stanford PHYSICS 370 — Condensed Matter II
 *   Oxford CMT — Quantum Magnetism
 *   ETH 402-0866 — Quantum Magnetism
 */

#ifndef HEISENBERG_H
#define HEISENBERG_H

#include <stddef.h>
#include <complex.h>

/* ─────────────────────────────────────────────
 * L1: Core Definitions
 * ───────────────────────────────────────────── */

/** Lattice types for magnetic systems. */
typedef enum {
    HEISENBERG_LATTICE_CHAIN       = 0,  /* 1D spin chain */
    HEISENBERG_LATTICE_SQUARE      = 1,  /* 2D square lattice */
    HEISENBERG_LATTICE_TRIANGULAR  = 2,  /* Frustrated triangular */
    HEISENBERG_LATTICE_HONEYCOMB   = 3,  /* Honeycomb (Kitaev candidate) */
    HEISENBERG_LATTICE_KAGOME      = 4,  /* Kagome (highly frustrated, spin liquid candidate) */
    HEISENBERG_LATTICE_PYROCHLORE  = 5   /* 3D pyrochlore (spin ice) */
} heisenberg_lattice_t;

/** Spin quantum number type.
 *
 *  S = 1/2: fundamental quantum spin (electron)
 *  S = 1:   integer spin (e.g., Ni²⁺, V³⁺)
 *  S = 3/2: higher half-integer spin (e.g., Cr³⁺, Mn²⁺)
 *  S = 2:   higher integer spin (e.g., Fe²⁺, Mn³⁺)
 */
typedef enum {
    SPIN_HALF   = 0,  /* S = 1/2 */
    SPIN_ONE    = 1,  /* S = 1   */
    SPIN_THREE_HALF = 2, /* S = 3/2 */
    SPIN_TWO    = 3   /* S = 2   */
} spin_quantum_number_t;

/** Heisenberg model parameters. */
typedef struct {
    int                     n_sites;       /* Number of spin sites */
    double                  J_exchange;     /* Exchange coupling J */
    double                  J_prime;        /* Next-nearest-neighbor J' */
    double                  J_doubleprime;  /* Third-neighbor J'' */
    double                  J_z;            /* Ising anisotropy (J_z ≠ J_xy) */
    double                  h_field;        /* External magnetic field (z-direction) */
    spin_quantum_number_t   S;              /* Spin magnitude */
    heisenberg_lattice_t    lattice;
    int                     dim_x;          /* Lattice dimensions */
    int                     dim_y;
} heisenberg_params_t;

/** Spin-1/2 basis state (up/down per site).
 *
 *  Each site i has spin s_i ∈ {+1/2 (↑), -1/2 (↓)}.
 *  For spin-1/2, the Hilbert space dimension is 2^{N_sites}.
 */
typedef struct {
    int     n_sites;
    int    *spin;         /* +1 for ↑, -1 for ↓ (S=1/2) */
    int     total_Sz;     /* Total S^z = (1/2)∑_i σ_i */
} heisenberg_spin_state_t;

/** Spin wave (magnon) dispersion.
 *
 *  Magnons are the low-energy collective excitations of ordered magnets.
 *  For the AFM Heisenberg model on a square lattice:
 *    ω(k) = 2JSz √(1 - γ_k²)   where γ_k = (1/z)∑_δ cos(k·δ)
 *
 *  For a FM: ω(k) = 2JSz (1 - γ_k)  (quadratic at small k)
 */
typedef struct {
    int     n_kpoints;
    double *k_path;         /* Momentum path [n_kpoints] */
    double *omega_magnon;   /* Magnon dispersion ω(k) [n_kpoints] */
    double  spin_wave_velocity; /* v_s = dω/dk|_{k→0} */
    double  spin_stiffness; /* ρ_s = JS² at T=0 */
} heisenberg_spin_wave_t;

/** Observables for the Heisenberg model. */
typedef struct {
    double  ground_state_energy;    /* E_0 per site */
    double  staggered_magnetization; /* Néel order parameter m_s */
    double  uniform_susceptibility; /* χ = ∂M/∂h|_{h→0} */
    double  spin_gap;              /* Δ_s = E(S=1) - E(S=0) */
    double  spin_spin_correlation; /* ⟨S_0 · S_r⟩ distance dependence */
    double  spin_stiffness;        /* ρ_s = ∂²E/∂θ² (twist) */
    double  neel_temperature;      /* T_N (mean-field estimate) */
    double  entropy_per_site;      /* S/N at given T */
} heisenberg_observables_t;

/** RVB (Resonating Valence Bond) state parameters.
 *
 *  Anderson's RVB theory (1987) proposed that the ground state of
 *  the doped Mott insulator is a quantum liquid of singlet pairs
 *  (valence bonds) that resonantly fluctuate among all pairings.
 */
typedef struct {
    int     n_sites;
    int     n_bonds;
    double *bond_amplitude; /* Δ_{ij} = ⟨c_{i↑}c_{j↓} - c_{i↓}c_{j↑}⟩ */
    double  pairing_symmetry; /* s-wave, d-wave, p-wave classification */
    int     is_spin_liquid; /* 1 if no magnetic order */
} heisenberg_rvb_state_t;

/* ─────────────────────────────────────────────
 * L2: Hamiltonian & Ground State
 * ───────────────────────────────────────────── */

/** Initialize Heisenberg model parameters.
 *
 *  The sign convention: J > 0 = antiferromagnetic.
 */
heisenberg_params_t heisenberg_params_create(
    int n_sites, double J_exchange,
    spin_quantum_number_t S, heisenberg_lattice_t lattice);

/** Get the spin magnitude as a double. */
double heisenberg_spin_value(spin_quantum_number_t S);

/** Dimension of spin basis: (2S+1)^{N_sites}. */
unsigned long heisenberg_basis_dimension(
    int n_sites, spin_quantum_number_t S);

/** Build the Heisenberg Hamiltonian matrix element between two basis states.
 *
 *  ⟨{s'}| H |{s}⟩: non-zero only for states differing by at most
 *  one spin flip on nearest-neighbor sites.
 *
 *  Diagonal: J ∑_{⟨ij⟩} s^z_i s^z_j
 *  Off-diagonal: (J/2) ∑_{⟨ij⟩} (s^+_i s^-_j + h.c.)
 */
double heisenberg_hamiltonian_element(
    const heisenberg_params_t *params,
    const heisenberg_spin_state_t *bra,
    const heisenberg_spin_state_t *ket);

/** Apply H to a wavefunction (matrix-vector product for Lanczos).
 *
 *  Complexity: O(dim × N_bonds)
 */
int heisenberg_hamiltonian_matvec(
    const heisenberg_params_t *params,
    const heisenberg_spin_state_t *basis,
    int basis_size,
    const double complex *vec_in,
    double complex *vec_out);

/** Generate all S^z eigenstates with fixed total S^z.
 *
 *  This decomposes the full 2^{N} space into sectors of fixed S^z,
 *  which is conserved: [H, S^z_total] = 0.
 */
int heisenberg_generate_basis_Sz(
    int n_sites, int target_Sz,
    heisenberg_spin_state_t *basis);

/* ─────────────────────────────────────────────
 * L3: Exact Diagonalization
 * ───────────────────────────────────────────── */

/** Compute the ground state energy via Lanczos.
 *
 *  For the S=1/2 AFM Heisenberg chain (Bethe ansatz exact):
 *    E_0/N = -J (ln 2 - 1/4) ≈ -0.4431 J   (Bethe, 1931)
 *
 *  For the 2D square lattice (QMC):
 *    E_0/N ≈ -0.6694 J  (Sandvik, 1997)
 */
double heisenberg_lanczos_gs_energy(
    const heisenberg_params_t *params,
    int n_lanczos_steps,
    double complex *gs_wavefunction);

/** Compute the staggered magnetization m_s† = (1/N)∑_i (-1)^i ⟨S^z_i⟩.
 *
 *  For the 1D chain (S=1/2): m_s = 0 (Mermin-Wagner: no long-range order)
 *  For the 2D square (S=1/2): m_s ≈ 0.307 (QMC, Reger & Young 1988)
 *
 *  The Mermin-Wagner theorem prohibits continuous symmetry breaking
 *  at finite T in d ≤ 2 (short-range interactions), but allows it
 *  at T=0 for d=2.
 */
double heisenberg_staggered_magnetization(
    const heisenberg_params_t *params,
    const double complex *wavefunction,
    const heisenberg_spin_state_t *basis,
    int basis_size);

/** Compute the spin gap Δ_s = E_0(S_z=1) - E_0(S_z=0).
 *
 *  Haldane conjecture (1983):
 *    Integer S chains: gapped (Δ > 0) — "Haldane gap"
 *    Half-integer S chains: gapless (Δ → 0 as N→∞)
 *
 *  The S=1 AFM chain has a Haldane gap Δ ≈ 0.4105J.
 */
double heisenberg_spin_gap(
    const heisenberg_params_t *params,
    int n_lanczos_steps);

/* ─────────────────────────────────────────────
 * L4: Spin Wave Theory
 * ───────────────────────────────────────────── */

/** Compute the spin wave (magnon) dispersion for AFM or FM order.
 *
 *  Spin wave theory (linearized Holstein-Primakoff):
 *    AFM: ω(k) = 2JSz √(1 - γ_k²)
 *    FM:  ω(k) = 2JSz (1 - γ_k)
 *
 *  where γ_k = (1/z) ∑_δ e^{ik·δ} summed over z nearest neighbors.
 *
 *  For the AFM square lattice: ω(k) ≈ 2√2 JS |k| at small k (linear dispersion).
 *  For the FM: ω(k) ≈ JS k² (quadratic, Goldstone mode).
 *
 *  Complexity: O(N_k)
 *  Reference: Holstein & Primakoff, Phys. Rev. 58, 1098 (1940)
 *            Anderson, Phys. Rev. 86, 694 (1952)
 */
int heisenberg_spin_wave_dispersion(
    const heisenberg_params_t *params,
    double *k_path, int n_kpoints,
    heisenberg_spin_wave_t *dispersion);

/** Compute the zero-point spin reduction due to quantum fluctuations.
 *
 *  In the AFM (S=1/2) square lattice:
 *    ΔS = ⟨a†_i a_i⟩ = (1/N) ∑_k (1/√(1-γ_k²) - 1)
 *       ≈ 0.197 for S=1/2 (reduces m_s from 0.5 to ~0.303)
 *
 *  This quantum correction reduces the staggered magnetization
 *  from its classical value S. For S=1/2 in 2D, the order survives
 *  (corrected m_s > 0); for the 1D chain, quantum fluctuations
 *  destroy long-range order entirely.
 */
double heisenberg_spin_reduction(
    const heisenberg_params_t *params, int n_kpoints);

/** Estimate the Néel temperature from mean-field theory.
 *
 *  MFT: k_B T_N^{MF} = (2/3) J z S(S+1)
 *
 *  For S=1/2 square lattice (z=4): T_N^{MF} = (4/3) J
 *  This overestimates T_N; actual T_N/J ≈ 0.57 for S=1/2 square lattice.
 *
 *  Improved estimate via random phase approximation (RPA):
 *    k_B T_N^{RPA} = JS² / [(1/N)∑_k 1/(1-γ_k)]
 */
double heisenberg_neel_temperature_mean_field(
    const heisenberg_params_t *params);

double heisenberg_neel_temperature_rpa(
    const heisenberg_params_t *params, int n_kpoints);

/** Compute the uniform magnetic susceptibility χ = ∂M/∂B|_{B→0}.
 *
 *  For the S=1/2 AFM chain at T=0:
 *    χ(0) = 1/(π² J)  (Eggert, Affleck & Takahashi 1994)
 *
 *  For the FM chain: χ → ∞ (divergence at T=0 in 1D/2D).
 */
double heisenberg_uniform_susceptibility(
    const heisenberg_params_t *params,
    double temperature);

/* ─────────────────────────────────────────────
 * L5: Frustration & Spin Liquid Physics
 * ───────────────────────────────────────────── */

/** Compute the frustration parameter f = |Θ_CW| / T_N.
 *
 *  f ≫ 1 indicates strong magnetic frustration (suppression of
 *  magnetic ordering relative to the Curie-Weiss temperature).
 *  f > 10 is typical for spin liquid candidates.
 */
double heisenberg_frustration_parameter(
    const heisenberg_params_t *params,
    double Theta_CW, double T_N);

/** Check if the lattice is geometrically frustrated.
 *
 *  Geometric frustration occurs when the lattice geometry prevents
 *  simultaneous minimization of all pairwise exchange interactions.
 *  Examples: triangular, kagome (2D), pyrochlore (3D).
 *
 *  For the triangular lattice with AFM J, the classical ground state
 *  is the 120° order (three-sublattice spiral).
 */
int heisenberg_is_frustrated(heisenberg_lattice_t lattice);

/** Compute the classical ground state spin configuration.
 *
 *  For unfrustrated bipartite lattices: Néel order.
 *  For the triangular lattice: 120° coplanar order.
 *  For the kagome lattice: macroscopically degenerate ground states.
 *
 *  The classical energy is a lower bound (by the variational principle)
 *  for the true quantum ground state energy.
 */
int heisenberg_classical_ground_state(
    const heisenberg_params_t *params,
    double *spin_angles); /* angle θ_i at each site */

/** Luttinger-Tisza method for classical spin ground state.
 *
 *  Diagonalize the exchange matrix J_{ij} in Fourier space.
 *  The minimal eigenvalue of J(k) determines the ordering wavevector Q.
 *
 *  Reference: Luttinger & Tisza, Phys. Rev. 70, 954 (1946)
 *            Kaplan & Menyuk, Phil. Mag. 87, 3711 (2007)
 */
int heisenberg_luttinger_tisza(
    const heisenberg_params_t *params,
    double *Q_vec, double *E_classical);

/* ─────────────────────────────────────────────
 * L6: Resonating Valence Bond (RVB) Theory
 * ───────────────────────────────────────────── */

/** Construct an RVB wavefunction as a superposition of dimer coverings.
 *
 *  |RVB⟩ = ∑_{D} ψ(D) |D⟩
 *
 *  where D runs over all nearest-neighbor dimer (singlet) coverings.
 *  For the short-range RVB on the square lattice, the wavefunction
 *  amplitude is a product of dimer weights:
 *
 *    ψ(D) = ∏_{⟨ij⟩∈D} h_{ij}
 *
 *  The RVB state is a spin liquid: no magnetic order, fractionalized
 *  excitations (spinons).
 *
 *  Reference: Anderson, Science 235, 1196 (1987)
 *            Kivelson, Rokhsar, Sethna, Phys. Rev. B 35, 8865 (1987)
 */
int heisenberg_rvb_wavefunction(
    int n_sites, heisenberg_lattice_t lattice,
    double *bond_weights,
    heisenberg_rvb_state_t *rvb);

/** Compute RVB energy expectation value.
 *
 *  ⟨RVB| H_Heis |RVB⟩ using the Marshall sign rule for bipartite lattices.
 *  The energy is computed via Monte Carlo sampling over dimer coverings.
 */
double heisenberg_rvb_energy(
    const heisenberg_params_t *params,
    const heisenberg_rvb_state_t *rvb,
    int n_monte_carlo_samples);

/** Detect d-wave pairing symmetry in the RVB state.
 *
 *  On the square lattice, the d_{x²-y²} pairing means:
 *    Δ_{i,i+x̂} = -Δ_{i,i+ŷ}
 *
 *  This is the symmetry of the cuprate superconducting order parameter.
 */
double heisenberg_rvb_pairing_symmetry(
    const heisenberg_rvb_state_t *rvb);

/* ─────────────────────────────────────────────
 * L7: Finite Temperature & Thermodynamics
 * ───────────────────────────────────────────── */

/** Compute the partition function Z = Tr(e^{-βH}) via exact diagonalization.
 *
 *  Only feasible for N_sites ≤ 10 due to exponential scaling.
 *  For larger systems, use quantum Monte Carlo (not implemented here).
 */
int heisenberg_partition_function(
    const heisenberg_params_t *params,
    double temperature, double *Z);

/** Compute the magnetic specific heat C_V(T) = (β²)(⟨H²⟩ - ⟨H⟩²).
 */
double heisenberg_specific_heat(
    const heisenberg_params_t *params,
    double temperature);

/** Compute the spin structure factor S(k).
 *
 *  S(k) = (1/N) ∑_{ij} e^{ik·(r_i-r_j)} ⟨S_i · S_j⟩
 *
 *  This is measured by neutron scattering. Magnetic Bragg peaks
 *  appear at the ordering wavevector Q.
 */
int heisenberg_structure_factor(
    const heisenberg_params_t *params,
    const double complex *wavefunction,
    const heisenberg_spin_state_t *basis,
    int basis_size,
    double *k_points, int n_kpoints,
    double *S_k);

#endif /* HEISENBERG_H */
