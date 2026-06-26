/**
 * @file dirac_2d.h
 * @brief Dirac fermion physics in 2D materials — linear dispersion,
 *        effective Hamiltonian, pseudospin textures, Klein tunneling,
 *        and Landau level quantization in graphene.
 *
 * References:
 *   - Novoselov et al., Nature 438, 197 (2005)
 *   - Castro Neto et al., Rev. Mod. Phys. 81, 109 (2009)
 *   - Katsnelson, "Graphene: Carbon in Two Dimensions" (2012)
 *
 * L1 Definitions: DiracFermion2D, Pseudospin, LandauLevel
 * L2 Concepts:    massless Dirac equation, chirality, Berry phase = π
 * L3 Structures:  effective 2+1D Dirac Hamiltonian, Pauli matrices
 * L4 Laws:        H = v_F σ·p, Klein tunneling T=1 at normal incidence
 * L6 Canonical:   Graphene Dirac cone, √B Landau levels, half-integer QHE
 */

#ifndef DIRAC_2D_H
#define DIRAC_2D_H

#include "graphene_lattice.h"
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Dirac fermion definitions
 * --------------------------------------------------------------------------- */

/**
 * @brief Effective 2+1D massless/massive Dirac Hamiltonian at a valley
 *
 * H_K  = hbar v_F ( σ_x k_x + σ_y k_y) + Δ σ_z
 * H_K' = hbar v_F (-σ_x k_x + σ_y k_y) + Δ σ_z
 *
 * σ_x, σ_y, σ_z are Pauli matrices in sublattice pseudospin space.
 * Δ is the sublattice asymmetry gap (0 for pristine graphene).
 */
typedef struct {
    double  hbar_vf;    /* hbar·v_F (eVA), ~0.658 for graphene */
    double  mass_gap;   /* sublattice asymmetry gap Δ (eV) */
    double  v_fermi;    /* Fermi velocity (m/s) */
    int     valley;     /* +1 for K, -1 for K' */
} DiracHamiltonian2D;

/**
 * @brief Pseudospin state in sublattice space
 *
 * For momentum k at angle φ: conduction pseudospin points parallel to k.
 * |s| = 1 for massless case (fully in-plane), s_z = 0.
 */
typedef struct {
    double sx, sy, sz;
    double norm;
} Pseudospin;

/**
 * @brief Single Dirac fermion eigenstate
 *
 * ψ_k(r) = (1/√2) [1, ±e^{iφ_k}]^T  (massless)
 * where φ_k = arctan(k_y/k_x).
 */
typedef struct {
    double complex spinor[2];
    double          energy;
    KVec2D          k;
    Pseudospin      pseudo;
} DiracEigenstate;

/* ---------------------------------------------------------------------------
 * L2: Core concepts — chirality, Berry phase
 * --------------------------------------------------------------------------- */

/**
 * Initialize the Dirac Hamiltonian at a given valley.
 *
 * @param h         Hamiltonian struct
 * @param v_fermi   Fermi velocity (m/s)
 * @param mass_gap  sublattice asymmetry gap Δ (eV), 0 = massless
 * @param valley    +1 for K, -1 for K'
 */
void dirac_hamiltonian_init(DiracHamiltonian2D *h,
                            double v_fermi, double mass_gap, int valley);

/**
 * Solve for the eigenstate at wavevector k relative to Dirac point.
 *
 * E(k) = ± √((hbar v_F k)^2 + Δ^2)
 * Wavefunction (K, conduction): [cos(θ/2), sin(θ/2) e^{iφ}]^T
 *   where tan φ = k_y/k_x, tan θ = v_F k / Δ.
 *
 * @param h      Dirac Hamiltonian parameters
 * @param k      wavevector from Dirac point (1/A)
 * @param state  output eigenstate (conduction band)
 */
void dirac_solve_eigenstate(const DiracHamiltonian2D *h, KVec2D k,
                            DiracEigenstate *state);

/**
 * Compute pseudospin expectation values for a Dirac eigenstate.
 *
 * Massless: s = (cos φ, sin φ, 0) [conduction] or (-cos φ, -sin φ, 0) [valence].
 * Chirality = s·p/|p| = ±1 locks pseudospin to momentum direction.
 *
 * @param state  Dirac eigenstate
 * @return       pseudospin vector
 */
Pseudospin dirac_pseudospin(const DiracEigenstate *state);

/**
 * Compute the Berry phase around a closed k-space loop enclosing
 * the Dirac point.
 *
 * Theorem: γ = π for massless Dirac cone (per valley), independent of
 * loop shape. For massive case: γ = π(1 - Δ/√(Δ^2 + (hbar v_F k_F)^2)).
 *
 * γ = -∮ Im[⟨u_k|∇_k|u_k⟩]·dk
 *
 * @param h       Dirac Hamiltonian
 * @param k_loop  array of k-points forming closed loop
 * @param n_pts   number of points in the loop
 * @return        Berry phase (radians)
 */
double dirac_berry_phase_loop(const DiracHamiltonian2D *h,
                              const KVec2D *k_loop, size_t n_pts);

/* ---------------------------------------------------------------------------
 * L4: Klein tunneling — chiral transmission through barriers
 * --------------------------------------------------------------------------- */

/**
 * @brief Klein tunneling barrier parameters
 *
 * Dirac electrons in graphene transmit perfectly at normal incidence
 * through arbitrary potential barriers (Klein paradox realized in C.M.).
 */
typedef struct {
    double barrier_height;   /* V0 (eV) */
    double barrier_width;    /* D (A) */
    double fermi_energy;     /* incident energy E (eV) */
    double incident_angle;   /* φ (rad) from normal */
} KleinBarrierParams;

/**
 * Compute Klein tunneling transmission probability T.
 *
 * Exact formula (Katsnelson et al., Nature Phys. 2, 620 (2006)):
 *   T = cos^2 φ / [cos^2(q_x D) cos^2 φ + sin^2(q_x D)]
 * where q_x = √((E-V0)^2/hbar^2 v_F^2 - k_y^2) inside barrier.
 *
 * At normal incidence (φ=0): T = 1 for ALL barrier parameters
 * (perfect transmission — the Klein paradox).
 *
 * @param params  barrier parameters
 * @return        T ∈ [0, 1]
 */
double klein_tunneling_transmission(const KleinBarrierParams *params);

/**
 * Compute conductance through a Klein barrier using Landauer formula.
 *
 * G = (4e^2/h) Σ_{k_y} T(k_y)
 *
 * The factor 4 = spin × valley degeneracy.
 *
 * @param params  barrier parameters
 * @param W       sample width (A)
 * @return        conductance (units of e^2/h)
 */
double klein_barrier_conductance(const KleinBarrierParams *params, double W);

/* ---------------------------------------------------------------------------
 * L6: Landau levels in perpendicular magnetic field
 * --------------------------------------------------------------------------- */

/**
 * @brief Dirac Landau level in graphene
 *
 * E_N = sgn(N) √(2e hbar v_F^2 B |N|)
 *
 * Contrast with non-relativistic 2DEG: E_n = hbar ω_c (n + 1/2).
 * The √B dependence is a unique signature of Dirac fermions.
 */
typedef struct {
    int     index;       /* N = 0, ±1, ±2, ... */
    double  energy;      /* eV */
    double  degeneracy;  /* per unit area: eB/(2π hbar) */
} DiracLandauLevel;

/**
 * Compute first max_N+1 Landau levels for graphene in field B.
 *
 * Unique features: N=0 level at E=0, √B and √N dependence,
 * four-fold degeneracy (spin × valley) per level.
 *
 * @param B       magnetic field (Tesla)
 * @param v_fermi Fermi velocity (m/s)
 * @param levels  output array of levels
 * @param max_N   max |N| to compute
 * @return        number of levels (2*max_N + 1)
 */
int dirac_landau_levels(double B, double v_fermi,
                        DiracLandauLevel *levels, int max_N);

/**
 * Quantum Hall conductivity of monolayer graphene.
 *
 * σ_xy = (4e^2/h)(N + 1/2), N = 0, 1, 2, ...
 *
 * The half-integer shift (1/2) comes from the Berry phase π
 * and was the first experimental proof of Dirac fermions in graphene.
 *
 * @param filling_factor  ν = n h/(eB)
 * @return                σ_xy (units of e^2/h)
 */
double graphene_qhe_conductivity(double filling_factor);

#endif /* DIRAC_2D_H */
