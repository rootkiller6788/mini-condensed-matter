/**
 * mini-topological-phase — Topological Phases of Matter
 *
 * Reference: MIT 8.511 (Physics of Solids), Bernevig & Hughes "Topological
 * Insulators and Topological Superconductors", Hasan & Kane RMP 82, 3045
 *
 * This header defines the core types and constants for topological phase
 * calculations. Each type corresponds to a physical observable or geometric
 * quantity in the Bloch bundle of crystalline materials.
 *
 * Knowledge mapping:
 *   L1 (Definitions): Chern number, Z2 invariant, Berry curvature, winding
 *                      number, Majorana parity, topological invariant types
 *   L3 (Math Structures): U(1) fibre bundle, Chern class, homotopy invariant,
 *                          Pfaffian, Wilson loop holonomy
 */

#ifndef TOPOLOGICAL_PHASE_H
#define TOPOLOGICAL_PHASE_H

#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

/* =========================================================================
 * Mathematical Constants
 * ========================================================================= */

#ifndef TP_PI
#define TP_PI 3.14159265358979323846
#endif

#ifndef TP_2PI
#define TP_2PI (2.0 * TP_PI)
#endif

#ifndef TP_HBAR
#define TP_HBAR 1.054571817e-34 /* J·s */
#endif

#ifndef TP_E
#define TP_E 1.602176634e-19 /* C, elementary charge */
#endif

#ifndef TP_H_OVER_E2
#define TP_H_OVER_E2 (TP_2PI * TP_HBAR / (TP_E * TP_E))
#endif

/* von Klitzing constant RK = h/e^2 (exact since 2019) */
#define TP_RK 25812.8074593045

/* =========================================================================
 * Topological Invariant Types (L1: Definitions)
 * ========================================================================= */

/**
 * tp_invariant_kind_t — classification of topological invariants.
 *
 * This enum enumerates the distinct topological classification schemes
 * appearing in the Altland-Zirnbauer (AZ) ten-fold way. Each entry
 * corresponds to a specific symmetry class and spatial dimension.
 *
 * Reference: Schnyder et al., PRB 78, 195125 (2008)
 *            Kitaev, AIP Conf. Proc. 1134, 22 (2009)
 */
typedef enum {
    TP_INVARIANT_Z,
    TP_INVARIANT_Z2,
    TP_INVARIANT_2Z,
    TP_INVARIANT_TRIVIAL,
    TP_INVARIANT_CUSTOM
} tp_invariant_kind_t;

/**
 * tp_symmetry_class_t — Altland-Zirnbauer symmetry classes.
 */
typedef enum {
    TP_CLASS_A,
    TP_CLASS_AIII,
    TP_CLASS_AI,
    TP_CLASS_BDI,
    TP_CLASS_D,
    TP_CLASS_DIII,
    TP_CLASS_AII,
    TP_CLASS_CII,
    TP_CLASS_C,
    TP_CLASS_CI
} tp_symmetry_class_t;

/* =========================================================================
 * Complex Vectors and Matrices (L3: Mathematical Structures)
 * ========================================================================= */

/**
 * tp_complex_2vec — 2-component complex vector (spinor / sublattice).
 */
typedef struct {
    double complex c0;
    double complex c1;
} tp_complex_2vec;

/**
 * tp_complex_4vec — 4-component complex vector (spin⊗sublattice).
 */
typedef struct {
    double complex c0;
    double complex c1;
    double complex c2;
    double complex c3;
} tp_complex_4vec;

/**
 * tp_herm_2x2 — 2×2 Hermitian matrix.
 *
 * Any 2-band Bloch Hamiltonian can be written in the form
 * H(k) = d₀(k)·I + d(k)·σ (Bloch sphere representation)
 * where σ = (σ_x, σ_y, σ_z) are the Pauli matrices.
 */
typedef struct {
    double complex h00;
    double complex h01;
    double complex h10;
    double complex h11;
} tp_herm_2x2;

/**
 * tp_herm_4x4 — 4×4 Hermitian matrix.
 */
typedef struct {
    double complex m[16];
} tp_herm_4x4;

/**
 * tp_pauli_vector — expansion coefficients of H(k) in Pauli basis.
 *
 * H(k) = d0(k)*σ0 + d1(k)*σ1 + d2(k)*σ2 + d3(k)*σ3
 *
 * Pauli matrices:
 *   σ₀ = [[1,0],[0,1]]   σ₁ = [[0,1],[1,0]]
 *   σ₂ = [[0,-i],[i,0]]  σ₃ = [[1,0],[0,-1]]
 */
typedef struct {
    double d0;
    double d1;
    double d2;
    double d3;
} tp_pauli_vector;

/* =========================================================================
 * Brillouin Zone Discretization (L5: Computational Methods)
 * ========================================================================= */

/**
 * tp_bz_mesh_1d — 1D Brillouin zone mesh.
 */
typedef struct {
    size_t N;
    double *k;
    double dk;
} tp_bz_mesh_1d;

/**
 * tp_bz_mesh_2d — 2D Brillouin zone mesh.
 */
typedef struct {
    size_t Nx;
    size_t Ny;
    double *kx;
    double *ky;
    double dkx;
    double dky;
} tp_bz_mesh_2d;

/* =========================================================================
 * Topological Phase Diagram (L2: Core Concepts)
 * ========================================================================= */

/**
 * tp_phase_diagram_1d — 1D phase diagram.
 */
typedef struct {
    size_t N;
    double *lambda;
    int *invariant;
    double *gap;
    size_t n_transitions;
    double *crit_lambda;
} tp_phase_diagram_1d;

/* =========================================================================
 * Edge State Types (L2: Bulk-Boundary Correspondence)
 * ========================================================================= */

/**
 * tp_edge_spectrum — spectrum of a slab/ribbon geometry.
 */
typedef struct {
    size_t N_sites;
    size_t bands_per_site;
    size_t N_kpts;
    double *k_parallel;
    double *energies;
    double *edge_weight;
} tp_edge_spectrum;

/**
 * tp_edge_state — a single edge-localized eigenstate.
 */
typedef struct {
    size_t N_sites;
    double *amplitude;
    double decay_length;
    double energy;
    int is_left_edge;
    int is_right_edge;
} tp_edge_state;

/* =========================================================================
 * Majorana Zero Mode Types (L2: Topological Superconductivity)
 * ========================================================================= */

/**
 * tp_majorana_mode — zero-energy Majorana bound state.
 */
typedef struct {
    size_t N_sites;
    double *u;
    double *v;
    double energy;
    double loc_length;
    int edge;
} tp_majorana_mode;

/* =========================================================================
 * Core API Functions
 * ========================================================================= */

/* BZ mesh constructors/destructors */
tp_bz_mesh_1d *tp_bz_mesh_1d_alloc(size_t N);
void tp_bz_mesh_1d_free(tp_bz_mesh_1d *mesh);

tp_bz_mesh_2d *tp_bz_mesh_2d_alloc(size_t Nx, size_t Ny);
void tp_bz_mesh_2d_free(tp_bz_mesh_2d *mesh);

/* Pauli vector operations */
tp_pauli_vector tp_pauli_zero(void);
double tp_pauli_norm(const tp_pauli_vector *d);
tp_pauli_vector tp_pauli_normalize(const tp_pauli_vector *d);
tp_herm_2x2 tp_pauli_to_hamiltonian(const tp_pauli_vector *d);

/* 2x2 Hermitian matrix operations */
tp_herm_2x2 tp_herm_2x2_zero(void);
tp_herm_2x2 tp_herm_2x2_identity(void);
tp_herm_2x2 tp_herm_2x2_add(const tp_herm_2x2 *A, const tp_herm_2x2 *B);
tp_herm_2x2 tp_herm_2x2_scale(double alpha, const tp_herm_2x2 *A);
void tp_herm_2x2_eigensystem(const tp_herm_2x2 *H,
                              double *eval0, double *eval1,
                              tp_complex_2vec *evec0,
                              tp_complex_2vec *evec1);
tp_pauli_vector tp_herm_2x2_to_pauli(const tp_herm_2x2 *H);

/* 4x4 Hermitian matrix operations */
tp_herm_4x4 tp_herm_4x4_zero(void);
void tp_herm_4x4_eigensystem(const tp_herm_4x4 *H,
                              double *evals,
                              tp_complex_4vec *evecs);

/* Phase diagram */
tp_phase_diagram_1d *tp_phase_diagram_1d_alloc(size_t N, double lambda_min,
                                                double lambda_max);
void tp_phase_diagram_1d_free(tp_phase_diagram_1d *pd);
void tp_phase_diagram_1d_find_transitions(tp_phase_diagram_1d *pd);

#endif /* TOPOLOGICAL_PHASE_H */
