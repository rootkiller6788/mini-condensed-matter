/**
 * edge_states.h — Edge States and Bulk-Boundary Correspondence
 *
 * L2 Core Concept: The bulk-boundary correspondence states that a nontrivial
 * topological invariant in the bulk implies the existence of gapless edge
 * states at the boundary.
 *
 * L4 Fundamental Law: The number of edge mode branches equals the bulk
 * topological invariant (Chern number or Z2 index).
 *
 * Key references:
 *   Halperin, PRB 25, 2185 (1982) — edge states in QHE
 *   Hatsugai, PRL 71, 3697 (1993) — bulk-boundary correspondence proof
 *   König et al., Science 318, 766 (2007) — HgTe quantum spin Hall
 */

#ifndef EDGE_STATES_H
#define EDGE_STATES_H

#include "topological_phase.h"

/* =========================================================================
 * 1D Edge States: Ribbon/Slab Geometry
 * ========================================================================= */

/**
 * tp_edge_spectrum_ribbon — compute edge state spectrum for ribbon geometry.
 *
 * For a 2D system with periodic boundary in one direction (k_parallel)
 * and open boundary in the other (N_sites layers), this function computes
 * the energy eigenvalues E_n(k_parallel) and identifies edge-localized
 * states via the inverse participation ratio (IPR).
 *
 * The Hamiltonian is constructed in the mixed representation:
 *   H(k_y)_{mn} = (1/2π) ∫ dk_x e^{i k_x (m-n)} H(k_x, k_y)
 * where m,n label layers.
 *
 * For the 2-band case in ribbon geometry, each layer contributes 2
 * orbitals, giving a 2*N_sites × 2*N_sites matrix at each k_y.
 *
 * @param kx_fn    H(k) callback (kx integrated out via Fourier)
 * @param N_sites  number of layers in open direction
 * @param k_vals   array of k_parallel values
 * @param N_kpts   number of k_parallel points
 * @param ctx      user context
 * @return         allocated tp_edge_spectrum (caller must free)
 */
tp_edge_spectrum *tp_edge_spectrum_ribbon(
    tp_herm_2x2 (*kx_fn)(double k, void *ctx),
    size_t N_sites,
    const double *k_vals,
    size_t N_kpts,
    void *ctx);

/**
 * tp_edge_spectrum_free — deallocate edge spectrum.
 */
void tp_edge_spectrum_free(tp_edge_spectrum *es);

/**
 * tp_find_edge_states — identify edge-localized states.
 *
 * For a given k_parallel, classify each eigenstate as bulk or edge
 * based on its inverse participation ratio (IPR):
 *   IPR(ψ) = Σ_n |ψ_n|⁴
 *
 * Edge-localized states have IPR ~ 1/ξ (large) while bulk states
 * have IPR ~ 1/N_sites (small). A threshold of IPR > 0.5 signals
 * edge localization.
 *
 * @param es           edge spectrum
 * @param k_idx        which k_parallel point
 * @param n_edge_left  output: # of left-edge states
 * @param n_edge_right output: # of right-edge states
 * @param threshold    IPR threshold for edge classification
 * @return             0 on success
 */
int tp_find_edge_states(const tp_edge_spectrum *es, size_t k_idx,
                         size_t *n_edge_left, size_t *n_edge_right,
                         double threshold);

/* =========================================================================
 * Iterative Green's Function Method (L5: Computational)
 * ========================================================================= */

/**
 * tp_surface_green_function — iterative surface Green's function.
 *
 * For a semi-infinite system, the surface Green's function G_s(E,k)
 * encodes the local density of states at the boundary. It satisfies:
 *   G_s⁻¹ = (E+iη)I - H_00 - H_01 G_s H_10
 *
 * Solved iteratively (Lopez Sancho et al., J. Phys. F 14, 1205, 1984;
 * 15, 851, 1985), converging rapidly for complex E = ω + iη.
 *
 * This is the standard method for computing surface spectral functions
 * in topological insulators.
 *
 * @param H00      onsite block (bands_per_site × bands_per_site)
 * @param H01      hopping to next layer
 * @param H10      hopping from next layer (Hermatian conj of H01)
 * @param E        complex energy E = ω + iη
 * @param N        matrix dimension (bands_per_site)
 * @param Gs_out   output surface Green's function (N×N complex)
 * @param max_iter maximum iterations
 * @param tol      convergence tolerance
 * @return         0 on success, 1 if not converged
 */
int tp_surface_green_function(const double complex *H00,
                               const double complex *H01,
                               const double complex *H10,
                               double complex E,
                               size_t N,
                               double complex *Gs_out,
                               int max_iter,
                               double tol);

/**
 * tp_surface_spectral_function — spectral function at surface.
 *
 * A_s(E,k) = -(1/π) Im Tr G_s(E,k)
 *
 * The surface spectral function reveals edge state dispersion directly.
 * Zero-bias peaks in A_s(ω=0,k) indicate topological edge states.
 *
 * @param H00, H01, H10  layer Hamiltonian blocks
 * @param omega           real energy
 * @param eta             broadening
 * @param N               matrix dimension
 * @param max_iter        iterations for Green's function
 * @param tol             convergence tolerance
 * @return                spectral weight A(ω)
 */
double tp_surface_spectral_function(const double complex *H00,
                                     const double complex *H01,
                                     const double complex *H10,
                                     double omega, double eta,
                                     size_t N,
                                     int max_iter, double tol);

/* =========================================================================
 * Edge State Wavefunction (L6: Canonical Problem)
 * ========================================================================= */

/**
 * tp_edge_state_wavefunction — compute edge state wavefunction.
 *
 * For a Hamiltonian in layer representation H_{mn}(k_parallel), this
 * function solves the eigenvalue problem H ψ = E ψ with open boundary
 * conditions and identifies the states localized at edges.
 *
 * The decay length ξ is extracted by fitting |ψ_n|² ~ exp(-n/ξ) for
 * states on the left edge and |ψ_n|² ~ exp(-(N-n)/ξ) for the right edge.
 *
 * @param H_ribbon  Hamiltonian matrix in layer basis (N×N)
 * @param N         matrix size
 * @param state_idx which eigenstate to analyze
 * @param es_out    output edge state structure (caller allocates)
 * @return          0 on success
 */
int tp_edge_state_wavefunction(const double complex *H_ribbon,
                                size_t N, size_t state_idx,
                                tp_edge_state *es_out);

#endif /* EDGE_STATES_H */
