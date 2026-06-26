/**
 * berry_phase.h — Berry Phase, Berry Curvature, and Berry Connection
 *
 * L2 Core Concept: Berry phase is the geometric phase acquired by a quantum
 * state under adiabatic transport around a closed loop in parameter space.
 *
 * L3 Math Structure: U(1) connection A_n(k) = -i⟨u_nk|∇_k|u_nk⟩ on the
 * Bloch bundle over the Brillouin zone.
 *
 * L4 Fundamental Law: The Berry curvature F_xy(k) acts as an effective
 * magnetic field in k-space. The integrated Berry curvature over the BZ
 * gives the first Chern number (TKNN formula).
 *
 * Key references:
 *   M.V. Berry, Proc. R. Soc. Lond. A 392, 45 (1984)
 *   B. Simon, Phys. Rev. Lett. 51, 2167 (1983)
 *   D. Xiao, M.C. Chang, Q. Niu, RMP 82, 1959 (2010)
 */

#ifndef BERRY_PHASE_H
#define BERRY_PHASE_H

#include "topological_phase.h"

/* =========================================================================
 * Berry Connection (L1 Definition)
 * ========================================================================= */

/**
 * tp_berry_connection_1d — compute the Berry connection A(k) along 1D path.
 *
 * For a single band n with eigenstate |u_nk⟩, the Berry connection is:
 *   A_n(k) = -i ⟨u_nk| ∂_k |u_nk⟩
 *
 * Discrete approximation using adjacent k-points:
 *   A_n(k_mid) = -Im log ⟨u_n(k_i) | u_n(k_{i+1})⟩ / Δk
 *
 * This is the "link variable" formulation of Fukui et al., JPSJ 74, 1674.
 *
 * @param mesh    1D BZ mesh with N k-points
 * @param vec_fn  callback: k → |u(k)⟩ (normalized 2-component spinor)
 * @param ctx     user context passed to vec_fn
 * @param A_out   output Berry connection, length N (periodic: A[N-1] wraps)
 * @return        0 on success, -1 on error
 */
int tp_berry_connection_1d(const tp_bz_mesh_1d *mesh,
                            tp_complex_2vec (*vec_fn)(double k, void *ctx),
                            void *ctx,
                            double *A_out);

/**
 * tp_berry_phase_closed — Berry phase for a closed loop.
 *
 * The Berry phase γ_n = ∮ A_n(k) dk is gauge-invariant modulo 2π.
 * Computed using the discrete product formula (King-Smith & Vanderbilt,
 * PRB 47, 1651, 1993):
 *   γ = -Im log ∏_{i=0}^{N-1} ⟨u(k_i) | u(k_{i+1})⟩
 *
 * For the 1D BZ, the closed loop is the full [-π, π) with periodic BC.
 *
 * @param mesh    1D BZ mesh
 * @param vec_fn  |u(k)⟩ callback
 * @param ctx     user context
 * @return        Berry phase in radians (principal value in (-π, π])
 */
double tp_berry_phase_closed(const tp_bz_mesh_1d *mesh,
                              tp_complex_2vec (*vec_fn)(double k, void *ctx),
                              void *ctx);

/* =========================================================================
 * Berry Curvature (L1 Definition)
 * ========================================================================= */

/**
 * tp_berry_curvature_2d — Berry curvature F_xy(k) on a 2D BZ mesh.
 *
 * For band n: F_{xy}^n(k) = ∂_{k_x} A_y^n - ∂_{k_y} A_x^n
 *                       = -2 Im ⟨∂_{k_x} u_n | ∂_{k_y} u_n⟩
 *
 * Discrete formula (Fukui-Hatsugai-Suzuki, JPSJ 74, 1674, 2005):
 *   F_{xy}(k_ij) = -Im log [ U_x(k_ij) U_y(k_ij+dx) U_x*(k_ij+dy) U_y*(k_ij) ]
 * where U_μ(k) = ⟨u(k) | u(k+Δk_μ)⟩ / |⟨u(k) | u(k+Δk_μ)⟩|
 *
 * This lattice gauge theory approach ensures gauge invariance and
 * integer-quantized Chern number for any finite mesh.
 *
 * @param mesh     2D BZ mesh
 * @param vec_fn   |u(kx,ky)⟩ callback
 * @param ctx      user context
 * @param F_out    output curvature, size (Nx-1)*(Ny-1) flat array
 * @return         0 on success
 */
int tp_berry_curvature_2d(const tp_bz_mesh_2d *mesh,
                           tp_complex_2vec (*vec_fn)(double kx, double ky,
                                                      int band, void *ctx),
                           int band_idx,
                           void *ctx,
                           double *F_out);

/**
 * tp_berry_curvature_abelian — Abelian Berry curvature for non-degenerate band.
 *
 * Computes F_xy at a single k-point using the finite-difference formula
 * for the 2-band case where eigenvectors are known analytically.
 *
 * @param H_fn    H(kx,ky) callback returning tp_herm_2x2
 * @param kx, ky  momentum coordinates
 * @param dk      finite-difference step
 * @param ctx     user context
 * @return        F_xy(kx, ky)
 */
double tp_berry_curvature_at_k(
    tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
    double kx, double ky, double dk, void *ctx);

/* =========================================================================
 * Wilson Loop (L3: Holonomy, L8: Non-Abelian Berry Phase)
 * ========================================================================= */

/**
 * tp_wilson_loop_1d — Wilson loop along k_y at fixed k_x.
 *
 * The Wilson loop W(k_x) = P exp(i ∫_{-π}^{π} A_y(k_x, k_y) dk_y)
 * is a key diagnostic for topological phases. Its eigenvalues λ_n(k_x)
 * encode the Wannier center positions.
 *
 * For a 2-band system, we track the Berry phase of the occupied band
 * as k_x sweeps across the BZ. This is equivalent to the "hybrid Wannier
 * charge center" method (Soluyanov & Vanderbilt, PRB 83, 235401, 2011).
 *
 * @param mesh     2D BZ mesh
 * @param H_fn     H(kx, ky) callback
 * @param ctx      user context
 * @param theta    output Wilson loop phases, length mesh->Nx
 * @return         0 on success
 */
int tp_wilson_loop_1d(const tp_bz_mesh_2d *mesh,
                       tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                       void *ctx,
                       double *theta);

/* =========================================================================
 * Zak Phase (L6: 1D Topological Invariant)
 * ========================================================================= */

/**
 * tp_zak_phase — compute the Zak phase for a 1D band insulator.
 *
 * The Zak phase (J. Zak, PRL 62, 2747, 1989) is the Berry phase
 * across the 1D BZ:
 *   γ_Zak = i ∫_{-π}^{π} ⟨u_k | ∂_k | u_k⟩ dk
 *
 * In the presence of inversion symmetry, the Zak phase is quantized
 * to 0 or π (mod 2π), providing a Z2 classification of 1D insulators.
 *
 * @param mesh   1D BZ mesh
 * @param H_fn   H(k) callback
 * @param ctx    user context
 * @return       Zak phase in radians
 */
double tp_zak_phase(const tp_bz_mesh_1d *mesh,
                     tp_herm_2x2 (*H_fn)(double k, void *ctx),
                     void *ctx);

/* =========================================================================
 * Quantum Metric (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_quantum_metric — Fubini-Study metric on the Bloch bundle.
 *
 * The quantum geometric tensor T_ij = ⟨∂_i u|∂_j u⟩ - ⟨∂_i u|u⟩⟨u|∂_j u⟩
 * has real part g_ij (quantum metric) and imaginary part -F_ij/2 (Berry
 * curvature). The metric determines the spread of Wannier functions.
 *
 * Reference: Provost & Vallee, CMP 76, 289 (1980)
 *            Marzari & Vanderbilt, PRB 56, 12847 (1997)
 *
 * @param H_fn   H(kx,ky) callback
 * @param kx, ky momentum
 * @param dk     finite-difference step
 * @param g_xx, g_xy, g_yx, g_yy  output metric components
 * @param ctx    user context
 */
void tp_quantum_metric(tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                        double kx, double ky, double dk,
                        double *g_xx, double *g_xy,
                        double *g_yx, double *g_yy,
                        void *ctx);

#endif /* BERRY_PHASE_H */
