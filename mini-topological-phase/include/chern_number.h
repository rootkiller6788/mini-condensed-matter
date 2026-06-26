/**
 * chern_number.h — Chern Number and TKNN Formula
 *
 * L1 Definition: The Chern number is the integral of Berry curvature over
 * the 2D Brillouin zone.
 *
 * L4 Fundamental Law: TKNN formula (Thouless, Kohmoto, Nightingale,
 * den Nijs, PRL 49, 405, 1982):
 *   σ_xy = (e²/h) C,  C = (1/2π) ∫_BZ F_xy d²k
 *
 * The Hall conductance is quantized in units of e²/h, with the Chern
 * number C ∈ Z as the topological invariant.
 *
 * L5 Computational Methods: Multiple algorithms for computing C on
 * discrete BZ meshes.
 */

#ifndef CHERN_NUMBER_H
#define CHERN_NUMBER_H

#include "topological_phase.h"

/* =========================================================================
 * Chern Number via Berry Curvature Integration (L5)
 * ========================================================================= */

/**
 * tp_chern_number_fhs — Chern number via Fukui-Hatsugai-Suzuki method.
 *
 * This is the standard lattice gauge theory method. The Berry curvature
 * on each plaquette is computed as:
 *   F_12(k) = -Im log[U_1(k) U_2(k+1̂) U_1*(k+2̂) U_2*(k)]
 * where U_μ(k) = ⟨u(k)|u(k+μ̂)⟩ / |⟨u(k)|u(k+μ̂)⟩| are the link variables.
 *
 * The Chern number is then C = (1/2π) Σ_plaquettes F_12(k).
 * This formula is guaranteed to give an integer for any mesh size
 * (as long as the gap does not close).
 *
 * Reference: Fukui, Hatsugai, Suzuki, JPSJ 74, 1674 (2005)
 *
 * @param mesh  2D BZ mesh (should be ≥ 10×10 for reliable results)
 * @param H_fn  Bloch Hamiltonian H(kx,ky) callback
 * @param ctx   user context
 * @return      Chern number (integer)
 */
int tp_chern_number_fhs(const tp_bz_mesh_2d *mesh,
                         tp_herm_2x2 (*H_fn)(double kx, double ky, void *ctx),
                         void *ctx);

/* =========================================================================
 * Chern Number via d-vector Winding (L5)
 * ========================================================================= */

/**
 * tp_chern_number_winding — Chern number from the winding of d̂(k).
 *
 * For a 2-band Hamiltonian H(k) = d(k)·σ, the Chern number of the
 * lower band is the degree (Pontryagin index) of the map
 * d̂ : BZ(T²) → S².
 *
 *   C = (1/4π) ∫ d²k  d̂ · (∂_kx d̂ × ∂_ky d̂)
 *
 * This is the "skyrmion number" formula. It is equivalent to the
 * Berry curvature method but uses the Pauli-vector representation.
 *
 * @param mesh  2D BZ mesh
 * @param d_fn  d(kx,ky) callback (returns tp_pauli_vector)
 * @param ctx   user context
 * @return      Chern number (integer)
 */
int tp_chern_number_winding(
    const tp_bz_mesh_2d *mesh,
    tp_pauli_vector (*d_fn)(double kx, double ky, void *ctx),
    void *ctx);

/**
 * tp_chern_number_2band_analytic — Chern number for the 2-band case
 * using the d-vector formula evaluated at a single k-point.
 *
 * Computes the integrand of the skyrmion formula:
 *   Ω(k) = d̂ · (∂_kx d̂ × ∂_ky d̂) / 2
 * The full Chern number is (1/4π) ∫ Ω(k) d²k.
 *
 * @param d_fn   d(kx,ky) callback
 * @param kx, ky momentum
 * @param dk     finite-difference step for derivatives
 * @param ctx    user context
 * @return       skyrmion density Ω(kx,ky) at this k-point
 */
double tp_skyrme_density(
    tp_pauli_vector (*d_fn)(double kx, double ky, void *ctx),
    double kx, double ky, double dk, void *ctx);

/* =========================================================================
 * Hall Conductance (L6: Integer Quantum Hall Effect)
 * ========================================================================= */

/**
 * tp_hall_conductance — quantized Hall conductance from Chern number.
 *
 * The Hall conductance σ_xy = C * e²/h, where the conductance quantum
 * e²/h = 1/25812.807... Ω⁻¹.
 *
 * This is the TKNN formula in physical units.
 *
 * @param C      Chern number
 * @return       σ_xy in units of e²/h
 */
double tp_hall_conductance(int C);

/**
 * tp_hall_conductance_si — Hall conductance in SI units (siemens).
 *
 * @param C      Chern number
 * @return       σ_xy in siemens (Ω⁻¹)
 */
double tp_hall_conductance_si(int C);

/* =========================================================================
 * Valley Chern Number (L8: Advanced Topic)
 * ========================================================================= */

/**
 * tp_valley_chern_number — valley-resolved Chern number.
 *
 * In systems with valley degeneracy (e.g., graphene with broken
 * inversion symmetry), each valley K/K' contributes a half-integer
 * Chern number. The total system has C = 0 but C_valley = ±1/2 per valley.
 *
 * This function computes the Chern number restricted to a region
 * around a specific valley in k-space.
 *
 * @param mesh      2D BZ mesh
 * @param H_fn      H(kx,ky) callback
 * @param k0x, k0y  valley center
 * @param radius    radius around valley (usually ~1 in lattice units)
 * @param ctx       user context
 * @return          valley Chern number (may be half-integer)
 */
double tp_valley_chern_number(const tp_bz_mesh_2d *mesh,
                               tp_herm_2x2 (*H_fn)(double kx, double ky,
                                                    void *ctx),
                               double k0x, double k0y, double radius,
                               void *ctx);

#endif /* CHERN_NUMBER_H */
