/**
 * models.h — Canonical Topological Models (L6)
 *
 * This header defines the standard model Hamiltonians for topological
 * phases of matter. Each model is a milestone in the field:
 *
 *   SSH (1979)  — 1D, chiral symmetry, winding number Z
 *   Haldane (1988) — 2D, broken TRS, Chern insulator Z
 *   Kane-Mele (2005) — 2D, TRS, Z2 topological insulator
 *   BHZ (2006) — HgTe quantum well, quantum spin Hall Z2
 *   Kitaev (2001) — 1D p-wave SC, Majorana zero modes Z2
 *
 * Each model Hamiltonian can be used with the generic Berry phase,
 * Chern number, and edge state routines in this module.
 */

#ifndef MODELS_H
#define MODELS_H

#include "topological_phase.h"

/* =========================================================================
 * SSH Model (Su-Schrieffer-Heeger, 1979) — L6
 * ========================================================================= */

/**
 * tp_ssh_hamiltonian — SSH model Bloch Hamiltonian.
 *
 * The SSH model describes spinless fermions on a 1D dimerized chain:
 *   H = Sum_i [ v c+_{A,i} c_{B,i} + w c+_{B,i} c_{A,i+1} + h.c. ]
 *
 * In k-space (2-band):
 *   H(k) = [0,           v + w e^{-ik}    ]
 *          [v + w e^{ik}, 0                ]
 *   d(k) = (v + w cos k, w sin k, 0)
 *
 * Topological invariant: winding number of d(k) around origin.
 *   nu = 1 (|v| < |w|): topological, edge zero modes
 *   nu = 0 (|v| > |w|): trivial
 *
 * @param k   momentum in [-pi, pi)
 * @param v   intra-cell hopping
 * @param w   inter-cell hopping
 * @return    H(k) as tp_herm_2x2
 */
tp_herm_2x2 tp_ssh_hamiltonian(double k, double v, double w);

/**
 * tp_ssh_d_vector — SSH model in d-vector representation.
 *
 * @return d(k) = (v + w cos k, w sin k, 0)
 */
tp_pauli_vector tp_ssh_d_vector(double k, double v, double w);

/**
 * tp_ssh_winding_number — winding number of the SSH model.
 *
 * The winding number nu = (1/2*pi*i) Integral dk d_k ln h(k) where
 * h(k) = v + w e^{ik} is the off-diagonal element.
 *
 * Analytical result: nu = 1 if |v| < |w|, 0 if |v| > |w|.
 *
 * @param v   intra-cell hopping
 * @param w   inter-cell hopping
 * @return    winding number (0 or 1)
 */
int tp_ssh_winding_number(double v, double w);

/**
 * tp_ssh_gap — SSH model energy gap.
 *
 * Delta = 2 * ||v| - |w|| (minimum gap at k=0 or k=pi).
 * Gap closes at |v| = |w| (topological phase transition).
 *
 * @return minimum gap
 */
double tp_ssh_gap(double v, double w);

/* =========================================================================
 * Haldane Model (1988) — L6
 * ========================================================================= */

/**
 * tp_haldane_hamiltonian — Haldane model on honeycomb lattice.
 *
 * The first model of a Chern insulator (quantum anomalous Hall effect)
 * without net magnetic flux. It adds complex next-nearest-neighbor
 * hoppings that break time-reversal symmetry while preserving zero
 * net flux per unit cell.
 *
 * H(k) = d0(k)I + d1(k)sigma1 + d2(k)sigma2 + d3(k)sigma3
 *
 * d1 = t1 [1 + cos(k.a1) + cos(k.a2)]
 * d2 = t1 [sin(k.a1) + sin(k.a2)]
 * d3 = M - 2*t2*sin(phi) [sin(k.a1) + sin(k.a2) + sin(k.(a1-a2))]
 * d0 = 2*t2*cos(phi) [cos(k.a1) + cos(k.a2) + cos(k.(a1-a2))]
 *
 * where a1 = (sqrt(3)/2, 3/2), a2 = (-sqrt(3)/2, 3/2) in units of lattice const.
 *
 * Phase diagram:
 *   |M| < 3*sqrt(3)*|t2*sin(phi)| -> Chern number C = +/-1 (topological)
 *   |M| > 3*sqrt(3)*|t2*sin(phi)| -> C = 0 (trivial)
 *
 * @param kx, ky  momentum components
 * @param t1      nearest-neighbor hopping
 * @param t2      next-nearest-neighbor hopping
 * @param phi     NNN hopping phase (TRS breaking)
 * @param M       on-site energy imbalance (inversion breaking)
 * @return        H(kx,ky) as tp_herm_2x2
 */
tp_herm_2x2 tp_haldane_hamiltonian(double kx, double ky,
                                    double t1, double t2,
                                    double phi, double M);

/**
 * tp_haldane_d_vector — Haldane model in d-vector representation.
 */
tp_pauli_vector tp_haldane_d_vector(double kx, double ky,
                                     double t1, double t2,
                                     double phi, double M);

/**
 * tp_haldane_gap — Haldane model minimum gap at K/K' points.
 *
 * Delta_K  = |M - 3*sqrt(3)*t2*sin(phi)|
 * Delta_K' = |M + 3*sqrt(3)*t2*sin(phi)|
 * Global gap Delta = min(Delta_K, Delta_K').
 *
 * @return minimum energy gap
 */
double tp_haldane_gap(double t2, double phi, double M);

/* =========================================================================
 * Kane-Mele Model (2005) — L6
 * ========================================================================= */

/**
 * tp_kane_mele_hamiltonian — Kane-Mele model on honeycomb lattice.
 *
 * The first model of a Z2 topological insulator. It adds spin-orbit
 * coupling (SOC) to graphene, preserving time-reversal symmetry.
 *
 * H = H_KM_up xor H_KM_dn, where each spin block is a 2x2 matrix with
 * opposite Chern numbers C_up = +1, C_dn = -1, giving Z2 = 1.
 *
 * The full Hamiltonian is 4x4 in (A_up, B_up, A_dn, B_dn) basis:
 *   H(k) = d1*sigma1*s0 + d2*sigma2*s0 + (d3 + d3_SO)sigma3*s3 + d0
 *
 * where d3_SO = 2*lambda_SO*[sin(k.a1) + sin(k.a2)] and s3 acts on spin.
 *
 * @param kx, ky   momentum
 * @param t        nearest-neighbor hopping
 * @param lambda_SO spin-orbit coupling strength
 * @param lambda_R  Rashba SOC (mixes spins)
 * @param lambda_v  sublattice potential (inversion breaking)
 * @return         H(kx,ky) as 4x4 Hermitian matrix
 */
tp_herm_4x4 tp_kane_mele_hamiltonian(double kx, double ky,
                                      double t, double lambda_SO,
                                      double lambda_R, double lambda_v);

/**
 * tp_kane_mele_z2 — Z2 invariant for the Kane-Mele model.
 *
 * In the lambda_R = 0 (spin-conserving) limit, the Z2 invariant is
 * determined by the spin Chern number:
 *   Z2 = (C_up - C_dn)/2 mod 2
 * Since C_up = -C_dn by TRS, Z2 = C_up mod 2.
 *
 * @param mesh  2D BZ mesh
 * @param t, lambda_SO, lambda_R, lambda_v  model parameters
 * @return      Z2 invariant (0 = trivial, 1 = topological)
 */
int tp_kane_mele_z2(const tp_bz_mesh_2d *mesh,
                     double t, double lambda_SO,
                     double lambda_R, double lambda_v);

/* =========================================================================
 * BHZ Model (Bernevig-Hughes-Zhang, 2006) — L6
 * ========================================================================= */

/**
 * tp_bhz_hamiltonian — BHZ model for HgTe/CdTe quantum wells.
 *
 * Effective 4x4 Hamiltonian describing the quantum spin Hall effect:
 *   H(k) = [ H(k)   0   ]
 *          [  0   H*(-k) ]
 *
 * where each 2x2 block is:
 *   H(k) = epsilon(k)*I + A*(k_x*sigma_x + k_y*sigma_y) + (M - B*k^2)*sigma_z
 *   epsilon(k) = C - D*k^2
 *
 * The model predicts a topological phase for d > d_c (well width
 * above critical value) with Z2 = 1 and helical edge states.
 *
 * Basis: (|E1,+>, |H1,+>, |E1,->, |H1,->)
 *   E1: electron-like, H1: hole-like, +/-: spin parity
 *
 * @param kx, ky  momentum (in units of inverse lattice constant)
 * @param A       linear coupling (velocity parameter)
 * @param B       quadratic mass parameter
 * @param C       overall energy shift
 * @param D       quadratic dispersion parameter
 * @param M       Dirac mass (band inversion parameter)
 * @return        H(kx,ky) as 4x4 Hermitian matrix
 */
tp_herm_4x4 tp_bhz_hamiltonian(double kx, double ky,
                                double A, double B, double C,
                                double D, double M);

/**
 * tp_bhz_z2 — Z2 invariant for the BHZ model.
 *
 * The BHZ model decouples into two spin blocks. The Z2 invariant
 * is 0 if M*B > 0 (trivial) and 1 if M*B < 0 (inverted).
 *
 * @return Z2 invariant (0 or 1)
 */
int tp_bhz_z2(double M, double B);

/**
 * tp_bhz_edge_dispersion — helical edge state dispersion.
 *
 * For the topological phase (M*B < 0), the edge states have
 * linear dispersion:
 *   E_+/-(k) = +/- A * sqrt(1 - D^2/B^2) * k
 * These are helical: opposite spins propagate in opposite directions.
 *
 * @param k      parallel momentum
 * @param A,B,D  BHZ model parameters
 * @return       edge state energy E(k)
 */
double tp_bhz_edge_dispersion(double k, double A, double B, double D);

/* =========================================================================
 * Kitaev Chain (2001) — L6
 * ========================================================================= */

/**
 * tp_kitaev_hamiltonian — Kitaev p-wave superconducting chain.
 *
 * 1D model of a topological superconductor hosting Majorana zero modes:
 *   H = -mu*Sum_i c+_i*c_i - Sum_i [ t*c+_{i+1}*c_i + D*c_{i+1}*c_i + h.c. ]
 *
 * In Nambu basis (c_k, c+_{-k})^T, the BdG Hamiltonian is:
 *   H_BdG(k) = [ -2t cos k - mu,    2i*D*sin k  ]
 *              [ -2i*D*sin k,      2t cos k + mu ]
 *
 * Expanding in Pauli basis: H(k) = d(k).sigma with
 *   d1 = 0,  d2 = -2*D*sin k,  d3 = -2t cos k - mu
 *
 * Topological invariant: Pfaffian sign at k=0 and k=pi.
 * Topological phase: |mu| < 2|t| (supports Majorana zero modes).
 *
 * @param k      momentum
 * @param t      hopping
 * @param Delta  p-wave pairing amplitude
 * @param mu     chemical potential
 * @return       H_BdG(k) as tp_herm_2x2
 */
tp_herm_2x2 tp_kitaev_hamiltonian(double k, double t,
                                   double Delta, double mu);

/**
 * tp_kitaev_topological_invariant — Kitaev chain topological invariant.
 *
 * The Z2 invariant is determined by the Pfaffian at TRIM points:
 *   nu = sgn(Pf[H(0)]) * sgn(Pf[H(pi)])
 *   topological: nu = -1 (|mu| < 2|t|)
 *   trivial:     nu = +1 (|mu| > 2|t|)
 *
 * The invariant can also be expressed via the winding of d(k):
 *   W = (1/2pi) Integral d_k arg(d3 + i*d2) dk
 *
 * @param t, Delta, mu  model parameters
 * @return              Z2 invariant (0 = trivial, 1 = topological)
 */
int tp_kitaev_topological_invariant(double t, double Delta, double mu);

/**
 * tp_kitaev_gap — Kitaev chain bulk gap.
 *
 * Delta_bulk = min_k 2|E(k)| = 2 * min(|mu+2t|, |mu-2t|)
 * Gap closes at mu = +/-2t (topological phase transition).
 *
 * @return bulk energy gap
 */
double tp_kitaev_gap(double t, double mu);

#endif /* MODELS_H */
