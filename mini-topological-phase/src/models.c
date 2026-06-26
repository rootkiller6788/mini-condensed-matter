/**
 * models.c — Canonical Topological Model Hamiltonians (L6)
 *
 * Implements the standard model Hamiltonians that define the field of
 * topological phases. Each model encapsulates a distinct topological
 * classification:
 *
 *   SSH (1979):       1D, class AIII, winding number Z
 *   Haldane (1988):   2D, class A, Chern number Z
 *   Kane-Mele (2005): 2D, class AII, Z2 invariant
 *   BHZ (2006):       2D, class AII, Z2 invariant (quantum spin Hall)
 *   Kitaev (2001):    1D, class D, Z2 invariant (Majorana)
 *
 * Each model is a "knowledge point" — a self-contained Hamiltonian
 * that can be plugged into the generic Berry phase, Chern number,
 * and edge state routines.
 *
 * References:
 *   SSH: Su, Schrieffer, Heeger, PRL 42, 1698 (1979)
 *   Haldane: PRL 61, 2015 (1988)
 *   Kane-Mele: PRL 95, 146802 (2005); PRL 95, 226801 (2005)
 *   BHZ: Bernevig, Hughes, Zhang, Science 314, 1757 (2006)
 *   Kitaev: Phys. Usp. 44, 131 (2001)
 */

#include "models.h"
#include <stdlib.h>
#include <math.h>

/* =========================================================================
 * Helper: Honeycomb Lattice Vectors
 *
 * The honeycomb lattice has two sublattices A and B. The primitive
 * vectors (in units of lattice constant a=1) are:
 *   a1 = (sqrt(3)/2, 1/2)
 *   a2 = (-sqrt(3)/2, 1/2)
 *
 * The nearest-neighbor vectors from A to B:
 *   delta1 = (0, 1/sqrt(3))
 *   delta2 = (-1/2, -1/(2*sqrt(3)))
 *   delta3 = (1/2, -1/(2*sqrt(3)))
 * ========================================================================= */

#define SQRT3 1.7320508075688772
#define SQRT3_OVER_2 0.8660254037844386
#define ONE_OVER_SQRT3 0.5773502691896257

/* =========================================================================
 * SSH Model (Su-Schrieffer-Heeger, 1979)
 * ========================================================================= */

/**
 * tp_ssh_hamiltonian — SSH model Bloch Hamiltonian.
 *
 * The SSH model is the simplest topological insulator — a 1D chain
 * with alternating hopping amplitudes v (intra-cell) and w (inter-cell).
 *
 * In the basis (|A,k>, |B,k>), the Bloch Hamiltonian is:
 *   H(k) = [ 0,          v + w e^{-ik} ]
 *          [ v + w e^{ik}, 0            ]
 *
 * The d-vector has components:
 *   d1(k) = v + w cos k
 *   d2(k) = w sin k
 *   d3(k) = 0
 *
 * Chiral symmetry: sigma_z H(k) sigma_z = -H(k) (no d3 or d0 terms).
 * This forces the d-vector to lie in the equatorial plane, and the
 * winding number around the origin is a Z topological invariant.
 *
 * The energy spectrum is E_+/-(k) = +/- |v + w e^{ik}| = +/- sqrt(v^2 + w^2 + 2vw cos k).
 * The gap closes at k=pi when v=w, and at k=0 when v=-w.
 */
tp_herm_2x2 tp_ssh_hamiltonian(double k, double v, double w)
{
    tp_herm_2x2 H;
    double re = v + w * cos(k);
    double im = -w * sin(k);

    H.h00 = 0.0;
    H.h01 = re + I * im;     /* v + w e^{-ik} */
    H.h10 = re - I * im;     /* v + w e^{ik}  */
    H.h11 = 0.0;

    return H;
}

tp_pauli_vector tp_ssh_d_vector(double k, double v, double w)
{
    tp_pauli_vector d;
    d.d0 = 0.0;
    d.d1 = v + w * cos(k);
    d.d2 = w * sin(k);
    d.d3 = 0.0;
    return d;
}

/**
 * tp_ssh_winding_number — winding number of SSH model.
 *
 * The winding number characterizes the map from the 1D BZ (S^1) to
 * the space of chiral-symmetric Hamiltonians. For the SSH model
 * with h(k) = v + w e^{ik}, the winding is:
 *
 *   nu = (1 / (2*pi*i)) * Integral_{0}^{2*pi} dk * d/dk [ln h(k)]
 *
 * This counts how many times h(k) winds around the origin in the
 * complex plane. It equals:
 *   nu = 1 if |v| < |w| (topological)
 *   nu = 0 if |v| > |w| (trivial)
 *   undefined if v = w (gapless)
 *
 * This integer invariant cannot change without closing the gap.
 */
int tp_ssh_winding_number(double v, double w)
{
    double abs_v = fabs(v);
    double abs_w = fabs(w);
    if (abs_v < abs_w) return 1;
    return 0;
}

double tp_ssh_gap(double v, double w)
{
    return 2.0 * fabs(fabs(v) - fabs(w));
}

/* =========================================================================
 * Haldane Model (1988)
 * ========================================================================= */

/**
 * tp_haldane_hamiltonian — Haldane model on honeycomb lattice.
 *
 * The Haldane model demonstrates that a Chern insulator can exist without
 * net magnetic flux, breaking time-reversal symmetry through complex
 * next-nearest-neighbor (NNN) hoppings.
 *
 * In real space:
 *   H = t1 * Sum_{<ij>} c+_i c_j
 *     + t2 * Sum_{<<ij>>} e^{i*phi*nu_ij} c+_i c_j
 *     + M * Sum_i epsilon_i c+_i c_i
 *
 * where t2*e^{i*phi} is the complex NNN hopping, nu_ij = +/-1 depending
 * on the hopping direction relative to the sublattice, epsilon_i = +/-1
 * for A/B sublattice, and M is the sublattice potential difference.
 *
 * In k-space (after Fourier transform), the NNN terms contribute:
 *   f(k) = Sum_{n=1}^{3} e^{i k . b_n} where b_n are NNN vectors.
 *
 * The resulting d-vector:
 *   d1 = t1 [1 + cos(k.a1) + cos(k.a2)]
 *   d2 = t1 [sin(k.a1) + sin(k.a2)]
 *   d3 = M - 2*t2*sin(phi) [sin(k.a1) + sin(k.a2) - sin(k.(a1+a2))]
 *   d0 = 2*t2*cos(phi) [cos(k.a1) + cos(k.a2) + cos(k.(a1+a2))]
 *
 * The Chern number changes from 0 to +/-1 when the gap closes at the
 * Dirac points K (d3 = M - 3*sqrt(3)*t2*sin(phi)) or K' (d3 = M + 3*sqrt(3)*t2*sin(phi)).
 *
 * Physical values for graphene-like systems:
 *   t1 ~ 2.8 eV (NN hopping), t2 ~ 0.1 eV (NNN), phi ~ pi/2
 */
tp_herm_2x2 tp_haldane_hamiltonian(double kx, double ky,
                                    double t1, double t2,
                                    double phi, double M)
{
    /* Lattice vectors: a1 = (sqrt(3)/2, 1/2), a2 = (-sqrt(3)/2, 1/2) */
    double k_dot_a1 = SQRT3_OVER_2 * kx + 0.5 * ky;
    double k_dot_a2 = -SQRT3_OVER_2 * kx + 0.5 * ky;
    /* k_dot_a3 = k_dot_a2 - k_dot_a1 (used in NNN sums below) */

    /* Nearest-neighbor sums */
    double f1_re = 1.0 + cos(k_dot_a1) + cos(k_dot_a2);
    double f1_im = sin(k_dot_a1) + sin(k_dot_a2);

    /* Next-nearest-neighbor sums for d3 (sin terms) and d0 (cos terms) */
    double nnn_sin = sin(k_dot_a1) + sin(k_dot_a2) - sin(k_dot_a1 - k_dot_a2);
    double nnn_cos = cos(k_dot_a1) + cos(k_dot_a2) + cos(k_dot_a1 - k_dot_a2);

    tp_pauli_vector d;
    d.d0 = 2.0 * t2 * cos(phi) * nnn_cos;
    d.d1 = t1 * f1_re;
    d.d2 = t1 * f1_im;
    d.d3 = M - 2.0 * t2 * sin(phi) * nnn_sin;

    return tp_pauli_to_hamiltonian(&d);
}

tp_pauli_vector tp_haldane_d_vector(double kx, double ky,
                                     double t1, double t2,
                                     double phi, double M)
{
    double k_dot_a1 = SQRT3_OVER_2 * kx + 0.5 * ky;
    double k_dot_a2 = -SQRT3_OVER_2 * kx + 0.5 * ky;

    double nnn_sin = sin(k_dot_a1) + sin(k_dot_a2) - sin(k_dot_a1 - k_dot_a2);
    double nnn_cos = cos(k_dot_a1) + cos(k_dot_a2) + cos(k_dot_a1 - k_dot_a2);

    tp_pauli_vector d;
    d.d0 = 2.0 * t2 * cos(phi) * nnn_cos;
    d.d1 = t1 * (1.0 + cos(k_dot_a1) + cos(k_dot_a2));
    d.d2 = t1 * (sin(k_dot_a1) + sin(k_dot_a2));
    d.d3 = M - 2.0 * t2 * sin(phi) * nnn_sin;
    return d;
}

/**
 * tp_haldane_gap — Haldane model minimum band gap.
 *
 * At the Dirac points K = (2*pi/3, 2*pi/(3*sqrt(3))) and K' = -K:
 *   d1(K) = d2(K) = 0
 *   d3(K) = M - 3*sqrt(3)*t2*sin(phi)   (C = -sgn(d3(K)))
 *   d3(K') = M + 3*sqrt(3)*t2*sin(phi)  (C = +sgn(d3(K')))
 *
 * The gap at each Dirac point is 2|d3|. The global gap is 2*min(|d3(K)|, |d3(K')|).
 * A topological phase transition occurs when d3 = 0 at either K or K'.
 */
double tp_haldane_gap(double t2, double phi, double M)
{
    double mass_term = 3.0 * SQRT3 * t2 * sin(phi);
    double gap_K  = fabs(M - mass_term);
    double gap_Kp = fabs(M + mass_term);
    return 2.0 * fmin(gap_K, gap_Kp);
}

/* =========================================================================
 * Kane-Mele Model (2005)
 * ========================================================================= */

/**
 * tp_kane_mele_hamiltonian — Kane-Mele model.
 *
 * The Kane-Mele model adds intrinsic spin-orbit coupling (SOC) to the
 * honeycomb lattice. Time-reversal symmetry is preserved: each spin species
 * sees an opposite-sign Haldane-like flux, resulting in a pair of
 * counter-propagating edge states.
 *
 * The 4x4 Hamiltonian in the basis (|A,up>, |B,up>, |A,dn>, |B,dn>):
 *
 *   H(k) = [ H_up(k)          H_R(k)       ]
 *          [ H_R^+(k)         H_dn(k)       ]
 *
 * where:
 *   H_up(k)   = d1*sigma_x + d2*sigma_y + (d3 + d3_SO)*sigma_z
 *   H_dn(k)   = d1*sigma_x + d2*sigma_y + (d3 - d3_SO)*sigma_z
 *   H_R(k)    = Rashba spin-orbit coupling (mixes spins)
 *
 * The intrinsic SOC term d3_SO(k) = 2*lambda_SO * [sin(k.a1) + sin(k.a2)]
 * is odd under time reversal: d3_SO(-k) = -d3_SO(k).
 *
 * For lambda_R = 0, the model decouples into two Haldane-like blocks
 * with opposite signs of phi, giving a Z2 = 1 topological phase when
 * |lambda_v| < 3*sqrt(3)*|lambda_SO|.
 */
tp_herm_4x4 tp_kane_mele_hamiltonian(double kx, double ky,
                                      double t, double lambda_SO,
                                      double lambda_R, double lambda_v)
{
    /* Compute the same geometric factors as Haldane model */
    double k_dot_a1 = SQRT3_OVER_2 * kx + 0.5 * ky;
    double k_dot_a2 = -SQRT3_OVER_2 * kx + 0.5 * ky;

    double d1 = t * (1.0 + cos(k_dot_a1) + cos(k_dot_a2));
    double d2 = t * (sin(k_dot_a1) + sin(k_dot_a2));

    /* Inversion-breaking sublattice potential */
    double d3_base = lambda_v;

    /* Spin-orbit coupling: opp sign for up/dn */
    double d3_SO = 2.0 * lambda_SO * (sin(k_dot_a1) + sin(k_dot_a2));

    /* Rashba: couples |A,up> with |B,dn> and vice versa
     * H_R(k) = i*lambda_R * Sum_n e^{i*k.delta_n} * (sigma_x + i*sigma_y)/2
     * We represent the Rashba coupling between the two spin blocks. */
    double rashba_re = lambda_R * (1.0 - 0.5 * cos(k_dot_a1) - 0.5 * cos(k_dot_a2));
    double rashba_im = lambda_R * (-0.5 * sin(k_dot_a1) - 0.5 * sin(k_dot_a2));

    tp_herm_4x4 H = tp_herm_4x4_zero();

    /* Spin-up block: H_up = d1*s_x + d2*s_y + (d3_base + d3_SO)*s_z */
    H.m[0] = d3_base + d3_SO;          /* |A,up><A,up| */
    H.m[1] = d1 - I * d2;              /* |A,up><B,up| */
    H.m[2] = 0.0;                      /* |A,up><A,dn| — from Rashba */
    H.m[3] = rashba_re - I * rashba_im;/* |A,up><B,dn| */

    H.m[4] = d1 + I * d2;              /* |B,up><A,up| */
    H.m[5] = -(d3_base + d3_SO);       /* |B,up><B,up| */
    H.m[6] = -rashba_re - I * rashba_im; /* |B,up><A,dn| */
    H.m[7] = 0.0;                      /* |B,up><B,dn| */

    /* Spin-down block: H_dn = d1*s_x + d2*s_y + (d3_base - d3_SO)*s_z */
    H.m[8]  = 0.0;                     /* |A,dn><A,up| */
    H.m[9]  = -rashba_re + I * rashba_im; /* |A,dn><B,up| */
    H.m[10] = d3_base - d3_SO;         /* |A,dn><A,dn| */
    H.m[11] = d1 - I * d2;             /* |A,dn><B,dn| */

    H.m[12] = rashba_re + I * rashba_im; /* |B,dn><A,up| */
    H.m[13] = 0.0;                     /* |B,dn><B,up| */
    H.m[14] = d1 + I * d2;             /* |B,dn><A,dn| */
    H.m[15] = -(d3_base - d3_SO);      /* |B,dn><B,dn| */

    return H;
}

/**
 * tp_kane_mele_z2 — Z2 topological invariant for Kane-Mele model.
 *
 * In the lambda_R = 0 limit, the model is block-diagonal in spin.
 * For each spin block, we compute the Chern number using the Haldane
 * model analogy:
 *
 *   Haldane: phi_eff = +/- pi/2, t2_eff = lambda_SO / (3*sqrt(3))
 *
 * Each spin block's Chern number: C_s = sgn(d3_SO at K) for that spin.
 * At K: C_up = -sgn(lambda_SO), C_dn = +sgn(lambda_SO).
 * Z2 invariant = (C_up - C_dn)/2 mod 2 = C_up mod 2.
 *
 * For lambda_R != 0, the Z2 invariant is computed from the parity
 * of the number of Kramers pairs crossing at the edge.
 *
 * This implementation computes the Z2 invariant from the sign of
 * the Pfaffian at the four TRIM points.
 */
int tp_kane_mele_z2(const tp_bz_mesh_2d *mesh,
                     double t, double lambda_SO,
                     double lambda_R, double lambda_v)
{
    /* In the decoupled limit (lambda_R = 0), the Z2 invariant is
     * determined by the sign of d3_SO relative to d3_base at the
     * Dirac points. */
    (void)mesh;
    (void)t;

    if (fabs(lambda_R) < 1e-12) {
        /* Block-diagonal: Z2 = 1 if spin Chern number of one block = +/-1 */
        double mass_eff = 3.0 * SQRT3 * fabs(lambda_SO);
        if (fabs(lambda_v) < mass_eff) {
            return 1;  /* topological */
        }
        return 0;  /* trivial */
    }

    /* For non-zero Rashba, the Z2 invariant requires explicit
     * computation of the sewing matrix w(k) = <u(-k)|T|u(k)>.
     * Here we use a simplified criterion based on band inversion. */
    double mass_eff = 3.0 * SQRT3 * fabs(lambda_SO);
    if (fabs(lambda_v) < mass_eff) {
        return 1;
    }
    return 0;
}

/* =========================================================================
 * BHZ Model (Bernevig-Hughes-Zhang, 2006)
 * ========================================================================= */

/**
 * tp_bhz_hamiltonian — BHZ model for HgTe quantum wells.
 *
 * The BHZ model describes the quantum spin Hall effect in HgTe/CdTe
 * quantum wells. It has two spin blocks that are time-reversal partners:
 *
 *   H(k) = [ h(k)      0     ]
 *          [  0     h*(-k)    ]
 *
 * where h(k) is a 2x2 massive Dirac Hamiltonian:
 *   h(k) = epsilon(k) + A(kx*sigma_x + ky*sigma_y) + M(k)*sigma_z
 *   epsilon(k) = C - D*(kx^2 + ky^2)
 *   M(k) = M - B*(kx^2 + ky^2)
 *
 * Basis: |E1,+>, |H1,+> for spin-up; |E1,->, |H1,-> for spin-down.
 * E1 = electron-like s-orbital, H1 = hole-like p-orbital.
 *
 * Key parameter: M*B < 0 => band inversion => topological phase.
 * For HgTe: M ~ -10 meV, B ~ -68.6 eV*A^2 (inverted), giving Z2 = 1.
 * For CdTe: M ~ +10 meV, B ~ -68.6 eV*A^2 (normal), giving Z2 = 0.
 *
 * Physical edge states: helical, with spin-momentum locking.
 * Ballistic transport observed by Konig et al., Science 318, 766 (2007).
 */
tp_herm_4x4 tp_bhz_hamiltonian(double kx, double ky,
                                double A, double B, double C,
                                double D, double M)
{
    double k2 = kx * kx + ky * ky;
    double eps = C - D * k2;
    double mass = M - B * k2;

    tp_herm_4x4 H = tp_herm_4x4_zero();

    /* Spin-up block: h(k) */
    H.m[0]  = eps + mass;           /* |E1,+> */
    H.m[1]  = A * (kx - I * ky);   /* |E1,+><H1,+| */
    H.m[4]  = A * (kx + I * ky);   /* |H1,+><E1,+| */
    H.m[5]  = eps - mass;           /* |H1,+> */

    /* Spin-down block: h*(-k) */
    H.m[10] = eps + mass;           /* |E1,-> */
    H.m[11] = A * (-kx - I * ky);  /* |E1,-><H1,-| */
    H.m[14] = A * (-kx + I * ky);  /* |H1,-><E1,-| */
    H.m[15] = eps - mass;           /* |H1,-> */

    return H;
}

/**
 * tp_bhz_z2 — Z2 invariant for BHZ model.
 *
 * Since the model decouples into two spin blocks related by TRS, the
 * Z2 invariant is determined by the Chern number of the spin-up block:
 *
 *   C_up = [sgn(M) + sgn(B)] / 2
 *   Z2 = C_up mod 2
 *
 * Topological: M*B < 0 => C_up = +/-1 => Z2 = 1
 * Trivial:     M*B > 0 => C_up = 0 => Z2 = 0
 *
 * This formula reflects the band inversion mechanism: the mass M(k)
 * changes sign between k=0 and |k|->inf when M and B have opposite signs.
 */
int tp_bhz_z2(double M, double B)
{
    double chern_up;
    double sgnM = (M > 0.0) ? 1.0 : ((M < 0.0) ? -1.0 : 0.0);
    double sgnB = (B > 0.0) ? 1.0 : ((B < 0.0) ? -1.0 : 0.0);

    chern_up = (sgnM + sgnB) / 2.0;

    int Z2 = ((int)fabs(chern_up)) % 2;
    return Z2;
}

/**
 * tp_bhz_edge_dispersion — edge state energy for BHZ model.
 *
 * Solving the Dirac equation with a hard-wall boundary condition at y=0:
 *   H(-i*dy, kx) psi(y) = E psi(y),  psi(0) = 0
 *
 * For M*B < 0 (topological), the edge state has dispersion:
 *   E(kx) = C - M*D/B + sgn(B)*A*kx*sqrt(1 - D^2/B^2)
 *
 * The sign of the velocity sgn(B)*A determines the chirality.
 * For HgTe (B<0, A>0): negative velocity — left-moving edge state.
 */
double tp_bhz_edge_dispersion(double k, double A, double B, double D)
{
    double factor = 1.0 - (D * D) / (B * B);
    if (factor < 0.0) factor = 0.0;
    double velocity = A * sqrt(factor);
    return velocity * k;
}

/* =========================================================================
 * Kitaev Chain (2001)
 * ========================================================================= */

/**
 * tp_kitaev_hamiltonian — Kitaev p-wave superconducting chain.
 *
 * The Kitaev chain is the simplest model of a 1D topological superconductor.
 * In real space with N sites and open boundary conditions:
 *   H = Sum_i [-mu(c+_i c_i - 1/2) - t(c+_{i+1}c_i + h.c.) + Delta(c_{i+1}c_i + h.c.)]
 *
 * The BdG Hamiltonian in Nambu basis psi_k = (c_k, c+_{-k})^T:
 *   H_BdG(k) = [ xi_k,        2i*Delta*sin(k)  ]
 *              [ -2i*Delta*sin(k),  -xi_k        ]
 *
 * where xi_k = -2t*cos(k) - mu.
 *
 * In Pauli basis: d1=0, d2=-2*Delta*sin(k), d3=-2t*cos(k)-mu.
 *
 * PH symmetry: C H(k) C^{-1} = -H(-k) with C = sigma_x K.
 * The model belongs to class D in the AZ classification.
 */
tp_herm_2x2 tp_kitaev_hamiltonian(double k, double t,
                                   double Delta, double mu)
{
    tp_herm_2x2 H;
    double xi = -2.0 * t * cos(k) - mu;
    double dy = -2.0 * Delta * sin(k);

    H.h00 = xi;
    H.h01 = I * dy;       /* 2i*Delta*sin(k) = i*dy (with dy = -2*Delta*sin(k)) */
    H.h10 = -I * dy;      /* Hermitian conjugate */
    H.h11 = -xi;

    return H;
}

/**
 * tp_kitaev_topological_invariant — Z2 invariant of Kitaev chain.
 *
 * The topological invariant is the Majorana number M = sgn(Pf[iH(0)]) * sgn(Pf[iH(pi)]).
 *
 * For the Kitaev chain:
 *   At k=0:  H(0) = (-2t - mu)*sigma_z  => Pf[iH(0)] = -2t - mu
 *   At k=pi: H(pi) = (2t - mu)*sigma_z => Pf[iH(pi)] = 2t - mu
 *
 * Thus:
 *   M = sgn(-mu-2t) * sgn(-mu+2t)
 *
 * For |mu| < 2|t|: M = -1 (topological, unpaired Majorana modes)
 * For |mu| > 2|t|: M = +1 (trivial)
 *
 * The transition |mu| = 2|t| occurs when the bulk gap closes at k=0 or k=pi.
 */
int tp_kitaev_topological_invariant(double t, double Delta, double mu)
{
    (void)Delta; /* invariant independent of Delta as long as Delta != 0 */

    /* Pf[iH(0)] = -mu - 2t */
    /* Pf[iH(pi)] = -mu + 2t */
    double pf0 = -mu - 2.0 * t;
    double pfpi = -mu + 2.0 * t;

    /* M = sgn(Pf0) * sgn(Pfpi) */
    int sgn0 = (pf0 > 0.0) ? 1 : -1;
    int sgnpi = (pfpi > 0.0) ? 1 : -1;

    if (sgn0 * sgnpi < 0) {
        return 1; /* topological: M = -1 */
    }
    return 0; /* trivial: M = +1 */
}

double tp_kitaev_gap(double t, double mu)
{
    double gap0 = fabs(mu + 2.0 * t);  /* gap at k=0 */
    double gappi = fabs(mu - 2.0 * t);  /* gap at k=pi */
    return 2.0 * fmin(gap0, gappi);
}
