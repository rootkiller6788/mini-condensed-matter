/**
 * quantum_hall_topology.h -- Topological Invariants in QHE
 *
 * Reference: Thouless et al. (TKNN, 1982), Kohmoto (1985),
 *            Haldane (1988), Hasan & Kane (RMP, 2010)
 * MIT 8.511, Stanford PHYSICS 370, Berkeley PHYS 242
 *
 * L3-L4: Chern numbers, Berry curvature, TKNN invariant,
 *        Kubo formula, edge-bulk correspondence
 */

#ifndef QUANTUM_HALL_TOPOLOGY_H
#define QUANTUM_HALL_TOPOLOGY_H

#include "quantum_hall_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L3: Berry Curvature and Chern Numbers
 * ================================================================ */

/**
 * berry_curvature_haldane: Compute Berry curvature on k-mesh
 *   for Haldane model (2-band Chern insulator)
 *
 * @kx, ky:        k-point coordinates (in units of 1/a)
 * @t1:            Nearest-neighbor hopping (eV)
 * @t2:            Next-nearest-neighbor hopping (eV)
 * @M:             Semion mass / sublattice potential (eV)
 * @phi:           NNN hopping phase (rad) -- breaks TRS
 * @result:        [out] berry_curvature_t at (kx,ky)
 *
 * Haldane Hamiltonian (1988):
 *   H(k) = d0(k)*I + d1(k)*sigma_x + d2(k)*sigma_y + d3(k)*sigma_z
 *
 * d1 = t1 * Sum_n cos(k . a_n)  -- nearest neighbor
 * d2 = t1 * Sum_n sin(k . a_n)
 * d3 = M - 2*t2*sin(phi) * Sum_n sin(k . b_n)  -- NNN with phase
 * d0 = 2*t2*cos(phi) * Sum_n cos(k . b_n)
 *
 * sigma_i are Pauli matrices in sublattice space
 * Berry curvature: Omega(k) = (1/2) * d_hat . (d_x d_hat x d_y d_hat)
 *   where d_hat = d/|d|
 *
 * Theorem: For |t2/t1*sin(phi)| > |M|/(3*sqrt(3)), system is topological
 *          with Chern number C = +-1
 */
void berry_curvature_haldane(double kx, double ky,
                              double t1, double t2, double M, double phi,
                              berry_curvature_t *result);

/**
 * berry_curvature_generic_2band: Compute Berry curvature for generic
 *   2-band Hamiltonian parametrized by d(k) vector field
 * @d1,d2,d3:     d(k) vector components at given k
 * @dkx1..dkx3:   Partial derivatives d(d)/d(kx)
 * @dky1..dky3:   Partial derivatives d(d)/d(ky)
 *
 * Returns: Omega = (1/2) * d_hat . (d_kx d_hat x d_ky d_hat)
 *
 * This is the general formula for Berry curvature of a 2-band system
 * where H(k) = d(k) . sigma
 * The Berry curvature is: Omega = eps_{ijk} d_i * d_j,kx * d_k,ky / (2*|d|^3)
 */
double berry_curvature_generic_2band(
    double d1, double d2, double d3,
    double dkx1, double dkx2, double dkx3,
    double dky1, double dky2, double dky3);

/**
 * berry_connection_from_wavefunction: Compute Berry connection from
 *   overlap of neighboring k-point wavefunctions
 *
 * @psi_k:         Wavefunction |u_k> as 2-component complex array
 * @psi_k_dx:      Wavefunction at k+dx
 * @psi_k_dy:      Wavefunction at k+dy
 * @dk:            k-space step size
 * @result:        [out] berry_connection_t
 *
 * Discrete formula:
 *   A_x = -Im[log(<u_k | u_{k+dx}>)] / dk
 *   A_y = -Im[log(<u_k | u_{k+dy}>)] / dk
 *
 * This is the Fukui-Hatsugai-Suzuki (2005) discrete Berry connection
 * which preserves integer Chern numbers on a finite mesh.
 */
void berry_connection_discrete(
    const double complex psi_k[2], const double complex psi_k_dx[2],
    const double complex psi_k_dy[2], double dk,
    berry_connection_t *result);

/**
 * chern_number_compute_fhs: Compute Chern number using
 *   Fukui-Hatsugai-Suzuki method on k-space mesh
 *
 * @wavefunctions:  Array of Nx*Ny wavefunctions (2-complex each)
 * @Nx, Ny:        Mesh dimensions
 * @num_bands:     Number of bands
 * @occupation:    Occupation array (1=occupied, 0=empty)
 * @result:        [out] chern_number_t
 *
 * Algorithm (FHS, JPSJ 2005):
 *   1. Compute U_mu(n) = det[<u_n(k)|u_n(k+mu)>] for each link
 *   2. Compute lattice field strength F_xy from plaquette product
 *   3. C = (1/(2*pi*i)) * Sum_{plaquettes} F_xy
 *
 * This algorithm guarantees exact integer Chern numbers
 * on any finite mesh for gapped systems.
 *
 * Complexity: O(Nx*Ny*num_bands)
 */
void chern_number_compute_fhs(
    const double complex *wavefunctions,
    int Nx, int Ny, int num_bands,
    const int *occupation,
    chern_number_t *result);

/**
 * chern_number_check_integer: Verify Chern number is integer
 * @c: computed chern_number_t
 *
 * Returns: 1 if |c.numerical_value - c.chern| < 0.01
 */
int chern_number_check_integer(const chern_number_t *c);

/* ================================================================
 * L4: TKNN Formula and Kubo Formula
 * ================================================================ */

/**
 * tknn_hall_conductance: Compute Hall conductance via TKNN formula
 * @total_chern: Total Chern number of occupied bands
 *
 * Returns: sigma_xy = C * e^2/h (S)
 *
 * Theorem (TKNN, PRL 1982):
 *   sigma_xy = (e^2/h) * (1/(2*pi*i)) * Sum_{occ} integral_{BZ} d^2k
 *              * [<d_x u_n|d_y u_n> - <d_y u_n|d_x u_n>]
 *           = (e^2/h) * Sum_{occ} C_n
 *
 * where C_n is the Chern number of band n.
 * This unifies the QHE with topology: each occupied band with Chern
 * number C_n contributes C_n * e^2/h to the Hall conductance.
 */
double tknn_hall_conductance(int total_chern);

/**
 * tknn_populate: Fill a tknn_invariant_t struct
 * @total_chern:   Total Chern number
 * @band_chern:    Per-band Chern array (length=total_bands)
 * @num_occupied:  Number of occupied bands
 * @total_bands:   Total number of bands
 * @result:        [out] populated tknn_invariant_t
 */
void tknn_populate(int total_chern, const int *band_chern,
                    int num_occupied, int total_bands,
                    tknn_invariant_t *result);

/**
 * kubo_hall_conductance: Compute Hall conductance via Kubo formula
 * @energies:      Array of eigenenergies (J)
 * @vx_matrix:     Velocity matrix elements <m|v_x|n> (m/s)
 * @vy_matrix:     Velocity matrix elements <m|v_y|n> (m/s)
 * @nstates:       Number of eigenstates
 * @fermi_idx:     Index of Fermi energy (states <= fermi_idx are occupied)
 * @broadening:    Broadening parameter eta (J)
 *
 * Returns: sigma_xy (S)
 *
 * Kubo formula for Hall conductance:
 * sigma_xy = (e^2*hbar/V) * Sum_{E_m<E_F<E_n}
 *            Im[<m|v_x|n><n|v_y|m>] / ((E_n - E_m)^2 + eta^2)
 *
 * For free electrons in B-field, reduces to:
 * sigma_xy = (e^2/h) * Sum_{occ} theta(E_F - E_n)
 * where the sum is over Landau levels.
 *
 * Complexity: O(nstates^2)
 */
double kubo_hall_conductance(
    const double *energies,
    const double complex *vx_matrix, const double complex *vy_matrix,
    int nstates, int fermi_idx, double broadening);

/**
 * kubo_longitudinal_conductance: Longitudinal conductance via Kubo formula
 * @energies, @vx_matrix, @nstates, @fermi_idx, @broadening, @temperature:
 *   Same as above
 *
 * Returns: sigma_xx (S)
 *
 * sigma_xx = (e^2*hbar/V) * Sum_{mn} |<m|v_x|n>|^2
 *            * (f(E_n) - f(E_m)) / ((E_n - E_m)^2 + eta^2)
 *
 * where f(E) = 1/(1+exp((E-E_F)/k_B T)) is Fermi-Dirac
 *
 * At integer fillings, sigma_xx = 0 (dissipationless)
 * Between plateaus, sigma_xx peaks at Landau level centers
 */
double kubo_longitudinal_conductance(
    const double *energies,
    const double complex *vx_matrix,
    int nstates, int fermi_idx, double broadening, double temperature);

/* ================================================================
 * L4: Edge-Bulk Correspondence
 * ================================================================ */

/**
 * edge_bulk_correspondence_verify: Verify edge-bulk correspondence
 * @chern:      Bulk Chern number
 * @n_edge_modes: Number of chiral edge modes
 *
 * Returns: 1 if n_edge_modes == |chern|, 0 otherwise
 *
 * Theorem (Hatsugai, PRL 1993):
 *   Number of chiral edge modes = |Total Chern number of occupied bands|
 *
 * This is the bulk-edge correspondence: the topological invariant
 * computed from bulk wavefunctions determines the number of gapless
 * edge states that must exist at the boundary.
 */
int edge_bulk_correspondence_verify(int chern, int n_edge_modes);

/* ================================================================
 * L4: Diophantine Equation for Hofstadter
 * ================================================================ */

/**
 * hofstadter_gap_labels: Compute gap labels via Diophantine equation
 * @p, q:    Rational flux alpha = p/q
 * @gap_idx: Gap index r (1 to q-1)
 * @t_r:     [out] Gap label t_r
 * @s_r:     [out] Gap label s_r
 *
 * Diophantine equation (Wannier, 1978; Streda, 1982):
 *   r = p*s_r + q*t_r,  |t_r| <= p/2
 *
 * Hall conductance for gap r:
 *   sigma_xy = t_r * e^2/h
 *
 * This is the integer QHE in the Hofstadter problem:
 * each gap has an integer Hall conductance given by the
 * solution of the Diophantine equation.
 */
void hofstadter_gap_labels(int p, int q, int gap_idx, int *t_r, int *s_r);

/**
 * hofstadter_spectrum_generate: Generate Hofstadter butterfly spectrum
 * @p, q:       Rational flux alpha = p/q
 * @kx_values:  Array of kx values (length nkx)
 * @nkx:        Number of kx points
 * @result:     [out] hofstadter_spectrum_t
 *
 * Harper equation for alpha = p/q:
 *   E*psi_n = t*(psi_{n+1} + psi_{n-1}) + 2*t*cos(2*pi*n*alpha + k_y)*psi_n
 *
 * This reduces to a q x q eigenvalue problem.
 * The spectrum as a function of alpha forms the famous
 * Hofstadter butterfly — a fractal energy spectrum.
 *
 * Complexity: O(q^3 * nkx) per diagonalization
 */
void hofstadter_spectrum_generate(int p, int q, const double *kx_values,
                                   int nkx, hofstadter_spectrum_t *result);

/**
 * hofstadter_spectrum_free: Free Hofstadter spectrum memory
 */
void hofstadter_spectrum_free(hofstadter_spectrum_t *spec);

/* ================================================================
 * L4: Streda Formula
 * ================================================================ */

/**
 * streda_formula: Compute Hall conductance from Streda formula
 * @dn_dB: Derivative of electron density with respect to B field
 *          at fixed chemical potential (m^-2 / T)
 *
 * Returns: sigma_xy = e * (dn/dB)_{mu=const}
 *
 * Theorem (Streda, 1982):
 *   Hall conductance relates to thermodynamic density of states:
 *   sigma_xy = e * (d n / d B)_{mu}
 *
 * This connects transport (sigma_xy) to thermodynamics (n),
 * providing an independent proof of quantization.
 */
double streda_formula(double dn_dB);

/**
 * streda_widom_formula: Compute dn/dB from density of states
 * @D_E:      Density of states at Fermi energy (J^-1 m^-2)
 * @dEf_dB:   Derivative of Fermi energy with respect to B (J/T)
 * @dmu_dB:   Derivative of chemical potential with respect to B (J/T)
 *
 * Returns: dn/dB = D_E * (dEf_dB - dmu_dB) (m^-2 / T)
 */
double streda_widom_formula(double D_E, double dEf_dB, double dmu_dB);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_HALL_TOPOLOGY_H */
