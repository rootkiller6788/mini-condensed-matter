/**
 * quantum_hall_edges.h -- Chiral Edge States in QHE
 *
 * Reference: Wen (Int J Mod Phys B, 1992), Halperin (PRB, 1982),
 *            Kane & Fisher (PRB, 1997), Chang (RMP, 2003)
 * MIT 8.511, Berkeley PHYS 242, Cambridge Part III
 *
 * L2-L4: Chiral edge states, chiral Luttinger liquid,
 *        edge reconstruction, fractional edge modes
 */

#ifndef QUANTUM_HALL_EDGES_H
#define QUANTUM_HALL_EDGES_H

#include "quantum_hall_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L2: Chiral Edge States - Basic Properties
 * ================================================================ */

/**
 * edge_state_dispersion: Compute edge state dispersion
 * @k:         Momentum along edge (1/m)
 * @v_F:       Fermi velocity (m/s)
 * @confinement: Confinement potential strength (J/m^2)
 * @n_ll:      Landau level index at edge
 *
 * Returns: E(k) = hbar * v_F * k + confinement * (k*ell_B^2)
 *
 * Edge states are skipping orbits at the sample boundary.
 * In IQHE, each filled bulk Landau level gives one chiral edge mode.
 *
 * Chirality: edge modes propagate in one direction only
 *   (determined by sign of B field)
 *   -> no backscattering -> quantized conductance
 */
double edge_state_dispersion(double k, double v_F,
                              double confinement, int n_ll);

/**
 * edge_state_wavefunction: Edge state wavefunction
 * @x:         Distance from edge (m), x >= 0 inside sample
 * @k:         Momentum along edge
 * @ell_B:     Magnetic length (m)
 * @X_k:       Guiding center X_k = k*ell_B^2
 *
 * Returns: psi_k(x) ~ exp(-(x-X_k)^2/(2*ell_B^2)) * exp(i*k*y)
 *
 * Edge states are localized near x = X_k.
 * As k increases, X_k moves toward the edge.
 */
double edge_state_wavefunction(double x, double k,
                                double ell_B, double X_k);

/**
 * edge_mode_count: Count number of chiral edge modes
 * @nu_integer: Integer filling factor
 *
 * Returns: N_edge = |nu| (for IQHE)
 *
 * Each occupied bulk Landau level contributes one edge mode.
 * All modes propagate in the same direction (chiral).
 */
int edge_mode_count(int nu_integer);

/**
 * edge_velocity: Edge mode propagation velocity
 * @n_ll:       Landau level index
 * @confinement_slope: Slope of confinement potential at edge (J/m)
 *
 * Returns: v = (1/hbar) * dE/dk ~ confinement_slope * ell_B^2 / hbar
 */
double edge_velocity(int n_ll, double confinement_slope);

/* ================================================================
 * L2: Edge Transport - Landauer-Buttiker Formalism
 * ================================================================ */

/**
 * edge_conductance_landauer: Edge conductance via Landauer formula
 * @N_edge_modes: Number of edge modes
 *
 * Returns: G = N_edge_modes * e^2/h (S)
 *
 * Landauer formula for ballistic chiral edge channels:
 * Each chiral mode contributes exactly e^2/h to the two-terminal
 * conductance, independent of the edge length or disorder.
 * (As long as no backscattering between edges)
 */
double edge_conductance_landauer(int N_edge_modes);

/**
 * edge_resistance_buttiker: Multi-terminal resistance
 *   using Buttiker formalism
 * @N_terminals:     Number of terminals
 * @transmission:    Transmission matrix T[i*N_terminals+j] (N_terminals x N_terminals)
 * @current:         Current injected at each terminal (A)
 * @voltage:         [out] Voltage at each terminal (V)
 *
 * Buttiker formula (1988):
 *   I_i = (e^2/h) * Sum_j [ T_{ji} V_i - T_{ij} V_j ]
 *
 * For QHE with N chiral edge modes:
 *   T_{i,i+1} = N, T_{i+1,i} = 0 (chiral)
 *   -> R_H = h/(N * e^2) (quantized Hall resistance)
 *
 * Complexity: O(N_terminals^3) for solving linear system
 */
void edge_resistance_buttiker(int N_terminals,
    const int *transmission, const double *current,
    double *voltage);

/**
 * edge_buttiker_matrix: Set up Buttiker transmission matrix
 *   for standard Hall bar geometry
 * @N_edge:     Number of edge modes
 * @N_contacts: Number of contacts (6 for standard Hall bar)
 * @T:          [out] N_contacts x N_contacts transmission matrix
 *
 * Standard Hall bar: contacts numbered 1-6
 *   1,4: source/drain (current)
 *   2,3,5,6: voltage probes
 *
 * Chiral propagation: T_{i,i+1} = N_edge, T_{i+1,i} = 0
 */
void edge_buttiker_matrix(int N_edge, int N_contacts, int *T);

/* ================================================================
 * L3: Chiral Luttinger Liquid Theory
 * ================================================================ */

/**
 * luttinger_parameter_fqhe: Luttinger parameter for FQHE edge
 * @nu: Filling factor
 *
 * Returns: g = nu (for single-mode FQHE edge)
 *
 * Laughlin state edge: chiral Luttinger liquid with g = nu = 1/m
 *
 * The edge action:
 *   S = (1/(4*pi*nu)) * integral dx dt [d_t phi * d_x phi - v * (d_x phi)^2]
 *
 * This is a chiral boson CFT with central charge c = 1.
 * The compactification radius R = sqrt(nu) determines the
 * allowed charge excitations: Q = e * nu * n, n in Z
 *
 * Tunneling density of states: rho(E) ~ E^{(1/nu - 1)}
 * -> For nu = 1/3: rho(E) ~ E^2 (suppressed at low E)
 * -> For nu = 1 (Fermi liquid): rho(E) ~ const
 */
double luttinger_parameter_fqhe(double nu);

/**
 * edge_tunneling_dos: Tunneling density of states exponent
 * @nu: Filling factor
 *
 * Returns: alpha = 1/nu - 1
 *
 * dI/dV ~ V^{alpha} for tunneling into FQHE edge
 *
 * For nu=1/3: alpha=2 -> dI/dV ~ V^2
 * For nu=1:   alpha=0 -> dI/dV ~ const (Ohmic)
 */
double edge_tunneling_dos(double nu);

/**
 * edge_green_function: Equal-time Green's function at edge
 * @x:         Distance along edge (m)
 * @nu:        Filling factor
 * @cutoff:    Short-distance cutoff (m)
 *
 * Returns: G(x) ~ 1/x^{1/nu}
 *
 * For nu=1: G(x) ~ 1/x (Fermi liquid)
 * For nu=1/3: G(x) ~ 1/x^3 (Luttinger liquid)
 */
double edge_green_function(double x, double nu, double cutoff);

/**
 * edge_correlation_exponent: Correlation function exponent
 * @nu: Filling factor
 * @charge: Charge of tunneling particle (in units of e)
 *
 * Returns: Delta = charge^2 / nu
 *
 * Operators e^{i*q*phi/sqrt(nu)} have scaling dimension Delta = q^2/(2*nu)
 * Tunneling operator dimension = 1/(2*nu)
 */
double edge_correlation_exponent(double nu, double charge);

/* ================================================================
 * L4: Edge Reconstruction and Fractionalization
 * ================================================================ */

/**
 * edge_reconstruction_stability: Check edge stability
 * @nu:              Filling factor
 * @confinement:     Confinement steepness parameter
 *
 * Returns: 1 if edge is stable, 0 if reconstruction occurs
 *
 * Chamon-Wen criterion (PRB 1994):
 *   If confinement is too soft, the edge reconstructs by
 *   forming multiple incompressible strips.
 *
 * Edge reconstruction changes the edge mode structure
 * and can introduce counter-propagating modes.
 */
int edge_reconstruction_stability(double nu, double confinement);

/**
 * edge_reconstructed_modes: Number of edge modes after reconstruction
 * @nu:              Filling factor
 * @confinement:     Confinement steepness
 *
 * Returns: Number of reconstructed edge channels
 *
 * For sharp confinement: N_modes = ceil(nu) (IQHE-like)
 * For soft confinement: additional neutral modes can appear
 */
int edge_reconstructed_modes(double nu, double confinement);

/**
 * edge_charge_fractionalization: Fractionalization of edge charge
 * @nu:            Bulk filling factor
 * @injected_charge: Charge injected at edge (in units of e)
 *
 * Returns: Number of fractionalized edge excitations
 *
 * In FQHE, an injected electron fractionalizes into multiple
 * edge quasiparticles. For nu = p/q (with p,q coprime):
 *   e -> p * (e/q) quasi-particles
 *
 * This is directly observed in quantum shot noise measurements.
 */
int edge_charge_fractionalization(double nu, double injected_charge);

/* ================================================================
 * L4: Edge Tunneling and Interference
 * ================================================================ */

/**
 * edge_anyon_tunneling_current: Tunneling current between edges
 * @nu:        Filling factor
 * @V:         Voltage bias (V)
 * @T:         Temperature (K)
 * @tunnel_amp: Tunneling amplitude (J)
 *
 * Returns: I_tunnel (A)
 *
 * At low temperatures (k_B T << eV):
 *   I ~ V^{1/nu}  (nonlinear, power-law I-V)
 *
 * At high temperatures (eV << k_B T):
 *   G ~ T^{1/nu - 1}  (power-law conductance vs T)
 *
 * These power laws are the hallmark of Luttinger liquid behavior.
 */
double edge_anyon_tunneling_current(double nu, double V, double T,
                                     double tunnel_amp);

/**
 * edge_fabry_perot_interference: Fabry-Perot interferometer phase
 * @area:       Interferometer area (m^2)
 * @B:          Magnetic field (T)
 * @nu:         Filling factor
 * @n_qp:       Number of localized quasiparticles inside cell
 *
 * Returns: Interference phase (rad)
 *
 * Aharonov-Bohm phase: phi = 2*pi * B*A / Phi_0
 * Statistical phase: phi_s = 2*pi * n_qp * nu
 *
 * For nu = 1/3: each quasiparticle contributes phi_s = 2*pi/3
 */
double edge_fabry_perot_interference(double area, double B,
                                      double nu, int n_qp);

/**
 * mach_zehnder_interferometer_visibility: Visibility of MZ interferometer
 * @nu:         Filling factor
 * @L:          Interferometer arm length (m)
 * @T:          Temperature (K)
 * @v_edge:     Edge velocity (m/s)
 *
 * Returns: Visibility (0 to 1)
 *
 * Visibility ~ exp(-L/L_phi(T))
 * Dephasing length L_phi(T) ~ v_edge * hbar / (nu * k_B * T)
 *
 * At nu=1/3, dephasing is stronger than at nu=1 due to
 * enhanced electron-electron interactions.
 */
double mach_zehnder_visibility(double nu, double L, double T, double v_edge);

/* ================================================================
 * L6: Edge Spectrum for Hierarchical States
 * ================================================================ */

/**
 * hierarchical_edge_spectrum: Edge mode structure for hierarchy state
 * @nu:             Filling factor
 * @K_matrix:       K-matrix of hierarchical state (K[dim*dim])
 * @dim:            Dimension of K-matrix
 * @charge_vector:  Charge vector t (length dim)
 * @n_modes:        [out] Number of edge modes
 * @chiralities:    [out] Chirality of each mode (+1 or -1)
 *
 * Wen's K-matrix classification (1995):
 *   Edge action: S = (1/(4*pi)) * integral [K_{ij} d_t phi_i d_x phi_j
 *                                         - V_{ij} d_x phi_i d_x phi_j]
 *
 * K-matrix signature (n_+, n_-): number of downstream/upstream modes
 * Hall conductance: sigma_xy = (e^2/h) * t^T * K^{-1} * t
 * Filling factor: nu = t^T * K^{-1} * t
 *
 * Edge modes = dim(K), chiralities = sign of K eigenvalues
 */
void hierarchical_edge_spectrum(const int *K_matrix, int dim,
    const int *charge_vector, int *n_modes, int *chiralities);

/**
 * kmatrix_hall_conductance: Compute Hall conductance from K-matrix
 * @K:       K-matrix (dim x dim, symmetric, integer)
 * @t:       Charge vector (dim)
 * @dim:     Dimension
 *
 * Returns: sigma_xy in units of e^2/h = t^T * K^{-1} * t
 */
double kmatrix_hall_conductance(const int *K, const int *t, int dim);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_HALL_EDGES_H */
