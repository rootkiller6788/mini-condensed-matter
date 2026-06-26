/**
 * quantum_hall_models.h -- Integer and Fractional QHE Model APIs
 *
 * Reference: Prange & Girvin (1990), Jain (2007), Tong (2016)
 * MIT 8.511, Cambridge Part III QFT, Princeton PHY 525
 *
 * L1-L4: Landau level quantization, IQHE plateaus,
 *        FQHE hierarchies, Laughlin states (L4: gauge invariance proof)
 */

#ifndef QUANTUM_HALL_MODELS_H
#define QUANTUM_HALL_MODELS_H

#include "quantum_hall_types.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Landau Level System
 * ================================================================ */

/**
 * landau_level_init: Initialize Landau level struct
 * @n:     Landau level index (0,1,2,...)
 * @B:     Magnetic field (T)
 * @level: [out] populated landau_level_t
 *
 * E_n = hbar * omega_c * (n + 1/2)
 * omega_c = eB / m*
 * Degeneracy per unit area = eB / (2*pi*hbar)
 * Magnetic length ell_B = sqrt(hbar / (eB))
 *
 * Returns: 0 on success, -1 if B <= 0
 */
int landau_level_init(int n, double B, double m_eff, landau_level_t *level);

/**
 * landau_level_energy: Compute Landau level energy
 * @n:    Landau index
 * @B:    Magnetic field (T)
 * @mstar: Effective mass (kg)
 *
 * Returns: E_n in Joules
 * Theorem: E_n = hbar * omega_c * (n + 1/2)
 * Proof: Schrodinger eq for 2D free electron in B field
 *        -> harmonic oscillator spectrum (Lev Landau, 1930)
 */
double landau_level_energy(int n, double B, double mstar);

/**
 * landau_level_degeneracy: Degeneracy per unit area
 * @B: Magnetic field (T)
 *
 * Returns: N_phi = eB / (2*pi*hbar) states/m^2
 * Each Landau level can accommodate exactly N_phi electrons per m^2
 */
double landau_level_degeneracy(double B);

/**
 * landau_magnetic_length: Magnetic length
 * @B: Magnetic field (T)
 *
 * Returns: ell_B = sqrt(hbar / (eB)) in meters
 * Sets the fundamental length scale for QHE
 */
double landau_magnetic_length(double B);

/**
 * landau_level_zeeman_splitting: Zeeman splitting
 * @B: Magnetic field (T)
 * @g_factor: Lande g-factor
 *
 * Returns: Delta E_Z = g * mu_B * B
 */
double landau_level_zeeman_splitting(double B, double g_factor);

/**
 * landau_level_spin_gap: Total gap including Zeeman
 * @B: Magnetic field (T)
 * @mstar: Effective mass (kg)
 * @g_factor: g-factor
 *
 * Returns: Total gap between spin-split LLs
 */
double landau_level_spin_gap(double B, double mstar, double g_factor);

/**
 * density_of_states_landau: DOS for broadened Landau levels
 * @E: Energy (J)
 * @B: Magnetic field (T)
 * @mstar: Effective mass (kg)
 * @gamma: Level broadening (J)
 *
 * Returns: D(E) in states/(J*m^2)
 */
double density_of_states_landau(double E, double B, double mstar, double gamma);

/**
 * quantum_hall_oscillation_frequency: SdH oscillation frequency
 * @n_e: Electron density (m^-2)
 *
 * Returns: F_SdH = n_e*h/(2e) (T)
 */
double quantum_hall_oscillation_frequency(double n_e);

/* ================================================================
 * L2: Filling Factor
 * ================================================================ */

/**
 * filling_factor_compute: Compute filling factor
 * @n_e: Electron density (m^-2)
 * @B:   Magnetic field (T)
 *
 * Returns: nu = n_e * h / (eB)
 *
 * Filling factor nu = number of occupied Landau levels
 *   nu = 1: first LL fully filled
 *   nu = 2: two LLs fully filled, etc.
 */
double filling_factor_compute(double n_e, double B);

/**
 * filling_factor_populate: Populate filling_factor_t struct
 * @n_e:     Electron density (m^-2)
 * @B:       Magnetic field (T)
 * @result:  [out] filling factor struct
 */
void filling_factor_populate(double n_e, double B, filling_factor_t *result);

/**
 * magnetic_field_for_filling: Find B field for desired filling factor
 * @n_e:   Electron density (m^-2)
 * @nu:    Desired filling factor
 *
 * Returns: B = n_e * h / (e * nu) in Tesla
 * Inverse of filling_factor_compute
 */
double magnetic_field_for_filling(double n_e, double nu);

/* ================================================================
 * L2: Integer Quantum Hall Effect (IQHE)
 * ================================================================ */

/**
 * iqhe_hall_conductance: Quantized Hall conductance for IQHE
 * @nu_integer: Integer filling factor
 *
 * Returns: sigma_xy = nu * e^2/h (S)
 *
 * Theorem (von Klitzing, 1980):
 *   Hall conductance is quantized in integer multiples of e^2/h,
 *   independent of material details.
 *   sigma_xy = n * e^2/h,  n in Z
 *
 * Proof sketch:
 *   1. Gauge invariance of 2D periodic system under flux insertion
 *   2. Laughlin argument: adiabatic flux threading pumps n electrons
 *      across sample -> Hall conductance quantized
 *   3. TKNN formula: sigma_xy = (e^2/h) * C, C in Z
 */
double iqhe_hall_conductance(int nu_integer);

/**
 * iqhe_resistivity: Compute resistivity tensor for IQHE
 * @nu_integer: Integer filling factor
 * @scattering_rate: Scattering rate gamma (s^-1), 0 for ideal
 * @result: [out] Resistivity tensor
 *
 * In the plateau regime (ideal):
 *   rho_xx = 0 (dissipationless transport)
 *   rho_xy = h / (nu * e^2) (quantized Hall resistance)
 *
 * With scattering (finite gamma):
 *   rho_xx ~ gamma (weak)
 *   rho_xy remains quantized within plateau
 */
void iqhe_resistivity(int nu_integer, double scattering_rate,
                       resistivity_tensor_t *result);

/**
 * iqhe_plateau_transition: Determine plateau transition region
 * @B:            Magnetic field (T)
 * @delta_nu:     Spread in filling factor
 * @level:        Landau level index for transition
 * @result:       [out] iqhe_state_t with plateau info
 *
 * Plateau transition (scaling theory):
 *   localisation length xi ~ |delta_nu|^(-gamma)
 *   gamma ~ 2.3 (universal critical exponent)
 */
void iqhe_plateau_transition(double B, double delta_nu, int level,
                              iqhe_state_t *result);

/**
 * iqhe_activation_energy: Activation energy for IQHE
 * @B:        Magnetic field (T)
 * @mstar:    Effective mass (kg)
 * @g_factor: g-factor (for Zeeman splitting)
 *
 * Returns: E_a = hbar*omega_c/2 - g*mu_B*B (J)
 * for transition from level n to n+1
 */
double iqhe_activation_energy(double B, double mstar, double g_factor);

/**
 * iqhe_state_init: Initialize an IQHE state
 * @nu_integer:  Integer filling factor
 * @B:           Magnetic field (T)
 * @temperature: Temperature (K)
 * @result:      [out] populated iqhe_state_t
 */
void iqhe_state_init(int nu_integer, double B, double temperature,
                      iqhe_state_t *result);

/* ================================================================
 * L2: Fractional Quantum Hall Effect (FQHE)
 * ================================================================ */

/**
 * fqhe_state_init: Initialize FQHE state
 * @p:          Numerator of nu = p/q
 * @q:          Denominator of nu = p/q (odd for primary Laughlin)
 * @B:          Magnetic field (T)
 * @result:     [out] populated fqhe_state_t
 *
 * Primary FQHE states (Laughlin sequence):
 *   nu = 1/3, 1/5, 1/7, 2/5, 3/7, ...
 *
 * Quasiparticle charge (Laughlin):
 *   e* = nu * e  for quasihole
 *   e* = e/q     in Jain's CF picture
 *
 * Energy gap (Coulomb):
 *   Delta ~ (e^2)/(epsilon * ell_B) ~ C * e^2/(epsilon * ell_B)
 *   C ~ 0.1 for nu=1/3 (numerical exact diagonalization)
 */
void fqhe_state_init(int p, int q, double B, fqhe_state_t *result);

/**
 * fqhe_gap_energy: Estimate FQHE gap energy
 * @nu:              Filling factor
 * @B:               Magnetic field (T)
 * @dielectric_const: Dielectric constant of host material
 *
 * Returns: Energy gap in Joules
 *
 * Delta ~ C(nu) * e^2 / (epsilon * ell_B)
 * C(1/3) ~ 0.1, C(2/5) ~ 0.05, C(3/7) ~ 0.03
 */
double fqhe_gap_energy(double nu, double B, double dielectric_const);

/**
 * fqhe_quasiparticle_charge: Quasiparticle/quasihole charge
 * @nu: Filling factor
 *
 * Returns: e* = nu * e (Laughlin quasihole) or e/q (CF)
 *
 * For Laughlin nu = 1/m: e* = e/m
 * For nu = 2/5: e* = e/5
 * For nu = p/q: e* = e/q (in CF theory)
 */
double fqhe_quasiparticle_charge(double nu);

/**
 * fqhe_correlation_length: Correlation length for FQHE
 * @nu: Filling factor
 * @B:  Magnetic field (T)
 *
 * Returns: xi ~ ell_B / sqrt(Delta) (proportional to)
 *
 * Correlation length diverges at phase transitions
 */
double fqhe_correlation_length(double nu, double B);

/* ================================================================
 * L3: Composite Fermion Theory (Jain, 1989)
 * ================================================================ */

/**
 * composite_fermion_filling: Map CF filling to electron filling
 * @p: CF Landau level filling (integer)
 *
 * Returns: nu = p / (2m*p +- 1)
 *   + for parallel B_eff (CFs see reduced field)
 *   - for anti-parallel
 *
 * For m=1: nu = p/(2p+1) -> 1/3, 2/5, 3/7, ...
 * For m=2: nu = p/(4p+1) -> 1/5, 2/9, ...
 *
 * Theorem (Jain, 1989): FQHE of electrons at nu = p/(2mp+1)
 *   = IQHE of composite fermions at nu* = p
 */
double composite_fermion_filling(int p, int m);

/**
 * composite_fermion_effective_field: Effective B field seen by CFs
 * @B:   Physical magnetic field (T)
 * @nu:  Electron filling factor
 *
 * Returns: B_eff = B * (1 - 2m*nu)
 *
 * CFs carry 2m flux quanta -> experience reduced B field
 */
double composite_fermion_effective_field(double B, double nu, int m);

/**
 * cf_effective_cyclotron_energy: CF cyclotron energy
 * @B:   Physical field (T)
 * @nu:  Electron filling factor
 * @mstar: Effective mass (kg)
 *
 * Returns: hbar * omega_c_eff (J)
 */
double cf_effective_cyclotron_energy(double B, double nu, double mstar, int m);

/* ================================================================
 * L4: Laughlin Gauge Argument
 * ================================================================ */

/**
 * laughlin_flux_threading: Simulate Laughlin's gedanken experiment
 * @B:      Magnetic field (T)
 * @area:   Sample area (m^2)
 * @nu:     Filling factor
 *
 * Returns: Number of electrons transported across sample
 *          per flux quantum threading
 *
 * Theorem (Laughlin, 1981):
 *   Adiabatic insertion of one flux quantum Phi_0 through
 *   the center of a Corbino disk transports exactly nu electrons
 *   from inner to outer edge.
 *
 *   This implies: sigma_xy = nu * e^2/h
 *
 * Proof: Gauge transformation argument:
 *   1. A_phi -> A_phi + Phi_0/(2*pi*r) is gauge-equivalent
 *   2. Eigenstates return to original after one Phi_0
 *      up to permutation
 *   3. Net charge transfer = nu * e per Phi_0
 */
double laughlin_flux_threading(double B, double area, double nu);

/**
 * laughlin_gauge_argument_integer: Verify IQHE quantization
 * @nu_integer: Integer filling factor
 *
 * Returns: 1 if quantization holds (should always be 1)
 *
 * Checks that sigma_xy = nu * e^2/h for integer nu
 */
int laughlin_gauge_argument_integer(int nu_integer);

/* ================================================================
 * L4-L6: Hierarchy and Phase Diagram
 * ================================================================ */

/**
 * hierarchy_level: Determine hierarchy level of fraction
 * @p, q: Fraction nu = p/q (coprime)
 *
 * Returns: 0=Laughlin, 1=first hierarchy (Jain), 2=higher
 */
int hierarchy_level(int p, int q);

/**
 * fqhe_hierarchy_parent: Find parent FQHE state in hierarchy
 * @nu_child:  Child fraction
 * @p_parent:  [out] Parent numerator
 * @q_parent:  [out] Parent denominator
 */
void fqhe_hierarchy_parent(double nu_child, int *p_parent, int *q_parent);

/**
 * fqhe_is_primary: Check if fraction is primary Jain/Laughlin
 * @p, @q: Fraction nu = p/q
 *
 * Returns: 1 if primary, 0 otherwise
 */
int fqhe_is_primary(int p, int q);

/**
 * fqhe_phase_diagram_point: Determine phase at given parameters
 * @B:   Magnetic field (T)
 * @n_e: Electron density (m^-2)
 * @T:   Temperature (K)
 * @W:   Disorder strength (J)
 *
 * Returns: 0=insulating, 1=IQHE, 2=FQHE,
 *          3=CF Fermi liquid, 4=Wigner crystal
 */
int fqhe_phase_diagram_point(double B, double n_e, double T, double W);

/**
 * fqhe_filling_factor_sequence: Generate FQHE fraction sequence
 * @max_denominator: Max denominator
 * @fractions:       [out] Array of fractions
 * @max_fractions:   Max array size
 *
 * Returns: Number of fractions generated
 */
int fqhe_filling_factor_sequence(int max_denominator,
    double *fractions, int max_fractions);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_HALL_MODELS_H */
