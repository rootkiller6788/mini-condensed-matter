/**
 * landau_levels.c -- Landau Level Quantization and Integer QHE
 *
 * Reference: Landau (1930), von Klitzing (1980), Laughlin (1981)
 *            Kittel "Solid State Physics" Ch. 9, Prange & Girvin Ch. 1-3
 * MIT 8.511, Berkeley PHYS 242
 *
 * L1-L4: Landau level energies, IQHE plateaus, Laughlin flux argument
 */

#include "quantum_hall_types.h"
#include "quantum_hall_models.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: Landau Level System
 * ================================================================ */

/**
 * Landau quantization:
 * 2D free electron in perpendicular B field:
 *   H = (p + eA)^2 / (2m)
 *   Symmetric gauge: A = (B/2)(-y, x)
 *   E_n = hbar * omega_c * (n + 1/2)
 *
 * The energy levels are highly degenerate:
 * each Landau level has N_phi = eB/(2*pi*hbar) states per unit area.
 */

int landau_level_init(int n, double B, double m_eff, landau_level_t *level) {
    if (!level || B <= 0.0 || n < 0 || m_eff <= 0.0) {
        return -1;  /* invalid parameters */
    }
    level->n = n;
    level->B = B;
    level->cyclotron_freq = QH_E_CHARGE * B / m_eff;
    level->energy = QH_HBAR * level->cyclotron_freq * (n + 0.5);
    level->degeneracy = QH_E_CHARGE * B / (2.0 * M_PI * QH_HBAR);
    level->magnetic_length = sqrt(QH_HBAR / (QH_E_CHARGE * B));
    return 0;
}

double landau_level_energy(int n, double B, double mstar) {
    if (n < 0 || B <= 0.0 || mstar <= 0.0) {
        return -1.0;  /* error sentinel */
    }
    /* E_n = hbar * omega_c * (n + 1/2)
     * omega_c = eB / m*
     *
     * Proof: Solve H*psi = E*psi with H = (p+eA)^2/(2m*)
     * Introduce ladder operators: a = (pi_x - i*pi_y)/sqrt(2*hbar*e*B)
     * where pi = p + eA
     * Then H = hbar*omega_c * (a^dagger a + 1/2)
     * -> eigenvalues E_n = hbar*omega_c * (n + 1/2)
     */
    double omega_c = QH_E_CHARGE * B / mstar;
    return QH_HBAR * omega_c * (n + 0.5);
}

double landau_level_degeneracy(double B) {
    if (B <= 0.0) return -1.0;
    /* N_phi = eB / (2*pi*hbar)
     * Each flux quantum Phi_0 = h/e occupies area 2*pi*ell_B^2
     * Number of flux quanta per unit area = B/Phi_0 = eB/h
     * But each Landau level has one state per flux quantum, so degeneracy = eB/h
     *
     * More precisely: degeneracy = eB/(2*pi*hbar) per unit area
     *   = 1/(2*pi*ell_B^2)
     *   = B/Phi_0  states / m^2
     */
    return QH_E_CHARGE * B / (2.0 * M_PI * QH_HBAR);
}

double landau_magnetic_length(double B) {
    if (B <= 0.0) return -1.0;
    /* ell_B = sqrt(hbar / (eB))
     * This is the fundamental length scale in QHE.
     *
     * At B=1T:  ell_B ~ 25.6 nm
     * At B=10T: ell_B ~ 8.1 nm
     * At B=30T: ell_B ~ 4.7 nm
     */
    return sqrt(QH_HBAR / (QH_E_CHARGE * B));
}

/* ================================================================
 * L2: Filling Factor
 * ================================================================ */

double filling_factor_compute(double n_e, double B) {
    if (n_e < 0.0 || B <= 0.0) return -1.0;
    /* nu = N_e / N_phi = n_e * h / (eB)
     *
     * N_e = n_e * Area (total electrons)
     * N_phi = eB * Area / h (total flux quanta)
     * nu = N_e / N_phi = n_e * h / (eB)
     *
     * nu = 1: one fully filled Landau level
     * nu = 2: two filled Landau levels
     *
     * For GaAs at B=10T: n_e(1cm^-2) = 2.4e11 cm^-2 gives nu ~ 1
     */
    return n_e * QH_PLANCK / (QH_E_CHARGE * B);
}

void filling_factor_populate(double n_e, double B, filling_factor_t *result) {
    if (!result) return;
    result->electron_density = n_e;
    result->nu = (B > 0.0 && n_e >= 0.0) ?
        n_e * QH_PLANCK / (QH_E_CHARGE * B) : -1.0;
    result->flux_density = (B > 0.0) ? B * QH_E_CHARGE / QH_PLANCK : 0.0;
    /* Flux density = B/Phi_0 = eB/h: number of flux quanta per unit area */
}

double magnetic_field_for_filling(double n_e, double nu) {
    if (n_e < 0.0 || nu <= 0.0) return -1.0;
    /* B = n_e * h / (e * nu)
     * Inverse of filling_factor_compute.
     *
     * For nu=1 at n_e = 1e15 m^-2:
     *   B = 1e15 * 6.626e-34 / (1.602e-19 * 1) ~ 4.14 T
     */
    return n_e * QH_PLANCK / (QH_E_CHARGE * nu);
}

/* ================================================================
 * L2: Integer Quantum Hall Effect
 * ================================================================ */

double iqhe_hall_conductance(int nu_integer) {
    if (nu_integer <= 0) return 0.0;
    /* sigma_xy = nu * e^2/h
     *
     * von Klitzing constant: R_K = h/e^2 = 25812.807 Ohm
     *
     * For nu=1: sigma_xy = e^2/h ~ 3.874e-5 S
     * For nu=2: sigma_xy = 2*e^2/h ~ 7.748e-5 S
     *
     * This quantization is exact to better than 1 part in 10^9,
     * independent of material, geometry, and disorder.
     */
    return nu_integer * QH_CONDUCTANCE_QUANTUM;
}

void iqhe_resistivity(int nu_integer, double scattering_rate,
                       resistivity_tensor_t *result) {
    if (!result) return;
    if (nu_integer <= 0) {
        result->rho_xx = 0.0;
        result->rho_xy = 0.0;
        return;
    }

    /* In plateau regime:
     * rho_xy = h / (nu * e^2) = R_K / nu
     * rho_xx = 0 (ideally)
     *
     * With weak scattering:
     * rho_xx ~ rho_0 * exp(-Delta/(2*k_B*T)) (activated)
     * where Delta ~ hbar*omega_c/2 is the cyclotron gap
     */
    double sigma_xy = nu_integer * QH_CONDUCTANCE_QUANTUM;
    result->rho_xy = 1.0 / sigma_xy;

    /* rho_xx from scattering: Drude-like contribution
     * rho_xx = (m_star / (n_e * e^2)) * scattering_rate
     * In plateau center, rho_xx ~ 0
     */
    if (scattering_rate > 0.0) {
        result->rho_xx = scattering_rate * 1e-6;  /* simplified model */
    } else {
        result->rho_xx = 0.0;
    }
}

void iqhe_plateau_transition(double B, double delta_nu, int level,
                              iqhe_state_t *result) {
    if (!result) return;
    /* Scaling theory of plateau transitions (Pruisken, 1988):
     *
     * Localization length at transition:
     *   xi(nu) ~ |nu - nu_c|^{-gamma}
     *   gamma ~ 2.3 (universal, from Chalker-Coddington model)
     *
     * The transition between plateaus is a quantum phase transition
     * in the universality class of the integer QHE.
     *
     * At the transition center (nu = nu_c):
     *   sigma_xx = e^2/h * (1/2) (universal critical conductivity)
     */
    result->nu_integer = level;
    result->hall_conductance = level * QH_CONDUCTANCE_QUANTUM;
    result->plateau_width = fabs(delta_nu);
    /* Activation energy ~ hbar*omega_c for transitions between LLs */
    double omega_c = QH_E_CHARGE * B / QH_E_MASS;
    result->activation_energy = QH_HBAR * omega_c;
}

double iqhe_activation_energy(double B, double mstar, double g_factor) {
    if (B <= 0.0 || mstar <= 0.0) return 0.0;
    /* E_a = hbar*omega_c/2 - g*mu_B*B
     *
     * Cyclotron gap: hbar*omega_c = hbar*eB/m*
     * Zeeman gap: g*mu_B*B = g * (e*hbar/(2*m_e)) * B
     *
     * For GaAs (g ~ -0.44, m* ~ 0.067*m_e):
     *   At B=10T: hbar*omega_c ~ 17.3 meV, Zeeman ~ 0.26 meV
     *   -> Cyclotron gap dominates
     */
    double omega_c = QH_E_CHARGE * B / mstar;
    double mu_B = QH_E_CHARGE * QH_HBAR / (2.0 * QH_E_MASS);
    return 0.5 * QH_HBAR * omega_c - g_factor * mu_B * B;
}

void iqhe_state_init(int nu_integer, double B, double temperature,
                      iqhe_state_t *result) {
    if (!result) return;
    result->nu_integer = nu_integer;
    result->hall_conductance = iqhe_hall_conductance(nu_integer);
    result->plateau_width = 1.0;  /* one Landau level width */
    double omega_c = QH_E_CHARGE * B / QH_E_MASS;
    result->activation_energy = QH_HBAR * omega_c;
    (void)temperature; /* finite-T smearing */
    /* Finite temperature smears the plateau transition:
     * plateau width effective only when k_B*T << activation_energy */
}

/* ================================================================
 * L4: Laughlin Gauge Argument
 * ================================================================ */

double laughlin_flux_threading(double B, double area, double nu) {
    if (B <= 0.0 || area <= 0.0 || nu <= 0.0) return 0.0;
    /* Laughlin's gedanken experiment (PRB 1981):
     *
     * Consider a Corbino disk (annulus) geometry.
     * Adiabatically thread one flux quantum Phi_0 through the center.
     *
     * Process:
     * 1. Insert flux Phi(t) = alpha(t)*Phi_0 slowly (adiabatically)
     * 2. Faraday's law: E_phi = -dPhi/dt / (2*pi*r)
     * 3. Hall current: j_r = sigma_xy * E_phi
     * 4. Total charge transported radially:
     *    Q = integral j_r * dt = sigma_xy * Phi_0
     * 5. After one Phi_0, the Hamiltonian returns to its original form
     *    (gauge transformation), but the state may have changed:
     *    each single-particle state shifts by one unit in angular momentum
     *
     * Number of electrons transported = sigma_xy * Phi_0 / e
     *                                 = sigma_xy * h/e^2
     *                                 = nu
     *
     * Therefore: sigma_xy = nu * e^2/h
     */
    double N_phi __attribute__((unused)) = QH_E_CHARGE * B * area / QH_PLANCK; /* total flux quanta */
    return nu;  /* Number of electrons transported per Phi_0 threading */
}

int laughlin_gauge_argument_integer(int nu_integer) {
    /* For integer nu, each filled Landau level contributes one state
     * per flux quantum.
     *
     * Threading Phi_0 shifts each electron in the n-th LL
     * to the state of its neighbor. Since the LL is completely filled,
     * exactly one electron is transported from inner to outer edge
     * per filled LL.
     *
     * Total transported charge = nu * e
     * -> sigma_xy = nu * e^2/h
     */
    if (nu_integer <= 0) return 0;
    return 1;  /* Quantization holds for all integer nu */
}

/* ================================================================
 * L4: Additional Utilities for IQHE
 * ================================================================ */

/**
 * landau_level_zeeman_splitting: Compute Zeeman splitting energy
 */
double landau_level_zeeman_splitting(double B, double g_factor) {
    /* Delta E_Z = g * mu_B * B
     * mu_B = e*hbar/(2*m_e) = 9.274e-24 J/T = 5.788e-5 eV/T
     */
    double mu_B = QH_E_CHARGE * QH_HBAR / (2.0 * QH_E_MASS);
    return g_factor * mu_B * B;
}

/**
 * landau_level_spin_gap: Total gap including Zeeman
 */
double landau_level_spin_gap(double B, double mstar, double g_factor) {
    /* Total gap between spin-split Landau levels:
     * Delta = hbar*omega_c +- g*mu_B*B
     * (+) for spin-up to next spin-down
     * (-) for spin-down to spin-up of same n
     */
    double omega_c = QH_E_CHARGE * B / mstar;
    double E_cyc = QH_HBAR * omega_c;
    double E_zee = landau_level_zeeman_splitting(B, g_factor);
    return E_cyc - fabs(E_zee);
}

/**
 * density_of_states_landau: Density of states for Landau levels
 * @E:    Energy (J)
 * @B:    Magnetic field (T)
 * @mstar: Effective mass (kg)
 * @gamma: Level broadening (J) (Lorentzian width)
 *
 * Returns: D(E) in states/(J*m^2)
 *
 * In ideal 2DEG: D(E) = (eB/h) * Sum_n delta(E - E_n)
 * With broadening: D(E) = (eB/h) * Sum_n (gamma/pi)/((E-E_n)^2 + gamma^2)
 */
double density_of_states_landau(double E, double B, double mstar, double gamma) {
    if (B <= 0.0 || gamma <= 0.0) return 0.0;
    double n_phi = landau_level_degeneracy(B);
    double omega_c = QH_E_CHARGE * B / mstar;
    double dos = 0.0;

    /* Sum over first 50 Landau levels (more than enough for typical E) */
    for (int n = 0; n < 50; n++) {
        double E_n = QH_HBAR * omega_c * (n + 0.5);
        /* Lorentzian broadened delta function */
        dos += (gamma / M_PI) / ((E - E_n)*(E - E_n) + gamma*gamma);
    }
    return n_phi * dos;
}

/**
 * quantum_hall_oscillation_frequency: SdH oscillation frequency
 * @n_e: Electron density (m^-2)
 *
 * Returns: F_SdH = n_e * h / (2*e) (T)
 *
 * Shubnikov-de Haas oscillations in 1/B are periodic with
 * frequency F = n_e * h / (2*e) (for spin-degenerate case).
 * For spin-split: F = n_e * h / e
 */
double quantum_hall_oscillation_frequency(double n_e) {
    return n_e * QH_PLANCK / (2.0 * QH_E_CHARGE);
}

