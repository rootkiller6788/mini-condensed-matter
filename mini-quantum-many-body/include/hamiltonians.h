/**
 * @file hamiltonians.h
 * @brief Model Hamiltonians for strongly correlated electron systems
 *
 * Reference: J. Hubbard (1963), Proc. Roy. Soc. A 276, 238
 *            P.W. Anderson (1961), Phys. Rev. 124, 41
 *            F.C. Zhang & T.M. Rice (1988), Phys. Rev. B 37, 3759
 *            MIT 8.511, Stanford PHYSICS 370, Berkeley PHYS 242
 *
 * Knowledge Level Map:
 *   L1: Hamiltonian struct definitions
 *   L2: Mott transition, Kondo effect, RVB concept
 *   L3: SU(2) spin algebra, t-J model as strong-coupling limit
 *   L4: Hubbard model (fundamental model of correlated electrons)
 *   L6: BCS reduced Hamiltonian (superconductivity)
 *   L8: Anderson impurity model (Kondo physics)
 */

#ifndef HAMILTONIANS_H
#define HAMILTONIANS_H

#include <complex.h>
#include <stddef.h>
#include <stdbool.h>

/* L1: Lattice model parameters */
typedef struct {
    size_t N_sites;          /**< Number of lattice sites */
    size_t N_spins;          /**< 2 for spin-1/2, 1 for spinless */
    double t;                /**< Nearest-neighbor hopping */
    double U;                /**< On-site Coulomb repulsion */
    double mu;               /**< Chemical potential */
    bool periodic;           /**< Periodic boundary conditions */
} hubbard_params_t;

typedef struct {
    size_t N_sites;
    double t;                /**< Nearest-neighbor hopping */
    double J;                /**< Superexchange coupling J = 4*t^2/U */
    double mu;
    bool periodic;
} tj_model_params_t;

typedef struct {
    double epsilon_d;        /**< Impurity level energy */
    double U;                /**< On-site Coulomb repulsion */
    double Gamma;            /**< Hybridization width */
    double mu;               /**< Chemical potential */
} anderson_impurity_params_t;

typedef struct {
    size_t N_k;              /**< Number of k-points */
    double* eps_k;           /**< Band dispersion [N_k] */
    double V;                /**< BCS pairing interaction strength (< 0 attractive) */
    double mu;               /**< Chemical potential */
} bcs_params_t;

typedef struct {
    size_t N_sites;
    double* J;               /**< Exchange coupling [N_sites-1] */
    double h;                /**< External magnetic field */
} heisenberg_chain_params_t;

/* L6: Electron gas (jellium) parameters */
typedef struct {
    double n;                /**< Electron density (3D) */
    double rs;               /**< Wigner-Seitz radius (a_0 units): (4pi/3)(rs*a0)^3 = 1/n */
    double rydberg;          /**< Rydberg energy = e^2/(2*a0) */
} electron_gas_params_t;

/**
 * L4: Build Hubbard Hamiltonian matrix in site-occupation basis.
 *
 * H = -t * sum_{<ij>, sigma} (c_i_sigma^? c_j_sigma + h.c.)
 *     + U * sum_i n_{i,up} * n_{i,down}
 *     - mu * sum_i,sigma n_i,sigma
 *
 * @param p          Model parameters
 * @param N_basis    Output: Hilbert space dimension
 * @param H          Output: sparse Hamiltonian (coordinate list format)
 *                   H_row[idx], H_col[idx], H_val[idx] for non-zero entries
 * @param n_nz       Output: number of non-zeros
 * @return           0 on success
 *
 * Complexity: O(dim * N_sites) where dim = C(2*N_sites, N_e)
 */
int hubbard_hamiltonian_sparse(const hubbard_params_t* p,
    size_t* N_basis, int** H_row, int** H_col, double** H_val, size_t* n_nz);

/**
 * L4: Hubbard model dispersion in 1D.
 *
 * eps_k = -2*t*cos(k*a) for 1D lattice with lattice constant a.
 *
 * @param k          Wavevector
 * @param t          Hopping
 * @param a          Lattice constant
 * @return           eps_k
 *
 * Complexity: O(1)
 */
double hubbard_dispersion_1d(double k, double t, double a);

/**
 * L4: Hubbard model dispersion in 2D square lattice.
 *
 * eps_k = -2*t*(cos(kx*a) + cos(ky*a))
 *
 * @param kx, ky     Wavevector components
 * @param t          Hopping
 * @param a          Lattice constant
 * @return           eps_k
 *
 * Complexity: O(1)
 */
double hubbard_dispersion_2d(double kx, double ky, double t, double a);

/**
 * L4: Critical U for Mott transition in Hubbard model at half-filling.
 *
 * U_c ? W = 2*Z*t  where Z is coordination number, W is bandwidth.
 *
 * For 2D square lattice (Z=4): U_c / W ? 1 (DMFT result).
 *
 * @param t          Hopping
 * @param z          Coordination number
 * @return           Approximate critical U
 *
 * Complexity: O(1)
 */
double hubbard_mott_critical_U(double t, int z);

/**
 * L6: BCS gap equation ? self-consistent solution for superconducting gap.
 *
 * Delta_k = - sum_{k'} V_{k,k'} * Delta_{k'} / (2*sqrt(eps_{k'}^2 + Delta_{k'}^2))
 *          * tanh(sqrt(eps_{k'}^2 + Delta_{k'}^2) / (2*kB*T))
 *
 * For s-wave (V_{k,k'} = V for |eps_k| < omega_D, 0 otherwise):
 *
 * 1 = |V| * N(0) * int_0^{omega_D} deps * tanh(sqrt(eps^2+Delta^2)/(2*kBT)) / sqrt(eps^2+Delta^2)
 *
 * @param N0         DOS at Fermi level
 * @param V          Attractive interaction (V < 0)
 * @param omegaD     Debye frequency cutoff
 * @param T          Temperature
 * @param Delta_init Initial guess for Delta
 * @param tol        Convergence tolerance
 * @param max_iter   Maximum iterations
 * @return           BCS gap Delta (0 if no solution)
 *
 * Reference: Bardeen, Cooper, Schrieffer (1957), Phys. Rev. 108, 1175.
 *
 * Complexity: O(max_iter * N_steps) for the integral
 */
double bcs_gap_equation(double N0, double V, double omegaD, double T,
                         double Delta_init, double tol, int max_iter);

/**
 * L6: BCS critical temperature Tc.
 *
 * k_B * T_c = 1.13 * hbar * omega_D * exp(-1 / (|V| * N(0)))
 *
 * @param N0         DOS at Fermi level
 * @param V          Attractive interaction (V < 0)
 * @param omegaD     Debye frequency
 * @return           Critical temperature Tc
 *
 * Complexity: O(1)
 */
double bcs_critical_temperature(double N0, double V, double omegaD);

/**
 * L6: T=0 BCS gap (weak-coupling limit).
 *
 * Delta(0) = 2 * hbar * omega_D * exp(-1 / (|V| * N(0)))
 *
 * @return Delta(T=0)
 *
 * Complexity: O(1)
 */
double bcs_gap_zero_temperature(double N0, double V, double omegaD);

/**
 * L6: BCS condensation energy.
 *
 * E_cond = - (1/2) * N(0) * Delta(0)^2
 *
 * @param N0      DOS at Fermi level
 * @param Delta0  Gap at T=0
 * @return        Condensation energy per unit volume
 *
 * Complexity: O(1)
 */
double bcs_condensation_energy(double N0, double Delta0);

/**
 * L6: Electron gas correlation energy (Wigner interpolation).
 *
 * epsilon_c(rs) connects high-density (RPA, rs->0) and
 * low-density (Wigner crystal, rs->infinity) limits.
 *
 * epsilon_c(rs) = -a / (b + rs)  (approximate form)
 *
 * @param rs       Wigner-Seitz radius
 * @return         Correlation energy per particle (in Rydbergs)
 *
 * Complexity: O(1)
 */
double electron_gas_correlation_energy(double rs);

/**
 * L8: Anderson impurity model ? hybridization function.
 *
 * Delta(omega) = pi * sum_k |V_k|^2 * delta(omega - eps_k)
 *
 * Flat-band approximation: Delta(omega) = Gamma for |omega| < D, 0 otherwise.
 *
 * @param omega      Frequency
 * @param Gamma      Hybridization strength
 * @param D          Half-bandwidth
 * @return           Delta(omega)
 *
 * Complexity: O(1)
 */
double anderson_hybridization_flat(double omega, double Gamma, double D);

/**
 * L8: Kondo temperature from Anderson impurity model.
 *
 * T_K ? D * sqrt(2*Gamma*U/pi) * exp(-pi*U/(8*Gamma) + pi*Gamma/(2*U))
 *
 * (Haldane scaling, Schrieffer-Wolff transformation limit)
 *
 * @param U         Coulomb repulsion
 * @param Gamma     Hybridization
 * @param D         Half-bandwidth
 * @return          Kondo temperature T_K
 *
 * Complexity: O(1)
 */
double kondo_temperature_anderson(double U, double Gamma, double D);

/**
 * L4: Heisenberg chain Hamiltonian in real space.
 *
 * H = J * sum_i S_i ? S_{i+1}  = J * sum_i [S_i^z S_{i+1}^z + 1/2(S_i^+ S_{i+1}^- + S_i^- S_{i+1}^+)]
 *
 * For the Bethe ansatz: ground state energy per site = J*(1/4 - ln 2) for S=1/2 AFM.
 *
 * @param N        Chain length
 * @param J        Exchange coupling (J > 0 antiferromagnetic)
 * @return         Ground state energy from Bethe ansatz
 *
 * Reference: H. Bethe (1931), Z. Phys. 71, 205.
 *
 * Complexity: O(1)
 */
double heisenberg_chain_ground_state_energy(size_t N, double J);

/** Free sparse Hamiltonian */
void hubbard_sparse_free(int* H_row, int* H_col, double* H_val);

#endif /* HAMILTONIANS_H */
