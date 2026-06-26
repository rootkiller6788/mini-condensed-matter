/**
 * @file dirac_2d.c
 * @brief Dirac fermion physics in 2D: eigenstate solution, pseudospin,
 *        Berry phase, Klein tunneling transmission, and Landau levels.
 *
 * L1: dirac_hamiltonian_init
 * L2: dirac_solve_eigenstate, dirac_pseudospin, dirac_berry_phase_loop
 * L4: klein_tunneling_transmission, klein_barrier_conductance
 * L6: dirac_landau_levels, graphene_qhe_conductivity
 */

#include "dirac_2d.h"
#include <stdlib.h>
#include <math.h>
#include <stdio.h>

/* Physical constants */
#define HBAR_EVS      6.582119569e-16  /* hbar in eV*s */
#define ELECTRON_CHARGE 1.602176634e-19 /* e in Coulombs */
#define BOHR_MAGNETON_EVT  5.7883818060e-5  /* mu_B in eV/T */

/* ========================================================================
 * Dirac Hamiltonian initialization
 * ======================================================================== */

void dirac_hamiltonian_init(DiracHamiltonian2D *h,
                            double v_fermi, double mass_gap, int valley)
{
    h->v_fermi  = v_fermi;
    h->hbar_vf  = HBAR_EVS * v_fermi * 1e10;  /* convert m/s to eV*A */
    h->mass_gap = mass_gap;
    h->valley   = valley;
}

/* ========================================================================
 * Eigenstate solution for massless/massive Dirac equation
 * ======================================================================== */

void dirac_solve_eigenstate(const DiracHamiltonian2D *h, KVec2D k,
                            DiracEigenstate *state)
{
    double kx = k.kx;
    double ky = k.ky;
    double k_mag = sqrt(kx * kx + ky * ky);
    double tau  = (double)h->valley;  /* +1 for K, -1 for K' */

    /* Hamiltonian in sublattice basis:
     * H = hbar_vf * [ 0,       tau*kx - i*ky ]
     *               [ tau*kx + i*ky,  0       ]  + Delta * sigma_z
     *
     * Eigenvalues: E = +- sqrt((hbar_vf * k)^2 + Delta^2)
     */
    double eps = h->hbar_vf * k_mag;
    double E_plus = sqrt(eps * eps + h->mass_gap * h->mass_gap);

    state->energy = E_plus;
    state->k = k;

    /* Conduction band spinor:
     * For K valley (tau=+1), the spinor is:
     *   psi = N * [ cos(theta/2), sin(theta/2) * e^{i*phi} ]^T
     * where tan(theta) = hbar_vf*k / Delta, phi = atan2(ky, kx) for K.
     *
     * For K' valley (tau=-1), phi = -atan2(ky, kx) + pi
     * (effectively opposite valley chirality).
     */
    double phi_k;
    if (k_mag < 1e-20) {
        phi_k = 0.0;
    } else {
        phi_k = atan2(ky, kx);
        if (tau < 0) phi_k = -phi_k;
    }

    /* theta parameter for massive Dirac */
    double theta;
    if (fabs(h->mass_gap) < 1e-15) {
        theta = M_PI / 2.0;  /* massless limit */
    } else {
        theta = atan2(eps, h->mass_gap);
    }

    double cos_half = cos(theta / 2.0);
    double sin_half = sin(theta / 2.0);

    /* Construct spinor */
    double complex e_iphi = cos(phi_k) + I * sin(phi_k);

    state->spinor[0] = cos_half;
    state->spinor[1] = sin_half * e_iphi;

    /* Normalize */
    double norm = sqrt(cabs(state->spinor[0]) * cabs(state->spinor[0])
                     + cabs(state->spinor[1]) * cabs(state->spinor[1]));
    if (norm > 1e-20) {
        state->spinor[0] /= norm;
        state->spinor[1] /= norm;
    }

    /* Compute pseudospin */
    state->pseudo = dirac_pseudospin(state);
}

/* ========================================================================
 * Pseudospin computation
 * ======================================================================== */

Pseudospin dirac_pseudospin(const DiracEigenstate *state)
{
    /* s = <psi| sigma |psi>  for the 2-component spinor */
    double complex u = state->spinor[0];
    double complex v = state->spinor[1];

    double complex sx_val = conj(u) * v + conj(v) * u;
    double complex sy_val = -I * conj(u) * v + I * conj(v) * u;
    double complex sz_val = conj(u) * u - conj(v) * v;

    Pseudospin s;
    s.sx = creal(sx_val);
    s.sy = creal(sy_val);
    s.sz = creal(sz_val);
    s.norm = sqrt(s.sx * s.sx + s.sy * s.sy + s.sz * s.sz);

    return s;
}

/* ========================================================================
 * Berry phase around a closed k-space loop
 * ======================================================================== */

/**
 * Compute the overlap <u(k_i)|u(k_{i+1})> between adjacent k-points
 * on the loop. The Berry phase is accumulated as:
 *   gamma = -Im[ ln prod_i <u(k_i)|u(k_{i+1})> ]
 */
double dirac_berry_phase_loop(const DiracHamiltonian2D *h,
                              const KVec2D *k_loop, size_t n_pts)
{
    if (n_pts < 2) return 0.0;

    double complex prod = 1.0;

    /* Compute eigenstates at all k-points */
    DiracEigenstate *states = (DiracEigenstate *)malloc(
        n_pts * sizeof(DiracEigenstate));
    if (!states) return 0.0;

    for (size_t i = 0; i < n_pts; i++) {
        dirac_solve_eigenstate(h, k_loop[i], &states[i]);
    }

    /* Accumulate overlaps along the loop */
    for (size_t i = 0; i < n_pts; i++) {
        size_t j = (i + 1) % n_pts;  /* next point (wrap around) */

        /* Overlap <psi_i|psi_j> */
        double complex overlap = conj(states[i].spinor[0]) * states[j].spinor[0]
                               + conj(states[i].spinor[1]) * states[j].spinor[1];
        prod *= overlap;
    }

    free(states);

    /* Berry phase = -Im[ln(prod)] = -atan2(Im(prod), Re(prod)) */
    double gamma = -atan2(cimag(prod), creal(prod));

    /* Normalize to [0, 2π) */
    if (gamma < 0.0) gamma += 2.0 * M_PI;

    return gamma;
}

/* ========================================================================
 * Klein tunneling transmission
 * ======================================================================== */

double klein_tunneling_transmission(const KleinBarrierParams *params)
{
    double V0 = params->barrier_height;
    double D  = params->barrier_width;
    double E  = params->fermi_energy;
    double phi = params->incident_angle;

    /* hbar v_F in eV*A */
    double hvf = GRAPHENE_HBARVF_EV_ANGSTROM;

    /* Prevent unphysical configurations */
    if (E <= 0.0) return 0.0;
    if (cos(phi) < 1e-10) return 0.0;

    /* Outside the barrier, energy E, momentum k = E/(hbar v_F) */
    double k_out = E / hvf;

    /* Inside barrier, energy E-V0, momentum q_in.
     * The x-component satisfies k_y conservation:
     * q_x = sqrt((E-V0)^2/(hvf)^2 - k_y^2)
     */
    double k_y = k_out * sin(phi);

    double E_V0_sq = (E - V0) * (E - V0) / (hvf * hvf);
    double q_x_sq = E_V0_sq - k_y * k_y;

    if (q_x_sq < 0.0) {
        /* Tunneling regime (evanescent inside barrier)
         * Actually Klein tunneling is still significant here
         * due to chirality. */
        return 0.0;
    }

    double q_x = sqrt(q_x_sq);

    /* Transmission coefficient (Katsnelson et al. 2006):
     * T = cos^2(phi) * cos^2(theta_in)
     *     / [cos^2(q_x*D)*cos^2(phi)*cos^2(theta_in)
     *        + sin^2(q_x*D)*(1 - sin(phi)*sin(theta_in))^2]
     *
     * For massless Dirac: theta_in = phi (chirality lock)
     * Simplified:
     * T = cos^2(phi) / [cos^2(q_x*D)*cos^2(phi) + sin^2(q_x*D)]
     */
    double cos_phi = cos(phi);
    double cos_qD  = cos(q_x * D);
    double sin_qD  = sin(q_x * D);

    double denom = cos_qD * cos_qD * cos_phi * cos_phi + sin_qD * sin_qD;

    if (denom < 1e-15) return 1.0;

    double T = (cos_phi * cos_phi) / denom;

    /* Clamp to [0, 1] */
    if (T > 1.0) T = 1.0;
    if (T < 0.0) T = 0.0;

    return T;
}

double klein_barrier_conductance(const KleinBarrierParams *params,
                                  double W)
{
    /* Landauer formula: G = (4e^2/h) * sum_{k_y} T(k_y)
     *
     * The sum over transverse modes: k_y,m = m * pi / W
     * Number of modes: N_modes = k_F * W / pi
     *
     * Continuous approximation:
     * G = (4e^2/h) * (W/pi) * int_{-k_F}^{k_F} T(k_y) dk_y
     *
     * Discretized: sum over angle phi.
     */
    int N_modes = 200;  /* angle discretization points */

    double hvf = GRAPHENE_HBARVF_EV_ANGSTROM;
    double k_F = params->fermi_energy / hvf;

    /* Number of propagating modes */
    int N_prop = (int)(k_F * W / M_PI);
    if (N_prop < 1) N_prop = 1;
    if (N_prop > N_modes) N_prop = N_modes;

    double sum_T = 0.0;

    for (int m = 1; m <= N_prop; m++) {
        /* Transverse momentum: k_y = m * pi / W */
        double k_y = (double)m * M_PI / W;

        if (fabs(k_y) >= k_F) continue;

        double phi = asin(k_y / k_F);

        KleinBarrierParams local = *params;
        local.incident_angle = phi;
        sum_T += klein_tunneling_transmission(&local);
    }

    /* G = (4e^2/h) * (sum_T)  [factor 4 = spin x valley] */
    return 4.0 * sum_T;
}

/* ========================================================================
 * Landau levels for Dirac fermions
 * ======================================================================== */

int dirac_landau_levels(double B, double v_fermi,
                        DiracLandauLevel *levels, int max_N)
{
    if (B <= 0.0 || max_N < 0) return 0;

    /* LL energy for massless Dirac fermions:
     * E_N = sgn(N) * sqrt(2 * e * hbar * v_F^2 * B * |N|)
     *
     * Using SI units:
     * E_N = sgn(N) * sqrt(2 * e * hbar * v_F^2 * B * |N|) / e
     *      = sgn(N) * sqrt(2 * hbar * v_F^2 * B * |N| / e)
     *
     * More conveniently in eV:
     * E_N [eV] = sgn(N) * v_F * sqrt(2 * hbar * e * B * |N|) * 1e10
     *
     * Using hbar [eV*s], e [C], v_F [m/s], B [T]:
     * E_N = sgn(N) * sqrt(2 * HBAR_EVS * ELECTRON_CHARGE * v_F^2 * B * |N|)
     *       * 1e10 / ELECTRON_CHARGE
     *     = sgn(N) * sqrt(2 * HBAR_EVS * v_F^2 * B * |N| / ELECTRON_CHARGE)
     *       * 1e10
     */
    double prefactor_sq = 2.0 * HBAR_EVS * v_fermi * v_fermi * B / ELECTRON_CHARGE;
    double prefactor = sqrt(prefactor_sq) * 1e10;

    /* Degeneracy per unit area: g = eB/(2*pi*hbar)
     * In cm^{-2}: g = 4 * eB/(2*pi*hbar) [include spin+valley degeneracy]
     * Actually for graphene: g = 4 * B / phi_0 where phi_0 = h/e
     * g = 4 * eB/h per unit area.
     */
    double degeneracy = 4.0 * ELECTRON_CHARGE * B
                        / (2.0 * M_PI * HBAR_EVS / ELECTRON_CHARGE);
    /* Convert to 1/cm^2 */
    degeneracy *= 1e-20;  /* per A^2 -> per cm^2 */

    int count = 0;

    /* N=0 Landau level (special, at E=0) */
    if (count < 2 * max_N + 1) {
        levels[count].index   = 0;
        levels[count].energy  = 0.0;
        levels[count].degeneracy = degeneracy;
        count++;
    }

    for (int N = 1; N <= max_N; N++) {
        double E_N = prefactor * sqrt((double)N);

        /* Positive branch */
        if (count < 2 * max_N + 1) {
            levels[count].index   = N;
            levels[count].energy  = E_N;
            levels[count].degeneracy = degeneracy;
            count++;
        }

        /* Negative branch */
        if (count < 2 * max_N + 1) {
            levels[count].index   = -N;
            levels[count].energy  = -E_N;
            levels[count].degeneracy = degeneracy;
            count++;
        }
    }

    return count;
}

/* ========================================================================
 * Quantum Hall conductivity
 * ======================================================================== */

double graphene_qhe_conductivity(double filling_factor)
{
    /* Graphene half-integer Quantum Hall effect:
     * sigma_xy = (4e^2/h) * (N + 1/2)
     *
     * The +1/2 comes from the Berry phase of pi for Dirac fermions.
     * The sequence of plateaus: +-2, +-6, +-10, ... (in units of e^2/h).
     *
     * Actually: sigma_xy = +- 4 (n + 1/2) e^2/h, n = 0, 1, 2, ...
     * which gives: +-2, +-6, +-10, ... e^2/h
     * (factor 4 from spin x valley degeneracy).
     *
     * With filling factor nu = n/(eB/h):
     * sigma_xy = sgn(nu) * 4 * (|nu|/4 + 1/2) for nu > 0
     * = 4 * (floor(|nu|/4) + 1/2) * sgn(nu)
     */

    double nu = filling_factor;
    int sign = (nu >= 0) ? 1 : -1;
    double abs_nu = fabs(nu);

    /* The LL index: N = floor(|nu|/4) */
    int N = (int)(abs_nu / 4.0);

    /* Half-integer quantization */
    return sign * 4.0 * ((double)N + 0.5);
}
