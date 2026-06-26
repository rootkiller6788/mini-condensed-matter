/**
 * @file dos_transport.c
 * @brief Density of states and electronic transport in 2D materials.
 *
 * Implements DOS histogram from band energies, analytical DOS
 * for Dirac fermions, carrier density, scattering rates,
 * conductivity (Kubo and Boltzmann), and mobility.
 *
 * L2: dos_compute_histogram, dos_graphene_analytical
 * L4: graphene_dc_conductivity, scattering_time_2d
 * L5: carrier_density_from_dos, graphene_conductivity_T
 */

#include "dos_transport.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

/* Physical constants */
#define HBAR_EVS       6.582119569e-16
#define ELECTRON_CHARGE 1.602176634e-19
#define K_B_EVK        8.617333262145e-5  /* Boltzmann constant in eV/K */
#define PI             3.14159265358979323846

/* ========================================================================
 * DOS histogram from tight-binding band energies
 * ======================================================================== */

void dos_compute_histogram(const double *energies,
                           const double *weights,
                           size_t n_kpts, int n_bands,
                           double e_min, double e_max, int n_bins,
                           DOS2D *dos)
{
    dos->n_points = (size_t)n_bins;
    dos->e_min = e_min;
    dos->e_max = e_max;
    dos->energies = (double *)malloc((size_t)n_bins * sizeof(double));
    dos->dos      = (double *)calloc((size_t)n_bins, sizeof(double));

    if (!dos->energies || !dos->dos) {
        fprintf(stderr, "dos_compute_histogram: allocation failed\n");
        return;
    }

    double de = (e_max - e_min) / (double)n_bins;

    /* Gaussian broadening parameter */
    double sigma = de * 2.0;

    /* Accumulate DOS using Gaussian broadening */
    for (size_t ik = 0; ik < n_kpts; ik++) {
        double w = weights[ik];
        for (int b = 0; b < n_bands; b++) {
            double E_nk = energies[ik * n_bands + b];

            /* Gaussian contribution to each bin */
            for (int i = 0; i < n_bins; i++) {
                double E_bin = e_min + ((double)i + 0.5) * de;
                double dE = E_nk - E_bin;
                double gauss = exp(-dE*dE / (2.0 * sigma*sigma))
                              / (sigma * sqrt(2.0 * PI));
                dos->dos[i] += w * gauss;
            }
        }
    }

    /* Energy grid */
    for (int i = 0; i < n_bins; i++) {
        dos->energies[i] = e_min + ((double)i + 0.5) * de;
    }
}

void dos_free(DOS2D *dos)
{
    free(dos->energies);
    free(dos->dos);
    dos->energies = NULL;
    dos->dos      = NULL;
    dos->n_points = 0;
}

/* ========================================================================
 * Analytical DOS for massless Dirac fermions
 * ======================================================================== */

double dos_graphene_analytical(double E, double v_fermi)
{
    /* g(E) = g_s * g_v * |E| / (2*pi * hbar^2 * v_F^2)
     *
     * g_s = 2 (spin), g_v = 2 (valley) -> total 4
     *
     * In units of eV^{-1} * m^{-2}:
     *   g(E) = 2 * |E| / (pi * hbar^2 * v_F^2)
     *
     * Converting hbar [eV*s] to [eV*s] and v_F [m/s]:
     *   hbar^2 * v_F^2 has units eV^2 * s^2 * m^2 / s^2 = eV^2 * m^2
     *
     * g(E) [eV^{-1} * m^{-2}] = 2|E| / (pi * hbar^2 * v_F^2)
     *
     * For E in eV, v_F in m/s:
     *   g(E) = 2|E| / (pi * (6.582e-16)^2 * v_F^2)
     *        = 2|E| / (pi * 4.332e-31 * v_F^2)
     *
     * Normalized: g(E) = 2|E|/(pi*hbar^2*v_F^2)
     */

    double hbar_sq = HBAR_EVS * HBAR_EVS;
    double vf_sq = v_fermi * v_fermi;

    if (hbar_sq * vf_sq < 1e-60) return 0.0;

    return 2.0 * fabs(E) / (PI * hbar_sq * vf_sq);
}

double carrier_density_from_dos(const DOS2D *dos, double chemical_potential)
{
    /* n(mu) = int_{-inf}^{mu} g(E) dE
     *
     * Integrate numerically from the DOS histogram.
     * For T=0.
     */
    double n = 0.0;
    for (size_t i = 0; i < dos->n_points; i++) {
        double E = dos->energies[i];
        if (E <= chemical_potential) {
            n += dos->dos[i];
        }
    }

    /* Scale by bin width (the dos values already include broadening,
     * approximate integration). */
    double de = (dos->e_max - dos->e_min) / (double)dos->n_points;
    n *= de;

    /* Convert from 1/(eV*A^2) to 1/cm^2:
     * 1 A^2 = 1e-16 cm^2 -> multiply by 1e16 */
    n *= 1e16;

    return n;
}

/* ========================================================================
 * Chemical potential from carrier density (analytical inversion)
 * ======================================================================== */

double chemical_potential_from_density(double n, double v_fermi)
{
    /* For graphene, the carrier density at T=0:
     * n = g_s * g_v * mu^2 / (4*pi * hbar^2 * v_F^2)
     *   = mu^2 / (pi * hbar^2 * v_F^2)
     *
     * -> mu = sgn(n) * hbar * v_F * sqrt(pi * |n|)
     *
     * n in cm^{-2}, convert to m^{-2}:
     * n [m^{-2}] = n [cm^{-2}] * 1e4
     */

    double abs_n = fabs(n);
    double n_per_m2 = abs_n * 1e4;  /* cm^{-2} -> m^{-2} */

    double hbar = HBAR_EVS;

    double mu_eV = hbar * v_fermi * sqrt(PI * n_per_m2);

    /* Convert from J to eV: 1 J = 1/1.602e-19 eV
     * mu_eV is already in eV since hbar is in eV*s */
    double mu = mu_eV;

    return (n >= 0) ? mu : -mu;
}

/* ========================================================================
 * Scattering time calculation
 * ======================================================================== */

double scattering_time_2d(double energy, const ScatteringParams *params)
{
    /* Energy-dependent scattering rate for different mechanisms.
     *
     * 1. Charged impurity (Coulomb): tau^{-1} = A * n_imp / |E|
     *    -> tau = |E| / (A * n_imp)
     *
     * 2. Short-range defects: tau^{-1} = B * |E|
     *    -> tau = 1 / (B * |E|)
     *
     * 3. Acoustic phonons: tau^{-1} = C * T * |E|
     *    -> tau = 1 / (C * T * |E|)
     *
     * For graphene, charged impurity scattering dominates at low T
     * and typical densities. The linear energy dependence of tau
     * (from Coulomb scattering) combined with linear dispersion
     * gives a density-independent conductivity.
     */

    double abs_E = fabs(energy) + 1e-6;  /* regularization at Dirac point */

    double tau_inv = 0.0;

    switch (params->type) {
    case SCATTER_COULOMB: {
        /* tau^{-1} ~ n_imp * V0^2 / |E| (within Born approx.)
         * tau [fs] = |E| [eV] * const / (n_imp [cm^{-2}] * V0^2 [eV^2])
         *
         * Rough estimate: for n_imp ~ 10^12 cm^{-2}, V0 ~ 1 eV*A^2
         *    tau ~ (E/0.1 eV) * 10 fs  at moderate doping.
         */
        double prefactor = 1e-3;  /* phenomenological, dimension eV^2*fs */
        tau_inv = params->impurity_density * 1e-12
                  * params->impurity_strength * params->impurity_strength
                  / abs_E * prefactor;
        break;
    }
    case SCATTER_SHORT_RANGE: {
        /* tau^{-1} = n_def * V0_sr^2 * DOS(E) ~ n_def * V0_sr^2 * |E|
         * in graphene because DOS ~ |E|.
         */
        double prefactor = 1e-6;
        tau_inv = params->impurity_density * 1e-12
                  * params->impurity_strength * params->impurity_strength
                  * abs_E * prefactor;
        break;
    }
    case SCATTER_PHONON_AC: {
        /* tau^{-1} ~ D^2 * k_B * T * |E| / (hbar * v_F^2 * rho) */
        double D = params->deformation_potential;  /* eV */
        double T = params->temperature;
        double prefactor = 1e-4;  /* rough for graphene */
        tau_inv = D * D * K_B_EVK * T * abs_E * prefactor;
        break;
    }
    case SCATTER_PHONON_OPT: {
        /* Optical phonon energy ~ 0.2 eV in graphene */
        double omega_opt = 0.2;
        if (abs_E < omega_opt) {
            tau_inv = 0.0;  /* no optical phonon emission below threshold */
        } else {
            double prefactor = 1e-3;
            tau_inv = prefactor * (abs_E - omega_opt);
        }
        break;
    }
    case SCATTER_RESONANT: {
        /* Resonant scatterers give energy-independent rate */
        double prefactor = 1e-2;
        tau_inv = prefactor * params->impurity_density * 1e-12;
        break;
    }
    default:
        tau_inv = 1e-3;
        break;
    }

    if (tau_inv < 1e-10) return 1e10;  /* ballistic limit */

    return 1.0 / tau_inv;
}

/* ========================================================================
 * DC conductivity from Kubo formula
 * ======================================================================== */

double graphene_dc_conductivity(double mu, double tau, double v_F)
{
    (void)v_F;  /* v_F implicit in hbar_vf parameterization of tau */
    /* Drude-Boltzmann conductivity for 2D Dirac fermions:
     *
     * sigma(omega=0) = (e^2/h) * (2/pi) * (mu * tau / hbar)
     *
     * where mu is chemical potential relative to Dirac point,
     * tau is the transport scattering time.
     *
     * At mu=0 (Dirac point), the Drude formula breaks down.
     * The minimum conductivity from ballistic / diffusive transport:
     *   sigma_min = 4e^2/(pi*h) ~ 4.9e-5 Siemens
     *
     * We implement the full formula:
     *   sigma = (e^2/h) * (g_s*g_v/pi) * (|mu|*tau/hbar)
     *         with cutoff at sigma_min.
     */

    double abs_mu = fabs(mu);
    double sigma_min = 4.0 / PI;  /* in units of e^2/h */

    if (abs_mu < 1e-10 || tau < 1e-15) {
        return sigma_min;
    }

    /* g_s * g_v = 4 for graphene */
    double sigma_drude = (4.0 / PI) * (abs_mu * tau / HBAR_EVS);

    /* Cross-over to minimum conductivity near Dirac point */
    if (sigma_drude < sigma_min) return sigma_min;

    return sigma_drude;
}

double carrier_mobility(double sigma_xx, double n_carrier)
{
    /* Mobility: mu_mob = sigma / (e * n)
     *
     * sigma_xx in e^2/h, convert to S/m or S:
     * 1 e^2/h = 3.874e-5 Siemens
     *
     * For 2D: sheet conductivity in S
     * n_carrier in cm^{-2}
     * mu_mob in cm^2/(V*s) = cm^2/Vs
     *
     * mu_mob = sigma [S] / (e [C] * n [cm^{-2}] * 1e4 [cm^2/m^2])
     *        = sigma [e^2/h] * 3.874e-5 / (1.602e-19 * n * 1e4)
     */

    if (n_carrier < 1e5) return 0.0;

    double sigma_S = sigma_xx * 3.874e-5;  /* e^2/h -> Siemens */
    double e = ELECTRON_CHARGE;
    double n_per_m2 = n_carrier * 1e4;     /* cm^{-2} -> m^{-2} */

    double mobility = sigma_S / (e * n_per_m2);

    return mobility;  /* m^2/Vs = 1e4 * cm^2/Vs */
}

/* ========================================================================
 * Temperature-dependent conductivity
 * ======================================================================== */

/**
 * Derivative of Fermi-Dirac: -df/dE = (1/kT) * exp(x) / (1+exp(x))^2
 */
static double neg_dfdE(double E, double mu, double kT)
{
    if (kT < 1e-15) {
        /* delta function approximation, handled separately */
        return 0.0;
    }
    double x = (E - mu) / kT;
    double ex = exp(x);
    return ex / (kT * (1.0 + ex) * (1.0 + ex));
}

double graphene_conductivity_T(double mu, double T,
                                double v_fermi, double tau_fs)
{
    /* Temperature-broadened conductivity:
     *
     * sigma(T) = int dE sigma(E) * [-df(E)/dE]
     *
     * where sigma(E) = (4/pi) * |E| * tau / hbar (in e^2/h)
     * and tau is energy-dependent.
     *
     * We use a fixed tau_fs for simplicity (average scattering time).
     * For energy-dependent tau, use scattering_time_2d() at each E.
     */

    double kT = K_B_EVK * T;
    if (kT < 1e-10) {
        /* T ~ 0 limit: use DC formula directly */
        return graphene_dc_conductivity(mu, tau_fs, v_fermi);
    }

    /* Integrate over energy with Gaussian quadrature approximation.
     * Integration range: mu +- 10*kT
     */
    double E_min = mu - 10.0 * kT;
    double E_max = mu + 10.0 * kT;
    int N_steps = 200;
    double dE = (E_max - E_min) / (double)N_steps;

    double sigma_sum = 0.0;

    for (int i = 0; i <= N_steps; i++) {
        double E = E_min + (double)i * dE;

        /* Energy-dependent conductivity (in e^2/h) */
        double sigma_E = graphene_dc_conductivity(E, tau_fs, v_fermi);

        /* -df/dE weight */
        double weight = neg_dfdE(E, mu, kT);

        /* Trapezoidal rule factor */
        double factor = dE;
        if (i == 0 || i == N_steps) factor *= 0.5;

        sigma_sum += sigma_E * weight * factor;
    }

    return sigma_sum;
}
