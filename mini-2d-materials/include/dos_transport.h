/**
 * @file dos_transport.h
 * @brief Density of states and electronic transport in 2D materials
 *
 * The DOS encodes the number of available electronic states per energy
 * interval, determining optical absorption, compressibility, and
 * screening. Transport properties (conductivity, mobility) follow
 * from the Boltzmann or Kubo formalism.
 *
 * References:
 *   - Kittel, "Introduction to Solid State Physics" (Chapter 8)
 *   - Das Sarma et al., Rev. Mod. Phys. 83, 407 (2011)
 *   - Nomura & MacDonald, PRL 98, 076602 (2007)
 *
 * L1 Definitions: DOS2D, ConductivityTensor, ScatteringRate
 * L2 Concepts:    Van Hove singularities, minimum conductivity
 * L4 Laws:        Kubo formula, Einstein relation
 * L5 Methods:     Tetrahedron method for DOS, Boltzmann transport
 * L6 Canonical:   Graphene DOS: g(E) ~ |E|, minimum σ ~ 4e²/h
 */

#ifndef DOS_TRANSPORT_H
#define DOS_TRANSPORT_H

#include <stddef.h>
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Definitions
 * --------------------------------------------------------------------------- */

/**
 * @brief 2D density of states g(E) = (1/A) sum_{n,k} delta(E - E_n(k))
 *
 * For graphene near Dirac point: g(E) = (2|E|) / (pi * hbar^2 * v_F^2)
 * For parabolic 2D band: g(E) = m_eff / (pi * hbar^2) (constant)
 * For massive Dirac: g(E) = |E| / (pi * hbar^2 * v_F^2), |E| > gap
 */
typedef struct {
    double *energies;      /* energy grid (eV) */
    double *dos;           /* DOS (eV^{-1} A^{-2}) */
    size_t  n_points;      /* number of energy points */
    double  e_min, e_max;  /* energy range */
} DOS2D;

/**
 * @brief 2D conductivity tensor
 */
typedef struct {
    double sigma_xx;       /* longitudinal (e²/h) */
    double sigma_xy;       /* Hall (e²/h) */
    double sigma_yy;
} Conductivity2D;

/**
 * @brief Scattering mechanisms in 2D materials
 */
typedef enum {
    SCATTER_COULOMB,        /* charged impurity scattering */
    SCATTER_SHORT_RANGE,    /* neutral defect / vacancy scattering */
    SCATTER_PHONON_AC,      /* acoustic phonon scattering */
    SCATTER_PHONON_OPT,     /* optical phonon scattering */
    SCATTER_RESONANT        /* resonant scatterers */
} ScatteringType;

/**
 * @brief Scattering rate parameters
 */
typedef struct {
    ScatteringType type;
    double impurity_density;  /* n_imp (cm^{-2}) */
    double impurity_strength; /* V0 (eV·A^2) */
    double temperature;       /* T (K) */
    double deformation_potential; /* D (eV) */
} ScatteringParams;

/* ---------------------------------------------------------------------------
 * L2: DOS computation
 * --------------------------------------------------------------------------- */

/**
 * Compute the DOS of monolayer graphene from the tight-binding
 * band structure.
 *
 * The DOS exhibits:
 *   1. Linear behavior near E=0 (Dirac point): g(E) ∝ |E|
 *   2. Van Hove singularities at E = ±t (M point of BZ)
 *
 * @param energies    band energies at all k-points (n_k · n_bands)
 * @param weights     k-point weights (integration)
 * @param n_kpts      number of k-points
 * @param n_bands     number of bands
 * @param e_min       minimum energy for histogram (eV)
 * @param e_max       maximum energy for histogram (eV)
 * @param n_bins      number of histogram bins
 * @param dos         output DOS
 */
void dos_compute_histogram(const double *energies,
                           const double *weights,
                           size_t n_kpts, int n_bands,
                           double e_min, double e_max, int n_bins,
                           DOS2D *dos);

/**
 * Analytical DOS for massless Dirac fermions in 2D.
 *
 * g(E) = g_s g_v |E| / (2π ħ² v_F²)
 *
 * where g_s = 2 (spin), g_v = 2 (valley).
 * This is the exact result for graphene at low energies.
 *
 * @param E         energy (eV)
 * @param v_fermi   Fermi velocity (m/s)
 * @return          g(E) (eV^{-1} m^{-2})
 *
 * The linear DOS is a direct consequence of the conical dispersion
 * and distinguishes graphene from conventional 2D semiconductors.
 */
double dos_graphene_analytical(double E, double v_fermi);

/**
 * Compute the electron density n from the DOS:
 *
 * n(μ) = ∫_{-∞}^{μ} g(E) dE
 *
 * For graphene at T=0: n = g_s g_v μ² / (4π ħ² v_F²) = μ²/(π ħ² v_F²)
 *   → μ = sgn(n) ħ v_F √(π|n|)
 *
 * @param dos        density of states
 * @param chemical_potential μ (eV)
 * @return           carrier density n (cm^{-2})
 */
double carrier_density_from_dos(const DOS2D *dos, double chemical_potential);

/* ---------------------------------------------------------------------------
 * L4: Transport — Kubo formula and conductivity
 * --------------------------------------------------------------------------- */

/**
 * Compute the DC conductivity of graphene from the Kubo formula
 * in the relaxation-time approximation.
 *
 * σ_xx(μ) = (e²/h) · (2/π) · [μ τ(μ)/ħ]
 *
 * At the Dirac point (μ=0), the minimum conductivity:
 *   σ_min = (4/π)(e²/h) ≈ 4.9 × 10^{-5} S
 * This universal value is characteristic of Dirac fermions.
 *
 * @param mu    chemical potential (eV)
 * @param tau   scattering time at energy μ (fs)
 * @param v_F   Fermi velocity (m/s)
 * @return      σ_xx (units of e²/h)
 */
double graphene_dc_conductivity(double mu, double tau, double v_F);

/**
 * Compute the scattering time τ(ε) for different scattering mechanisms
 * in 2D Dirac materials.
 *
 * For charged impurity scattering (dominates at low T in graphene):
 *   τ_Coul^{-1}(ε) ∝ n_imp / ε   →  τ ∝ ε
 *
 * For short-range defects:
 *   τ_sr^{-1} ∝ ε   →  τ ∝ 1/ε (constant for graphene at μ=0!)
 *
 * For acoustic phonons:
 *   τ_ph^{-1} ∝ T ε   →  τ ∝ (T ε)^{-1}
 *
 * @param energy   carrier energy ε (eV)
 * @param params   scattering parameters
 * @return         scattering time τ (fs)
 */
double scattering_time_2d(double energy, const ScatteringParams *params);

/**
 * Compute the mobility μ_mob = σ / (e n) from conductivity and carrier density.
 *
 * For graphene with charged impurity scattering:
 *   μ_mob ≈ (e/ħ) · (1/n_imp) · (1/α²) ≈ 10⁴ cm²/Vs at n ~ 10^{12} cm^{-2}
 *
 * @param sigma_xx    longitudinal conductivity (e²/h)
 * @param n_carrier   carrier density (cm^{-2})
 * @return            mobility (cm²/Vs)
 */
double carrier_mobility(double sigma_xx, double n_carrier);

/* ---------------------------------------------------------------------------
 * L5: Numerical integration for transport
 * --------------------------------------------------------------------------- */

/**
 * Compute the chemical potential μ from the carrier density n
 * by numerically solving n(μ) = ∫_0^μ g(E) dE.
 *
 * Uses the analytical DOS for Dirac fermions, inverted:
 *   μ(n) = sgn(n) ħ v_F √(π|n|)
 *
 * @param n        carrier density (cm^{-2}), positive for electrons
 * @param v_fermi  Fermi velocity (m/s)
 * @return         chemical potential μ (eV)
 */
double chemical_potential_from_density(double n, double v_fermi);

/**
 * Compute the longitudinal conductivity σ_xx(μ) including
 * temperature broadening (Mott formula for thermopower).
 *
 * Using the energy-dependent conductivity:
 *   σ_xx(T) = ∫ dε σ_xx(ε) [-∂f(ε)/∂ε]
 *
 * where f(ε) = 1/(1 + exp[(ε-μ)/k_B T]) is the Fermi-Dirac distribution.
 *
 * @param mu       chemical potential (eV)
 * @param T        temperature (K)
 * @param v_fermi  Fermi velocity (m/s)
 * @param tau_fs   scattering time (fs)
 * @return         σ_xx (e²/h)
 */
double graphene_conductivity_T(double mu, double T,
                                double v_fermi, double tau_fs);

/**
 * Free DOS structure memory.
 */
void dos_free(DOS2D *dos);

#endif /* DOS_TRANSPORT_H */
