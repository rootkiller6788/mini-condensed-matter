/*
 * correlation.c — General Strong Correlation Concepts
 * ======================================================
 *
 * Implements Fermi liquid theory, Green's functions & self-energy,
 * Luttinger theorem, non-Fermi liquid classification, Luttinger
 * liquid theory (1D), heavy fermion physics, and density wave
 * instabilities.
 */

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include <assert.h>

#include "correlation.h"

/* ─────────────────────────────────────────────
 * L2: Green's Functions & Self-Energy
 * ───────────────────────────────────────────── */

int correlation_free_greens_function(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double eta,
    greens_function_kw_t *G0)
{
    /* G₀(k, ω) = 1/(ω + iη - ε_k)
     *
     * Construct the non-interacting Green's function on a k-ω grid.
     * This is the building block for perturbation theory.
     */
    assert(k_dispersion && omega && G0);
    assert(n_k > 0 && n_omega > 0);

    G0->n_k = n_k;
    G0->n_omega = n_omega;
    G0->k_values = (double*)malloc(n_k * sizeof(double));
    G0->omega_values = (double*)malloc(n_omega * sizeof(double));
    G0->G = (double complex**)malloc(n_k * sizeof(double complex*));
    G0->A = (double**)malloc(n_k * sizeof(double*));

    if (!G0->k_values || !G0->omega_values || !G0->G || !G0->A) return -1;

    for (int ik = 0; ik < n_k; ik++) {
        G0->k_values[ik] = -M_PI + 2.0 * M_PI * ik / n_k;
        G0->G[ik] = (double complex*)malloc(n_omega * sizeof(double complex));
        G0->A[ik] = (double*)malloc(n_omega * sizeof(double));
        if (!G0->G[ik] || !G0->A[ik]) return -1;
    }
    for (int io = 0; io < n_omega; io++) {
        G0->omega_values[io] = omega[io];
    }

    for (int ik = 0; ik < n_k; ik++) {
        double ek = k_dispersion[ik];
        for (int io = 0; io < n_omega; io++) {
            double w = omega[io];
            G0->G[ik][io] = 1.0 / (w + I * eta - ek);
            G0->A[ik][io] = -cimag(G0->G[ik][io]) / M_PI;
        }
    }

    return 0;
}

int correlation_full_greens_function(
    const greens_function_kw_t *G0,
    const self_energy_t *Sigma,
    greens_function_kw_t *G_full)
{
    /* Dyson equation: G(k,ω) = 1 / (G₀^{-1}(k,ω) - Σ(k,ω))
     *
     * For a local self-energy (DMFT): Σ(k,ω) → Σ(ω).
     * This function assumes a k-independent self-energy for simplicity.
     */
    assert(G0 && Sigma && G_full);
    assert(G0->n_k == G_full->n_k);
    assert(G0->n_omega == G_full->n_omega);

    int nk = G0->n_k, nw = G0->n_omega;

    for (int ik = 0; ik < nk; ik++) {
        for (int io = 0; io < nw; io++) {
            if (cabs(G0->G[ik][io]) > 1e-15) {
                double complex G0_inv = 1.0 / G0->G[ik][io];

                /* Find closest Sigma frequency */
                int is = 0;
                double min_dist = 1e100;
                double w = G0->omega_values[io];
                for (int s = 0; s < Sigma->n_omega; s++) {
                    double dist = fabs(w - Sigma->omega[s]);
                    if (dist < min_dist) { min_dist = dist; is = s; }
                }

                double complex denom = G0_inv - Sigma->Sigma[is];
                if (cabs(denom) > 1e-15) {
                    G_full->G[ik][io] = 1.0 / denom;
                    G_full->A[ik][io] = -cimag(G_full->G[ik][io]) / M_PI;
                } else {
                    G_full->G[ik][io] = 0.0 + 0.0 * I;
                    G_full->A[ik][io] = 0.0;
                }
            } else {
                G_full->G[ik][io] = 0.0 + 0.0 * I;
                G_full->A[ik][io] = 0.0;
            }
        }
    }

    return 0;
}

int correlation_quasiparticle_dispersion(
    const greens_function_kw_t *A,
    double *E_star, double *width, int n_k)
{
    /* Extract quasiparticle dispersion E*(k) from A(k,ω).
     *
     * For each k, find the peak position (maximum of A) and width
     * (full width at half maximum).
     */
    assert(A && E_star && n_k > 0);
    (void)width;

    for (int ik = 0; ik < n_k; ik++) {
        double max_val = -1.0;
        int i_max = 0;
        for (int io = 0; io < A->n_omega; io++) {
            if (A->A[ik][io] > max_val) {
                max_val = A->A[ik][io];
                i_max = io;
            }
        }
        E_star[ik] = A->omega_values[i_max];

        /* FWHM */
        if (width) {
            double half_max = max_val * 0.5;
            int i_left = i_max, i_right = i_max;
            while (i_left > 0 && A->A[ik][i_left] > half_max) i_left--;
            while (i_right < A->n_omega-1 && A->A[ik][i_right] > half_max) i_right++;
            width[ik] = A->omega_values[i_right] - A->omega_values[i_left];
        }
    }

    return 0;
}

/* ─────────────────────────────────────────────
 * L3: Luttinger Theorem & Sum Rules
 * ───────────────────────────────────────────── */

int correlation_luttinger_theorem_check(
    const greens_function_kw_t *G,
    double *fermi_volume, double *density)
{
    /* Verify Luttinger theorem:
     *
     * The Fermi surface volume (in 1D: 2k_F) is invariant under
     * interactions if the self-energy satisfies:
     *
     *   Im ∫ dω Σ(k,ω) ∂G(k,ω)/∂ω = 0  (Luttinger-Ward identity)
     *
     * Practically: count the number of k-points where
     * Re G(k, ω=0) changes sign (Luttinger surface).
     */
    assert(G && fermi_volume && density);

    /* For 1D: count k-points where G(k, ω→0) changes sign.
     * k_F is where G(k,0) has a pole (diverges).
     *
     * In practice: A(k, ω=0) has a peak at k_F.
     * The Fermi volume = k_F / π (in 1D units). */

    /* Find ω nearest to 0 */
    int io_0 = 0;
    for (int io = 0; io < G->n_omega; io++) {
        if (fabs(G->omega_values[io]) < fabs(G->omega_values[io_0]))
            io_0 = io;
    }

    /* Find k_F: where A(k, ω≈0) peaks */
    double max_A = -1.0;
    int ik_F = 0;
    for (int ik = 0; ik < G->n_k; ik++) {
        if (G->A[ik][io_0] > max_A) {
            max_A = G->A[ik][io_0];
            ik_F = ik;
        }
    }

    /* Fermi wavevector in 1D */
    double k_F_est = fabs(G->k_values[ik_F]);
    *fermi_volume = 2.0 * k_F_est; /* In 1D: volume = 2k_F */
    *density = k_F_est / M_PI; /* For spin-1/2: n = k_F/π (spin-degenerate) */

    return 0;
}

double correlation_f_sum_rule_check(const greens_function_kw_t *A, int ik)
{
    /* ∫ dω A(k, ω) = 1 (exact sum rule)
     *
     * This follows from the fermion anticommutation relations.
     * Any approximation (GW, DMFT, etc.) should satisfy this.
     */
    assert(A && ik >= 0 && ik < A->n_k);

    double sum = 0.0;
    for (int io = 1; io < A->n_omega; io++) {
        double dw = A->omega_values[io] - A->omega_values[io-1];
        sum += A->A[ik][io] * dw;
    }
    return sum;
}

double correlation_compressibility_sum_rule(
    const greens_function_kw_t *A, int ik_F)
{
    /* κ = ∂n/∂μ = 2 ∫ dω A(k_F, ω) / ω
     *
     * In a Fermi liquid: κ = N(0) m_star/m > 0
     * At the Mott transition: κ → 0
     * Negative κ signals phase separation.
     */
    assert(A && ik_F >= 0 && ik_F < A->n_k);

    double kappa = 0.0;
    for (int io = 1; io < A->n_omega; io++) {
        double w = A->omega_values[io];
        if (fabs(w) < 1e-10) continue;
        double dw = A->omega_values[io] - A->omega_values[io-1];
        kappa += A->A[ik_F][io] * dw / w;
    }
    return 2.0 * kappa;
}

/* ─────────────────────────────────────────────
 * L4: Non-Fermi Liquid & Strange Metal
 * ───────────────────────────────────────────── */

int correlation_marginal_fl_self_energy(
    double omega, double T,
    double coupling, double cutoff,
    double complex *Sigma)
{
    /* Marginal Fermi liquid self-energy (Varma et al., 1989):
     *
     * Σ(ω, T) = λ [ ω ln(x/ω_c) - i (π/2) x ]
     *
     * where x = max(|ω|, πT).
     *
     * This phenomenological form captures the key anomalies of
     * cuprate strange metals:
     *   - Linear-T resistivity (from -Im Σ(0,T) ∝ T)
     *   - ω/T scaling of optical spectra
     *   - T ln T specific heat anomaly
     */
    double x = fmax(fabs(omega), M_PI * T);

    double Re_Sigma = coupling * omega * log(x / cutoff);
    double Im_Sigma = -coupling * (M_PI / 2.0) * x;

    *Sigma = Re_Sigma + I * Im_Sigma;
    return 0;
}

double correlation_planckian_bound(double T, double tau)
{
    /* Planckian dissipation bound:
     *
     * ℏ/τ ≤ α k_B T  with α ≈ 1
     *
     * In natural units (ℏ = k_B = 1):
     *   1/τ ≤ T
     *
     * The scattering rate 1/τ cannot exceed the thermal energy scale.
     * This bound is saturated in "Planckian" strange metals.
     *
     * Returns: (ℏ/τ) / (k_B T) — the Planckian ratio.
     *   ~1: Planckian dissipation
     *   ≪1: conventional (Fermi liquid)
     */
    if (T < 1e-15 || tau < 1e-15) return 1e10;
    return 1.0 / (tau * T);
}

/* ─────────────────────────────────────────────
 * L5: Luttinger Liquid (1D)
 * ───────────────────────────────────────────── */

double correlation_luttinger_K_from_hubbard(double U, double t, double filling)
{
    /* Luttinger parameter K from the Hubbard model.
     *
     * From Bethe ansatz (1D Hubbard model):
     *
     * For repulsive U and n ≠ 1:
     *   K = ξ(Λ)² / 2  where ξ is the dressed charge
     *
     * At half-filling (n=1) and U > 0:
     *   K = 1/2  (independent of U, due to umklapp gap)
     *
     * At low density:
     *   K → 1 as n → 0 (free fermions)
     *
     * Phenomenological interpolation:
     *   K(U, n) ≈ 1 / [1 + U/(π t sin(π n/2))]
     */
    assert(t > 1e-12);

    if (filling >= 1.0) return 0.5; /* Half-filled: K → 1/2 for any U>0 */

    double k_F = filling * M_PI / 2.0;
    double v_F = 2.0 * t * sin(k_F);
    if (v_F < 1e-12) return 0.5;

    double K = 1.0 / sqrt(1.0 + U / (M_PI * v_F));
    return K;
}

double correlation_luttinger_dos_exponent(double K)
{
    /* Tunneling DOS exponent α in a Luttinger liquid:
     *
     * ρ(ω) ∝ |ω|^α  where α = (K + 1/K - 2)/4
     *
     * K=1 (free fermions): α = 0 (constant DOS)
     * K=1/2 (half-filled repulsive): α = 1/8 (weak suppression)
     * K→0 (strong repulsion): α → ∞ (hard gap)
     *
     * STM: dI/dV ∝ V^α at low bias.
     */
    assert(K > 0.0);
    return (K + 1.0/K - 2.0) / 4.0;
}

int correlation_luttinger_nk(
    double K, double *k, int nk_pts,
    double *nk_data)
{
    /* Momentum distribution in a Luttinger liquid:
     *
     * n(k) ≈ 1/2 - C |k - k_F|^α sgn(k - k_F)
     *
     * No jump at k_F (unlike Fermi liquid).
     * The power-law replaces the Fermi step:
     *   Δn = n(k_F^-) - n(k_F^+) = 0  (Luttinger liquid)
     *   Δn = Z                          (Fermi liquid)
     */
    assert(k && nk_data && nk_pts > 0);

    double alpha = correlation_luttinger_dos_exponent(K);
    double k_F = M_PI / 2.0; /* half-filling for 1D */

    for (int i = 0; i < nk_pts; i++) {
        double dk = k[i] - k_F;
        if (fabs(dk) < 1e-10) {
            nk_data[i] = 0.5;
        } else {
            nk_data[i] = 0.5 - 0.3 * pow(fabs(dk), alpha) * ((dk > 0) ? 1.0 : -1.0);
        }
    }

    return 0;
}

/* ─────────────────────────────────────────────
 * L6: Heavy Fermion Systems
 * ───────────────────────────────────────────── */

double correlation_kondo_temperature(double U, double Gamma, double half_bandwidth)
{
    /* Kondo temperature from the Anderson impurity model.
     *
     * Haldane's scaling formula:
     *   T_K ≈ (D U/2)^{1/2} exp(-πU/(8Γ) + πΓ/(2U))
     *
     * where Γ = π V² ρ(0) is the hybridization width.
     *
     * For U ≫ Γ (Kondo regime):
     *   T_K ≈ D exp(-πU/(8Γ))
     *
     * For Ce-based heavy fermions: T_K ~ 1-100 K
     * For U-based: T_K ~ 50-200 K
     */
    assert(half_bandwidth > 0.0 && Gamma > 1e-15);

    double D = half_bandwidth;
    double exponent = -M_PI * U / (8.0 * Gamma) + M_PI * Gamma / (2.0 * U);
    double prefactor = sqrt(D * U / 2.0);

    return prefactor * exp(exponent);
}

double correlation_kadowaki_woods_ratio(double A_coefficient, double gamma)
{
    /* Kadowaki-Woods ratio: A/γ²
     *
     * Universal value: A/γ² ≈ 10⁻⁵ μΩ cm mol² K²/mJ²
     *
     * In natural units (a₀ = 1, k_B = 1):
     *   A/γ² ≈ (81ħ)/(4π² e² k_B²) × (a³/N_A) ≈ constant
     *
     * This universality reflects the Fermi liquid nature of
     * heavy fermion compounds at low T.
     *
     * Reference: Kadowaki & Woods, Solid State Commun. 58, 507 (1986)
     */
    if (fabs(gamma) < 1e-20) return 0.0;
    return A_coefficient / (gamma * gamma);
}

double correlation_wilson_ratio(double chi_spin, double gamma)
{
    /* Wilson ratio:
     *
     * R_W = (π² k_B²/3μ_B²) × (χ/γ)
     *     = (χ/χ₀) / (m_star/m)
     *     = 1 / (1 + F₀^a)
     *
     * R_W = 1: free electron gas (F₀^a = 0)
     * R_W = 2: enhanced spin fluctuations (F₀^a ≈ -0.5)
     * R_W ≫ 1: near ferromagnetic instability (F₀^a → -1)
     */
    if (fabs(gamma) < 1e-20) return 1.0;

    /* In natural units: k_B = μ_B = 1, the prefactor is π²/3 */
    double chi_free = (M_PI * M_PI / 3.0) * gamma;
    return chi_spin / chi_free;
}

double correlation_coherence_temperature(
    double T_K, double carrier_density, double mass_enhancement)
{
    /* Coherence temperature for the Kondo lattice.
     *
     * T_coh separates the incoherent Kondo scattering regime
     * (T_coh < T < T_K) from the coherent heavy Fermi liquid
     * regime (T < T_coh).
     *
     * In the large-N approximation:
     *   T_coh ≈ T_K / (2N)  where N is the spin degeneracy
     *
     * Empirically: T_coh ∝ T_K × (T_K/D)^{1/(N-1)}
     *
     * For CeCoIn₅: T_K ~ 30 K, T_coh ~ 5 K, m_star/m ~ 50
     */
    assert(T_K > 0.0);

    double n = carrier_density;
    if (n < 1e-10) n = 1.0;

    /* Simple estimate: T_coh ≈ T_K / m* proportional to
     * the lattice coherence scale */
    double m_star = mass_enhancement;
    if (m_star < 1.0) m_star = 1.0;

    return T_K / m_star;
}

/* ─────────────────────────────────────────────
 * L7: Charge & Spin Density Waves
 * ───────────────────────────────────────────── */

int correlation_cdw_susceptibility(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double Q, double U,
    double complex *chi_CDW)
{
    /* CDW susceptibility in RPA:
     *
     * χ_CDW(Q, ω) = χ₀(Q, ω) / [1 - U χ₀(Q, ω)]
     *
     * Instability when 1 - U χ₀(Q, 0) = 0.
     *
     * For the 1D chain with nesting: χ₀(2k_F, 0) ~ ln(W/T) → ∞
     *   → instability at T_P > 0 for any U > 0 (Peierls).
     *
     * For the 2D square at half-filling: nesting at Q=(π,π)
     *   → χ₀ diverges as ln² → instability for infinitesimal U.
     */
    assert(k_dispersion && omega && chi_CDW);
    double T = 0.01, mu = 0.0, eta = 0.01;

    for (int io = 0; io < n_omega; io++) {
        double complex chi0 = 0.0 + 0.0 * I;
        correlation_lindhard_function(
            k_dispersion, n_k, &omega[io], 1, Q, T, mu, eta, &chi0);

        chi_CDW[io] = chi0 / (1.0 - U * chi0);
    }

    return 0;
}

int correlation_sdw_susceptibility(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double Q, double U,
    double complex *chi_SDW)
{
    /* SDW susceptibility in RPA:
     *
     * χ_SDW(Q, ω) = χ₀(Q, ω) / [1 + U χ₀(Q, ω)]
     *
     * Note the sign difference from CDW: the spin channel
     * has +U (repulsive interaction enhances SDW for U>0).
     *
     * Stoner criterion for magnetism: 1 + U χ₀(Q, 0) = 0
     * → instability when U χ₀(Q, 0) = -1.
     *
     * For the 2D Hubbard model at half-filling:
     * SDW at Q=(π,π) → AFM order, stable for any U>0.
     */
    assert(k_dispersion && omega && chi_SDW);
    double T = 0.01, mu = 0.0, eta = 0.01;

    for (int io = 0; io < n_omega; io++) {
        double complex chi0 = 0.0 + 0.0 * I;
        correlation_lindhard_function(
            k_dispersion, n_k, &omega[io], 1, Q, T, mu, eta, &chi0);

        chi_SDW[io] = chi0 / (1.0 + U * chi0);
    }

    return 0;
}

int correlation_lindhard_function(
    double *k_dispersion, int n_k,
    double *omega, int n_omega,
    double q, double T, double mu, double eta,
    double complex *chi0)
{
    /* Lindhard function (bare polarization bubble):
     *
     * χ₀(q, ω) = (1/N) Σ_k (f(ξ_k) - f(ξ_{k+q})) / (ω + iη + ξ_k - ξ_{k+q})
     *
     * where ξ_k = ε_k - μ.
     *
     * Properties:
     *   - In 1D at q=2k_F: χ₀ diverges as ln(W/T) (Peierls instability)
     *   - In 2D with nesting: χ₀ ~ ln²(W/max(T,ω))
     *   - In 3D: χ₀ finite (no perfect nesting in generic 3D)
     *
     * At ω=0 and T=0:
     *   Re χ₀(q,0) = P ∫ dk (f(ξ_k) - f(ξ_{k+q})) / (ξ_k - ξ_{k+q})
     *   Im χ₀(q,ω) = -π ∫ dk (f(ξ_k)-f(ξ_{k+q})) δ(ω+ξ_k-ξ_{k+q})
     */
    assert(k_dispersion && omega && chi0);
    assert(n_k > 1);

    for (int io = 0; io < n_omega; io++) {
        double w = omega[io];
        double complex sum = 0.0 + 0.0 * I;

        for (int ik = 0; ik < n_k; ik++) {
            double k = -M_PI + 2.0 * M_PI * ik / n_k;
            double kq = k + q;

            /* Wrap k+q back into [-π, π] */
            while (kq > M_PI) kq -= 2.0 * M_PI;
            while (kq < -M_PI) kq += 2.0 * M_PI;

            /* Get dispersions by interpolation */
            double ek = k_dispersion[ik];

            /* Find index for k+q */
            int ikq = (int)((kq + M_PI) / (2.0 * M_PI) * n_k);
            if (ikq < 0) ikq = 0;
            if (ikq >= n_k) ikq = n_k - 1;
            double ekq = k_dispersion[ikq];

            /* Fermi-Dirac at T */
            double xk = (ek - mu) / (T + 1e-15);
            double xkq = (ekq - mu) / (T + 1e-15);

            /* Avoid overflow in exp */
            double fk, fkq;
            if (xk > 50.0) fk = 0.0;
            else if (xk < -50.0) fk = 1.0;
            else fk = 1.0 / (1.0 + exp(xk));

            if (xkq > 50.0) fkq = 0.0;
            else if (xkq < -50.0) fkq = 1.0;
            else fkq = 1.0 / (1.0 + exp(xkq));

            double num = fk - fkq;
            double denom = w + I * eta + ek - ekq;

            if (fabs(num) > 1e-15 && fabs(creal(denom)) + fabs(cimag(denom)) > 1e-15) {
                sum += num / denom;
            }
        }

        chi0[io] = sum / n_k;
    }

    return 0;
}

double correlation_nesting_quality(double *k_dispersion, int n_k, double Q)
{
    /* Quantify the nesting quality: how well ε_k ≈ -ε_{k+Q}.
     *
     * Perfect nesting (1D at 2k_F, 2D square at half-filling):
     *   ε_{k+Q} = -ε_k for all k → nesting_quality = 1.0
     *
     * The nesting quality determines the strength of density wave
     * instabilities and the effectiveness of Fermi surface "hot spots".
     */
    assert(k_dispersion && n_k > 0);

    double sum = 0.0, sum_abs = 0.0;

    for (int ik = 0; ik < n_k; ik++) {
        double k = -M_PI + 2.0 * M_PI * ik / n_k;
        double kq = k + Q;
        while (kq > M_PI) kq -= 2.0 * M_PI;
        while (kq < -M_PI) kq += 2.0 * M_PI;

        double ek = k_dispersion[ik];
        int ikq = (int)((kq + M_PI)/(2.0*M_PI)*n_k);
        if (ikq < 0) ikq = 0;
        if (ikq >= n_k) ikq = n_k - 1;
        double ekq = k_dispersion[ikq];

        sum += fabs(ek + ekq);
        sum_abs += fabs(ek) + fabs(ekq);
    }

    /* nesting_quality = 1 → perfect nesting, 0 → no nesting */
    if (sum_abs < 1e-15) return 1.0;
    return 1.0 - sum / sum_abs;
}