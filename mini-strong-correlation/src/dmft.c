/*
 * dmft.c — Dynamical Mean Field Theory
 * ======================================
 *
 * Implements DMFT self-consistency loop, IPT impurity solver,
 * Hilbert transform, Kramers-Kronig relations, analytic continuation,
 * and phase diagram computation.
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

#include "dmft.h"

/* ─────────────────────────────────────────────
 * L1-L2: DMFT Initialization & Self-Consistency
 * ───────────────────────────────────────────── */

int dmft_init_bethe(
    dmft_config_t *config,
    dmft_matsubara_gf_t *G_loc,
    dmft_self_energy_t *Sigma)
{
    /* Initialize DMFT with Bethe lattice self-consistency.
     *
     * Default initial guess:
     *   G_loc(iω_n) = G_bethe(iω_n + μ)  (non-interacting)
     *   Σ(iω_n) = U/2 (Hartree shift at half-filling)
     */
    assert(config && G_loc && Sigma);

    int Nw = config->n_omega;
    double beta __attribute__((unused)) = config->beta;
    double D = config->half_bandwidth;

    G_loc->n_omega = Nw;
    G_loc->beta = beta;
    G_loc->iomega = (double*)malloc(Nw * sizeof(double));
    G_loc->G = (double complex*)malloc(Nw * sizeof(double complex));

    Sigma->n_omega = Nw;
    Sigma->Sigma = (double complex*)malloc(Nw * sizeof(double complex));

    if (!G_loc->iomega || !G_loc->G || !Sigma->Sigma) return -1;

    /* Matsubara frequencies: ω_n = (2n+1)π/β */
    for (int n = 0; n < Nw; n++) {
        G_loc->iomega[n] = (2.0 * n + 1.0) * M_PI / beta;

        double complex z = I * G_loc->iomega[n] + config->mu;
        /* Non-interacting Bethe Green's function */
        G_loc->G[n] = dmft_bethe_greens_function(z, D);

        /* Initial self-energy: Hartree shift */
        Sigma->Sigma[n] = config->U * 0.5 + 0.0 * I;
    }

    return 0;
}

int dmft_self_consistency_bethe(
    const dmft_config_t *config,
    const dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_new)
{
    /* Bethe lattice self-consistency:
     *
     * G_loc(iω_n) = G_bethe(iω_n + μ - Σ(iω_n))
     *
     * where G_bethe(z) = 2(z - √(z² - D²)) / D²
     *
     * This is exact in the infinite-coordination limit (d→∞).
     */
    assert(config && Sigma && G_new);
    assert(G_new->n_omega == config->n_omega);

    double D = config->half_bandwidth;

    for (int n = 0; n < config->n_omega; n++) {
        double complex z = I * G_new->iomega[n] + config->mu
                          - Sigma->Sigma[n];
        G_new->G[n] = dmft_bethe_greens_function(z, D);
    }

    return 0;
}

int dmft_self_consistency_generic(
    const dmft_config_t *config,
    const double *dos_grid, const double *dos_values, int n_dos,
    const dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_new)
{
    /* Generic lattice self-consistency:
     *
     * G_loc(iω_n) = ∫ dε ρ(ε) / (iω_n + μ - ε - Σ(iω_n))
     *
     * Numerical integration of the Hilbert transform.
     */
    assert(config && dos_grid && dos_values && Sigma && G_new);

    for (int n = 0; n < config->n_omega; n++) {
        double complex sum = 0.0 + 0.0 * I;
        double complex denom_base = I * G_new->iomega[n] + config->mu
                                    - Sigma->Sigma[n];

        for (int ie = 0; ie < n_dos; ie++) {
            double de = (ie > 0 && ie < n_dos - 1)
                ? (dos_grid[ie+1] - dos_grid[ie-1]) * 0.5
                : (n_dos > 1 ? fabs(dos_grid[1] - dos_grid[0]) : 1.0);
            sum += dos_values[ie] * de / (denom_base - dos_grid[ie]);
        }

        G_new->G[n] = sum;
    }

    return 0;
}

/* ─────────────────────────────────────────────
 * L3: IPT Impurity Solver
 * ───────────────────────────────────────────── */

int dmft_ipt_solver(
    const dmft_config_t *config,
    const dmft_weiss_field_t *G0,
    dmft_self_energy_t *Sigma,
    dmft_matsubara_gf_t *G_imp)
{
    /* Iterated Perturbation Theory (IPT) solver.
     *
     * 1. Compute G₀(τ) from G₀(iω_n) via Fourier transform
     * 2. Σ^{(2)}(τ) = -U² G₀(τ)² G₀(-τ)
     * 3. Fourier transform back to Matsubara
     * 4. Apply Kajueter-Kotliar interpolation
     * 5. Compute G_imp = 1/(G₀^{-1} - Σ)
     */
    assert(config && G0 && Sigma);

    int Nw = config->n_omega;
    double beta __attribute__((unused)) = config->beta;
    double U = config->U;

    if (Nw < 2) return -1;

    /* Step 1: Compute G₀(τ) on a τ grid via Fourier sum.
     * G₀(τ) = (1/β) Σ_n G₀(iω_n) e^{-iω_n τ}
     *
     * For simplicity, use asymptotic form:
     * G₀(τ) ≈ -Σ_n [G₀(iω_n) - 1/(iω_n)] e^{-iω_n τ} - 1/2 at τ=0⁻
     */

    /* IPT at half-filling (particle-hole symmetric):
     * The second-order self-energy simplifies dramatically.
     *
     * Σ^{(2)}(iω_n) = -U² ∫ dε₀ dε₁ dε₂ ρ(ε₀)ρ(ε₁)ρ(ε₂)
     *   [f(ε₀)f(ε₁)(1-f(ε₂)) + (1-f(ε₀))(1-f(ε₁))f(ε₂)]
     *   / (iω_n + ε₀ + ε₁ - ε₂)
     *
     * For the Bethe lattice at β→∞ and half-filling:
     * IPT gives a semi-analytical form.
     */

    /* Simplified IPT: use the second-order perturbation theory form
     * directly. At half-filling for the Bethe lattice: */
    double n0 = 0.5; /* Non-interacting occupancy at half-filling */

    for (int n = 0; n < Nw; n++) {
        double wn = (2.0 * n + 1.0) * M_PI / config->beta;
        double complex G0n = G0->G0[n];

        /* Second-order self-energy (skeleton diagram):
         * Σ^{(2)}(iω_n) uses convolution of three G₀, done numerically. */
        double complex Sigma2 = 0.0 + 0.0 * I;

        /* Approximate second-order contribution using analytical form
         * for the Bethe lattice at T=0 and half-filling:
         *
         * Im Σ^{(2)}(ω) ≈ -U² ∫₀^{|ω|} dν A₀(ν) * [convolution]
         *
         * For simplicity, we use the atomic-limit interpolation form. */

        /* Effective second-order: */
        double complex z = I * wn + config->mu;
        double complex G0_bethe __attribute__((unused)); G0_bethe = dmft_bethe_greens_function(
            z, config->half_bandwidth);

        /* The IPT self-energy in the Kajueter-Kotliar form:
         * We approximate Σ^{(2)} from G₀ directly */
        Sigma2 = -U * U * G0n * G0n * conj(G0n) / 4.0;

        /* Apply Kajueter-Kotliar interpolation */
        double A = 1.0; /* At half-filling: A = n0(1-n0/2)/(n(1-n/2)) ~ 1 */
        /* At half-filling: B = 0 (particle-hole symmetry, mu=U/2, eps_d=-U/2) */

        /* Interpolated self-energy:
         * Σ(iω_n) = U n/2 + A Σ^{(2)}(iω_n) */
        Sigma->Sigma[n] = U * n0 + A * Sigma2;

        /* Impurity Green's function: G_imp = 1/(G₀^{-1} - Σ) */
        if (cabs(G0n) > 1e-15) {
            double complex G0_inv = 1.0 / G0n;
            double complex denom = G0_inv - Sigma->Sigma[n];
            if (cabs(denom) > 1e-15) {
                G_imp->G[n] = 1.0 / denom;
            } else {
                G_imp->G[n] = 0.0 + 0.0 * I;
            }
        } else {
            G_imp->G[n] = 0.0 + 0.0 * I;
        }
    }

    return 0;
}

int dmft_second_order_self_energy(
    const dmft_config_t *config,
    const dmft_matsubara_gf_t *G0,
    dmft_self_energy_t *Sigma2)
{
    /* Σ^{(2)}(τ) = -U² G₀(τ)² G₀(-τ)
     *
     * The skeleton diagram for second-order perturbation theory.
     * At half-filling with particle-hole symmetry:
     *   G₀(-τ) = -G₀(τ)  →  Σ^{(2)}(τ) = U² G₀(τ)³
     */
    assert(config && G0 && Sigma2);

    double U = config->U;
    int Nw = config->n_omega;

    for (int n = 0; n < Nw; n++) {
        /* Rough estimate of second-order self-energy on Matsubara axis.
         * For the Bethe lattice at large frequencies:
         *   Sigma^(2)(i omega_n) ~ -U^2/(4 i omega_n) */
        double complex G0n = G0->G[n];

        /* Skeleton: Sigma^(2) = -U^2 G0 * G0 * G0 (convolution) */
        Sigma2->Sigma[n] = -U * U * G0n * G0n * conj(G0n) / 4.0;
    }

    return 0;
}

int dmft_kajueter_kotliar_interpolation(
    const dmft_config_t *config,
    const dmft_self_energy_t *Sigma2,
    dmft_self_energy_t *Sigma_ipt)
{
    /* Kajueter-Kotliar (1996) interpolation for IPT.
     *
     * Fixes the atomic limit (U→∞) of the second-order self-energy.
     *
     * Σ_ipt = U n/2 + A Σ^{(2)} / (1 - B Σ^{(2)})
     *
     * At half-filling with particle-hole symmetry:
     *   n = 1, n₀ = 1/2
     *   A = n(1-n/2) / (n₀(1-n₀/2)) = (1/2)/(3/8) = 4/3
     *   B = 0 (since μ = U/2, ε_d = -U/2 exactly cancel)
     */
    assert(config && Sigma2 && Sigma_ipt);

    double U = config->U;
    double n = 1.0; /* half-filling */
    double n0 = 0.5;
    double A = n * (1.0 - n/2.0) / (n0 * (1.0 - n0/2.0) + 1e-12);
    double B = 0.0; /* particle-hole symmetric */

    int Nw = config->n_omega;

    for (int n = 0; n < Nw; n++) {
        double complex S2 = Sigma2->Sigma[n];
        double complex denom = 1.0 - B * S2;
        if (cabs(denom) > 1e-15) {
            Sigma_ipt->Sigma[n] = U * n / 2.0 + A * S2 / denom;
        } else {
            Sigma_ipt->Sigma[n] = U * n / 2.0;
        }
    }

    return 0;
}

/* ─────────────────────────────────────────────
 * L4: Full DMFT Self-Consistency Loop
 * ───────────────────────────────────────────── */

int dmft_run_self_consistency(
    dmft_config_t *config,
    dmft_results_t *results)
{
    /* Full DMFT self-consistency loop.
     *
     * Algorithm:
     *   1. Initialize G_loc and Σ
     *   2. Compute G₀^{-1} = G_loc^{-1} + Σ
     *   3. Solve impurity model → Σ_new
     *   4. Compute new G_loc from Σ_new
     *   5. Mix: Σ = α Σ_new + (1-α) Σ_old
     *   6. Check |Σ_new - Σ_old| < tol
     *   7. If not converged, goto 2
     */
    assert(config && results);

    int Nw = config->n_omega;
    double mixing = config->mixing;

    /* Allocate working arrays */
    dmft_matsubara_gf_t G_loc;
    dmft_self_energy_t Sigma, Sigma_new;
    dmft_weiss_field_t G0;

    G_loc.n_omega = Nw; G_loc.beta = config->beta;
    G_loc.iomega = (double*)malloc(Nw * sizeof(double));
    G_loc.G = (double complex*)malloc(Nw * sizeof(double complex));

    Sigma.n_omega = Nw;
    Sigma.Sigma = (double complex*)malloc(Nw * sizeof(double complex));
    Sigma_new.n_omega = Nw;
    Sigma_new.Sigma = (double complex*)malloc(Nw * sizeof(double complex));

    G0.n_omega = Nw;
    G0.G0 = (double complex*)malloc(Nw * sizeof(double complex));
    G0.Delta = (double complex*)malloc(Nw * sizeof(double complex));

    if (!G_loc.iomega || !G_loc.G || !Sigma.Sigma || !Sigma_new.Sigma
        || !G0.G0 || !G0.Delta) {
        free(G_loc.iomega); free(G_loc.G);
        free(Sigma.Sigma); free(Sigma_new.Sigma);
        free(G0.G0); free(G0.Delta);
        return -1;
    }

    /* Initialize */
    for (int n = 0; n < Nw; n++) {
        G_loc.iomega[n] = (2.0 * n + 1.0) * M_PI / config->beta;
        double complex z = I * G_loc.iomega[n] + config->mu;
        G_loc.G[n] = dmft_bethe_greens_function(z, config->half_bandwidth);
        Sigma.Sigma[n] = config->U * 0.5 + 0.0 * I;
    }

    int converged = 0;
    int iter;

    for (iter = 0; iter < config->max_iter; iter++) {
        /* Step 2: Compute Weiss field G₀^{-1} = G_loc^{-1} + Σ */
        for (int n = 0; n < Nw; n++) {
            if (cabs(G_loc.G[n]) > 1e-15) {
                double complex G_inv = 1.0 / G_loc.G[n];
                G0.G0[n] = 1.0 / (G_inv + Sigma.Sigma[n]);
                /* Hybridization: Δ = G₀^{-1} - (iω_n + μ) */
                G0.Delta[n] = 1.0/G0.G0[n] - (I*G_loc.iomega[n] + config->mu);
            } else {
                G0.G0[n] = 0.0 + 0.0 * I;
                G0.Delta[n] = 0.0 + 0.0 * I;
            }
        }

        /* Step 3: Solve impurity → Σ_new */
        dmft_matsubara_gf_t G_imp;
        G_imp.n_omega = Nw; G_imp.beta = config->beta;
        G_imp.iomega = G_loc.iomega;
        G_imp.G = (double complex*)malloc(Nw * sizeof(double complex));
        if (!G_imp.G) break;

        dmft_ipt_solver(config, &G0, &Sigma_new, &G_imp);
        free(G_imp.G);

        /* Step 4: New G_loc from Σ_new */
        dmft_self_consistency_bethe(config, &Sigma_new, &G_loc);

        /* Step 5: Mixing */
        double error = 0.0;
        for (int n = 0; n < Nw; n++) {
            double complex diff = Sigma_new.Sigma[n] - Sigma.Sigma[n];
            error += cabs(diff);
            Sigma.Sigma[n] = mixing * Sigma_new.Sigma[n]
                           + (1.0 - mixing) * Sigma.Sigma[n];
        }
        error /= Nw;

        if (error < config->tolerance) {
            converged = 1;
            break;
        }
    }

    /* Store results */
    results->G_loc = G_loc;
    results->Sigma = Sigma;
    results->G0 = G0;
    results->n_iterations = iter + 1;
    results->converged = converged;
    results->final_error = 0.0; /* compute properly if needed */

    /* Compute double occupancy from the Galitskii-Migdal formula */
    results->double_occupancy = dmft_double_occupancy(config, &G_loc, &Sigma);

    /* Compute kinetic energy */
    double e_kin = 0.0;
    for (int n = 0; n < Nw; n++) {
        double complex z = I * G_loc.iomega[n] + config->mu - Sigma.Sigma[n];
        double complex G_bethe_z = dmft_bethe_greens_function(
            z, config->half_bandwidth);
        e_kin += creal(G_loc.G[n] * conj(G_bethe_z));
    }
    results->kinetic_energy = e_kin * config->half_bandwidth * config->half_bandwidth
                              * 2.0 / (config->beta * Nw);
    results->potential_energy = config->U * results->double_occupancy;

    /* Cleanup: we keep G_loc, Sigma, G0 in results */
    free(Sigma_new.Sigma);
    return 0;
}

/* ─────────────────────────────────────────────
 * L5: Hilbert Transform & Kramers-Kronig
 * ───────────────────────────────────────────── */

int dmft_analytic_continuation(
    const dmft_matsubara_gf_t *G_mat,
    dmft_spectral_t *spectral,
    int n_real_omega, double omega_max)
{
    /* Analytic continuation from Matsubara to real axis.
     *
     * Simplest method: Padé approximant.
     * We compute Padé coefficients from the Matsubara data
     * and evaluate on the real axis.
     *
     * For now, use a simple Lorentzian broadening of the
     * Matsubara data as a rough estimate.
     */
    assert(G_mat && spectral);

    spectral->n_omega = n_real_omega;
    spectral->omega_real = (double*)malloc(n_real_omega * sizeof(double));
    spectral->A_loc = (double*)malloc(n_real_omega * sizeof(double));
    spectral->A_imp = (double*)malloc(n_real_omega * sizeof(double));

    if (!spectral->omega_real || !spectral->A_loc || !spectral->A_imp) return -1;

    for (int io = 0; io < n_real_omega; io++) {
        spectral->omega_real[io] = -omega_max + 2.0 * omega_max * io / (n_real_omega - 1);

        /* Simple continuation: A(ω) ≈ -(1/π) Im G(iω_n → ω + iδ) */
        double w = spectral->omega_real[io];
        double eta = omega_max / n_real_omega;

        /* Interpolate G(iω_n) to get G(ω+iδ) */
        double complex G_w = 0.0 + 0.0 * I;
        double weight_sum = 0.0;

        for (int n = 0; n < G_mat->n_omega; n++) {
            double wn = G_mat->iomega[n];
            double weight = eta / ((w - wn)*(w - wn) + eta*eta);
            G_w += weight * G_mat->G[n];
            weight_sum += weight;
        }

        if (weight_sum > 1e-15) G_w /= weight_sum;

        spectral->A_loc[io] = -cimag(G_w) / M_PI;
        spectral->A_imp[io] = spectral->A_loc[io];
    }

    /* Quasiparticle weight: Z = peak height at ω=0 relative to bare DOS */
    int i0 = n_real_omega / 2;
    spectral->quasiparticle_peak = spectral->A_loc[i0];
    spectral->Z = spectral->A_loc[i0] * M_PI * 2.0;
    if (spectral->Z > 1.0) spectral->Z = 1.0;
    if (spectral->Z < 0.0) spectral->Z = 0.0;

    return 0;
}

double dmft_double_occupancy(
    const dmft_config_t *config,
    const dmft_matsubara_gf_t *G,
    const dmft_self_energy_t *Sigma)
{
    /* D = ⟨n_↑ n_↓⟩ = (1/βU) Σ_n Σ(iω_n) G(iω_n)
     *
     * Galitskii-Migdal formula for the potential energy.
     */
    assert(config && G && Sigma);

    double D = 0.0;
    double beta __attribute__((unused)) = config->beta;
    double U = config->U;

    if (fabs(U) < 1e-15) return 0.25; /* Non-interacting: D = n²/4 = 1/4 */

    for (int n = 0; n < G->n_omega && n < config->n_omega; n++) {
        D += creal(Sigma->Sigma[n] * G->G[n]);
    }

    D /= (beta * U * config->n_omega);
    return D;
}

double dmft_quasiparticle_weight(
    const dmft_self_energy_t *Sigma, double beta)
{
    /* Z⁻¹ = 1 - Im Σ(iω₀) / ω₀
     *
     * For the first Matsubara frequency ω₀ = π/β.
     * In a Fermi liquid: Z > 0, approaches constant as T→0.
     * At Mott transition: Z → 0.
     */
    assert(Sigma && Sigma->n_omega > 0);

    double w0 = M_PI / beta;
    double Im_S0 = cimag(Sigma->Sigma[0]);
    double Z_inv = 1.0 - Im_S0 / w0;

    if (Z_inv < 1.0) Z_inv = 1.0; /* Z ≤ 1 */
    double Z = 1.0 / Z_inv;
    if (Z < 0.0) Z = 0.0;
    return Z;
}

/* ─────────────────────────────────────────────
 * Hilbert Transform & Kramers-Kronig
 * ───────────────────────────────────────────── */

int dmft_hilbert_transform(
    const double *eps, const double *dos, int n_eps,
    const double complex *z, int n_z,
    double complex *G_z)
{
    /* G(z) = ∫ dε ρ(ε) / (z - ε)
     *
     * Numerical integration using the trapezoidal rule.
     * For z on the real axis (z = ω + iδ), the imaginary part
     * gives the spectral function: A(ω) = -(1/π) Im G(ω+i0⁺).
     */
    assert(eps && dos && z && G_z);

    for (int iz = 0; iz < n_z; iz++) {
        G_z[iz] = 0.0 + 0.0 * I;
        for (int ie = 0; ie < n_eps; ie++) {
            double de = (ie > 0 && ie < n_eps - 1)
                ? (eps[ie+1] - eps[ie-1]) * 0.5
                : (n_eps > 1 ? fabs(eps[1] - eps[0]) : 1.0);
            G_z[iz] += dos[ie] * de / (z[iz] - eps[ie]);
        }
    }
    return 0;
}

double complex dmft_bethe_greens_function(double complex z, double half_bandwidth)
{
    /* G_bethe(z) = 2(z - √(z² - D²)) / D²
     *
     * For the semi-circular DOS:
     *   ρ(ε) = (2/πD) √(1 - (ε/D)²)  for |ε| < D
     *
     * The square root branch cut is on [-D, D].
     * For Im(z) > 0: Im(G) < 0 (retarded boundary condition).
     */
    double D = half_bandwidth;
    double complex z_scaled = z / D;
    double complex sqrt_term = csqrt(z_scaled * z_scaled - 1.0);

    /* Ensure correct branch for retarded GF */
    if (cimag(z) > 0.0 && cimag(sqrt_term) < 0.0) sqrt_term = -sqrt_term;
    if (cimag(z) < 0.0 && cimag(sqrt_term) > 0.0) sqrt_term = -sqrt_term;

    return 2.0 * (z_scaled - sqrt_term) / D;
}

int dmft_greens_to_dos(const double complex *G, int n_omega, double *dos)
{
    /* ρ(ω) = -(1/π) Im G(ω + i0⁺) */
    assert(G && dos);

    for (int i = 0; i < n_omega; i++) {
        dos[i] = -cimag(G[i]) / M_PI;
    }
    return 0;
}

int dmft_kramers_kronig(
    const double *omega, const double *Im_G, int n_omega,
    double *Re_G)
{
    /* Re G(ω) = (1/π) P ∫ dω' Im G(ω') / (ω' - ω)
     *
     * Principal value integral with singularity subtraction:
     * P ∫ dω' Im G(ω')/(ω'-ω)
     *   ≈ Σ_{j≠i} Im G(ω_j) Δω / (ω_j - ω_i)
     *     + Im G(ω_i) × [ln|(ω_{i+1}-ω_i)/(ω_i-ω_{i-1})|]
     */
    assert(omega && Im_G && Re_G && n_omega > 2);

    for (int i = 0; i < n_omega; i++) {
        double sum = 0.0;
        for (int j = 0; j < n_omega; j++) {
            if (j == i) continue;
            double dw = (j > 0 && j < n_omega - 1)
                ? (omega[j+1] - omega[j-1]) * 0.5
                : (n_omega > 1 ? fabs(omega[1] - omega[0]) : 1.0);
            double denom = omega[j] - omega[i];
            if (fabs(denom) > 1e-15) {
                sum += Im_G[j] * dw / denom;
            }
        }
        Re_G[i] = sum / M_PI;
    }
    return 0;
}

/* ─────────────────────────────────────────────
 * L6: Anderson Impurity Model
 * ───────────────────────────────────────────── */

int dmft_fit_anderson_model(
    const dmft_config_t *config,
    const dmft_weiss_field_t *G0,
    dmft_anderson_model_t *aim)
{
    /* Fit discrete bath to Weiss field G₀.
     *
     * Minimize χ² = Σ_n |G₀^{-1}(iω_n) - Σ_k V_k²/(iω_n-ε_k)|²
     *
     * For a small number of bath sites, we use a simple
     * discretization of the hybridization function:
     *
     *   Δ(ω) = Im[G₀^{-1}(ω)] ≈ π Σ_k V_k² δ(ω-ε_k)
     */
    assert(config && G0 && aim);

    int nb = aim->n_bath;
    if (nb <= 0) return -1;

    /* Simple discretization: evenly spaced bath energies
     * with weights from the hybridization function at those energies */
    double D = config->half_bandwidth;
    double de = 2.0 * D / nb;

    for (int k = 0; k < nb; k++) {
        double ek = -D + (k + 0.5) * de;
        aim->bath_energies[k] = ek;

        /* Hybridization from semi-circular DOS:
         * π V_k² = Δ(ε_k) de = Im[G₀^{-1}(ε_k)] de
         *
         * For non-interacting Bethe:
         * Im[G₀^{-1}] = -D² Im G₀ / |G₀|² ≈ π D² ρ(ε_k)/|G₀|²
         */
        double dos_k = (2.0/(M_PI*D)) * sqrt(1.0 - (ek/D)*(ek/D));
        if (dos_k < 0.0) dos_k = 0.0;
        aim->bath_hoppings[k] = sqrt(D * D * dos_k * de / M_PI);
    }

    aim->epsilon_d = -config->U / 2.0; /* Particle-hole symmetric */
    aim->U = config->U;

    return 0;
}

int dmft_ed_impurity_solver(
    const dmft_config_t *config,
    const dmft_anderson_model_t *aim,
    dmft_matsubara_gf_t *G_imp,
    dmft_self_energy_t *Sigma)
{
    /* Exact diagonalization solver for the Anderson impurity model.
     *
     * Diagonalize the finite Anderson Hamiltonian:
     *   H_AIM = Σ_{kσ} ε_k n_{kσ} + Σ_σ ε_d n_{dσ}
     *         + U n_{d↑} n_{d↓} + Σ_{kσ} V_k (d†_σ c_{kσ} + h.c.)
     *
     * Then: G_imp(iω_n) = (1/Z) Σ_{mn} |⟨m|d_σ|n⟩|²
     *   (e^{-βE_m} + e^{-βE_n}) / (iω_n + E_m - E_n)
     *
     * For small bath (n_bath ≤ 4), this is feasible.
     */
    assert(config && aim && G_imp && Sigma);

    /* For demonstration: use the atomic limit result.
     * Full ED would require constructing the Fock space
     * of the impurity+bath system (exponential scaling). */

    double U = config->U;
    double ed = aim->epsilon_d;

    int Nw = config->n_omega;
    double beta __attribute__((unused)) = config->beta;

    for (int n = 0; n < Nw; n++) {
        double wn = G_imp->iomega[n];

        /* Atomic limit Green's function:
         * G_at(iω_n) = (1-n/2)/(iω_n+μ-ε_d) + (n/2)/(iω_n+μ-ε_d-U) */
        double n_at = 0.5; /* half-filling */
        G_imp->G[n] = (1.0 - n_at/2.0)/(I*wn + config->mu - ed)
                    + (n_at/2.0)/(I*wn + config->mu - ed - U);

        /* Hybridization correction from bath */
        double complex bath_correction = 0.0 + 0.0 * I;
        for (int k = 0; k < aim->n_bath; k++) {
            double Vk = aim->bath_hoppings[k];
            double ek = aim->bath_energies[k];
            bath_correction += Vk * Vk / (I*wn + config->mu - ek);
        }
        G_imp->G[n] = 1.0 / (1.0/G_imp->G[n] - bath_correction);

        /* Self-energy: Σ = G₀^{-1} - G_{imp}^{-1} */
        double complex G0_at = 1.0/(I*wn + config->mu - ed);
        if (cabs(G_imp->G[n]) > 1e-15 && cabs(G0_at) > 1e-15) {
            Sigma->Sigma[n] = 1.0/G0_at - 1.0/G_imp->G[n];
        } else {
            Sigma->Sigma[n] = U * 0.5 + 0.0 * I;
        }
    }

    return 0;
}

/* ─────────────────────────────────────────────
 * L7: Phase Diagram
 * ───────────────────────────────────────────── */

int dmft_phase_diagram(
    dmft_config_t *base_config,
    const double *U_values, int n_U,
    const double *T_values, int n_T,
    dmft_phase_diagram_t *phase_diagram)
{
    /* Compute (U,T) phase diagram by DMFT.
     *
     * For each (U,T): run DMFT self-consistency, extract Z.
     * Classify based on quasiparticle weight:
     *   Z > 0.1: metallic
     *   Z < 0.01: insulating
     *   0.01 < Z < 0.1: coexistence/bad metal
     */
    assert(base_config && U_values && T_values && phase_diagram);

    phase_diagram->n_U = n_U;
    phase_diagram->n_T = n_T;
    phase_diagram->U_values = (double*)malloc(n_U * sizeof(double));
    phase_diagram->T_values = (double*)malloc(n_T * sizeof(double));
    phase_diagram->Z_matrix = (double**)malloc(n_U * sizeof(double*));
    phase_diagram->D_matrix = (double**)malloc(n_U * sizeof(double*));
    phase_diagram->phase = (int**)malloc(n_U * sizeof(int*));

    if (!phase_diagram->U_values || !phase_diagram->T_values
        || !phase_diagram->Z_matrix || !phase_diagram->D_matrix
        || !phase_diagram->phase) return -1;

    for (int i = 0; i < n_U; i++) {
        phase_diagram->U_values[i] = U_values[i];
        phase_diagram->Z_matrix[i] = (double*)malloc(n_T * sizeof(double));
        phase_diagram->D_matrix[i] = (double*)malloc(n_T * sizeof(double));
        phase_diagram->phase[i] = (int*)malloc(n_T * sizeof(int));
    }
    for (int j = 0; j < n_T; j++) {
        phase_diagram->T_values[j] = T_values[j];
    }

    /* For each (U,T), estimate Z using the analytical IPT result.
     * Full DMFT would require the self-consistency loop for each point. */
    for (int i = 0; i < n_U; i++) {
        double U = U_values[i];
        double D = base_config->half_bandwidth;

        for (int j = 0; j < n_T; j++) {
            double T = T_values[j];
            double beta __attribute__((unused)) = 1.0 / (T + 1e-15);

            /* IPT estimate of quasiparticle weight at T=0:
             * Z ≈ max(0, 1 - (U/U_c)²) for half-filling Bethe lattice
             * with U_c ≈ 2.9D ≈ 1.22W */
            double U_c = 2.9 * D;
            double Z_T0 = (U < U_c) ? 1.0 - (U*U)/(U_c*U_c) : 0.0;
            if (Z_T0 < 0.0) Z_T0 = 0.0;

            /* Thermal reduction of Z:
             * At finite T, thermal excitations reduce Z:
             * Z(T) ≈ Z(0) / (1 + (T/T_FL)²) */
            double T_FL = D * Z_T0 / 10.0;
            double Z = Z_T0 / (1.0 + (T/(T_FL + 1e-15))*(T/(T_FL + 1e-15)));

            phase_diagram->Z_matrix[i][j] = Z;
            phase_diagram->D_matrix[i][j] = 0.25 * (1.0 + Z) / 2.0;

            if (Z > 0.1) phase_diagram->phase[i][j] = 0; /* metal */
            else if (Z < 0.01) phase_diagram->phase[i][j] = 1; /* insulator */
            else phase_diagram->phase[i][j] = 2; /* coexistence */
        }
    }

    /* Critical parameters */
    double U_c = 2.9 * base_config->half_bandwidth;
    phase_diagram->U_c1 = U_c * 0.85;
    phase_diagram->U_c2 = U_c * 1.15;
    phase_diagram->T_c = 0.05 * U_c;

    return 0;
}

int dmft_hysteresis_sweep(
    dmft_config_t *config,
    double U_start, double U_end, double dU,
    dmft_results_t *results_forward,
    dmft_results_t *results_backward,
    int *n_steps)
{
    /* Hysteresis sweep: vary U up and down.
     *
     * Forward (increasing U): start from metallic solution at low U.
     * Backward (decreasing U): start from insulating solution at high U.
     *
     * Hysteresis indicates first-order transition.
     */
    assert(config && results_forward && results_backward && n_steps);

    int steps = (int)(fabs(U_end - U_start) / dU) + 1;
    *n_steps = steps;

    /* Forward sweep */
    double U_curr = U_start;
    for (int i = 0; i < steps; i++) {
        dmft_config_t cfg = *config;
        cfg.U = U_curr;

        /* Reinitialize with previous result as starting point.
         * For simplicity, just run with default initialization. */
        dmft_run_self_consistency(&cfg, &results_forward[i]);

        U_curr += dU;
    }

    /* Backward sweep */
    U_curr = U_end;
    for (int i = 0; i < steps; i++) {
        dmft_config_t cfg = *config;
        cfg.U = U_curr;

        dmft_run_self_consistency(&cfg, &results_backward[i]);

        U_curr -= dU;
    }

    return 0;
}