/**
 * @file green_functions.h
 * @brief Green's functions for quantum many-body theory
 *
 * Reference: G.D. Mahan "Many-Particle Physics" (2000)
 *            A.L. Fetter & J.D. Walecka "Quantum Theory of Many-Particle
 *            Systems" (1971)
 *            MIT 8.511 Theory of Solids I
 *
 * Covers: Retarded, advanced, time-ordered, Matsubara, lesser/greater
 *         Green's functions. Spectral representation and Lehmann
 *         representation. Kramers-Kronig relations.
 *
 * Knowledge Level Map:
 *   L1: Green's function typedefs, spectral function struct
 *   L2: Analytic continuation, quasiparticle concept
 *   L3: Complex analysis (contour integration, Matsubara sums)
 *   L4: Lehmann representation (exact spectral decomposition)
 */

#ifndef GREEN_FUNCTIONS_H
#define GREEN_FUNCTIONS_H

#include <complex.h>
#include <stddef.h>
#include <stdbool.h>

/* L1: Complex frequency grid */
typedef struct {
    double* omega;
    double complex* vals;
    size_t N_omega;
} gf_spectrum_t;

typedef struct {
    double* tau;
    double complex* G;
    size_t N_tau;
    double beta;
} gf_imagtime_t;

typedef struct {
    double* k_points;
    double* omega_grid;
    double* A;
    size_t N_k;
    size_t N_omega;
} spectral_function_t;

typedef struct {
    double complex* a;
    double complex* b;
    int order;
} pade_approx_t;

double complex gf_retarded_bare(double omega, double eps_k, double eta);
double complex gf_advanced_bare(double omega, double eps_k, double eta);
double complex gf_matsubara_bare(int n, double beta, double eps_k, bool fermion);
double complex gf_time_ordered_bare(double omega, double eps_k, double eta, double mu);
double complex gf_lesser_from_spectral(double omega, double spectral_weight,
                                        double beta, double mu);
double complex gf_greater_from_spectral(double omega, double spectral_weight,
                                         double beta, double mu);
double spectral_weight_from_GR(double complex GR);
double complex lehmann_GR_from_spectral(const double* A, const double* omega_grid,
                                         size_t N_omega, double omega, double eta);
double spectral_sum_rule(const double* A, const double* omega_grid, size_t N_omega);
double* dos_from_spectral_function(const spectral_function_t* sf);
double kramers_kronig_real(const double* ImG, const double* omega_grid,
                            size_t N_omega, double omega);
double kramers_kronig_imag(const double* ReG, const double* omega_grid,
                            size_t N_omega, double omega);
double matsubara_fermion(int n, double beta);
double matsubara_boson(int n, double beta);
double matsubara_sum_single_pole(double eps_k, double beta, bool fermion);
double fermi_dirac(double omega, double beta, double mu);
double bose_einstein(double omega, double beta);
int pade_fit(const double* iomega_n, const double complex* G_iomega,
             size_t N, pade_approx_t* pa);
double complex pade_eval(const pade_approx_t* pa, double complex z);
void pade_free(pade_approx_t* pa);
gf_spectrum_t* gf_spectrum_alloc(size_t N_omega);
void gf_spectrum_free(gf_spectrum_t* gf);
gf_imagtime_t* gf_imagtime_alloc(size_t N_tau, double beta);
void gf_imagtime_free(gf_imagtime_t* gf);
spectral_function_t* spectral_function_alloc(size_t N_k, size_t N_omega);
void spectral_function_free(spectral_function_t* sf);

#endif /* GREEN_FUNCTIONS_H */
