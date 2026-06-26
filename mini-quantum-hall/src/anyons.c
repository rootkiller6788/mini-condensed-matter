/**
 * anyons.c -- Anyon Statistics, Braiding and Fusion Rules
 *
 * Reference: Leinaas & Myrheim (NC 1977), Wilczek (PRL 1982),
 *            Arovas, Schrieffer, Wilczek (PRL 1984),
 *            Nayak, Simon, Stern, Freedman, Das Sarma (RMP 2008)
 *            Kitaev (Ann Phys 2006), Preskill (Lecture Notes 2004)
 *
 * L2-L8: Abelian anyon statistics (Laughlin FQHE),
 *        Non-Abelian anyon models (Ising, Fibonacci),
 *        Topological quantum computing primitives
 */

#include "quantum_hall_types.h"
#include "quantum_hall_anyons.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L2: Abelian Anyon Statistics
 * ================================================================ */

double anyon_statistical_phase(double nu) {
    if (nu <= 0.0) return 0.0;
    /* Statistical angle for Laughlin anyons:
     * theta = pi * nu (mod 2*pi)
     *
     * Arovas-Schrieffer-Wilczek (PRL 53, 722, 1984):
     * adiabatic transport of quasiparticle around another
     * gives Berry phase gamma = 2*pi*nu.
     *
     * For nu=1/3: theta = pi/3 (Abelian anyon)
     * For nu=1:   theta = pi   (fermion)
     * For nu=0:   theta = 0    (boson)
     */
    return M_PI * nu;
}

double anyon_exchange_phase(double nu) {
    /* Exchange phase:
     * Exchanging two identical anyons counterclockwise:
     *   Psi(r1,r2) -> e^{i*pi*nu} * Psi(r2,r1)
     *
     * This is half the braiding phase (which is 2*pi*nu).
     */
    return M_PI * nu;
}

double anyon_braid_phase_abelian(double nu, int winding) {
    /* Braiding phase for winding number w:
     * gamma = 2*pi*nu*w
     *
     * w=+1: counterclockwise braid
     * w=-1: clockwise braid
     * w=0:  no braid (particles return to original positions)
     */
    return 2.0 * M_PI * nu * (double)winding;
}

void anyon_init(anyon_type_t type, double nu, anyon_t *result) {
    if (!result) return;
    result->type = type;

    switch (type) {
        case ANYON_BOSON:
            result->statistical_angle = 0.0;
            result->charge = 0.0;
            result->topological_spin = 0.0;
            result->fusion_channel = 1;
            break;
        case ANYON_FERMION:
            result->statistical_angle = M_PI;
            result->charge = QH_E_CHARGE;
            result->topological_spin = 0.5;
            result->fusion_channel = 1;
            break;
        case ANYON_SEMION:
            /* nu = 1/2 anyon (appears in nu=1/2 CF Fermi liquid) */
            result->statistical_angle = M_PI / 2.0;
            result->charge = 0.5 * QH_E_CHARGE;
            result->topological_spin = 0.25;
            result->fusion_channel = 1;
            break;
        case ANYON_LAUGHLIN_1_3:
            /* nu = 1/3 quasiparticle */
            result->statistical_angle = M_PI / 3.0;
            result->charge = QH_E_CHARGE / 3.0;
            result->topological_spin = 1.0 / 6.0;
            result->fusion_channel = 1;
            break;
        case ANYON_MOORE_READ:
            /* Non-Abelian Ising anyon (sigma particle) */
            result->statistical_angle = 0.0;  /* determined by R-matrix, not simple phase */
            result->charge = QH_E_CHARGE / 4.0;
            result->topological_spin = 0.0;   /* sigma has h=1/16 in Ising CFT */
            result->fusion_channel = 2;        /* sigma x sigma = 1 + psi */
            break;
        case ANYON_FIBONACCI:
            /* Universal non-Abelian anyon */
            result->statistical_angle = 0.0;  /* non-Abelian */
            result->charge = 0.0;
            result->topological_spin = 2.0 / 5.0;
            result->fusion_channel = 2;        /* tau x tau = 1 + tau */
            break;
        case ANYON_GENERIC:
        default:
            result->statistical_angle = M_PI * nu;
            result->charge = nu * QH_E_CHARGE;
            result->topological_spin = nu / 2.0;
            result->fusion_channel = 1;
            break;
    }
}

/* ================================================================
 * L2: Abelian Fusion Rules
 * ================================================================ */

double anyon_fusion_laughlin(int n1, int n2, double nu) {
    /* Fusion of Laughlin anyons:
     *
     * Each quasiparticle carries charge e* = nu*e.
     *
     * Fusion: a^{x n1} x a^{x n2} = a^{x (n1+n2)}
     *
     * Total charge: q = (n1 + n2) * nu * e
     * If q > e: can "decay" to q mod e (electron can escape to contact)
     *
     * For nu=1/3:
     *   qp + qp = 2e/3 anyon
     *   qp + qp + qp = e (electron — can tunnel out)
     */
    return (n1 + n2) * nu * QH_E_CHARGE;
}

int anyon_fusion_multiplicity(anyon_type_t type_a, anyon_type_t type_b) {
    /* Fusion multiplicity N_{ab}^c:
     *
     * For Abelian anyons: unique fusion channel -> N = 1
     * For Non-Abelian anyons: can have N > 1
     */

    /* Non-Abelian cases */
    if ((type_a == ANYON_MOORE_READ && type_b == ANYON_MOORE_READ) ||
        (type_a == ANYON_FIBONACCI && type_b == ANYON_FIBONACCI)) {
        return 2;
    }

    return 1;
}

/* ================================================================
 * L8: Ising Anyon Category (Moore-Read)
 * ================================================================ */

/**
 * Ising anyon theory:
 *
 * Particle types: {1, sigma, psi}
 *   1 (I): vacuum/identity, d=1, theta=0
 *   sigma: non-Abelian anyon, d=sqrt(2), theta=exp(i*pi/8)
 *   psi: fermion, d=1, theta=-1
 *
 * Fusion rules:
 *   sigma x sigma = 1 + psi
 *   sigma x psi   = sigma
 *   psi   x psi   = 1
 *
 * This is the anyon content of the Moore-Read Pfaffian state.
 * The chiral edge theory is: U(1) charged boson + Ising CFT (c=1/2)
 */

void ising_fusion_rules(int a, int b, int *result, int *n_channels) {
    if (!result || !n_channels) return;

    /* a,b in {0=I, 1=sigma, 2=psi} */
    if (a == 0) {
        /* I x X = X */
        result[0] = b;
        *n_channels = 1;
    } else if (b == 0) {
        result[0] = a;
        *n_channels = 1;
    } else if (a == 1 && b == 1) {
        /* sigma x sigma = I + psi */
        result[0] = 0;
        result[1] = 2;
        *n_channels = 2;
    } else if (a == 1 && b == 2) {
        /* sigma x psi = sigma */
        result[0] = 1;
        *n_channels = 1;
    } else if (a == 2 && b == 1) {
        result[0] = 1;
        *n_channels = 1;
    } else if (a == 2 && b == 2) {
        /* psi x psi = I */
        result[0] = 0;
        *n_channels = 1;
    } else {
        *n_channels = 0;
    }
}

void ising_braiding_matrix_R(int a, int b, int c, double complex *R_ab_c) {
    if (!R_ab_c) return;

    /* R-matrices for Ising anyons:
     *
     * R_{sigma,sigma}^I     = exp(-i*pi/8)
     * R_{sigma,sigma}^{psi} = exp(i*3*pi/8)
     * R_{psi,psi}^I         = exp(i*pi) = -1
     * R_{sigma,psi}^{sigma} = exp(-i*pi/2) = -i
     * R_{psi,sigma}^{sigma} = exp(-i*pi/2) = -i
     * R_{I,X}^X = R_{X,I}^X = 1
     */

    if ((a == 1 && b == 1 && c == 0) || (a == 1 && b == 1 && c == 0)) {
        /* sigma x sigma -> I */
        *R_ab_c = cos(-M_PI/8.0) + I * sin(-M_PI/8.0);
    } else if (a == 1 && b == 1 && c == 2) {
        /* sigma x sigma -> psi */
        *R_ab_c = cos(3.0*M_PI/8.0) + I * sin(3.0*M_PI/8.0);
    } else if (a == 2 && b == 2 && c == 0) {
        /* psi x psi -> I */
        *R_ab_c = -1.0;
    } else if ((a == 1 && b == 2 && c == 1) ||
               (a == 2 && b == 1 && c == 1)) {
        /* sigma x psi -> sigma or psi x sigma -> sigma */
        *R_ab_c = cos(-M_PI/2.0) + I * sin(-M_PI/2.0);  /* -i */
    } else {
        /* Identity or trivial braiding: R = 1 */
        *R_ab_c = 1.0;
    }
}

double complex ising_F_matrix(int a, int b, int c, int d, int e, int f) {
    /* F-matrix for Ising anyons:
     *
     * The only non-trivial F-matrix is for (sigma, sigma, sigma):
     *
     * F^{sigma,sigma,sigma}_{sigma} =
     *   (1/sqrt(2)) * [ [1,  1],
     *                   [1, -1] ]
     *
     * where rows/columns are indexed by intermediate anyon:
     *   row (e): I, psi
     *   col (f): I, psi
     *
     * F^{abc}_{def} transforms between fusion bases:
     *   ((a x b) -> e, (e x c) -> d)  <--F--> ((b x c) -> f, (a x f) -> d)
     */

    /* Only non-trivial: a=b=c=d=sigma (1) */
    if (a == 1 && b == 1 && c == 1 && d == 1) {
        double inv_sqrt2 = 1.0 / sqrt(2.0);
        if (e == 0 && f == 0) return inv_sqrt2;
        if (e == 0 && f == 2) return inv_sqrt2;
        if (e == 2 && f == 0) return inv_sqrt2;
        if (e == 2 && f == 2) return -inv_sqrt2;
        return 0.0;
    }

    /* Trivial F-matrices: F = 1 if allowed, 0 otherwise */
    /* For I (identity) as any anyon: F = 1 */
    if (a == 0 || b == 0 || c == 0) return 1.0;

    /* For psi (2): all F = 1 (psi is Abelian) */
    return 1.0;
}

/* ================================================================
 * L8: Fibonacci Anyons
 * ================================================================ */

/**
 * Fibonacci anyon theory:
 *
 * Particle types: {1, tau}
 *   1 (I): vacuum, d=1
 *   tau: non-Abelian anyon, d = phi = (1+sqrt(5))/2 (golden ratio)
 *
 * Fusion rules:
 *   tau x tau = 1 + tau
 *   tau x 1   = tau
 *   1   x 1   = 1
 *
 * Total quantum dimension: D = sqrt(1^2 + phi^2) = sqrt(3+phi)
 *
 * Fibonacci anyons are universal for TQC:
 * braiding alone densely generates SU(2) rotations.
 *
 * Candidate realizations:
 * - nu = 12/5 Read-Rezayi state (Z_3 parafermions)
 * - Certain fractional Chern insulators
 */

void fibonacci_fusion_rules(int a, int b, int *result, int *n_channels) {
    if (!result || !n_channels) return;

    /* a,b in {0=1, 1=tau} */
    if (a == 0) {
        result[0] = b;
        *n_channels = 1;
    } else if (b == 0) {
        result[0] = a;
        *n_channels = 1;
    } else if (a == 1 && b == 1) {
        /* tau x tau = 1 + tau */
        result[0] = 0;  /* 1 */
        result[1] = 1;  /* tau */
        *n_channels = 2;
    } else {
        *n_channels = 0;
    }
}

void fibonacci_braiding_matrix_R(int a, int b, int c, double complex *R) {
    if (!R) return;

    /* Fibonacci R-matrices:
     *
     * R_{tau,tau}^1     = exp(-4*pi*i/5)
     * R_{tau,tau}^{tau} = exp(3*pi*i/5)
     * R_{1,X}^X = R_{X,1}^X = 1
     */

    if (a == 1 && b == 1) {
        if (c == 0) {
            *R = cos(-4.0*M_PI/5.0) + I * sin(-4.0*M_PI/5.0);
        } else if (c == 1) {
            *R = cos(3.0*M_PI/5.0) + I * sin(3.0*M_PI/5.0);
        } else {
            *R = 1.0;
        }
    } else {
        *R = 1.0;
    }
}

double complex fibonacci_F_matrix_element(int a, int b, int c, int d,
                                            int e, int f) {
    /* Fibonacci F-matrix:
     *
     * The only non-trivial F-matrix is F^{tau,tau,tau}_{tau}:
     *
     * F = [ [phi^{-1},            phi^{-1/2}],
     *       [phi^{-1/2},        -phi^{-1}   ] ]
     *
     * where phi = (1+sqrt(5))/2 is the golden ratio.
     *
     * Rows/columns indexed by intermediate channels (1, tau).
     */

    if (a == 1 && b == 1 && c == 1 && d == 1) {
        double phi = (1.0 + sqrt(5.0)) / 2.0;
        double inv_phi = 1.0 / phi;
        double inv_sqrt_phi = 1.0 / sqrt(phi);

        if (e == 0 && f == 0) return inv_phi;
        if (e == 0 && f == 1) return inv_sqrt_phi;
        if (e == 1 && f == 0) return inv_sqrt_phi;
        if (e == 1 && f == 1) return -inv_phi;
        return 0.0;
    }

    /* Trivial F-moves */
    return 1.0;
}

/* ================================================================
 * L8: Topological Quantum Computing Operations
 * ================================================================ */

void topological_braid_operator(anyon_type_t type_a, anyon_type_t type_b,
    int fusion_channel, int clockwise, double complex *result) {

    if (!result) { *result = 0.0; return; }

    /* Compute braiding operator B_{ab}^c = R_{ab}^c (Abelian)
     * or B = F * R * F^{-1} (Non-Abelian)
     *
     * For Non-Abelian anyons, the braid operator acts in the
     * fusion space and is generally a matrix, not a phase.
     *
     * Here we return the simplest braiding phase factor.
     */

    /* Map type to Ising/Fibonacci label */
    int a_label, b_label;
    switch (type_a) {
        case ANYON_MOORE_READ:  a_label = 1; break;  /* sigma */
        case ANYON_FIBONACCI:   a_label = 1; break;  /* tau */
        default:                a_label = 0; break;  /* Abelian */
    }
    switch (type_b) {
        case ANYON_MOORE_READ:  b_label = 1; break;
        case ANYON_FIBONACCI:   b_label = 1; break;
        default:                b_label = 0; break;
    }

    double complex R = 1.0;

    if (type_a == ANYON_MOORE_READ) {
        ising_braiding_matrix_R(a_label, b_label, fusion_channel, &R);
    } else if (type_a == ANYON_FIBONACCI) {
        fibonacci_braiding_matrix_R(a_label, b_label, fusion_channel, &R);
    } else if (type_a == ANYON_LAUGHLIN_1_3) {
        /* Abelian braiding */
        double theta = M_PI / 3.0;
        R = cos(theta) + I * sin(theta);
    } else if (type_a == ANYON_SEMION) {
        double theta = M_PI / 2.0;
        R = cos(theta) + I * sin(theta);
    } else if (type_a == ANYON_FERMION) {
        R = -1.0;  /* exp(i*pi) */
    }

    /* Apply clockwise reversal if needed */
    if (clockwise) {
        R = conj(R);
    }

    *result = R;
}

void topological_F_move(const int *anyon_labels, double complex *new_basis) {
    if (!anyon_labels || !new_basis) return;

    int a = anyon_labels[0];
    int b = anyon_labels[1];
    int c = anyon_labels[2];
    int d = anyon_labels[3];
    int e = anyon_labels[4];

    /* F-move: ((a x b) -> e, (e x c) -> d)
     *         -> Sum_f F^{abc}_{def} * ((b x c) -> f, (a x f) -> d)
     *
     * This is the associativity transformation in a
     * modular tensor category.
     */

    for (int f = 0; f < 3; f++) {
        new_basis[f] = ising_F_matrix(a, b, c, d, e, f);
    }
}

/* ================================================================
 * L8: Anyon Interferometry
 * ================================================================ */

double anyon_interferometer_signal(double nu, int n_qp_inside,
    int n_qp_loop, double B, double area) {

    /* Anyon Fabry-Perot interferometer signal:
     *
     * For Abelian anyons (e.g., nu=1/3 Laughlin qp):
     *   I ~ cos(2*pi*B*A/Phi_0 + 2*pi*nu*n_qp_inside + 2*pi*nu*n_qp_loop)
     *
     * The interference pattern as a function of B shows:
     * - Period Delta B = Phi_0/A (Aharonov-Bohm)
     * - Phase jumps when number of localized qp changes
     * - Statistical phase 2*pi*nu per encircled qp
     *
     * For Non-Abelian anyons (nu=5/2 Moore-Read):
     *   The interference depends on the fusion channel of the
     *   anyons inside the interferometer.
     *
     *   If the total topological charge inside is trivial (I):
     *     -> interference observed (cosine pattern)
     *   If the total topological charge is non-trivial (sigma):
     *     -> interference suppressed (topological decoherence)
     *
     * This provides a readout mechanism for topological qubits.
     */
    double phi0 = QH_PLANCK / QH_E_CHARGE;
    double phi = 2.0 * M_PI * (B * area / phi0
                               + nu * n_qp_inside
                               + nu * n_qp_loop);
    return cos(phi);
}

double anyon_shot_noise_fano(double nu, double backscattering) {
    /* Fano factor for anyon tunneling:
     *
     * F = S_I / (2*e*I)
     *
     * For weak backscattering between FQHE edges:
     *   F = e_star/e = nu (for Laughlin states)
     *
     * For nu=1/3: F = 1/3
     * For nu=2/5: F = 1/5 (in simplest model)
     *
     * Experimental measurements:
     * - de-Picciotto et al., Nature 389, 162 (1997): F ~ 1/3 at nu=1/3
     * - Saminadayar et al., PRL 79, 2526 (1997): F ~ 1/5 at nu=2/5
     *
     * This directly confirms fractional charge.
     */
    if (nu <= 0.0) return 1.0;
    return nu * backscattering;
}

/* ================================================================
 * L8: Topological Entanglement Entropy
 * ================================================================ */

double topological_entanglement_entropy(double total_quantum_dimension) {
    /* Topological entanglement entropy:
     *
     * gamma = log(D)
     *
     * where D = sqrt(Sum_a d_a^2) is the total quantum dimension.
     *
     * Kitaev-Preskill (PRL 96, 110404, 2006):
     *   S_topo = -log(D)  (negative sign in their convention)
     *
     * Levin-Wen (PRL 96, 110405, 2006):
     *   gamma = log(D)
     *
     * This is a universal constant characterizing the topological order.
     *
     * For Laughlin nu=1/m: gamma = (1/2)*log(m)
     *   nu=1/3: gamma ~ 0.549
     *   nu=1/5: gamma ~ 0.805
     *
     * For Moore-Read: gamma = log(4) ~ 1.386
     * For Fibonacci: gamma = log(sqrt(1+phi^2)) ~ 0.643
     *
     * The TEE has been measured numerically in DMRG
     * and is a key diagnostic for topological order.
     */
    if (total_quantum_dimension <= 0.0) return 0.0;
    return log(total_quantum_dimension);
}

void quantum_dimension_laughlin(int m, double *d_a, double *D) {
    if (!d_a || !D || m <= 0) return;

    /* For Laughlin nu = 1/m:
     *
     * Anyon types: a = 0, 1, ..., m-1
     * Each has quantum dimension d_a = 1 (all Abelian)
     *
     * Fusion rules: a * b = (a + b) mod m
     *
     * Total quantum dimension: D = sqrt(Sum_a d_a^2) = sqrt(m)
     *
     * The m anyon types form the group Z_m under fusion.
     * The topological spin of anyon a: theta_a = pi*a^2/m
     */
    for (int a = 0; a < m; a++) {
        d_a[a] = 1.0;  /* all Abelian anyons have d=1 */
    }

    *D = sqrt((double)m);
}

/* ================================================================
 * Additional anyon utility functions
 * ================================================================ */

/**
 * anyon_topological_spin: Compute topological spin of anyon
 * @anyon_type: Anyon type
 * @nu:         Filling factor
 *
 * Returns: h = topological spin (scaling dimension)
 *
 * For Laughlin anyons: h_a = a^2/(2m) where e* = a*e/m
 * For Abelian anyons: h = theta/(2*pi) (mod 1)
 */
double anyon_topological_spin(anyon_type_t anyon_type, double nu) {
    switch (anyon_type) {
        case ANYON_BOSON:       return 0.0;
        case ANYON_FERMION:     return 0.5;
        case ANYON_SEMION:      return 0.25;
        case ANYON_LAUGHLIN_1_3: return 1.0/6.0;  /* 1/(2*3) */
        case ANYON_MOORE_READ:  return 1.0/16.0;  /* sigma in Ising CFT */
        case ANYON_FIBONACCI:   return 2.0/5.0;   /* tau in Fibonacci */
        case ANYON_GENERIC:     return nu / 2.0;
        default:                return 0.0;
    }
}

/**
 * anyon_modular_S_matrix: Compute modular S-matrix element
 * @a, b:      Anyon labels for Laughlin nu=1/m
 * @m:         Laughlin exponent
 *
 * Returns: S_{ab}
 *
 * Modular S-matrix for Z_m (Laughlin) category:
 *   S_{ab} = (1/sqrt(m)) * exp(2*pi*i*a*b/m)
 *
 * Note: This S-matrix satisfies:
 *   S^2 = C (charge conjugation), S^4 = I
 *   (ST)^3 = S^2  (modular group relation)
 */
double complex anyon_modular_S_matrix(int a, int b, int m) {
    if (m <= 0) return 0.0;
    double theta = 2.0 * M_PI * a * b / (double)m;
    return (cos(theta) + I * sin(theta)) / sqrt((double)m);
}

/**
 * anyon_modular_T_matrix: Compute modular T-matrix element
 * @a:     Anyon label
 * @m:     Laughlin exponent
 *
 * Returns: T_{aa} = exp(2*pi*i*(h_a - c/24))
 *
 * For Laughlin: T_{aa} = exp(i*pi*a^2/m) * exp(-i*2*pi/24)
 * (c=1 for Laughlin edge)
 */
double complex anyon_modular_T_matrix(int a, int m) {
    if (m <= 0) return 0.0;
    double h_a = (double)(a * a) / (2.0 * m);
    double c_over_24 = 1.0 / 24.0;  /* c=1 for Laughlin */
    double theta = 2.0 * M_PI * (h_a - c_over_24);
    return cos(theta) + I * sin(theta);
}

