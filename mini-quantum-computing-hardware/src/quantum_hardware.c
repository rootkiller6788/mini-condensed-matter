/**
 * @file quantum_hardware.c
 * @brief Core quantum computing hardware physics implementation
 *
 * Knowledge coverage:
 *   L1: Qubit states, Bloch sphere, Pauli matrices, density matrices
 *   L2: Superconducting qubit models (transmon, fluxonium, CPB)
 *   L3: Circuit quantization basics
 *   L4: DiVincenzo criteria evaluation
 *
 * Each function implements an independent knowledge point.
 * All formulas reference original papers.
 */

#include "quantum_hardware.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L1 — Qubit State Manipulation
 * ========================================================================== */

QubitState qubit_init(double complex alpha, double complex beta) {
    QubitState s;
    s.alpha = alpha;
    s.beta  = beta;
    qubit_normalize(&s);
    return s;
}

QubitState qubit_zero(void) {
    QubitState s = {1.0 + 0.0*I, 0.0 + 0.0*I};
    return s;
}

QubitState qubit_one(void) {
    QubitState s = {0.0 + 0.0*I, 1.0 + 0.0*I};
    return s;
}

QubitState qubit_plus(void) {
    double r = 1.0 / sqrt(2.0);
    QubitState s = {r + 0.0*I, r + 0.0*I};
    return s;
}

QubitState qubit_minus(void) {
    double r = 1.0 / sqrt(2.0);
    QubitState s = {r + 0.0*I, -r + 0.0*I};
    return s;
}

QubitState qubit_plus_i(void) {
    double r = 1.0 / sqrt(2.0);
    QubitState s = {r + 0.0*I, 0.0 + r*I};
    return s;
}

QubitState qubit_minus_i(void) {
    double r = 1.0 / sqrt(2.0);
    QubitState s = {r + 0.0*I, 0.0 - r*I};
    return s;
}

/**
 * @brief Fidelity between two pure states: F = |⟨ψ|φ⟩|²
 *        F = 1 for identical states, F = 0 for orthogonal.
 *        Complexity: O(1)
 */
double qubit_fidelity(const QubitState *a, const QubitState *b) {
    double complex overlap = conj(a->alpha) * b->alpha
                           + conj(a->beta)  * b->beta;
    double f = creal(overlap) * creal(overlap)
             + cimag(overlap) * cimag(overlap);
    return f;
}

/**
 * @brief Check normalization: ||ψ||² = |α|² + |β|² ≅ 1
 *        Complexity: O(1)
 */
int qubit_is_normalized(const QubitState *s, double tol) {
    double nrm = creal(s->alpha)*creal(s->alpha)
               + cimag(s->alpha)*cimag(s->alpha)
               + creal(s->beta)*creal(s->beta)
               + cimag(s->beta)*cimag(s->beta);
    return (fabs(nrm - 1.0) < tol);
}

/**
 * @brief Normalize state: |ψ⟩ → |ψ⟩/√⟨ψ|ψ⟩
 *        Complexity: O(1)
 */
void qubit_normalize(QubitState *s) {
    double nrm = creal(s->alpha)*creal(s->alpha)
               + cimag(s->alpha)*cimag(s->alpha)
               + creal(s->beta)*creal(s->beta)
               + cimag(s->beta)*cimag(s->beta);
    if (nrm < 1e-30) return;
    double inv_nrm = 1.0 / sqrt(nrm);
    s->alpha *= inv_nrm;
    s->beta  *= inv_nrm;
}

/* ==========================================================================
 * L1 — Bloch Sphere: SU(2) to SO(3) mapping
 *   |ψ⟩ = cos(θ/2)|0⟩ + e^{iφ} sin(θ/2)|1⟩
 *   r = (sinθ cosφ, sinθ sinφ, cosθ)
 * ========================================================================== */

BlochVector bloch_from_state(const QubitState *s) {
    BlochVector v;
    double a_real = creal(s->alpha), a_imag = cimag(s->alpha);
    double b_real = creal(s->beta),  b_imag = cimag(s->beta);

    /* Z = |α|² − |β|² = cos θ */
    double rho00 = a_real*a_real + a_imag*a_imag;
    double rho11 = b_real*b_real + b_imag*b_imag;
    v.rz = rho00 - rho11;

    /* X = 2 Re(α*β) = sin θ cos φ */
    v.rx = 2.0 * (a_real * b_real + a_imag * b_imag);

    /* Y = 2 Im(α*β) = sin θ sin φ */
    v.ry = 2.0 * (a_real * b_imag - a_imag * b_real);

    return v;
}

QubitState bloch_to_state(const BlochVector *v) {
    double r_norm = sqrt(v->rx*v->rx + v->ry*v->ry + v->rz*v->rz);
    /* Clamp to unit sphere */
    if (r_norm > 1.0) {
        double scl = 1.0 / r_norm;
        BlochVector vn = {v->rx * scl, v->ry * scl, v->rz * scl};
        return bloch_to_state(&vn);
    }

    /* cos(θ/2) = √((1+z)/2), sin(θ/2) = √((1-z)/2) */
    double cos_half = sqrt((1.0 + v->rz) / 2.0);
    double sin_half = sqrt((1.0 - v->rz) / 2.0);
    double phi = atan2(v->ry, v->rx);

    QubitState s;
    s.alpha = cos_half + 0.0*I;
    s.beta  = sin_half * (cos(phi) + sin(phi)*I);
    return s;
}

double bloch_norm(const BlochVector *v) {
    return sqrt(v->rx*v->rx + v->ry*v->ry + v->rz*v->rz);
}

/**
 * @brief Rotate Bloch vector around axis n by angle θ
 *
 * U = exp(-iθ/2 n·σ)
 * r' = R(n,θ)·r  where R is the SO(3) rotation matrix.
 * Complexity: O(1)
 */
BlochVector bloch_rotate(const BlochVector *v, double theta,
                         double nx, double ny, double nz) {
    /* Normalize axis */
    double n_norm = sqrt(nx*nx + ny*ny + nz*nz);
    if (n_norm < 1e-15) return *v;
    nx /= n_norm; ny /= n_norm; nz /= n_norm;

    double c = cos(theta);
    double s = sin(theta);
    double c1 = 1.0 - c;

    /* Rodrigues rotation formula */
    BlochVector out;
    out.rx = (c + c1*nx*nx) * v->rx
           + (c1*nx*ny - s*nz) * v->ry
           + (c1*nx*nz + s*ny) * v->rz;

    out.ry = (c1*ny*nx + s*nz) * v->rx
           + (c + c1*ny*ny) * v->ry
           + (c1*ny*nz - s*nx) * v->rz;

    out.rz = (c1*nz*nx - s*ny) * v->rx
           + (c1*nz*ny + s*nx) * v->ry
           + (c + c1*nz*nz) * v->rz;
    return out;
}

/* ==========================================================================
 * L1 — Pauli Matrices
 *   σ_x, σ_y, σ_z satisfy [σ_i, σ_j] = 2i·ε_{ijk}·σ_k
 *   {σ_i, σ_j} = 2δ_{ij}
 * ========================================================================== */

PauliMatrix pauli_x(void) {
    PauliMatrix p = {0.0, 1.0, 1.0, 0.0};
    return p;
}

PauliMatrix pauli_y(void) {
    PauliMatrix p = {0.0 + 0.0*I, 0.0 - 1.0*I,
                     0.0 + 1.0*I, 0.0 + 0.0*I};
    return p;
}

PauliMatrix pauli_z(void) {
    PauliMatrix p = {1.0, 0.0, 0.0, -1.0};
    return p;
}

PauliMatrix pauli_identity(void) {
    PauliMatrix p = {1.0, 0.0, 0.0, 1.0};
    return p;
}

/**
 * @brief Commutator [A, B] = AB − BA
 *
 * For Pauli matrices: [σ_i, σ_j] = 2i·ε_{ijk}·σ_k
 * Complexity: O(4) = O(1)
 */
PauliMatrix pauli_commutator(const PauliMatrix *A, const PauliMatrix *B) {
    PauliMatrix C;
    C.xx = A->xx*B->xx + A->xy*B->yx - B->xx*A->xx - B->xy*A->yx;
    C.xy = A->xx*B->xy + A->xy*B->yy - B->xx*A->xy - B->xy*A->yy;
    C.yx = A->yx*B->xx + A->yy*B->yx - B->yx*A->xx - B->yy*A->yx;
    C.yy = A->yx*B->xy + A->yy*B->yy - B->yx*A->xy - B->yy*A->yy;
    return C;
}

PauliMatrix pauli_anticommutator(const PauliMatrix *A,
                                  const PauliMatrix *B) {
    PauliMatrix C;
    C.xx = A->xx*B->xx + A->xy*B->yx + B->xx*A->xx + B->xy*A->yx;
    C.xy = A->xx*B->xy + A->xy*B->yy + B->xx*A->xy + B->xy*A->yy;
    C.yx = A->yx*B->xx + A->yy*B->yx + B->yx*A->xx + B->yy*A->yx;
    C.yy = A->yx*B->xy + A->yy*B->yy + B->yx*A->xy + B->yy*A->yy;
    return C;
}

/**
 * @brief Expectation value ⟨ψ|P|ψ⟩
 * Complexity: O(1)
 */
double pauli_expectation(const PauliMatrix *P, const QubitState *s) {
    double complex a = s->alpha, b = s->beta;
    double complex out = conj(a)*(P->xx*a + P->xy*b)
                       + conj(b)*(P->yx*a + P->yy*b);
    return creal(out);
}

double pauli_trace(const PauliMatrix *P) {
    return creal(P->xx + P->yy);
}

/* ==========================================================================
 * L1 — Density Matrix
 *   ρ = Σ p_i |ψ_i⟩⟨ψ_i|,  Tr(ρ) = 1, ρ ≥ 0
 * ========================================================================== */

DensityMatrix1Q density_from_state(const QubitState *psi) {
    DensityMatrix1Q rho;
    double complex a = psi->alpha, b = psi->beta;
    rho.rho00 = a * conj(a);
    rho.rho01 = a * conj(b);
    rho.rho10 = b * conj(a);
    rho.rho11 = b * conj(b);
    return rho;
}

/**
 * @brief Purity: P = Tr(ρ²), 1/d ≤ P ≤ 1
 *        Pure state ⇔ P = 1, Maximally mixed ⇔ P = 1/d = ½
 * Complexity: O(1)
 */
double density_purity(const DensityMatrix1Q *rho) {
    double p = creal(rho->rho00)*creal(rho->rho00)
             + creal(rho->rho01)*creal(rho->rho01)*2.0
             + creal(rho->rho11)*creal(rho->rho11)
             + cimag(rho->rho01)*cimag(rho->rho01)*2.0;
    return p;
}

/**
 * @brief von Neumann entropy: S(ρ) = −Tr(ρ ln ρ) = −Σ λ_i ln λ_i
 *
 * For a 2×2 matrix: λ_{1,2} = ½(1 ± √(1 − 4 det_ρ_complement))
 * S = −λ₁ ln λ₁ − λ₂ ln λ₂ (0 ln 0 ≡ 0)
 * Complexity: O(1)
 */
double density_von_neumann_entropy(const DensityMatrix1Q *rho) {
    double r00 = creal(rho->rho00), r11 = creal(rho->rho11);
    double r01_r = creal(rho->rho01), r01_i = cimag(rho->rho01);

    /* Eigenvalues of 2×2 Hermitian matrix */
    double trace = r00 + r11;
    double det   = r00 * r11 - (r01_r*r01_r + r01_i*r01_i);
    double disc  = trace*trace - 4.0 * det;
    if (disc < 0.0) disc = 0.0;
    double sqrt_disc = sqrt(disc);

    double lambda1 = 0.5 * (trace + sqrt_disc);
    double lambda2 = 0.5 * (trace - sqrt_disc);

    /* Clamp eigenvalues to [0, 1] */
    if (lambda1 < 0.0) lambda1 = 0.0;
    if (lambda1 > 1.0) lambda1 = 1.0;
    if (lambda2 < 0.0) lambda2 = 0.0;
    if (lambda2 > 1.0) lambda2 = 1.0;

    double S = 0.0;
    if (lambda1 > 1e-15) S -= lambda1 * log(lambda1);
    if (lambda2 > 1e-15) S -= lambda2 * log(lambda2);
    return S;
}

/**
 * @brief Extract Bloch vector from density matrix:
 *        r_k = Tr(ρ σ_k) for k = x,y,z
 * Complexity: O(1)
 */
BlochVector density_bloch_vector(const DensityMatrix1Q *rho) {
    BlochVector v;
    double r01_r = creal(rho->rho01);
    double r01_i = cimag(rho->rho01);
    v.rx = 2.0 * r01_r;
    v.ry = -2.0 * r01_i;  /* σ_y has −i, i on off-diagonals */
    v.rz = creal(rho->rho00) - creal(rho->rho11);
    return v;
}

/**
 * @brief Thermal mixed state: ρ = p|0⟩⟨0| + (1−p)|1⟩⟨1|
 *        p = 1/(1 + exp(−ħω/kT)) for thermal equilibrium
 */
DensityMatrix1Q density_mixed(double p) {
    if (p < 0.0) p = 0.0;
    if (p > 1.0) p = 1.0;
    DensityMatrix1Q rho = {
        p   + 0.0*I, 0.0 + 0.0*I,
        0.0 + 0.0*I, (1.0 - p) + 0.0*I
    };
    return rho;
}

/* ==========================================================================
 * L2 — Superconducting Qubit Parameters
 *
 * The transmon is a Cooper pair box with EJ ≫ EC, making it
 * exponentially insensitive to charge noise.
 *    H = 4E_C (n̂ − n_g)² − E_J cos(φ̂)
 *
 * Transmon eigenenergies (Koch et al., PRA 76, 042319, 2007):
 *    E_m ≈ −E_J + √(8E_J E_C) (m + ½) − E_C (6m² + 6m + 3)/12
 * ========================================================================== */

SuperconductingQubit transmon_init(double E_J, double E_C, double temp) {
    SuperconductingQubit q;
    memset(&q, 0, sizeof(q));
    q.type           = QUBIT_TYPE_TRANSMON;
    q.E_J            = E_J;
    q.E_C            = E_C;
    q.temperature    = temp;
    q.omega_01       = qubit_omega_01(&q);
    q.omega_12       = q.omega_01 - E_C / QHW_HBAR;
    q.anharmonicity  = q.omega_12 - q.omega_01;
    q.qubit_capacitance = QHW_E * QHW_E / (2.0 * E_C);
    /* Assume Al/AlOx/Al junction for typical values */
    q.delta          = 1.76 * QHW_KB * 1.2; /* T_c ≈ 1.2 K for Al */
    q.I_c            = (2.0 * M_PI * E_J) / QHW_PHI_0;
    q.L_J            = QHW_PHI_0 / (2.0 * M_PI * q.I_c);
    q.junction_capacitance = q.qubit_capacitance * 0.1;
    q.shunt_capacitance    = q.qubit_capacitance * 0.9;
    return q;
}

SuperconductingQubit fluxonium_init(double E_J, double E_C,
                                     double E_L, double temp) {
    SuperconductingQubit q;
    memset(&q, 0, sizeof(q));
    q.type           = QUBIT_TYPE_FLUXONIUM;
    q.E_J            = E_J;
    q.E_C            = E_C;
    q.E_L            = E_L;
    q.temperature    = temp;
    q.omega_01       = qubit_omega_01(&q);
    q.omega_12       = qubit_omega_01(&q);
    q.anharmonicity  = -E_C / QHW_HBAR;
    q.qubit_capacitance = QHW_E * QHW_E / (2.0 * E_C);
    q.delta          = 1.76 * QHW_KB * 1.2;
    q.I_c            = (2.0 * M_PI * E_J) / QHW_PHI_0;
    q.L_J            = QHW_PHI_0 / (2.0 * M_PI * q.I_c);
    return q;
}

SuperconductingQubit cooper_pair_box_init(double E_J, double E_C,
                                           double n_g, double temp) {
    SuperconductingQubit q;
    memset(&q, 0, sizeof(q));
    q.type           = QUBIT_TYPE_CHARGE;
    q.E_J            = E_J;
    q.E_C            = E_C;
    q.temperature    = temp;
    /* CPB eigenenergies: E_m = 4E_C (m − n_g)² for small E_J */
    q.omega_01       = 4.0 * E_C * (1.0 - 2.0 * n_g) / QHW_HBAR;
    q.omega_12       = 4.0 * E_C * (4.0 - 2.0 * n_g) / QHW_HBAR;
    q.anharmonicity  = 4.0 * E_C / QHW_HBAR;
    q.qubit_capacitance = QHW_E * QHW_E / (2.0 * E_C);
    q.delta          = 1.76 * QHW_KB * 1.2;
    q.I_c            = (2.0 * M_PI * E_J) / QHW_PHI_0;
    q.L_J            = QHW_PHI_0 / (2.0 * M_PI * q.I_c);
    return q;
}

/**
 * @brief |0⟩→|1⟩ transition frequency: ω₀₁ = √(8E_J E_C)/ħ (transmon limit)
 *        More general (Mathieu equation): E_m ≈ −E_J + √(8E_J E_C)·(m+½) − E_C(6m²+6m+3)/12
 *
 * Return units: rad/s
 */
double qubit_omega_01(const SuperconductingQubit *qubit) {
    if (qubit->type == QUBIT_TYPE_TRANSMON ||
        qubit->type == QUBIT_TYPE_XMON ||
        qubit->type == QUBIT_TYPE_2D_TRANSMON) {
        double E_J = qubit->E_J;
        double E_C = qubit->E_C;
        return (sqrt(8.0 * E_J * E_C) - E_C) / QHW_HBAR;
    } else if (qubit->type == QUBIT_TYPE_FLUXONIUM) {
        /* Fluxonium: ω_p = √(8E_L·E_C + 8E_J·E_C)/ħ */
        double E_J = qubit->E_J;
        double E_C = qubit->E_C;
        double E_L = qubit->E_L;
        if (E_L < 1e-30) E_L = E_J * 0.1;
        return sqrt(8.0 * E_L * E_C + 8.0 * E_J * E_C) / QHW_HBAR;
    } else if (qubit->type == QUBIT_TYPE_CHARGE) {
        return fabs(qubit->omega_01);
    }
    /* Default: transmon approximation */
    return sqrt(8.0 * qubit->E_J * qubit->E_C) / QHW_HBAR;
}

/**
 * @brief Anharmonicity α = ω₁₂ − ω₀₁
 *
 * For transmon: α ≈ −E_C/ħ (always negative — level spacing decreases)
 * This negative anharmonicity isolates |0⟩ and |1⟩ as qubit subspace.
 */
double qubit_anharmonicity(const SuperconductingQubit *qubit) {
    if (qubit->type == QUBIT_TYPE_TRANSMON ||
        qubit->type == QUBIT_TYPE_XMON) {
        return -qubit->E_C / QHW_HBAR;
    } else if (qubit->type == QUBIT_TYPE_CHARGE) {
        return 4.0 * qubit->E_C / QHW_HBAR; /* Positive for charge qubit */
    }
    return qubit->anharmonicity;
}

/**
 * @brief Charge dispersion: ε_m = E_m(n_g=0) − E_m(n_g=1/2)
 *        For transmon: ε_m ∝ exp(−√(8E_J/E_C)) → exponentially suppressed
 *
 * Koch et al., PRA 76, 042319 (2007):
 *   ε_m ≈ (−1)^m E_C · 2^{4m+5} √(2/π) (E_J/(2E_C))^{m/2 + 3/4} e^{−√(8E_J/E_C)} / m!
 */
double qubit_charge_dispersion(const SuperconductingQubit *qubit, int level) {
    double ratio = qubit->E_J / qubit->E_C;
    if (ratio < 1.0) {
        /* Charge regime: dispersion ≈ E_C */
        return qubit->E_C;
    }
    /* Transmon regime: exponential suppression */
    double exponent = -sqrt(8.0 * ratio);
    /* Prefactor simplified for level 0,1 */
    double prefactor = qubit->E_C * pow(2.0, 4.0 * level + 5.0)
                       * sqrt(2.0 / M_PI)
                       * pow(ratio / 2.0, level / 2.0 + 0.75);
    /* Approximate m! */
    double m_fact = 1.0;
    for (int i = 2; i <= level; i++) m_fact *= i;
    if (m_fact < 1.0) m_fact = 1.0;
    double dispersion = (prefactor / m_fact) * exp(exponent);
    if (level % 2 == 1) dispersion = -dispersion;
    return fabs(dispersion);
}

/**
 * @brief Flux sensitivity: ∂E_m/∂Φ_ext
 *
 * Flux qubit tunes ω₀₁ via external flux through SQUID loop.
 * E_J_eff(Φ) = E_J_max·|cos(πΦ/Φ₀)|
 */
double qubit_flux_sensitivity(const SuperconductingQubit *qubit,
                               double Phi_ext) {
    double phi = M_PI * Phi_ext / QHW_PHI_0;
    double dE_dphi = qubit->E_J * fabs(sin(phi)) * M_PI / QHW_PHI_0;
    /* Chain rule: dω/dΦ = ∂ω/∂E_J · dE_J/dΦ */
    double domega_dEJ = sqrt(2.0 * qubit->E_C / qubit->E_J) / QHW_HBAR;
    return domega_dEJ * dE_dphi;
}

/**
 * @brief T1 coherence limit from dielectric loss:
 *        Γ_diel = ω₀₁·tan δ · coth(ħω₀₁/(2k_B T))
 *
 * Martinis et al., PRL 95, 210503 (2005)
 */
double qubit_T1_dielectric_loss(const SuperconductingQubit *q,
                                 double tan_delta, double omega) {
    double x = QHW_HBAR * omega / (2.0 * QHW_KB * q->temperature);
    double coth_x;
    if (x > 20.0) {
        coth_x = 1.0; /* thermal occupation negligible */
    } else if (x < 1e-3) {
        coth_x = 1.0 / x;
    } else {
        coth_x = cosh(x) / sinh(x);
    }
    double Gamma_diel = omega * tan_delta * coth_x;
    return 1.0 / Gamma_diel;
}

/**
 * @brief Purcell limit on T1 from cavity coupling:
 *        Γ_Purcell = κ·g²/Δ² (for |Δ| ≫ g)
 *
 * Houck et al., PRL 101, 080502 (2008)
 */
double qubit_purcell_limit(const SuperconductingQubit *qubit,
                           const CircuitQEDParams *cqed) {
    (void)qubit;
    double detuning = cqed->omega_q - cqed->omega_r;
    if (fabs(detuning) < 1.0) return 1e99;
    double Gamma_Purcell = cqed->kappa * (cqed->g / detuning)
                         * (cqed->g / detuning);
    return 1.0 / Gamma_Purcell;
}

double transmon_EJ_EC_ratio(const SuperconductingQubit *qubit) {
    return (qubit->E_J / qubit->E_C);
}

/**
 * @brief Qubit coherence limit from quasiparticle tunneling
 *
 * Catelani et al., PRB 84, 064517 (2011):
 * Γ_qp ∝ x_qp · √(2Δ/(ħω₀₁))
 * where x_qp is quasiparticle density normalized to Cooper pair density.
 */
double qubit_T1_quasiparticle(const SuperconductingQubit *q,
                               double x_qp, double Delta_aluminum) {
    double omega = q->omega_01;
    double prefactor = x_qp * sqrt(2.0 * Delta_aluminum / (QHW_HBAR * omega));
    /* Typical rate ~ 10⁻⁶ − 10⁻⁸ per ns */
    double Gamma_qp = prefactor * (omega / (2.0 * M_PI));
    if (Gamma_qp < 1e-9) Gamma_qp = 1e-9; /* Floor for numerics */
    return 1.0 / Gamma_qp;
}

/* ==========================================================================
 * L4 — DiVincenzo Criteria Evaluation
 *
 * DiVincenzo, Fortschr. Phys. 48, 771 (2000):
 * Five + two criteria for physical implementation of quantum computation.
 * ========================================================================== */

/**
 * @brief Evaluate all 7 DiVincenzo criteria for given qubit platform
 *
 * C1: Scalability — can we have >100 qubits of this type?
 * C2: Initialization — can we prepare |00...0⟩?
 * C3: Coherence — T2 ≫ T_gate?
 * C4: Gate set — do we have universal gates?
 * C5: Measurement — can we read out individual qubits?
 * C6: Stationary-flying conversion
 * C7: Faithful flying qubit transmission
 */
DiVincenzoCriteria di_vincenzo_evaluate(const SuperconductingQubit *qubit,
                                         double gate_time,
                                         int n_qubits_available,
                                         int has_readout,
                                         int has_flying_qubits) {
    DiVincenzoCriteria crit;
    memset(&crit, 0, sizeof(crit));

    /* C1: Scalable — transmon arrays routinely > 100 qubits */
    crit.scalable_qubits = (n_qubits_available >= 10);

    /* C2: Initialization — cooling to mK + active reset */
    double p_excited = exp(-QHW_HBAR * qubit->omega_01
                           / (QHW_KB * qubit->temperature));
    crit.qubit_initialization = (p_excited < 0.01);

    /* C3: Long coherence — T2 > 100× gate_time */
    double T2 = (qubit->T2 > 0) ? qubit->T2 : qubit->T2_star;
    crit.long_coherence = (T2 > 100.0 * gate_time);

    /* C4: Universal gates — single-qubit + two-qubit (entangling) */
    crit.universal_gate_set = 1; /* Transmons have native CX/CR gates */

    /* C5: Qubit-specific measurement */
    crit.qubit_specific_measurement = has_readout;

    /* C6: Stationary ↔ flying qubit conversion */
    crit.flying_qubits = has_flying_qubits;

    /* C7: Faithful transmission */
    crit.faithful_transmission = has_flying_qubits;

    return crit;
}

/**
 * @brief Numerical score out of 7 for how many DiVincenzo criteria pass
 */
int di_vincenzo_score(const DiVincenzoCriteria *criteria) {
    int score = 0;
    score += criteria->scalable_qubits;
    score += criteria->qubit_initialization;
    score += criteria->long_coherence;
    score += criteria->universal_gate_set;
    score += criteria->qubit_specific_measurement;
    score += criteria->flying_qubits;
    score += criteria->faithful_transmission;
    return score;
}

/* ==========================================================================
 * L3 — Circuit QED
 * ========================================================================== */

CircuitQEDParams cqed_init(double omega_r, double omega_q, double g,
                            double kappa, double gamma) {
    CircuitQEDParams cqed;
    memset(&cqed, 0, sizeof(cqed));
    cqed.omega_r    = omega_r;
    cqed.omega_q    = omega_q;
    cqed.g          = g;
    cqed.kappa      = kappa;
    cqed.gamma      = gamma;
    cqed.Delta      = omega_q - omega_r;
    cqed.chi        = cqed_dispersive_shift(&cqed);
    cqed.n_crit     = (int)cqed_critical_photon_number(&cqed);
    cqed.dispersive = cqed_is_dispersive(&cqed);
    return cqed;
}

/**
 * @brief Dispersive shift: χ = g²/Δ (for |Δ| ≫ g)
 *
 * In the dispersive regime, the cavity frequency shifts by ±χ
 * depending on qubit state: ω_r → ω_r ± χ.
 */
double cqed_dispersive_shift(const CircuitQEDParams *cqed) {
    double Delta = cqed->Delta;
    if (fabs(Delta) < 1.0) return cqed->g;
    return (cqed->g * cqed->g) / Delta;
}

double cqed_critical_photon_number(const CircuitQEDParams *cqed) {
    double Delta = cqed->Delta;
    if (fabs(Delta) < cqed->g) return 1;
    return (int)(Delta * Delta / (4.0 * cqed->g * cqed->g));
}

int cqed_is_dispersive(const CircuitQEDParams *cqed) {
    return (fabs(cqed->Delta) > 5.0 * cqed->g);
}

/**
 * @brief Vacuum Rabi splitting: 2g (frequency splitting at Δ = 0)
 *
 * At resonance, the first excited states are |1,0⟩ ± |0,1⟩
 * with energy splitting 2ħg (dressed states).
 */
double cqed_vacuum_rabi_splitting(const CircuitQEDParams *cqed) {
    return 2.0 * cqed->g;
}

/**
 * @brief Dispersive readout signal phase shift:
 *        Δφ ≈ ±2χ/κ for qubit in |0⟩/|1⟩
 *
 * The phase of the reflected/transmitted probe tone depends
 * on qubit state through the dispersive shift.
 */
double cqed_readout_signal(const CircuitQEDParams *cqed,
                            int qubit_state, double probe_power) {
    double chi = cqed->chi;
    if (fabs(cqed->kappa) < 1.0) return 0.0;
    double phase_shift = 2.0 * atan2(2.0 * chi, cqed->kappa);
    if (qubit_state == 1) phase_shift = -phase_shift;
    /* Power dependence: saturation at n_crit */
    double photons = probe_power / (QHW_HBAR * cqed->omega_r);
    if (photons > cqed->n_crit) {
        phase_shift *= cqed->n_crit / photons;
    }
    return phase_shift;
}
