/**
 * @file coherence.c
 * @brief Qubit decoherence — T1, T2, Lindblad master equation
 *
 * Knowledge coverage:
 *   L2: Decoherence, dephasing, relaxation mechanisms
 *   L4: Lindblad master equation (fundamental law of open quantum systems)
 *   L5: Numerical simulation of open quantum dynamics
 *   L6: T1/T2 measurement physics
 *
 * Reference: Schoelkopf et al., PRL 80, 4008 (1998)
 *            Martinis et al., PRL 95, 210503 (2005)
 *            Lindblad, Commun. Math. Phys. 48, 119 (1976)
 */

#include "quantum_hardware.h"
#include "readout_control.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L4 — T1 Relaxation (Energy Relaxation)
 *
 * T1 = Q/ω₀₁ for dielectric loss
 * 1/T1 = 1/T1_dielectric + 1/T1_Purcell + 1/T1_qp + ...
 *
 * The qubit loses energy to the environment by emitting a photon.
 * |1⟩ → |0⟩ at rate Γ₁ = 1/T1.
 * ========================================================================== */

/**
 * @brief T1 from Purcell effect: Γ_Purcell = κ·g²/Δ²
 *
 * In dispersive regime, the qubit sees the cavity as a
 * frequency-dependent impedance. The Purcell filter can
 * suppress this relaxation channel.
 */
double qubit_T1_from_Purcell(const SuperconductingQubit *q,
                              const CircuitQEDParams *cqed) {
    return qubit_purcell_limit(q, cqed);
}

/**
 * @brief T_phi from 1/f noise
 *
 * Γ_φ = A_Φ · ln(ω_high/ω_low) / (2π)
 *
 * Typical: A_Φ ~ 1 µΦ₀/√Hz for flux noise in SQUIDs.
 * The logarithmic divergence is cut off by the experimental bandwidth.
 */
double qubit_T_phi_from_1f_noise(double A_phi, double omega_low,
                                  double omega_high) {
    if (omega_high <= omega_low) return 1e99;
    double Gamma_phi = A_phi * log(omega_high / omega_low) / (2.0 * M_PI);
    if (Gamma_phi < 1e-15) return 1e99;
    return 1.0 / Gamma_phi;
}

/**
 * @brief T2 from T1 and T_phi: 1/T2 = 1/(2·T1) + 1/T_phi
 *
 * T2 is the coherence time measured in Ramsey experiment.
 * It is limited by both energy relaxation and pure dephasing.
 */
double qubit_T2_from_T1_Tphi(double T1, double T_phi) {
    if (T1 <= 0.0) return 0.0;
    if (T_phi <= 0.0) return 2.0 * T1; /* Pure T1 limit */
    return 1.0 / (1.0 / (2.0 * T1) + 1.0 / T_phi);
}

/**
 * @brief T2* (Ramsey dephasing time) from T2 and echo
 *
 * In Ramsey experiment: P(|1⟩) = ½[1 + cos(Δ·τ)·exp(−τ/T2*)]
 * Hahn echo refocuses low-frequency noise → T2_echo ≥ T2*
 *
 * T2* is typically limited by inhomogeneous broadening
 * (ensemble of qubits with slightly different frequencies).
 */
double qubit_T2_star_from_T2(double T2, double T2_echo) {
    /* 1/T2* ≈ 1/T2 + 1/T2_inhomogeneous */
    if (T2_echo < 1e-15 || T2 < 1e-15) return T2;
    double Gamma_inhom = 1.0/T2 - 1.0/T2_echo;
    if (Gamma_inhom < 0.0) return T2;
    return 1.0 / (1.0/T2 + Gamma_inhom);
}

/* ==========================================================================
 * L5 — Lindblad Master Equation
 *
 * dρ/dt = −(i/ħ)[H, ρ] + Σₖ (Lₖ ρ Lₖ† − ½{Lₖ† Lₖ, ρ})
 *
 * For a single qubit:
 *   H = (ħω₀₁/2) σ_z
 *   L₁ = √(Γ₁) σ⁻ (relaxation)
 *   L_φ = √(Γ_φ/2) σ_z (pure dephasing)
 *
 * In the rotating frame (eliminating ħω₀₁σ_z/2):
 *   dρ₀₀/dt =  Γ₁ ρ₁₁
 *   dρ₁₁/dt = −Γ₁ ρ₁₁
 *   dρ₀₁/dt = −(Γ₁/2 + Γ_φ) ρ₀₁
 *   dρ₁₀/dt = −(Γ₁/2 + Γ_φ) ρ₁₀
 * ========================================================================== */

/**
 * @brief Single Lindblad time step (Euler method)
 *
 * Updates density matrix in the qubit frame (no coherent evolution).
 *
 * Physical interpretation:
 *   T1: population relaxes |1⟩→|0⟩
 *   T_phi: phase information lost
 */
void lindblad_step(DensityMatrix1Q *rho, double omega_q,
                   double T1, double T_phi, double dt) {
    if (T1 <= 0.0) T1 = 1e-6;
    double Gamma1 = 1.0 / T1;
    double Gamma_phi = 0.0;
    if (T_phi > 0.0) Gamma_phi = 1.0 / T_phi;
    double Gamma2 = Gamma1 / 2.0 + Gamma_phi;

    double r00 = creal(rho->rho00);
    double r11 = creal(rho->rho11);
    double r01_r = creal(rho->rho01);
    double r01_i = cimag(rho->rho01);

    /* Coherent part (in lab frame with ω_q) */
    double d_rot = omega_q * dt;
    double cr = cos(d_rot), sr = sin(d_rot);
    double r01_r_new = r01_r * cr - r01_i * sr;
    double r01_i_new = r01_r * sr + r01_i * cr;

    /* Lindblad relaxation */
    double dr11 = -Gamma1 * r11 * dt;
    double dr01_r = -Gamma2 * r01_r_new * dt;
    double dr01_i = -Gamma2 * r01_i_new * dt;

    rho->rho00 = (r00 + Gamma1 * r11 * dt) + 0.0*I;
    rho->rho11 = (r11 + dr11) + 0.0*I;
    rho->rho01 = (r01_r_new + dr01_r) + (r01_i_new + dr01_i)*I;
    rho->rho10 = conj(rho->rho01);
}

void lindblad_evolve(DensityMatrix1Q *rho, double omega_q,
                     double T1, double T_phi, double dt, int n_steps) {
    for (int i = 0; i < n_steps; i++) {
        lindblad_step(rho, omega_q, T1, T_phi, dt);
    }
}

/**
 * @brief Lindblad with microwave drive
 *
 * In the rotating frame at drive frequency ω_d:
 *   H_RWA = (ħΔ/2)σ_z + (ħΩ_R/2)σ_x
 *
 * where Δ = ω_q − ω_d is the detuning.
 */
void lindblad_with_drive(DensityMatrix1Q *rho, double omega_q,
                         double Omega_Rabi, double omega_drive,
                         double detuning, double T1, double T_phi,
                         double dt, int n_steps) {
    if (T1 <= 0.0) T1 = 1e-6;
    double Gamma1 = 1.0 / T1;
    double Gamma_phi = 0.0;
    if (T_phi > 0.0) Gamma_phi = 1.0 / T_phi;
    double Gamma2 = Gamma1 / 2.0 + Gamma_phi;

    for (int step = 0; step < n_steps; step++) {
        double r00 = creal(rho->rho00);
        double r11 = creal(rho->rho11);
        double r01_r = creal(rho->rho01);
        double r01_i = cimag(rho->rho01);

        /* Coherent evolution (rotating frame):
         *   d⟨X⟩/dt = −Δ⟨Y⟩
         *   d⟨Y⟩/dt =  Δ⟨X⟩ − Ω_R⟨Z⟩
         *   d⟨Z⟩/dt =  Ω_R⟨Y⟩
         *
         * Where ⟨X⟩ = ρ₀₁ + ρ₁₀, ⟨Y⟩ = i(ρ₀₁ − ρ₁₀), ⟨Z⟩ = ρ₁₁ − ρ₀₀
         */
        double X = 2.0 * r01_r;
        double Y = 2.0 * r01_i;
        double Z = r11 - r00;

        double dX = -detuning * Y * dt;
        double dY = (detuning * X - Omega_Rabi * Z) * dt;
        double dZ = Omega_Rabi * Y * dt;

        X += dX; Y += dY; Z += dZ;

        /* Lindblad decay */
        double decay_factor = exp(-Gamma2 * dt);
        X *= decay_factor;
        Y *= decay_factor;
        Z *= exp(-Gamma1 * dt);

        /* Reconstruct density matrix */
        rho->rho00 = (1.0 - Z) / 2.0 + 0.0*I;
        rho->rho11 = (1.0 + Z) / 2.0 + 0.0*I;
        rho->rho01 = (X/2.0) + (Y/2.0)*I;
        rho->rho10 = conj(rho->rho01);
    }
    (void)omega_q;
    (void)omega_drive;
}

/* ==========================================================================
 * L6 — Ramsey Experiment
 *
 * P_excited(τ) = ½[1 + cos(Δ·τ)·exp(−τ/T2*)]
 *
 * A pair of π/2 pulses separated by time τ:
 * 1. π/2 pulse prepares superposition |+⟩
 * 2. Wait τ (free evolution)
 * 3. π/2 pulse projects back to Z basis
 *
 * The Ramsey experiment is the fundamental tool for
 * measuring qubit frequency and T2*.
 * ========================================================================== */

RamseyExperiment ramsey_init(int n_points, double tau_max) {
    RamseyExperiment exp;
    memset(&exp, 0, sizeof(exp));
    exp.n_points = n_points;
    exp.tau_values = (double*)malloc(n_points * sizeof(double));
    exp.P_excited  = (double*)malloc(n_points * sizeof(double));
    if (exp.tau_values && n_points > 0) {
        for (int i = 0; i < n_points; i++) {
            exp.tau_values[i] = tau_max * i / (n_points - 1);
            exp.P_excited[i] = 0.5;
        }
    }
    exp.T2_star_fitted = tau_max * 2.0;
    exp.contrast = 1.0;
    return exp;
}

void ramsey_free(RamseyExperiment *rexp) {
    free(rexp->tau_values);
    free(rexp->P_excited);
}

void ramsey_simulate(RamseyExperiment *rexp, double detuning,
                      double T2_star) {
    for (int i = 0; i < rexp->n_points; i++) {
        double tau = rexp->tau_values[i];
        rexp->P_excited[i] = 0.5 * (1.0 + cos(detuning * tau)
                                   * exp(-tau / T2_star));
    }
    rexp->delta_fitted = detuning;
    rexp->T2_star_fitted = T2_star;
    rexp->contrast = exp(-rexp->tau_values[rexp->n_points-1] / T2_star);
}

/**
 * @brief Fit Ramsey fringes to extract detuning and T2*
 *
 * Simple analytical fit: extract envelope and frequency.
 * Returns 0 on success, 1 if fit likely failed.
 */
int ramsey_fit(RamseyExperiment *rexp) {
    if (rexp->n_points < 4) return 1;
    int n = rexp->n_points;

    /* Find the oscillation frequency via zero crossings */
    int zero_crossings = 0;
    double first_t = 0.0, last_t = 0.0;
    for (int i = 1; i < n; i++) {
        if ((rexp->P_excited[i] - 0.5) * (rexp->P_excited[i-1] - 0.5) < 0.0) {
            if (zero_crossings == 0) first_t = rexp->tau_values[i];
            last_t = rexp->tau_values[i];
            zero_crossings++;
        }
    }
    if (zero_crossings >= 2) {
        rexp->delta_fitted = 2.0 * M_PI / (last_t - first_t) * (zero_crossings - 1);
    } else {
        rexp->delta_fitted = 0.0;
    }

    /* Fit envelope: find peaks */
    double max_env = 0.0;
    for (int i = 0; i < n; i++) {
        if (rexp->P_excited[i] > max_env) {
            max_env = rexp->P_excited[i];
        }
    }
    /* Average decay of peak envelope */
    double sum_decay = 0.0;
    int count = 0;
    double prev_peak = max_env;
    for (int i = 0; i < n; i++) {
        if (i > 0 && rexp->P_excited[i] > rexp->P_excited[i-1]
            && rexp->P_excited[i] > 0.5) {
            double t = rexp->tau_values[i];
            if (prev_peak > 0.0 && rexp->P_excited[i] < prev_peak) {
                sum_decay += -t / log(rexp->P_excited[i] / prev_peak);
                count++;
            }
            prev_peak = rexp->P_excited[i];
        }
    }

    if (count > 0 && sum_decay > 0.0) {
        rexp->T2_star_fitted = sum_decay / count;
    } else {
        double final_val = rexp->P_excited[n-1];
        double contrast = 2.0 * fabs(final_val - 0.5);
        if (contrast > 1e-6) {
            rexp->T2_star_fitted = -rexp->tau_values[n-1] / log(contrast);
        }
    }
    rexp->contrast = rexp->P_excited[rexp->n_points-1] > 0.5 ?
                    2.0*(rexp->P_excited[rexp->n_points-1] - 0.5) :
                    2.0*(0.5 - rexp->P_excited[rexp->n_points-1]);
    return 0;
}

double ramsey_estimate_freq(RamseyExperiment *exp) {
    return exp->delta_fitted;
}

/* ==========================================================================
 * L6 — Rabi Experiment
 *
 * P_excited(t) = (Ω/Ω_R)² sin²(Ω_R·t/2)  [resonant]
 * Ω_R = √(Ω² + Δ²) [off-resonant]
 *
 * Varying the drive pulse length maps out the Rabi oscillation.
 * The π-pulse is the time to reach the first maximum of P_excited.
 * ========================================================================== */

RabiExperiment rabi_init(int n_points, double t_max) {
    RabiExperiment exp;
    memset(&exp, 0, sizeof(exp));
    exp.n_points = n_points;
    exp.pulse_lengths = (double*)malloc(n_points * sizeof(double));
    exp.P_excited     = (double*)malloc(n_points * sizeof(double));
    if (exp.pulse_lengths && n_points > 0) {
        for (int i = 0; i < n_points; i++) {
            exp.pulse_lengths[i] = t_max * i / (n_points - 1);
            exp.P_excited[i] = 0.0;
        }
    }
    return exp;
}

void rabi_free(RabiExperiment *exp) {
    free(exp->pulse_lengths);
    free(exp->P_excited);
}

void rabi_simulate(RabiExperiment *exp, double Omega_R, double detuning) {
    double Omega_gen = sqrt(Omega_R*Omega_R + detuning*detuning);
    for (int i = 0; i < exp->n_points; i++) {
        double t = exp->pulse_lengths[i];
        double amp = Omega_R / Omega_gen;
        exp->P_excited[i] = amp*amp * sin(Omega_gen * t / 2.0)
                          * sin(Omega_gen * t / 2.0);
    }
    exp->Omega_R_fitted = Omega_R;
    if (Omega_gen > 1e-15) {
        exp->pi_pulse_time = M_PI / Omega_gen;
        exp->pi_half_pulse_time = M_PI / (2.0 * Omega_gen);
    }
}

/**
 * @brief Fit Rabi oscillation to extract π-pulse length
 *
 * Find first maximum in P_excited — this is the π-pulse.
 */
int rabi_fit(RabiExperiment *exp) {
    if (exp->n_points < 3) return 1;
    double max_P = 0.0;
    int max_idx = 0;
    for (int i = 1; i < exp->n_points; i++) {
        if (exp->P_excited[i] > max_P) {
            max_P = exp->P_excited[i];
            max_idx = i;
        }
    }
    if (max_idx > 0 && max_P > 0.1) {
        exp->pi_pulse_time = exp->pulse_lengths[max_idx];
        exp->pi_half_pulse_time = exp->pi_pulse_time / 2.0;
        /* Estimate Ω_R from π-pulse time */
        exp->Omega_R_fitted = M_PI / exp->pi_pulse_time;
    }
    return 0;
}

double rabi_estimate_pi_pulse(const RabiExperiment *exp) {
    return exp->pi_pulse_time;
}

/* ==========================================================================
 * L7 — Randomized Benchmarking (RB)
 * ========================================================================== */

RBResult rb_init(int n_cliffords, int n_sequences) {
    RBResult res;
    memset(&res, 0, sizeof(res));
    res.n_cliffords = n_cliffords;
    res.n_sequences = n_sequences;
    res.clifford_lengths = (double*)malloc(n_cliffords * sizeof(double));
    res.fidelities = (double*)malloc(n_cliffords * sizeof(double));
    if (res.clifford_lengths) {
        for (int i = 0; i < n_cliffords; i++) {
            res.clifford_lengths[i] = (double)(i + 1);
            res.fidelities[i] = 1.0;
        }
    }
    return res;
}

void rb_free(RBResult *res) {
    free(res->clifford_lengths);
    free(res->fidelities);
}

/**
 * @brief Fit RB decay: F(m) = A·p^m + B
 *
 * Linearize: log(F(m) − B) = log(A) + m·log(p)
 *
 * For single qubit, B = 1/2 (fully mixed state fidelity).
 * Returns 0 on success.
 */
int rb_fit_exponential(RBResult *res) {
    if (res->n_cliffords < 3) return 1;
    double B = 0.5;
    int n = res->n_cliffords;

    /* Linear least squares: y = a + b·m where y = log(F − B) */
    double sum_m = 0.0, sum_y = 0.0, sum_mm = 0.0, sum_my = 0.0;
    int valid_count = 0;
    for (int i = 0; i < n; i++) {
        double F = res->fidelities[i];
        double diff = F - B;
        if (diff > 1e-6) {
            double m = res->clifford_lengths[i];
            double y = log(diff);
            sum_m  += m;
            sum_y  += y;
            sum_mm += m * m;
            sum_my += m * y;
            valid_count++;
        }
    }
    if (valid_count < 2) return 1;

    double denom = valid_count * sum_mm - sum_m * sum_m;
    if (fabs(denom) < 1e-15) return 1;
    double b = (valid_count * sum_my - sum_m * sum_y) / denom;
    double a = (sum_y - b * sum_m) / valid_count;

    res->p = exp(b);
    res->A = exp(a);
    res->B = B;
    /* Average gate fidelity: F_g = 1 − (d−1)(1−p)/d, d=2 for single qubit */
    res->avg_gate_fidelity = 1.0 - 0.5 * (1.0 - res->p);
    res->avg_gate_error = 1.0 - res->avg_gate_fidelity;

    return 0;
}

double rb_gate_error_from_p(double p, int n_qubits) {
    int d = 1 << n_qubits;
    return (double)(d - 1) * (1.0 - p) / (double)d;
}

void rb_sample_clifford_lengths(RBResult *res, int max_length) {
    for (int i = 0; i < res->n_cliffords; i++) {
        int L = (int)((double)(i + 1) / res->n_cliffords * max_length);
        if (L < 1) L = 1;
        res->clifford_lengths[i] = (double)L;
    }
}

/* ==========================================================================
 * L7 — RB Sequence Construction
 * ========================================================================== */

RBSequence rb_sequence_create(int n_cliffords) {
    RBSequence seq;
    memset(&seq, 0, sizeof(seq));
    seq.n_cliffords = n_cliffords;
    seq.clifford_group = (int*)malloc(n_cliffords * sizeof(int));
    seq.gate_sequence  = (double*)malloc(n_cliffords * 3 * sizeof(double));
    if (seq.clifford_group) {
        for (int i = 0; i < n_cliffords; i++) seq.clifford_group[i] = 0;
    }
    return seq;
}

void rb_sequence_free(RBSequence *seq) {
    free(seq->clifford_group);
    free(seq->gate_sequence);
}

int rb_sequence_clifford_inverse(const RBSequence *seq,
                                  int *recovery_clifford) {
    /* For single qubit: product of Cliffords is a Clifford, find its inverse */
    /* Simplified: return identity as recovery */
    *recovery_clifford = 0;
    (void)seq;
    return 0;
}

void rb_simulate_sequence(QubitState *psi, const RBSequence *seq,
                           double gate_error) {
    for (int i = 0; i < seq->n_cliffords; i++) {
        /* Apply imperfect Clifford */
        double fid = 1.0 - gate_error;
        /* Depolarizing channel approximation */
        double p_depol = 1.0 - fid;
        double r = sqrt(1.0 - 4.0 * p_depol / 3.0);
        if (r < 0.0) r = 0.0;
        /* Multiply state by r (Bloch vector shrinkage) + mix */
        BlochVector v = bloch_from_state(psi);
        v.rx *= r; v.ry *= r; v.rz *= r;
        *psi = bloch_to_state(&v);
    }
}

double rb_sequence_fidelity(const QubitState *psi_ideal,
                             const QubitState *psi_actual) {
    return qubit_fidelity(psi_ideal, psi_actual);
}
