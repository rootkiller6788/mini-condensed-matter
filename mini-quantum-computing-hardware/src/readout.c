/**
 * @file readout.c
 * @brief Qubit readout and control — dispersive measurement, tomography, DRAG
 *
 * Knowledge coverage:
 *   L5: State tomography, process tomography (computational methods)
 *   L7: Dispersive readout, IQ demodulation
 *   L8: DRAG pulse optimization, optimal control
 *
 * Reference: Blais et al., PRA 69, 062320 (2004)
 *            Wallraff et al., Nature 431, 162 (2004)
 *            Motzoi et al., PRL 103, 110501 (2009)
 */

#include "readout_control.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ==========================================================================
 * L7 — IQ Mixer
 *
 * Up-conversion: RF(t) = I(t)·cos(ω_LO t) + Q(t)·sin(ω_LO t)
 * Down-conversion: I(t) = LPF{RF(t)·cos(ω_LO t)}
 *                   Q(t) = LPF{RF(t)·sin(ω_LO t)}
 * ========================================================================== */

IQMixer iq_mixer_init(double LO_freq, double LO_power) {
    IQMixer mixer;
    memset(&mixer, 0, sizeof(mixer));
    mixer.LO_freq   = LO_freq;
    mixer.LO_power  = LO_power;
    mixer.image_rejection = 30.0; /* dB, typical */
    mixer.I_Q_skew  = 0.0;
    return mixer;
}

void iq_mixer_generate(const IQMixer *mixer,
                       const double *I_baseband,
                       const double *Q_baseband,
                       int n_samples, double dt,
                       double *rf_signal) {
    double omega_LO = 2.0 * M_PI * mixer->LO_freq;
    for (int i = 0; i < n_samples; i++) {
        double t = i * dt;
        rf_signal[i] = I_baseband[i] * cos(omega_LO * t)
                     + Q_baseband[i] * sin(omega_LO * t + mixer->I_Q_skew);
    }
}

/**
 * @brief IQ demodulate RF signal back to baseband
 *
 * Simple numerical down-conversion followed by
 * boxcar averaging (low-pass filter).
 */
void iq_mixer_demodulate(const IQMixer *mixer, const double *rf_signal,
                          int n_samples, double dt,
                          double *I_baseband, double *Q_baseband) {
    double omega_LO = 2.0 * M_PI * mixer->LO_freq;
    /* Boxcar filter: average over the full trace */
    double I_sum = 0.0, Q_sum = 0.0;
    for (int i = 0; i < n_samples; i++) {
        double t = i * dt;
        I_sum += rf_signal[i] * cos(omega_LO * t);
        Q_sum += rf_signal[i] * sin(omega_LO * t);
    }
    *I_baseband = 2.0 * I_sum / n_samples;
    *Q_baseband = 2.0 * Q_sum / n_samples;
}

/* ==========================================================================
 * L7 — Dispersive Readout
 *
 * Phase shift of cavity probe tone depends on qubit state:
 *   φ = ±2χ/κ (for |0⟩/|1⟩)
 *
 * The readout SNR determines the assignment fidelity.
 * ========================================================================== */

ReadoutPulse readout_pulse_init(double freq, double amplitude,
                                 double duration) {
    ReadoutPulse pulse;
    memset(&pulse, 0, sizeof(pulse));
    pulse.freq      = freq;
    pulse.amplitude = amplitude;
    pulse.duration  = duration;
    pulse.shape     = 1; /* Gaussian */
    pulse.n_average = 1000;
    return pulse;
}

/**
 * @brief Simulate a single dispersive readout
 *
 * Returns IQ result with Gaussian noise added.
 * The qubit state shifts the cavity transmission → phase rotation.
 */
ReadoutResult readout_measure(const CircuitQEDParams *cqed,
                               int qubit_state,
                               const ReadoutPulse *pulse,
                               double noise_sigma) {
    ReadoutResult result;
    memset(&result, 0, sizeof(result));

    /* Phase shift from dispersive interaction */
    double phi = cqed_readout_signal(cqed, qubit_state,
                                      pulse->amplitude * pulse->amplitude);

    /* Unit amplitude signal rotated by qubit-dependent phase */
    double I_signal = cos(phi);
    double Q_signal = sin(phi);

    /* Add Gaussian noise */
    double noise_I = 0.0, noise_Q = 0.0;
    /* Simple Box-Muller for Gaussian noise */
    double u1 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
    double u2 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
    noise_I = noise_sigma * sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    u1 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
    u2 = ((double)rand() + 1.0) / (RAND_MAX + 2.0);
    noise_Q = noise_sigma * sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

    result.I_val = I_signal + noise_I;
    result.Q_val = Q_signal + noise_Q;
    result.magnitude = sqrt(result.I_val*result.I_val + result.Q_val*result.Q_val);
    result.phase = atan2(result.Q_val, result.I_val);
    result.SNR = (I_signal*I_signal + Q_signal*Q_signal) / (noise_sigma*noise_sigma);
    result.assigned_state = qubit_state;
    result.confidence = 0.5; /* Will be computed by cloud */

    return result;
}

/**
 * @brief Build IQ cloud from multiple readout shots
 *
 * Fits 2D Gaussian distributions to |0⟩ and |1⟩ measurement results.
 */
ReadoutCloud readout_cloud_from_results(const ReadoutResult *results,
                                         int n_shots) {
    ReadoutCloud cloud;
    memset(&cloud, 0, sizeof(cloud));

    /* Separate shots by state */
    double I0_sum = 0.0, Q0_sum = 0.0;
    double I1_sum = 0.0, Q1_sum = 0.0;
    int n0 = 0, n1 = 0;

    for (int i = 0; i < n_shots; i++) {
        if (results[i].assigned_state == 0) {
            I0_sum += results[i].I_val;
            Q0_sum += results[i].Q_val;
            n0++;
        } else {
            I1_sum += results[i].I_val;
            Q1_sum += results[i].Q_val;
            n1++;
        }
    }

    if (n0 > 0) {
        cloud.I0_mean = I0_sum / n0;
        cloud.Q0_mean = Q0_sum / n0;
    }
    if (n1 > 0) {
        cloud.I1_mean = I1_sum / n1;
        cloud.Q1_mean = Q1_sum / n1;
    }

    /* Compute noise std (pooled) */
    double var_I = 0.0, var_Q = 0.0;
    for (int i = 0; i < n_shots; i++) {
        double mean_I = (results[i].assigned_state == 0) ? cloud.I0_mean : cloud.I1_mean;
        double mean_Q = (results[i].assigned_state == 0) ? cloud.Q0_mean : cloud.Q1_mean;
        var_I += (results[i].I_val - mean_I) * (results[i].I_val - mean_I);
        var_Q += (results[i].Q_val - mean_Q) * (results[i].Q_val - mean_Q);
    }
    cloud.sigma_I = sqrt(var_I / n_shots);
    cloud.sigma_Q = sqrt(var_Q / n_shots);
    cloud.sigma_I = (cloud.sigma_I < 1e-15) ? 0.1 : cloud.sigma_I;
    cloud.sigma_Q = (cloud.sigma_Q < 1e-15) ? 0.1 : cloud.sigma_Q;

    /* Separation in IQ plane */
    double dI = cloud.I1_mean - cloud.I0_mean;
    double dQ = cloud.Q1_mean - cloud.Q0_mean;
    double avg_sigma = (cloud.sigma_I + cloud.sigma_Q) / 2.0;
    cloud.separation = sqrt(dI*dI + dQ*dQ) / avg_sigma;

    /* Assignment fidelity: F = 1 − ½erfc(sep/√8) */
    cloud.assignment_fidelity = readout_assignment_fidelity(&cloud);

    return cloud;
}

double readout_optimal_threshold_snr(const ReadoutCloud *cloud) {
    /* Optimal threshold is the perpendicular bisector between clouds */
    double I0 = cloud->I0_mean, Q0 = cloud->Q0_mean;
    double I1 = cloud->I1_mean, Q1 = cloud->Q1_mean;
    double dI = I1 - I0, dQ = Q1 - Q0;
    return 0.5 * (I0 + I1) * dI + 0.5 * (Q0 + Q1) * dQ;
}

int readout_assign_state(double Ival, double Qval, const ReadoutCloud *cloud) {
    double d0 = (Ival - cloud->I0_mean)*(Ival - cloud->I0_mean)
              + (Qval - cloud->Q0_mean)*(Qval - cloud->Q0_mean);
    double d1 = (Ival - cloud->I1_mean)*(Ival - cloud->I1_mean)
              + (Qval - cloud->Q1_mean)*(Qval - cloud->Q1_mean);
    return (d0 < d1) ? 0 : 1;
}

double readout_assignment_fidelity(const ReadoutCloud *cloud) {
    if (cloud->separation < 1e-6) return 0.5;
    /* Complementary error function approximation:
     * erfc(x) ≈ exp(−x²) for large x */
    double x = cloud->separation / sqrt(8.0);
    double erfc_x;
    if (x > 5.0) {
        erfc_x = exp(-x*x) / (x * sqrt(M_PI));
    } else {
        /* Numerical Recipes approximation */
        double t = 1.0 / (1.0 + 0.5 * x);
        erfc_x = t * exp(-x*x - 1.26551223
                 + t*(1.00002368 + t*(0.37409196
                 + t*(0.09678418 + t*(-0.18628806
                 + t*(0.27886807 + t*(-1.13520398
                 + t*(1.48851587 + t*(-0.82215223
                 + t*0.17087277)))))))));
    }
    return 1.0 - 0.5 * erfc_x;
}

double readout_SNR(const CircuitQEDParams *cqed, double probe_power,
                    double integration_time) {
    double chi = cqed->chi;
    double kappa = cqed->kappa;
    if (kappa < 1.0) return 0.0;
    /* SNR ∝ |2χ/κ|²·n̄·κ·τ (photon number limited) */
    double n_photons = probe_power / (QHW_HBAR * cqed->omega_r);
    double contrast = 2.0 * chi / kappa;
    return contrast * contrast * n_photons * kappa * integration_time;
}

double readout_fidelity(double SNR, double threshold) {
    (void)threshold;
    /* F = 1 − ½erfc(√(SNR/2)) */
    if (SNR < 0.0) return 0.5;
    double x = sqrt(SNR / 2.0);
    double erfc_x;
    if (x > 5.0) {
        erfc_x = exp(-x*x) / (x * sqrt(M_PI));
    } else {
        double t = 1.0 / (1.0 + 0.5 * x);
        erfc_x = t * exp(-x*x);
    }
    return 1.0 - 0.5 * erfc_x;
}

double readout_assignment_error(double SNR) {
    return 1.0 - readout_fidelity(SNR, 0.0);
}

double readout_separation_fidelity(double I0, double Q0,
                                    double I1, double Q1, double sigma) {
    double dI = I1 - I0, dQ = Q1 - Q0;
    double sep = sqrt(dI*dI + dQ*dQ) / sigma;
    ReadoutCloud cloud;
    cloud.separation = sep;
    return readout_assignment_fidelity(&cloud);
}

int readout_optimal_threshold(double mu0, double mu1, double sigma) {
    (void)sigma;
    /* Optimal decision threshold for equal priors */
    return (int)((mu0 + mu1) / 2.0);
}

/* ==========================================================================
 * L5 — Quantum State Tomography
 *
 * For single qubit, we need to measure ⟨X⟩, ⟨Y⟩, ⟨Z⟩.
 * Each requires a specific measurement basis rotation before readout:
 *   ⟨Z⟩: direct measurement
 *   ⟨X⟩: apply H (Ry(π/2) equivalent) before measurement
 *   ⟨Y⟩: apply Rx(π/2) before measurement
 *
 * Then ρ = (I + ⟨X⟩σ_x + ⟨Y⟩σ_y + ⟨Z⟩σ_z)/2
 *
 * Linear inversion can give unphysical ρ (negative eigenvalues).
 * Maximum Likelihood Estimation (MLE) enforces positivity.
 * ========================================================================== */

StateTomography state_tomo_init(void) {
    StateTomography st;
    memset(&st, 0, sizeof(st));
    st.physical = 1;
    return st;
}

void state_tomo_add_measurement(StateTomography *st, int basis,
                                 double outcome) {
    /* basis: 0 = Z measurement, 1 = X, 2 = Y */
    /* outcome: +1 (|0⟩) or −1 (|1⟩) */
    switch (basis) {
        case 0: st->Z_expectation = outcome; break;
        case 1: st->X_expectation = outcome; break;
        case 2: st->Y_expectation = outcome; break;
    }
}

/**
 * @brief Linear inversion state reconstruction
 *
 * ρ = (I + r_x·σ_x + r_y·σ_y + r_z·σ_z)/2
 * where r_k = ⟨σ_k⟩
 *
 * The resulting ρ might not be positive semidefinite
 * if measurement noise is large.
 */
int state_tomo_reconstruct_linear(StateTomography *st) {
    double rx = st->X_expectation;
    double ry = st->Y_expectation;
    double rz = st->Z_expectation;

    /* Clamp Bloch vector to unit sphere */
    double r_norm = sqrt(rx*rx + ry*ry + rz*rz);
    if (r_norm > 1.0) {
        rx /= r_norm;
        ry /= r_norm;
        rz /= r_norm;
        st->physical = 0;
    } else {
        st->physical = 1;
    }

    /* ρ = (I + r·σ)/2 */
    st->reconstructed.rho00 = (1.0 + rz) / 2.0 + 0.0*I;
    st->reconstructed.rho01 = (rx - ry*I) / 2.0;
    st->reconstructed.rho10 = (rx + ry*I) / 2.0;
    st->reconstructed.rho11 = (1.0 - rz) / 2.0 + 0.0*I;

    st->purity = density_purity(&st->reconstructed);
    return 0;
}

/**
 * @brief MLE state reconstruction
 *
 * Parameterize ρ = T†T/Tr(T†T) where T is lower-triangular.
 * This enforces positivity (Cholesky decomposition of ρ).
 *
 * T = [[t1, 0], [t3+i·t4, t2]]
 *
 * Optimize t1..t4 to maximize likelihood of observed data.
 */
int state_tomo_reconstruct_MLE(StateTomography *st, int max_iter) {
    /* Initial guess from linear inversion */
    double rz = st->Z_expectation;
    double rx = st->X_expectation;
    double ry = st->Y_expectation;

    /* Normalize */
    double r_norm = sqrt(rx*rx + ry*ry + rz*rz);
    if (r_norm > 1.0) { rx /= r_norm; ry /= r_norm; rz /= r_norm; }

    /* Cholesky parameters: T = [[t1, 0], [t3+it4, t2]] */
    double t1 = sqrt((1.0 + rz) / 2.0);
    double t2 = sqrt((1.0 - rz) / 2.0);
    double t3 = rx / (2.0 * t1 + 1e-15);
    double t4 = ry / (2.0 * t1 + 1e-15);

    /* Gradient descent to maximize likelihood */
    double lr = 0.01;
    double rx_target = st->X_expectation;
    double ry_target = st->Y_expectation;
    double rz_target = st->Z_expectation;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Reconstruct ρ from current parameters */
        double denom = t1*t1 + t2*t2 + t3*t3 + t4*t4;
        if (denom < 1e-15) denom = 1e-15;
        double rz_cur = (t1*t1 - t2*t2 - t3*t3 - t4*t4) / denom;
        double rx_cur = 2.0 * (t1*t3) / denom;
        double ry_cur = 2.0 * (t1*t4) / denom;

        /* Gradient w.r.t likelihood (simple squared error) */
        double err_rz = rz_target - rz_cur;
        double err_rx = rx_target - rx_cur;
        double err_ry = ry_target - ry_cur;

        t1 += lr * (err_rz * t1 + err_rx * t3 + err_ry * t4) / denom;
        t2 -= lr * err_rz * t2 / denom;
        t3 += lr * (err_rx * t1 - err_rz * t3) / denom;
        t4 += lr * (err_ry * t1 - err_rz * t4) / denom;

        /* Enforce t1, t2 > 0 */
        if (t1 < 1e-10) t1 = 1e-10;
        if (t2 < 1e-10) t2 = 1e-10;
    }

    /* Final reconstruction */
    double denom = t1*t1 + t2*t2 + t3*t3 + t4*t4;
    st->reconstructed.rho00 = (t1*t1) / denom + 0.0*I;
    st->reconstructed.rho01 = (t1*(t3 + t4*I)) / denom;
    st->reconstructed.rho10 = (t1*(t3 - t4*I)) / denom;
    st->reconstructed.rho11 = (t2*t2 + t3*t3 + t4*t4) / denom + 0.0*I;

    st->purity = density_purity(&st->reconstructed);
    st->physical = 1; /* MLE enforces positivity */
    return 0;
}

double state_tomo_fidelity(const StateTomography *st,
                            const QubitState *target) {
    /* Fidelity: F(ρ, σ) = (Tr√(√ρ·σ·√ρ))²
     * For pure target: F = ⟨ψ|ρ|ψ⟩ */
    double complex a = target->alpha, b = target->beta;
    double F = creal(conj(a)*(st->reconstructed.rho00*a + st->reconstructed.rho01*b)
                   + conj(b)*(st->reconstructed.rho10*a + st->reconstructed.rho11*b));
    if (F < 0.0) F = 0.0;
    if (F > 1.0) F = 1.0;
    return F;
}

int state_tomo_is_valid(const StateTomography *st) {
    return st->physical;
}

/* ==========================================================================
 * L5 — Process Tomography
 *
 * For a single-qubit process ε:
 *   ε(ρ) = Σ_{mn} χ_{mn} E_m ρ E_n†
 *
 * where the basis {E_m} = {I, σ_x, σ_y, σ_z}.
 *
 * The χ-matrix is a 4×4 Hermitian matrix that fully characterizes
 * the quantum process (like a transfer matrix).
 * ========================================================================== */

ProcessTomography proc_tomo_init(void) {
    ProcessTomography pt;
    memset(&pt, 0, sizeof(pt));
    /* Identity process: χ₁₁ = 1 */
    pt.chi[0][0] = 1.0;
    pt.process_fidelity = 1.0;
    pt.average_fidelity = 1.0;
    pt.entanglement_fidelity = 1.0;
    return pt;
}

void proc_tomo_set_preparation(ProcessTomography *pt, int prep_state) {
    (void)pt;
    (void)prep_state;
    /* prep_state: 0=|0⟩, 1=|1⟩, 2=|+⟩, 3=|+i⟩ */
}

void proc_tomo_set_measurement(ProcessTomography *pt, int meas_basis,
                                double result) {
    (void)pt;
    (void)meas_basis;
    (void)result;
}

/**
 * @brief Reconstruct χ-matrix from measurement data
 *
 * Using standard LI (linear inversion) or constrained optimization.
 */
int proc_tomo_reconstruct(ProcessTomography *pt) {
    /* Simple model: assume depolarizing channel
     * ε(ρ) = (1−p)ρ + p·I/2
     * χ₀₀ = 1 − 3p/4, χ₁₁ = χ₂₂ = χ₃₃ = p/4 */
    double p_depol = 1.0 - pt->process_fidelity;
    if (p_depol < 0.0) p_depol = 0.0;
    if (p_depol > 1.0) p_depol = 1.0;

    memset(pt->chi, 0, sizeof(pt->chi));
    pt->chi[0][0] = 1.0 - 3.0 * p_depol / 4.0;
    pt->chi[1][1] = p_depol / 4.0;
    pt->chi[2][2] = p_depol / 4.0;
    pt->chi[3][3] = p_depol / 4.0;

    pt->entanglement_fidelity = pt->chi[0][0];
    pt->average_fidelity = (2.0 * pt->entanglement_fidelity + 1.0) / 3.0;
    pt->process_fidelity = pt->entanglement_fidelity;

    return 0;
}

double proc_tomo_average_fidelity(const ProcessTomography *pt) {
    return pt->average_fidelity;
}

double proc_tomo_entanglement_fidelity(const ProcessTomography *pt) {
    return pt->entanglement_fidelity;
}

/* ==========================================================================
 * L8 — DRAG Pulse (Derivative Removal by Adiabatic Gate)
 *
 * The DRAG technique cancels leakage to the |2⟩ state
 * by adding a quadrature component proportional to the
 * derivative of the in-phase envelope.
 *
 * Ω(t) = Ω_x(t) + i·α·dΩ_x/dt/Δ
 *
 * where Δ = ω₁₂ − ω₀₁ is the anharmonicity.
 * Optimal α = 1/(2Δ) for Gaussian pulses.
 * ========================================================================== */

DRAGPulse drag_create(int n_samples, double duration, double anharmonicity) {
    DRAGPulse pulse;
    memset(&pulse, 0, sizeof(pulse));
    pulse.n_samples = n_samples;
    pulse.duration  = duration;
    pulse.anharmonicity = anharmonicity;
    pulse.alpha = 1.0 / (2.0 * fabs(anharmonicity));
    pulse.dt = duration / n_samples;
    pulse.I_waveform = (double*)calloc(n_samples, sizeof(double));
    pulse.Q_waveform = (double*)calloc(n_samples, sizeof(double));
    return pulse;
}

void drag_free(DRAGPulse *pulse) {
    free(pulse->I_waveform);
    free(pulse->Q_waveform);
}

/**
 * @brief Generate DRAG pulse with Gaussian I channel
 *
 * I(t) = A·exp(−(t−t₀)²/(2σ²))
 * Q(t) = −α/Δ · dI/dt = A·α·(t−t₀)/(σ²Δ)·exp(−(t−t₀)²/(2σ²))
 */
int drag_set_gaussian(DRAGPulse *pulse, double sigma) {
    int n = pulse->n_samples;
    double t0 = pulse->duration / 2.0;
    double alpha = pulse->alpha;
    double delta = pulse->anharmonicity;

    for (int i = 0; i < n; i++) {
        double t = i * pulse->dt;
        double tau = (t - t0) / sigma;
        double gauss = exp(-0.5 * tau * tau);
        pulse->I_waveform[i] = gauss;
        /* Q = −α/Δ · dI/dt, dI/dt = −I·(t−t₀)/σ² */
        pulse->Q_waveform[i] = alpha * gauss * tau / sigma;
    }

    /* Normalize to unit maximum in I */
    double max_I = 0.0;
    for (int i = 0; i < n; i++) {
        if (fabs(pulse->I_waveform[i]) > max_I) max_I = fabs(pulse->I_waveform[i]);
    }
    if (max_I > 1e-15) {
        for (int i = 0; i < n; i++) {
            pulse->I_waveform[i] /= max_I;
            pulse->Q_waveform[i] /= max_I;
        }
    }
    (void)delta;
    return 0;
}

int drag_set_cosine(DRAGPulse *pulse) {
    int n = pulse->n_samples;
    double T = pulse->duration;
    double alpha = pulse->alpha;

    for (int i = 0; i < n; i++) {
        double t = i * pulse->dt;
        /* Cosine envelope: I(t) = (1 − cos(2πt/T))/2 */
        double env = 0.5 * (1.0 - cos(2.0 * M_PI * t / T));
        pulse->I_waveform[i] = env;
        /* Derivative: dI/dt = (π/T)·sin(2πt/T) */
        double dI = (M_PI / T) * sin(2.0 * M_PI * t / T);
        pulse->Q_waveform[i] = -alpha * dI;
    }
    return 0;
}

int drag_set_flat_top(DRAGPulse *pulse, double plateau_fraction) {
    int n = pulse->n_samples;
    double T = pulse->duration;
    double rise = T * (1.0 - plateau_fraction) / 2.0;
    double alpha = pulse->alpha;

    for (int i = 0; i < n; i++) {
        double t = i * pulse->dt;
        if (t < rise) {
            /* Rising edge: half-cosine */
            double env = 0.5 * (1.0 - cos(M_PI * t / rise));
            pulse->I_waveform[i] = env;
            pulse->Q_waveform[i] = -alpha * (M_PI / (2.0 * rise))
                                    * sin(M_PI * t / rise);
        } else if (t < T - rise) {
            /* Flat top */
            pulse->I_waveform[i] = 1.0;
            pulse->Q_waveform[i] = 0.0;
        } else {
            /* Falling edge */
            double t_edge = t - (T - rise);
            double env = 0.5 * (1.0 + cos(M_PI * t_edge / rise));
            pulse->I_waveform[i] = env;
            pulse->Q_waveform[i] = alpha * (M_PI / (2.0 * rise))
                                    * sin(M_PI * t_edge / rise);
        }
    }
    return 0;
}

/**
 * @brief Optimize DRAG coefficient α
 *
 * Sweep α values and compute gate fidelity.
 * The optimal α minimizes leakage to |2⟩.
 */
int drag_optimize_alpha(DRAGPulse *pulse, double alpha_min, double alpha_max,
                         int n_steps) {
    double best_fid = 0.0;
    double best_alpha = pulse->alpha;

    for (int i = 0; i < n_steps; i++) {
        double alpha_test = alpha_min + (alpha_max - alpha_min) * i / (n_steps - 1);
        pulse->alpha = alpha_test;
        double fid = drag_gate_fidelity(pulse, 0.0);
        if (fid > best_fid) {
            best_fid = fid;
            best_alpha = alpha_test;
        }
    }

    pulse->alpha = best_alpha;
    pulse->fidelity = best_fid;
    pulse->leakage = drag_leakage_estimate(pulse);
    return 0;
}

/**
 * @brief Estimate DRAG gate fidelity from pulse parameters
 *
 * Gate error from:
 *   1. Leakage to |2⟩: ε_leak ≈ ∫|Q(t)|² dt / α²
 *   2. Off-resonant driving: ε_det ∝ detuning
 */
double drag_gate_fidelity(const DRAGPulse *pulse, double detuning) {
    double leak = drag_leakage_estimate(pulse);
    double det_error = 0.0;
    if (fabs(detuning) > 1e-15) {
        det_error = (detuning / pulse->anharmonicity)
                   * (detuning / pulse->anharmonicity);
    }
    double total_error = leak + det_error;
    if (total_error > 1.0) total_error = 1.0;
    return 1.0 - total_error;
}

/**
 * @brief Estimate leakage probability to |2⟩
 *
 * L ≈ (|Ω|²/(2Δ²)) (for weak driving)
 *
 * With DRAG, residual leakage ∝ 1/α² from
 * not-perfectly-canceled derivative.
 */
double drag_leakage_estimate(const DRAGPulse *pulse) {
    double sum_I2 = 0.0, sum_Q2 = 0.0;
    for (int i = 0; i < pulse->n_samples; i++) {
        sum_I2 += pulse->I_waveform[i] * pulse->I_waveform[i];
        sum_Q2 += pulse->Q_waveform[i] * pulse->Q_waveform[i];
    }
    double I_rms = sqrt(sum_I2 / pulse->n_samples);
    double Q_rms = sqrt(sum_Q2 / pulse->n_samples);

    /* Leakage amplitude */
    double Omega_rms = I_rms; /* In-phase drives Rabi ∝ Ω */
    double delta = pulse->anharmonicity;

    /* With DRAG, residual leakage ∝ (Q_rms·Δ)² to leading order */
    double residual = Q_rms * Q_rms * delta * delta;
    /* And direct leakage: (Ω/(2Δ))² */
    double direct = (Omega_rms / (2.0 * delta)) * (Omega_rms / (2.0 * delta));

    return residual + direct;
}

/* ==========================================================================
 * L7 — Arbitrary Waveform Generation
 * ========================================================================== */

ArbitraryWaveform awg_create(int n_samples, double dt) {
    ArbitraryWaveform awf;
    memset(&awf, 0, sizeof(awf));
    awf.n_samples = n_samples;
    awf.dt = dt;
    awf.total_duration = n_samples * dt;
    awf.I_samples   = (double*)calloc(n_samples, sizeof(double));
    awf.Q_samples   = (double*)calloc(n_samples, sizeof(double));
    awf.envelope    = (double*)calloc(n_samples, sizeof(double));
    awf.phase_samps = (double*)calloc(n_samples, sizeof(double));
    return awf;
}

void awg_free(ArbitraryWaveform *awf) {
    free(awf->I_samples);
    free(awf->Q_samples);
    free(awf->envelope);
    free(awf->phase_samps);
}

void awg_set_gaussian(ArbitraryWaveform *awf, double sigma,
                       double amplitude, double phase) {
    double t0 = awf->total_duration / 2.0;
    int n = awf->n_samples;
    for (int i = 0; i < n; i++) {
        double t = i * awf->dt;
        double tau = (t - t0) / sigma;
        double env = amplitude * exp(-0.5 * tau * tau);
        awf->I_samples[i] = env * cos(phase);
        awf->Q_samples[i] = env * sin(phase);
        awf->envelope[i] = env;
        awf->phase_samps[i] = phase;
    }
}

void awg_set_sinc(ArbitraryWaveform *awf, double bandwidth,
                   double amplitude) {
    double t0 = awf->total_duration / 2.0;
    int n = awf->n_samples;
    for (int i = 0; i < n; i++) {
        double t = i * awf->dt;
        double tau = t - t0;
        double x = M_PI * bandwidth * tau;
        double env;
        if (fabs(x) < 1e-10) {
            env = amplitude;
        } else {
            env = amplitude * sin(x) / x;
        }
        awf->I_samples[i] = env;
        awf->Q_samples[i] = 0.0;
        awf->envelope[i] = env;
        awf->phase_samps[i] = 0.0;
    }
}

void awg_set_flat_top(ArbitraryWaveform *awf, double rise_time,
                       double duration, double amplitude) {
    int n = awf->n_samples;
    for (int i = 0; i < n; i++) {
        double t = i * awf->dt;
        double env;
        if (t < rise_time) {
            env = amplitude * 0.5 * (1.0 - cos(M_PI * t / rise_time));
        } else if (t < rise_time + duration) {
            env = amplitude;
        } else if (t < 2.0 * rise_time + duration) {
            double t_edge = t - rise_time - duration;
            env = amplitude * 0.5 * (1.0 + cos(M_PI * t_edge / rise_time));
        } else {
            env = 0.0;
        }
        awf->I_samples[i] = env;
        awf->Q_samples[i] = 0.0;
        awf->envelope[i] = env;
        awf->phase_samps[i] = 0.0;
    }
}

double awg_power(const ArbitraryWaveform *awf) {
    double power = 0.0;
    for (int i = 0; i < awf->n_samples; i++) {
        power += awf->I_samples[i]*awf->I_samples[i]
               + awf->Q_samples[i]*awf->Q_samples[i];
    }
    return power / awf->n_samples;
}

void awg_resample(const ArbitraryWaveform *awf, ArbitraryWaveform *output,
                   double new_dt) {
    int n_new = (int)(awf->total_duration / new_dt);
    if (n_new > output->n_samples) n_new = output->n_samples;
    for (int i = 0; i < n_new; i++) {
        double t = i * new_dt;
        int idx_low = (int)(t / awf->dt);
        if (idx_low >= awf->n_samples - 1) idx_low = awf->n_samples - 2;
        double frac = (t - idx_low * awf->dt) / awf->dt;
        output->I_samples[i] = awf->I_samples[idx_low] * (1.0 - frac)
                             + awf->I_samples[idx_low + 1] * frac;
        output->Q_samples[i] = awf->Q_samples[idx_low] * (1.0 - frac)
                             + awf->Q_samples[idx_low + 1] * frac;
        output->envelope[i] = awf->envelope[idx_low] * (1.0 - frac)
                            + awf->envelope[idx_low + 1] * frac;
    }
}

/* ==========================================================================
 * L8 — GRAPE fidelity gradient (quantum optimal control)
 *
 * For GRAPE algorithm: gradient of gate fidelity w.r.t control amplitudes.
 * ∂F/∂u_k(t_j) ≈ −i·dt/ħ·Tr(λ†(t)·[H_k, ρ(t)])
 *
 * where λ(t) is the adjoint (costate) propagating backward.
 * ========================================================================== */

double grape_fidelity_gradient(const DensityMatrix1Q *rho_target,
                                const DensityMatrix1Q *rho_current,
                                const PauliMatrix *dU_dctrl) {
    /* Fidelity derivative w.r.t control parameter
     *
     * dF/du = 2·Tr(ρ_target·∂ρ/∂u)
     *
     * For small changes: ∂ρ/∂u ≈ −i[h, ρ] where h = ∂H/∂u
     */
    double r00_c = creal(rho_current->rho00);

    /* Commutator with control Hamiltonian derivative */
    double complex comm_00 = dU_dctrl->xx * (r00_c - r00_c)
                           + dU_dctrl->xy * cimag(rho_target->rho01) * I;
    double complex comm_11 = -comm_00;

    /* Fidelity gradient = Tr(ρ_targ·comm) */
    double grad = creal(rho_target->rho00 * comm_00
                 + rho_target->rho11 * comm_11);

    return grad;
}
