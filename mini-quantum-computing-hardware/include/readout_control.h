/**
 * @file readout_control.h
 * @brief Qubit readout and control — dispersive measurement, drive, tune-up
 *
 * Covers: L7 Applications — qubit readout,
 *   L8 Advanced — quantum control, optimal pulses
 *
 * Reference: Blais et al., PRA 69, 062320 (2004)
 *            Wallraff et al., Nature 431, 162 (2004)
 *            MIT 8.511 — Circuit QED
 */

#ifndef READOUT_CONTROL_H
#define READOUT_CONTROL_H

#include "quantum_hardware.h"

/* ==========================================================================
 * L7 — Readout Signal Chain
 * ========================================================================== */

/**
 * @brief IQ mixer — quadrature modulation/demodulation
 *
 * Generates microwave pulses at qubit frequency:
 * V(t) = I(t)cos(ωt) + Q(t)sin(ωt)
 */
typedef struct {
    double LO_freq;     /**< Local oscillator frequency (Hz) */
    double LO_power;    /**< LO power (dBm) */
    double image_rejection; /**< Image rejection ratio (dB) */
    double I_offset;    /**< DC offset in I channel (V) */
    double Q_offset;    /**< DC offset in Q channel (V) */
    double I_Q_skew;    /**< Phase skew between I and Q (rad) */
} IQMixer;

/**
 * @brief Readout pulse parameters
 *
 * Dispersive readout: probe the cavity at ω_r,
 * phase response depends on qubit state via χ shift.
 */
typedef struct {
    double freq;           /**< Probe frequency (Hz) */
    double amplitude;      /**< Probe amplitude (V or √photons) */
    double duration;       /**< Pulse duration (s) */
    double rise_time;      /**< Pulse rise/fall time (s) */
    double delta_f;        /**< Detuning from cavity ω_r (Hz) */
    int    shape;          /**< 0=square, 1=Gaussian, 2=flat-top, 3=DRAG */
    double phase;          /**< Initial phase (rad) */
    int    n_average;      /**< Number of averages per point */
} ReadoutPulse;

/**
 * @brief Readout result after IQ quadrature demodulation
 */
typedef struct {
    double I_val;        /**< In-phase component (V or ADC counts) */
    double Q_val;        /**< Quadrature component (V or ADC counts) */
    double magnitude;    /**< √(I²+Q²) */
    double phase;        /**< atan2(Q, I) */
    double SNR;          /**< Signal-to-noise ratio */
    int    assigned_state; /**< 0 or 1 after thresholding */
    double confidence;   /**< Assignment confidence (0–1) */
} ReadoutResult;

/**
 * @brief IQ blobs for state discrimination
 *
 * Gaussian distributions in IQ plane with means μ₀, μ₁
 * and covariance matrix Σ.
 */
typedef struct {
    double I0_mean, Q0_mean;    /**< |0⟩ state cloud center */
    double I1_mean, Q1_mean;    /**< |1⟩ state cloud center */
    double sigma_I, sigma_Q;    /**< RMS noise in each quadrature */
    double cov_IQ;              /**< Covariance between I and Q */
    double separation;          /**< |μ₁ − μ₀|/σ */
    double assignment_fidelity; /**< 1 − ½erfc(separation/√8) */
} ReadoutCloud;

/* ==========================================================================
 * L7 — Qubit Drive
 * ========================================================================== */

/**
 * @brief Driven qubit parameters
 *
 * Under microwave drive at frequency ω_d with amplitude Ω:
 * H_drive = (ħΩ/2) [σₓ cos(ω_d t) + σ_y sin(ω_d t)]
 */
typedef struct {
    double omega_d;         /**< Drive frequency (rad/s) */
    double Omega_Rabi;      /**< Rabi frequency (rad/s) */
    double pulse_amplitude; /**< Pulse amplitude in volts at source */
    double detuning;        /**< Δ = ω_q − ω_d (rad/s) */
    double phase;           /**< Drive phase (rad) */
    int    quadrature;      /**< 0=X drive, 1=Y drive */
} QubitDrive;

/**
 * @brief Ramsey fringe experiment
 *
 * Two π/2 pulses separated by time τ.
 * P_excited(τ) = ½[1 + cos(Δ·τ) exp(−τ/T2*)]
 */
typedef struct {
    double *tau_values;       /**< Array of delay times (s) */
    double *P_excited;        /**< Measured excited state probability */
    int     n_points;
    double  delta_fitted;     /**< Fitted detuning (rad/s) */
    double  T2_star_fitted;   /**< Fitted T₂* (s) */
    double  contrast;         /**< Fringe contrast = exp(−τ/T2*) */
} RamseyExperiment;

/**
 * @brief Rabi experiment
 *
 * Gaussian pulse of varying amplitude/duration:
 * P_excited(t) = (Ω/Ω_R)² sin²(Ω_R·t/2)
 * with Ω_R = √(Ω² + Δ²)
 */
typedef struct {
    double *pulse_lengths;    /**< Array of pulse durations (s) */
    double *P_excited;        /**< Measured excited state probability */
    int     n_points;
    double  Omega_R_fitted;   /**< Fitted Rabi frequency (rad/s) */
    double  pi_pulse_time;    /**< π-pulse time = π/Ω_R */
    double  pi_half_pulse_time; /**< π/2-pulse time */
} RabiExperiment;

/* ==========================================================================
 * L7 — Randomized Benchmarking
 * ========================================================================== */

typedef struct {
    int     *clifford_group;  /**< Array of n Cliffords applied */
    int      n_cliffords;
    double   survival_prob;   /**< |⟨ψ₀|ψ_final⟩|² */
    double  *gate_sequence;   /**< Flattened sequence of physical gates */
    int      sequence_length;
    int      recovery_idx;    /**< Index of recovery Clifford */
} RBSequence;

/* ==========================================================================
 * L5 — Quantum State Tomography
 * ========================================================================== */

/**
 * @brief Single-qubit state tomography
 *
 * Measures ⟨X⟩, ⟨Y⟩, ⟨Z⟩ from three measurement bases.
 * Reconstructs ρ via linear inversion or MLE.
 */
typedef struct {
    double X_expectation;    /**< tr(ρσₓ) */
    double Y_expectation;    /**< tr(ρσ_y) */
    double Z_expectation;    /**< tr(ρσ_z) */
    double purity;           /**< tr(ρ²) */
    double fidelity_to_target;
    DensityMatrix1Q reconstructed;
    int    physical;         /**< 1 if eigenvalues ≥ 0 */
} StateTomography;

/**
 * @brief Clifford-group single-qubit process tomography
 *
 * Characterizes a quantum process ε by its χ-matrix.
 * Measured via input states {|0⟩,|1⟩,|+⟩,|+i⟩} × output measurements.
 */
typedef struct {
    double chi[4][4];         /**< Process χ-matrix (4×4 real) */
    double process_fidelity;  /**< F_proc = tr(χ χ_ideal) */
    double entanglement_fidelity;
    double average_fidelity;  /**< F_avg = (d·F_ent + 1)/(d+1) */
} ProcessTomography;

/* ==========================================================================
 * L8 — Optimal Control (DRAG / GRAPE basics)
 * ========================================================================== */

/**
 * @brief DRAG (Derivative Removal by Adiabatic Gate) pulse
 *
 * Reduces leakage to |2⟩ by adding quadrature component:
 * Ω(t) = Ω_x(t) + i·α·dΩ_x/dt/Δ
 *
 * Motzoi et al., PRL 103, 110501 (2009)
 */
typedef struct {
    double *I_waveform;    /**< In-phase envelope Ω_x(t) */
    double *Q_waveform;    /**< Quadrature envelope Ω_y(t) = α·dΩ_x/dt/α */
    int     n_samples;
    double  dt;            /**< Sample spacing (s) */
    double  alpha;         /**< DRAG coefficient */
    double  anharmonicity; /**< α_qubit = ω12−ω01 (rad/s) */
    double  duration;      /**< Total pulse duration (s) */
    double  fidelity;      /**< Simulated gate fidelity */
    double  leakage;       /**< Leakage to |2⟩ */
} DRAGPulse;

/**
 * @brief Digital pulse representation (arbitrary waveform generator)
 */
typedef struct {
    double *I_samples;      /**< In-phase samples */
    double *Q_samples;      /**< Quadrature samples */
    double *envelope;       /**< Amplitude envelope |Ω(t)| */
    double *phase_samps;    /**< Phase φ(t) = atan2(Q, I) */
    int     n_samples;
    double  dt;
    double  total_duration;
} ArbitraryWaveform;

/* ==========================================================================
 * API Functions
 * ========================================================================== */

/* ---------- Readout Signal Chain (L7) ---------- */
IQMixer         iq_mixer_init(double LO_freq, double LO_power);
void            iq_mixer_generate(const IQMixer *mixer,
                                  const double *I_baseband,
                                  const double *Q_baseband,
                                  int n_samples, double dt,
                                  double *rf_signal);
void            iq_mixer_demodulate(const IQMixer *mixer,
                                    const double *rf_signal,
                                    int n_samples, double dt,
                                    double *I_baseband,
                                    double *Q_baseband);

ReadoutPulse    readout_pulse_init(double freq, double amplitude,
                                    double duration);
ReadoutResult   readout_measure(const CircuitQEDParams *cqed,
                                 int qubit_state,
                                 const ReadoutPulse *pulse,
                                 double noise_sigma);
ReadoutCloud    readout_cloud_from_results(const ReadoutResult *results,
                                            int n_shots);
double          readout_optimal_threshold_snr(const ReadoutCloud *cloud);
int             readout_assign_state(double Ival, double Qval,
                                      const ReadoutCloud *cloud);
double          readout_assignment_fidelity(const ReadoutCloud *cloud);

/* ---------- Qubit Drive (L4) ---------- */
QubitDrive      qubit_drive_init(double omega_q, double Omega_Rabi,
                                  double phase_deg);
void            qubit_drive_apply(const QubitDrive *drive,
                                  double t, double dt,
                                  QubitState *psi);
void            qubit_drive_pulse(const QubitDrive *drive,
                                  double duration, int n_steps,
                                  QubitState *psi);

/* ---------- Ramsey / Rabi (L6) ---------- */
RamseyExperiment ramsey_init(int n_points, double tau_max);
void             ramsey_free(RamseyExperiment *exp);
void             ramsey_simulate(RamseyExperiment *exp, double detuning,
                                  double T2_star);
int              ramsey_fit(RamseyExperiment *exp);
double           ramsey_estimate_freq(RamseyExperiment *exp);

RabiExperiment   rabi_init(int n_points, double t_max);
void             rabi_free(RabiExperiment *exp);
void             rabi_simulate(RabiExperiment *exp, double Omega_R,
                                double detuning);
int              rabi_fit(RabiExperiment *exp);
double           rabi_estimate_pi_pulse(const RabiExperiment *exp);

/* ---------- Randomized Benchmarking (L7) ---------- */
RBSequence       rb_sequence_create(int n_cliffords);
void             rb_sequence_free(RBSequence *seq);
int              rb_sequence_clifford_inverse(const RBSequence *seq,
                                               int *recovery_clifford);
void             rb_simulate_sequence(QubitState *psi,
                                       const RBSequence *seq,
                                       double gate_error);
double           rb_sequence_fidelity(const QubitState *psi_ideal,
                                       const QubitState *psi_actual);

/* ---------- State Tomography (L5) ---------- */
StateTomography  state_tomo_init(void);
void             state_tomo_add_measurement(StateTomography *st,
                                             int basis, double outcome);
int              state_tomo_reconstruct_linear(StateTomography *st);
int              state_tomo_reconstruct_MLE(StateTomography *st,
                                             int max_iter);
double           state_tomo_fidelity(const StateTomography *st,
                                      const QubitState *target);
int              state_tomo_is_valid(const StateTomography *st);

/* ---------- Process Tomography (L5) ---------- */
ProcessTomography proc_tomo_init(void);
void              proc_tomo_set_preparation(ProcessTomography *pt,
                                             int prep_state);
void              proc_tomo_set_measurement(ProcessTomography *pt,
                                             int meas_basis, double result);
int               proc_tomo_reconstruct(ProcessTomography *pt);
double            proc_tomo_average_fidelity(const ProcessTomography *pt);
double            proc_tomo_entanglement_fidelity(const ProcessTomography *pt);

/* ---------- DRAG Pulse (L8) ---------- */
DRAGPulse    drag_create(int n_samples, double duration, double anharmonicity);
void         drag_free(DRAGPulse *pulse);
int          drag_set_gaussian(DRAGPulse *pulse, double sigma);
int          drag_set_cosine(DRAGPulse *pulse);
int          drag_set_flat_top(DRAGPulse *pulse, double plateau_fraction);
int          drag_optimize_alpha(DRAGPulse *pulse, double alpha_min,
                                  double alpha_max, int n_steps);
double       drag_gate_fidelity(const DRAGPulse *pulse, double detuning);
double       drag_leakage_estimate(const DRAGPulse *pulse);

/* ---------- Arbitrary Waveform Generation (L7) ---------- */
ArbitraryWaveform awg_create(int n_samples, double dt);
void              awg_free(ArbitraryWaveform *awf);
void              awg_set_gaussian(ArbitraryWaveform *awf, double sigma,
                                    double amplitude, double phase);
void              awg_set_sinc(ArbitraryWaveform *awf, double bandwidth,
                                double amplitude);
void              awg_set_flat_top(ArbitraryWaveform *awf,
                                    double rise_time, double duration,
                                    double amplitude);
double            awg_power(const ArbitraryWaveform *awf);
void              awg_resample(const ArbitraryWaveform *awf,
                                ArbitraryWaveform *output, double new_dt);

#endif /* READOUT_CONTROL_H */
