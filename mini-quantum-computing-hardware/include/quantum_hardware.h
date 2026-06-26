/**
 * @file quantum_hardware.h
 * @brief Core definitions for superconducting quantum computing hardware
 *
 * Covers: L1 Definitions — qubit types, superconducting circuits,
 *   Pauli matrices, Bloch sphere, density matrix, physical constants
 *
 * Reference: Devoret & Schoelkopf, Science 339, 1169 (2013)
 *            DiVincenzo, Fortschr. Phys. 48, 771 (2000)
 *            MIT 8.511 — Superconducting Qubits
 *
 * @note All structs correspond to physically measurable quantities.
 *       Each typedef maps to a distinct knowledge point (L1).
 */

#ifndef QUANTUM_HARDWARE_H
#define QUANTUM_HARDWARE_H

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

/* ==========================================================================
 * L1 — Physical Constants (CODATA 2018 / NIST)
 * ========================================================================== */

/** Reduced Planck constant (J·s) */
#define QHW_HBAR  1.054571817e-34

/** Electron charge magnitude (C) */
#define QHW_E     1.602176634e-19

/** Magnetic flux quantum Φ₀ = h/(2e)  (Wb) */
#define QHW_PHI_0 2.067833848e-15

/** Boltzmann constant (J/K) */
#define QHW_KB    1.380649e-23

/** Vacuum permittivity ε₀ (F/m) */
#define QHW_EPSILON_0 8.8541878128e-12

/** Josephson constant K_J = 2e/h (Hz/V) */
#define QHW_KJ    4.835978484e14

/** von Klitzing constant R_K = h/e² (Ω) */
#define QHW_RK    2.581280745e4

/* ==========================================================================
 * L1 — Quantum State Representations (typedefs for core definitions)
 * ========================================================================== */

/**
 * @brief Single-qubit pure state: |ψ⟩ = α|0⟩ + β|1⟩
 *
 * Normalization: |α|² + |β|² = 1.
 * Global phase is irrelevant — 2 real degrees of freedom → Bloch sphere.
 */
typedef struct {
    double complex alpha;   /**< Amplitude of |0⟩ component */
    double complex beta;    /**< Amplitude of |1⟩ component */
} QubitState;

/**
 * @brief Two-qubit state in computational basis
 *
 * |ψ⟩ = c00|00⟩ + c01|01⟩ + c10|10⟩ + c11|11⟩
 * Entanglement measure: concurrence.
 */
typedef struct {
    double complex c00, c01, c10, c11;
} TwoQubitState;

/**
 * @brief Single-qubit density matrix ρ (2×2 complex Hermitian, Tr(ρ)=1)
 *
 * ρ = (1/2)(I + r·σ),  |r| ≤ 1 (Bloch vector)
 * Pure state ⇔ |r| = 1, Mixed state ⇔ |r| < 1.
 */
typedef struct {
    double complex rho00;   /**< ⟨0|ρ|0⟩ */
    double complex rho01;   /**< ⟨0|ρ|1⟩ */
    double complex rho10;   /**< ⟨1|ρ|0⟩ = rho01* (must be ensured) */
    double complex rho11;   /**< ⟨1|ρ|1⟩ */
} DensityMatrix1Q;

/**
 * @brief Bloch sphere vector r = (rx, ry, rz)
 *
 * Maps SU(2) to SO(3): any single-qubit unitary is a rotation on Bloch sphere.
 */
typedef struct {
    double rx, ry, rz;
} BlochVector;

/* ==========================================================================
 * L1 — Pauli Matrices & Clifford Algebra
 * ========================================================================== */

/**
 * @brief Pauli matrix representation (2×2 complex)
 *
 * σ_x = [[0,1],[1,0]], σ_y = [[0,-i],[i,0]], σ_z = [[1,0],[0,-1]]
 * Together with identity they span all single-qubit observables.
 */
typedef struct {
    double complex xx, xy, yx, yy;
} PauliMatrix;

/* ==========================================================================
 * L1 — Superconducting Qubit Types
 * ========================================================================== */

typedef enum {
    QUBIT_TYPE_CHARGE,       /**< Cooper pair box — charge regime */
    QUBIT_TYPE_TRANSMON,     /**< Transmon — EJ ≫ EC, charge-insensitive */
    QUBIT_TYPE_FLUX,         /**< Flux qubit — persistent current states */
    QUBIT_TYPE_FLUXONIUM,    /**< Fluxonium — large shunt inductance */
    QUBIT_TYPE_PHASE,        /**< Phase qubit — current-biased JJ */
    QUBIT_TYPE_XMON,         /**< Cross-shaped transmon (Google/Martinis) */
    QUBIT_TYPE_2D_TRANSMON,  /**< 2D transmon (Yale/Schoelkopf) */
    QUBIT_TYPE_C_SHUNT_FLUX  /**< Capacitively-shunted flux qubit */
} QubitType;

/**
 * @brief Physical parameters of a superconducting qubit
 *
 * Represents the complete description of a single superconducting
 * qubit in the circuit QED architecture.  Maps to Devoret et al.
 * circuit quantization framework.
 */
typedef struct {
    QubitType type;              /**< Qubit topology */
    double E_J;                  /**< Josephson energy (Joules) */
    double E_C;                  /**< Charging energy (Joules) */
    double E_L;                  /**< Inductive energy (Joules), flux qubits only */
    double omega_01;             /**< |0⟩→|1⟩ transition frequency (rad/s) */
    double omega_12;             /**< |1⟩→|2⟩ transition frequency (rad/s) */
    double anharmonicity;        /**< α = ω12 − ω01 (Hz, rad/s units) */
    double T1;                   /**< Relaxation time (seconds) */
    double T2;                   /**< Dephasing time (seconds) */
    double T2_star;              /**< Ramsey dephasing time (seconds) */
    double T_phi;                /**< Pure dephasing time (seconds) */
    double qubit_capacitance;    /**< Total qubit capacitance (F) */
    double junction_capacitance; /**< JJ capacitance C_J (F) */
    double shunt_capacitance;    /**< Shunt capacitance C_S (F) */
    double I_c;                  /**< Critical current (A) */
    double L_J;                  /**< Josephson inductance (H) */
    double delta;                /**< Superconducting gap Δ (Joules) */
    double temperature;          /**< Operating temperature (K) */
} SuperconductingQubit;

/**
 * @brief Josephson junction model parameters
 *
 * Governs the nonlinear inductance that enables qubit operation.
 * JJ is the essential nonlinear element.
 */
typedef struct {
    double I_c;            /**< Critical current (A) */
    double C_J;            /**< Junction self-capacitance (F) */
    double R_N;            /**< Normal-state resistance (Ω) */
    double I_cR_N;         /**< I_c·R_N product (V) — Ambegaokar-Baratoff */
    double gap_energy;     /**< Superconducting gap Δ (Joules) */
    double plasma_freq;    /**< JJ plasma frequency ω_p (rad/s) */
    double McCumber;       /**< McCumber parameter β_c */
    int is_SIS;            /**< 1 = SIS junction, 0 = SNS */
    double junction_area;  /**< Physical junction area (m²) */
    double J_c;            /**< Critical current density (A/m²) */
} JosephsonJunction;

/* ==========================================================================
 * L2 — Core Concept: DiVincenzo Criteria (with formal weight)
 * ========================================================================== */

/**
 * @brief DiVincenzo's 5+2 criteria for physical quantum computing
 *
 * DiVincenzo, Fortschr. Phys. 48, 771 (2000)
 *
 * Criteria 1-5 are necessary for quantum computation.
 * Criteria 6-7 are necessary for quantum communication.
 */
typedef struct {
    int scalable_qubits;            /**< C1: Well-characterized scalable qubits */
    int qubit_initialization;       /**< C2: Initialize to |00...0⟩ */
    int long_coherence;             /**< C3: T2 ≫ T_gate (long decoherence time) */
    int universal_gate_set;         /**< C4: Universal set of quantum gates */
    int qubit_specific_measurement; /**< C5: Qubit-specific measurement */
    int flying_qubits;              /**< C6: Interconvert stationary/flying qubits */
    int faithful_transmission;      /**< C7: Faithful transmission of flying qubits */
} DiVincenzoCriteria;

/* ==========================================================================
 * L3 — Mathematical Structure: Circuit Hamiltonian
 * ========================================================================== */

/**
 * @brief Circuit QED Hamiltonian parameters
 *
 * H = ħω_r a†a + ħω_q σ_z/2 + ħg(a†σ⁻ + aσ⁺)
 *
 * The Jaynes-Cummings Hamiltonian with dispersive shift χ.
 */
typedef struct {
    double omega_r;    /**< Cavity (resonator) frequency (rad/s) */
    double omega_q;    /**< Qubit frequency (rad/s) */
    double g;          /**< Coupling strength (rad/s) */
    double chi;        /**< Dispersive shift χ = g²/Δ (rad/s) */
    double Delta;      /**< Detuning Δ = ω_q − ω_r (rad/s) */
    double kappa;      /**< Cavity decay rate (rad/s) */
    double gamma;      /**< Qubit decay rate (rad/s) */
    int n_crit;        /**< Critical photon number n_crit = Δ²/(4g²) */
    int dispersive;    /**< 1 if |Δ| ≫ g, in dispersive regime */
} CircuitQEDParams;

/* ==========================================================================
 * L3 — Gate Representation
 * ========================================================================== */

/** Single-qubit gate type based on generator */
typedef enum {
    GATE_I,       /**< Identity */
    GATE_X,       /**< Pauli-X (NOT) */
    GATE_Y,       /**< Pauli-Y */
    GATE_Z,       /**< Pauli-Z */
    GATE_H,       /**< Hadamard */
    GATE_S,       /**< Phase S = √Z */
    GATE_T,       /**< π/8 gate T = ⁴√Z */
    GATE_SX,      /**< √X */
    GATE_RX,      /**< Rotation around X axis by angle θ */
    GATE_RY,      /**< Rotation around Y axis by angle θ */
    GATE_RZ       /**< Rotation around Z axis by angle θ */
} SingleQubitGateType;

/** Two-qubit gate type */
typedef enum {
    TWOQ_GATE_CZ,     /**< Controlled-Z */
    TWOQ_GATE_CNOT,   /**< Controlled-NOT */
    TWOQ_GATE_SWAP,   /**< SWAP */
    TWOQ_GATE_iSWAP,  /**< iSWAP */
    TWOQ_GATE_CR,     /**< Cross-resonance (ZX interaction) */
    TWOQ_GATE_MS,     /**< Mølmer-Sørensen (XX interaction) */
    TWOQ_GATE_CZ_vZ,  /**< CZ with virtual-Z rotations */
    TWOQ_GATE_fSim,   /**< Fermionic simulation gate */
    TWOQ_GATE_ISWAP   /**< √iSWAP */
} TwoQubitGateType;

/**
 * @brief Single-qubit gate represented as 2×2 unitary matrix
 */
typedef struct {
    SingleQubitGateType type;
    double complex u00, u01, u10, u11;
    double gate_time;      /**< Gate duration (seconds) */
    double fidelity;       /**< Gate fidelity (0–1) */
    double leakage;        /**< Leakage to |2⟩ state probability */
} SingleQubitGate;

/**
 * @brief Two-qubit gate represented as 4×4 unitary matrix
 */
typedef struct {
    TwoQubitGateType type;
    double complex U[4][4];
    double gate_time;      /**< Gate duration (seconds) */
    double fidelity;       /**< Gate fidelity (0–1) */
    double conditional_phase; /**< Accumulated conditional phase (rad) */
} TwoQubitGate;

/* ==========================================================================
 * L5 — Randomized Benchmarking (RB) Data Structure
 * ========================================================================== */

/**
 * @brief RB experiment result for estimating average gate fidelity
 *
 * Clifford-group RB protocol (Knill et al., PRA 77, 012307, 2008).
 * Sequence fidelity F(m) = A·p^m + B, gate fidelity F_g = (1+p)/2.
 */
typedef struct {
    int n_cliffords;          /**< Number of Cliffords per sequence */
    int n_sequences;          /**< Number of random sequences */
    double *clifford_lengths; /**< Array of sequence lengths */
    double *fidelities;       /**< Measured fidelity at each length */
    double p;                 /**< Depolarizing parameter (fitted) */
    double A;                 /**< SPAM coefficient */
    double B;                 /**< Asymptotic fidelity */
    double avg_gate_fidelity; /**< Average gate fidelity F_g = (1+p)/2 */
    double avg_gate_error;    /**< r = 1 − F_g = (d-1)(1-p)/d, d=2^n */
} RBResult;

/* ==========================================================================
 * L4 — Quantum Limit of Amplification
 * ========================================================================== */

/**
 * @brief Quantum-limited amplifier parameters
 *
 * Caves, PRD 26, 1817 (1982): phase-insensitive amplifier
 * adds at least ½ photon of noise (standard quantum limit).
 */
typedef struct {
    double gain;             /**< Amplifier gain G (power) */
    double added_noise;      /**< Added noise quanta n_added */
    double SQL_noise;        /**< SQL = (1 − 1/G)/2 ≈ ½ quanta */
    int quantum_limited;     /**< 1 if within 1 dB of SQL */
    double noise_temperature;/**< System noise temperature (K) */
    double bandwidth;        /**< Amplifier bandwidth (Hz) */
    double saturation_power; /**< 1 dB compression point (W) */
} QuantumAmplifier;

/* ==========================================================================
 * API — Core Functions (declared here, implemented in src/)
 * ========================================================================== */

/* ---------- L1: State Initialization & Manipulation ---------- */
QubitState    qubit_init(double complex alpha, double complex beta);
QubitState    qubit_zero(void);
QubitState    qubit_one(void);
QubitState    qubit_plus(void);
QubitState    qubit_minus(void);
QubitState    qubit_plus_i(void);
QubitState    qubit_minus_i(void);
double        qubit_fidelity(const QubitState *a, const QubitState *b);
int           qubit_is_normalized(const QubitState *s, double tol);
void          qubit_normalize(QubitState *s);

/* ---------- L1: Bloch Sphere ---------- */
BlochVector   bloch_from_state(const QubitState *s);
QubitState    bloch_to_state(const BlochVector *v);
double        bloch_norm(const BlochVector *v);
BlochVector   bloch_rotate(const BlochVector *v, double theta,
                           double nx, double ny, double nz);

/* ---------- L1: Pauli Matrices ---------- */
PauliMatrix   pauli_x(void);
PauliMatrix   pauli_y(void);
PauliMatrix   pauli_z(void);
PauliMatrix   pauli_identity(void);
PauliMatrix   pauli_commutator(const PauliMatrix *A, const PauliMatrix *B);
PauliMatrix   pauli_anticommutator(const PauliMatrix *A, const PauliMatrix *B);
double        pauli_expectation(const PauliMatrix *P, const QubitState *s);
double        pauli_trace(const PauliMatrix *P);

/* ---------- L1: Density Matrix ---------- */
DensityMatrix1Q density_from_state(const QubitState *psi);
double          density_purity(const DensityMatrix1Q *rho);
double          density_von_neumann_entropy(const DensityMatrix1Q *rho);
BlochVector     density_bloch_vector(const DensityMatrix1Q *rho);
DensityMatrix1Q density_mixed(double p); /* p = probability of |0⟩ */

/* ---------- L2: Superconducting Qubit Parameters ---------- */
SuperconductingQubit transmon_init(double E_J, double E_C, double temp);
SuperconductingQubit fluxonium_init(double E_J, double E_C, double E_L, double temp);
SuperconductingQubit cooper_pair_box_init(double E_J, double E_C, double n_g, double temp);
double qubit_omega_01(const SuperconductingQubit *qubit);
double qubit_anharmonicity(const SuperconductingQubit *qubit);
double qubit_charge_dispersion(const SuperconductingQubit *qubit, int level);
double qubit_flux_sensitivity(const SuperconductingQubit *qubit, double Phi_ext);
double qubit_coherence_limit_T1(const SuperconductingQubit *qubit, double Q_dielectric);
double qubit_purcell_limit(const SuperconductingQubit *qubit, const CircuitQEDParams *cqed);
double transmon_EJ_EC_ratio(const SuperconductingQubit *qubit);

/* ---------- L3: Josephson Junction Physics ---------- */
JosephsonJunction jj_init(double I_c, double C_J, double R_N, double gap, int is_SIS);
double jj_current_phase(const JosephsonJunction *jj, double phi);
double jj_voltage_phase(const JosephsonJunction *jj, double dphi_dt);
double jj_inductance(const JosephsonJunction *jj, double phi);
double jj_energy(const JosephsonJunction *jj, double phi);
double jj_plasma_frequency(const JosephsonJunction *jj);
double jj_ambegaokar_baratoff(const JosephsonJunction *jj);
double jj_rsj_voltage(const JosephsonJunction *jj, double I_bias, double dt);

/* ---------- L3: Circuit QED ---------- */
CircuitQEDParams cqed_init(double omega_r, double omega_q, double g,
                           double kappa, double gamma);
double cqed_dispersive_shift(const CircuitQEDParams *cqed);
double cqed_critical_photon_number(const CircuitQEDParams *cqed);
int    cqed_is_dispersive(const CircuitQEDParams *cqed);
double cqed_vacuum_rabi_splitting(const CircuitQEDParams *cqed);
double cqed_readout_signal(const CircuitQEDParams *cqed, int qubit_state,
                           double probe_power);

/* ---------- L4: Gate Operations ---------- */
SingleQubitGate sqgate_create(SingleQubitGateType type, double theta);
TwoQubitGate     tqgate_create(TwoQubitGateType type, double theta);
QubitState       sqgate_apply(const SingleQubitGate *gate, const QubitState *psi);
TwoQubitState    tqgate_apply(const TwoQubitGate *gate, const TwoQubitState *psi);
SingleQubitGate  sqgate_rx(double theta);
SingleQubitGate  sqgate_ry(double theta);
SingleQubitGate  sqgate_rz(double theta);
SingleQubitGate  sqgate_hadamard(void);
SingleQubitGate  sqgate_phase(void);
SingleQubitGate  sqgate_t(void);
SingleQubitGate  sqgate_sx(void);
TwoQubitGate     tqgate_cnot(void);
TwoQubitGate     tqgate_cz(void);
TwoQubitGate     tqgate_swap(void);
TwoQubitGate     tqgate_iswap(void);
double           sqgate_fidelity_estimate(const SingleQubitGate *gate,
                                          double T1, double T2);

/* ---------- L4: T1, T2, Decoherence ---------- */
double qubit_T1_from_Purcell(const SuperconductingQubit *q,
                             const CircuitQEDParams *cqed);
double qubit_T_phi_from_1f_noise(double A_phi, double omega_low,
                                 double omega_high);
double qubit_T2_from_T1_Tphi(double T1, double T_phi);
double qubit_T2_star_from_T2(double T2, double T2_echo);
double qubit_T1_dielectric_loss(const SuperconductingQubit *q,
                                double tan_delta, double omega);
double qubit_T1_quasiparticle(const SuperconductingQubit *q,
                              double x_qp, double Delta_aluminum);

/* ---------- L4: DiVincenzo Criteria ---------- */
DiVincenzoCriteria di_vincenzo_evaluate(const SuperconductingQubit *qubit,
                                         double gate_time,
                                         int n_qubits_available,
                                         int has_readout,
                                         int has_flying_qubits);
int di_vincenzo_score(const DiVincenzoCriteria *criteria);

/* ---------- L5: Randomized Benchmarking ---------- */
RBResult rb_init(int n_cliffords, int n_sequences);
void     rb_free(RBResult *res);
int      rb_fit_exponential(RBResult *res);
double   rb_gate_error_from_p(double p, int n_qubits);
void     rb_sample_clifford_lengths(RBResult *res, int max_length);

/* ---------- L5: Master Equation (Lindblad) ---------- */
void lindblad_step(DensityMatrix1Q *rho, double omega_q,
                   double T1, double T_phi, double dt);
void lindblad_evolve(DensityMatrix1Q *rho, double omega_q,
                     double T1, double T_phi, double dt, int n_steps);
void lindblad_with_drive(DensityMatrix1Q *rho, double omega_q,
                         double Omega_Rabi, double omega_drive,
                         double detuning, double T1, double T_phi,
                         double dt, int n_steps);

/* ---------- L5: Rabi Oscillations ---------- */
double rabi_frequency(double dipole_moment, double E_field);
double rabi_population_excited(double Omega_R, double t, double detuning);
double rabi_generalized_population(double Omega_R, double t,
                                   double detuning, double gamma);

/* ---------- L6: Surface Code ---------- */
void surface_code_plaquette_operators(int d, double *A_p, double *B_p);
int  surface_code_error_syndrome(const int *stabilizers, int n_stabs,
                                  const int *syndrome);
int  surface_code_minimum_distance(int logical_error_rate, int d,
                                   double p_phys);
void surface_code_threshold_estimate(double **p_L_array,
                                     int n_sizes, const int *distances,
                                     double *p_threshold);

/* ---------- L7: Qubit Readout ---------- */
double readout_SNR(const CircuitQEDParams *cqed, double probe_power,
                   double integration_time);
double readout_fidelity(double SNR, double threshold);
double readout_assignment_error(double SNR);
double readout_separation_fidelity(double I0, double Q0,
                                   double I1, double Q1, double sigma);
int    readout_optimal_threshold(double mu0, double mu1, double sigma);

/* ---------- L8: Advanced — Bosonic Codes ---------- */
double cat_code_overlap(double alpha, int even_odd_parity);
double cat_code_photon_loss_rate(double alpha, double kappa, int code_type);
double gkp_code_squeezing_parameter(double Delta_dB);

/* ---------- L8: Quantum Optimal Control (GRAPE basics) ---------- */
double grape_fidelity_gradient(const DensityMatrix1Q *rho_target,
                               const DensityMatrix1Q *rho_current,
                               const PauliMatrix *dU_dctrl);

#endif /* QUANTUM_HARDWARE_H */
