/**
 * @file josephson.h
 * @brief Josephson junction physics — RCSJ model, noise, I-V characteristics
 *
 * Covers: L3 Mathematical Structures — Josephson equations,
 *   L4 Fundamental Laws — dc/ac Josephson effect,
 *   L6 Canonical Systems — RCSJ model, Shapiro steps
 *
 * Reference: Josephson, Phys. Lett. 1, 251 (1962)
 *            Likharev, Dynamics of Josephson Junctions and Circuits (1986)
 *            Tinkham, Introduction to Superconductivity (2004)
 *            MIT 8.511 — Josephson junction devices
 */

#ifndef JOSEPHSON_H
#define JOSEPHSON_H

#include "quantum_hardware.h"

/* ==========================================================================
 * L3 — RCSJ (Resistively and Capacitively Shunted Junction) Model
 * ========================================================================== */

/**
 * @brief RCSJ model: the standard model for JJ dynamics
 *
 * I_bias = I_c sin(φ) + V/R + C dV/dt
 * Equivalent mechanical analogy: particle in tilted washboard potential
 * U(φ) = −E_J cos(φ) − (ħI_bias/2e) φ
 */
typedef struct {
    double I_c;       /**< Critical current (A) */
    double R_N;       /**< Normal resistance (Ω) */
    double C_J;       /**< Junction capacitance (F) */
    double E_J;       /**< Josephson energy E_J = ħI_c/(2e) (J) */
    double omega_p;   /**< Plasma frequency ω_p = √(2eI_c/(ħC)) (rad/s) */
    double beta_c;    /**< McCumber parameter β_c = 2eI_cR_N²C/ħ */
    double Phi_0;     /**< Flux quantum (Wb) */
} RCSJModel;

/**
 * @brief State of the RCSJ dynamical system
 *
 * Phase space: (φ, dφ/dt) or equivalently (φ, V)
 */
typedef struct {
    double phi;        /**< Phase difference across JJ (rad) */
    double dphi_dt;    /**< Phase velocity (rad/s) */
    double V;          /**< Voltage across JJ (V) */
    double I_jj;       /**< Supercurrent through JJ (A) */
    int    phase_slip; /**< Number of 2π phase slips (voltage pulses) */
} RCSJState;

/**
 * @brief Shapiro step parameters
 *
 * When irradiated with microwaves at frequency f,
 * dc I-V shows voltage steps at V_n = n·h·f/(2e).
 */
typedef struct {
    double f_rf;        /**< RF drive frequency (Hz) */
    double I_rf;        /**< RF current amplitude (A) */
    int    step_order;  /**< Step index n */
    double step_voltage;/**< V_n = n·Φ₀·f_rf */
    double step_width;  /**< Current width of nth step (A) */
    double step_slope;  /**< Z_dyn = dV/dI at step center */
} ShapiroStep;

/**
 * @brief SIS junction I-V characteristic (T = 0, BCS theory)
 *
 * At subgap voltage: dc current = 0 (except quasi-particle leakage).
 * At V = 2Δ/e: sharp current rise.
 */
typedef struct {
    double gap_voltage;    /**< 2Δ/e (V) */
    double R_N;            /**< Normal resistance (Ω) */
    double I_c;            /**< Ambegaokar-Baratoff: I_c·R_N = πΔ/(2e) */
    double subgap_leakage; /**< Sub-gap leakage conductance / R_N */
    double excess_current; /**< I_excess = I_measured − I_BCS_ideal */
} SIS_IV_Curve;

/**
 * @brief Thermal noise in RCSJ model
 *
 * Johnson-Nyquist noise: S_I(ω) = 4k_BT/R for T > 0
 * Phase diffusion when k_BT ~ E_J
 */
typedef struct {
    double T;              /**< Temperature (K) */
    double noise_current;  /**< RMS noise current I_n = √(4k_BT·BW/R) */
    double phase_diffusion;/**< Phase diffusion rate (rad²/s) */
    double escape_rate;    /**< Thermal escape rate from well (Hz) */
    double quantum_escape; /**< Macroscopic quantum tunneling rate (Hz) */
} JJThermalNoise;

/* ==========================================================================
 * L4 — dc Josephson Effect: I = I_c sin(φ)
 * L4 — ac Josephson Effect: dφ/dt = 2e·V/ħ
 * ========================================================================== */

/* dc */
double jj_dc_current(const JosephsonJunction *jj, double phi);
double jj_dc_current_max(const JosephsonJunction *jj);
double jj_phase_for_current(const JosephsonJunction *jj, double Ibias);
double jj_critical_current_depression(const JosephsonJunction *jj,
                                       double T, double T_c);
double jj_critical_current_field(const JosephsonJunction *jj,
                                  double B, double B_c);

/* ac */
double jj_ac_voltage_to_frequency(double V);
double jj_ac_frequency_to_voltage(double f);
double jj_phase_evolution(const JosephsonJunction *jj,
                          double V, double dt);

/* energy */
double jj_potential_energy(const JosephsonJunction *jj, double phi);
double jj_washboard_potential(const JosephsonJunction *jj,
                               double phi, double I_bias);
double jj_well_depth(const JosephsonJunction *jj, double I_bias);
int    jj_well_count(const JosephsonJunction *jj, double I_bias);

/* ==========================================================================
 * L5 — RCSJ Dynamical Simulation
 * ========================================================================== */

RCSJModel  rcsj_init(double I_c, double R_N, double C_J);
void       rcsj_reset(RCSJState *state);
int        rcsj_step(RCSJState *state, const RCSJModel *model,
                     double I_bias, double dt);
void       rcsj_simulate_IV(RCSJState *state, const RCSJModel *model,
                            double I_start, double I_end, int n_points,
                            double dt_per_point, int n_transient,
                            double *I_array, double *V_array);
int        rcsj_is_switched(const RCSJState *state, double V_threshold);
double     rcsj_switching_current(const RCSJModel *model, double T,
                                  double I_bias_start, double sweep_rate);
double     rcsj_retrapping_current(const RCSJModel *model, double T);

/* ==========================================================================
 * L6 — Shapiro Steps
 * ========================================================================== */

ShapiroStep shapiro_init(const RCSJModel *model, double f_rf, double I_rf);
void        shapiro_simulate(const RCSJModel *model, const ShapiroStep *step,
                             double I_dc_start, double I_dc_end, int n_I,
                             int n_transient, double dt,
                             double *I_dc, double *V_dc);
int         shapiro_detect_steps(const double *I_dc, const double *V_dc,
                                  int n_points, double tolerance,
                                  ShapiroStep *steps_found, int max_steps);

/* ==========================================================================
 * L5 — Thermal & Quantum Escape
 * ========================================================================== */

JJThermalNoise jj_noise_init(const RCSJModel *model, double T, double BW);
double         jj_thermal_escape_rate(const RCSJModel *model, double T,
                                      double I_bias);
double         jj_quantum_escape_rate(const RCSJModel *model,
                                      double I_bias, int n_levels);
double         jj_crossover_temperature(const RCSJModel *model,
                                         double I_bias);
double         jj_MQT_crossover(const RCSJModel *model, double T,
                                 double I_bias);

/* ==========================================================================
 * L2 — Superconducting Quantum Interference Device (SQUID)
 * ========================================================================== */

/**
 * @brief dc SQUID: two JJs in parallel loop
 *
 * I_c(Φ) = 2I_c0|cos(πΦ/Φ₀)|
 * Acts as tunable Josephson junction (used in transmons).
 */
typedef struct {
    JosephsonJunction jj1;
    JosephsonJunction jj2;
    double L_loop;       /**< Loop inductance (H) */
    double Phi_ext;      /**< External flux (Wb) */
    double I_c_max;      /**< Maximum critical current (A) */
    double I_c_mod;      /**< Modulation depth ΔI_c/I_c_max */
    double beta_L;       /**< Screening parameter 2I_cL/Φ₀ */
} DCSQUID;

DCSQUID dc_squid_init(const JosephsonJunction *jj1,
                      const JosephsonJunction *jj2, double L_loop);
double  dc_squid_critical_current(const DCSQUID *squid, double Phi_ext);
double  dc_squid_voltage_modulation(const DCSQUID *squid,
                                     double I_bias, double Phi_ext);
double  dc_squid_flux_noise(const DCSQUID *squid, double T, double BW);
double  dc_squid_transfer_function(const DCSQUID *squid, double I_bias);
double  dc_squid_flux_to_voltage(const DCSQUID *squid,
                                  double Phi_signal, double I_bias);

#endif /* JOSEPHSON_H */
