/**
 * @file josephson.c
 * @brief Josephson junction physics — RCSJ model, Shapiro steps, SQUID
 *
 * Knowledge coverage:
 *   L2: dc/ac Josephson effect, SQUID interferometry
 *   L3: RCSJ dynamical system (mathematical structure)
 *   L4: Josephson equations (fundamental laws)
 *   L5: RCSJ numerical integration, Shapiro step simulation
 *   L6: Phase dynamics, escape rates (canonical systems)
 *
 * Reference: Josephson, Phys. Lett. 1, 251 (1962)
 *            Stewart (1968), McCumber (1968) — RCSJ model
 *            Likharev, Dynamics of JJs and Circuits (1986)
 */

#include "josephson.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L4 — dc Josephson Effect
 *
 * I = I_c sin(φ)   (first Josephson equation)
 *
 * When biased below I_c, zero voltage across junction.
 * Current flows as supercurrent with phase difference φ.
 * ========================================================================== */

JosephsonJunction jj_init(double I_c, double C_J, double R_N,
                           double gap, int is_SIS) {
    JosephsonJunction jj;
    memset(&jj, 0, sizeof(jj));
    jj.I_c       = I_c;
    jj.C_J       = C_J;
    jj.R_N       = R_N;
    jj.gap_energy = gap;
    jj.is_SIS    = is_SIS;
    /* Ambegaokar-Baratoff relation: I_c·R_N = πΔ/(2e) at T=0 */
    jj.I_cR_N    = jj_ambegaokar_baratoff(&jj);
    jj.J_c       = I_c / (jj.junction_area > 0 ? jj.junction_area : 1e-14);
    jj.plasma_freq = jj_plasma_frequency(&jj);
    /* McCumber parameter β_c = 2e·I_c·R_N²·C/ħ */
    jj.McCumber  = (2.0 * QHW_E * I_c * R_N * R_N * C_J) / QHW_HBAR;
    return jj;
}

double jj_dc_current(const JosephsonJunction *jj, double phi) {
    return jj->I_c * sin(phi);
}

double jj_dc_current_max(const JosephsonJunction *jj) {
    return jj->I_c;
}

/**
 * @brief Find phase for given supercurrent: φ = arcsin(I/I_c)
 *        Returns NAN if |I| > I_c (no dc solution)
 */
double jj_phase_for_current(const JosephsonJunction *jj, double Ibias) {
    double ratio = Ibias / jj->I_c;
    if (fabs(ratio) > 1.0) return NAN;
    return asin(ratio);
}

/**
 * @brief Critical current depression with temperature (Ambegaokar-Baratoff)
 *
 * I_c(T) = I_c(0)·(Δ(T)/Δ(0))·tanh(Δ(T)/(2k_B T))
 * For T close to T_c: I_c ∝ (1 − T/T_c)^(3/2) near T_c
 */
double jj_critical_current_depression(const JosephsonJunction *jj,
                                       double T, double T_c) {
    if (T >= T_c) return 0.0;
    if (T <= 1e-6) return jj->I_c;
    /* BCS temperature dependence of gap, approximate */
    double t = T / T_c;
    double Delta_T = jj->gap_energy * sqrt(cos(M_PI * t * t / 2.0));
    if (Delta_T < 1e-30) return 0.0;
    double tanh_arg = Delta_T / (2.0 * QHW_KB * T);
    double reduction = (Delta_T / jj->gap_energy) * tanh(tanh_arg);
    return jj->I_c * reduction;
}

/**
 * @brief Critical current modulation by magnetic field
 *
 * Fraunhofer pattern: I_c(B) = I_c(0)·|sin(πΦ/Φ₀)/(πΦ/Φ₀)|
 * where Φ = B·A is flux through junction area.
 */
double jj_critical_current_field(const JosephsonJunction *jj,
                                   double B, double B_c) {
    if (fabs(B) < 1e-15) return jj->I_c;
    double x = M_PI * B / B_c;
    return jj->I_c * fabs(sin(x) / x);
}

/* ==========================================================================
 * L4 — ac Josephson Effect
 *
 * dφ/dt = 2eV/ħ = 2πV/Φ₀  (second Josephson equation)
 *
 * When biased with V > 0, phase evolves linearly → ac current
 * at frequency f_J = 2eV/h = V/Φ₀.
 * ========================================================================== */

double jj_ac_voltage_to_frequency(double V) {
    /* f_J = 2eV/h = V/Φ₀ */
    return fabs(V) / QHW_PHI_0;
}

double jj_ac_frequency_to_voltage(double f) {
    return QHW_PHI_0 * f;
}

double jj_phase_evolution(const JosephsonJunction *jj,
                           double V, double dt) {
    (void)jj;
    /* dφ = (2eV/ħ)·dt = (2πV/Φ₀)·dt */
    return (2.0 * M_PI * V / QHW_PHI_0) * dt;
}

/* ==========================================================================
 * L2 — Josephson Energy (washboard potential)
 *
 * U(φ) = −E_J cos(φ) − (ħI_bias/2e)·φ
 *
 * E_J = Φ₀·I_c/(2π) = ħ·I_c/(2e)
 *
 * The washboard potential analogy:
 *   Capacitor → mass
 *   Resistor  → friction
 *   U(φ)     → tilted sinusoidal potential
 * ========================================================================== */

double jj_potential_energy(const JosephsonJunction *jj, double phi) {
    double E_J = (QHW_PHI_0 * jj->I_c) / (2.0 * M_PI);
    return -E_J * cos(phi);
}

double jj_energy(const JosephsonJunction *jj, double phi) {
    return jj_potential_energy(jj, phi);
}

double jj_washboard_potential(const JosephsonJunction *jj,
                               double phi, double I_bias) {
    double E_J = (QHW_PHI_0 * jj->I_c) / (2.0 * M_PI);
    double tilt = (QHW_HBAR / (2.0 * QHW_E)) * I_bias * phi;
    return -E_J * cos(phi) - tilt;
}

double jj_well_depth(const JosephsonJunction *jj, double I_bias) {
    double E_J = (QHW_PHI_0 * jj->I_c) / (2.0 * M_PI);
    double ratio = I_bias / jj->I_c;
    if (fabs(ratio) >= 1.0) return 0.0; /* No well */
    /* Barrier height: ΔU = 2E_J [√(1−α²) − α·arccos(α)] where α = I/I_c */
    double alpha = ratio;
    double barrier = 2.0 * E_J * (sqrt(1.0 - alpha*alpha)
                    - alpha * acos(alpha));
    return barrier;
}

/**
 * @brief Number of local minima in washboard potential for given bias
 *        Effectively infinite for I/I_c ≪ 1, 0 for I ≥ I_c
 */
int jj_well_count(const JosephsonJunction *jj, double I_bias) {
    if (fabs(I_bias) >= jj->I_c) return 0;
    /* Each 2π interval has one well; we count ~ 10 per typical device */
    return 10;
}

double jj_inductance(const JosephsonJunction *jj, double phi) {
    /* L_J = Φ₀/(2π·I_c·cos(φ)) = L_J0/cos(φ) */
    double L_J0 = QHW_PHI_0 / (2.0 * M_PI * jj->I_c);
    double cos_phi = cos(phi);
    if (fabs(cos_phi) < 1e-15) return 1e99;
    return L_J0 / cos_phi;
}

double jj_plasma_frequency(const JosephsonJunction *jj) {
    /* ω_p = 1/√(L_J·C_J) = √(2e·I_c/(ħ·C_J)) */
    if (jj->C_J < 1e-30) return 1e12;
    return sqrt((2.0 * QHW_E * jj->I_c) / (QHW_HBAR * jj->C_J));
}

double jj_ambegaokar_baratoff(const JosephsonJunction *jj) {
    /* I_c·R_N = πΔ/(2e) (at T = 0, BCS theory) */
    return (M_PI * jj->gap_energy) / (2.0 * QHW_E);
}

/* ==========================================================================
 * L3 — RCSJ Model Implementation
 *
 * d²φ/dt² + (1/RC)·dφ/dt + (2eI_c/(ħC))·sin(φ) = (2e/(ħC))·I_bias
 *
 * Mechanical analogy:
 *   m·d²x/dt² + γ·dx/dt + k·sin(x) = F_ext
 *   m ↔ C, γ ↔ 1/R, k ↔ I_c, x ↔ φ
 * ========================================================================== */

RCSJModel rcsj_init(double I_c, double R_N, double C_J) {
    RCSJModel model;
    memset(&model, 0, sizeof(model));
    model.I_c     = I_c;
    model.R_N     = R_N;
    model.C_J     = C_J;
    model.E_J     = (QHW_PHI_0 * I_c) / (2.0 * M_PI);
    model.Phi_0   = QHW_PHI_0;
    model.omega_p = sqrt((2.0 * QHW_E * I_c) / (QHW_HBAR * C_J));
    model.beta_c  = (2.0 * QHW_E * I_c * R_N * R_N * C_J) / QHW_HBAR;
    return model;
}

void rcsj_reset(RCSJState *state) {
    memset(state, 0, sizeof(RCSJState));
}

/**
 * @brief Single RCSJ time step (4th-order Runge-Kutta)
 *
 * State vector: y = [φ, dφ/dt]
 * dy[0]/dt = y[1]
 * dy[1]/dt = (2e/(ħC))[I_bias − I_c sin(y[0]) − (ħ/(2eR))·y[1]]
 *
 * Returns 0 on success, 1 if phase slip detected.
 */
int rcsj_step(RCSJState *state, const RCSJModel *model,
              double I_bias, double dt) {
    double phi0 = state->phi;
    double v0   = state->dphi_dt;

    /* RK4 for 2D system */
    double f_phi = v0;
    double f_v   = (2.0 * QHW_E / (QHW_HBAR * model->C_J))
                 * (I_bias - model->I_c * sin(phi0)
                    - (QHW_HBAR / (2.0 * QHW_E * model->R_N)) * v0);

    double k1_phi = f_phi;
    double k1_v   = f_v;

    double phi1 = phi0 + 0.5 * dt * k1_phi;
    double v1   = v0   + 0.5 * dt * k1_v;
    f_phi = v1;
    f_v   = (2.0 * QHW_E / (QHW_HBAR * model->C_J))
          * (I_bias - model->I_c * sin(phi1)
             - (QHW_HBAR / (2.0 * QHW_E * model->R_N)) * v1);

    double k2_phi = f_phi;
    double k2_v   = f_v;

    double phi2 = phi0 + 0.5 * dt * k2_phi;
    double v2   = v0   + 0.5 * dt * k2_v;
    f_phi = v2;
    f_v   = (2.0 * QHW_E / (QHW_HBAR * model->C_J))
          * (I_bias - model->I_c * sin(phi2)
             - (QHW_HBAR / (2.0 * QHW_E * model->R_N)) * v2);

    double k3_phi = f_phi;
    double k3_v   = f_v;

    double phi3 = phi0 + dt * k3_phi;
    double v3   = v0   + dt * k3_v;
    f_phi = v3;
    f_v   = (2.0 * QHW_E / (QHW_HBAR * model->C_J))
          * (I_bias - model->I_c * sin(phi3)
             - (QHW_HBAR / (2.0 * QHW_E * model->R_N)) * v3);

    double k4_phi = f_phi;
    double k4_v   = f_v;

    state->phi      = phi0 + (dt/6.0)*(k1_phi + 2.0*k2_phi + 2.0*k3_phi + k4_phi);
    state->dphi_dt  = v0   + (dt/6.0)*(k1_v   + 2.0*k2_v   + 2.0*k3_v   + k4_v);
    state->V        = (QHW_HBAR / (2.0 * QHW_E)) * state->dphi_dt;
    state->I_jj     = model->I_c * sin(state->phi);

    /* Detect 2π phase slip */
    double delta_phi = state->phi - phi0;
    int slips = (int)(fabs(delta_phi) / (2.0 * M_PI));
    if (slips > 0) state->phase_slip += slips;

    return (slips > 0) ? 1 : 0;
}

/**
 * @brief Simulate I-V curve by sweeping bias current
 *
 * For each bias point: let transients decay, then average voltage.
 * V_dc = ⟨V(t)⟩ the time-averaged voltage.
 */
void rcsj_simulate_IV(RCSJState *state, const RCSJModel *model,
                      double I_start, double I_end, int n_points,
                      double dt_per_point, int n_transient,
                      double *I_array, double *V_array) {
    double I_step = (I_end - I_start) / (n_points - 1);
    for (int i = 0; i < n_points; i++) {
        double I_bias = I_start + i * I_step;
        rcsj_reset(state);

        /* Let transients decay */
        for (int j = 0; j < n_transient; j++) {
            rcsj_step(state, model, I_bias, dt_per_point);
        }

        /* Measure steady-state voltage */
        double V_sum = 0.0;
        int n_measure = 100;
        for (int j = 0; j < n_measure; j++) {
            rcsj_step(state, model, I_bias, dt_per_point);
            V_sum += state->V;
        }
        I_array[i] = I_bias;
        V_array[i] = V_sum / n_measure;
    }
}

int rcsj_is_switched(const RCSJState *state, double V_threshold) {
    return (fabs(state->V) > V_threshold) ? 1 : 0;
}

/**
 * @brief Switching current from thermal activation
 *
 * I_sw(T) ~ I_c·[1 − (k_BT/E_J)·ln(ω_p·τ/2π)]^{2/3}
 *
 * Kurkijärvi, PRB 6, 832 (1972)
 */
double rcsj_switching_current(const RCSJModel *model, double T,
                               double I_bias_start, double sweep_rate) {
    double E_J = model->E_J;
    double kT = QHW_KB * T;
    if (kT < 1e-30) return model->I_c;
    double tau = fabs(I_bias_start / sweep_rate);
    double log_factor = log(model->omega_p * tau / (2.0 * M_PI));
    if (log_factor < 0.0) log_factor = 0.0;
    double reduction = pow(kT / E_J * log_factor, 2.0/3.0);
    return model->I_c * (1.0 - reduction);
}

double rcsj_retrapping_current(const RCSJModel *model, double T) {
    /* I_r ≈ 4I_c/(π·Q) where Q = ω_p·R·C is quality factor */
    double Q = model->omega_p * model->R_N * model->C_J;
    if (Q < 1.0) return model->I_c;
    if (T > 1.0) {
        /* Thermal: I_r smaller */
        return 4.0 * model->I_c / (M_PI * Q) * 0.5;
    }
    return 4.0 * model->I_c / (M_PI * Q);
}

/* ==========================================================================
 * L6 — Shapiro Steps
 *
 * Under microwave drive I(t) = I_dc + I_rf sin(ω_rf t),
 * dc I-V shows constant-voltage steps at V_n = n·ħ·ω_rf/(2e) = n·Φ₀·f_rf.
 *
 * Shapiro, PRL 11, 80 (1963)
 * ========================================================================== */

ShapiroStep shapiro_init(const RCSJModel *model, double f_rf, double I_rf) {
    (void)model;
    ShapiroStep step;
    memset(&step, 0, sizeof(step));
    step.f_rf    = f_rf;
    step.I_rf    = I_rf;
    step.step_voltage = QHW_PHI_0 * f_rf;
    step.step_width   = I_rf * 0.637; /* Approx: 2·J₁(I_rf/I_c) behavior */
    return step;
}

void shapiro_simulate(const RCSJModel *model, const ShapiroStep *step,
                      double I_dc_start, double I_dc_end, int n_I,
                      int n_transient, double dt,
                      double *I_dc, double *V_dc) {
    double I_step = (I_dc_end - I_dc_start) / (n_I - 1);
    RCSJState state;
    double omega_rf = 2.0 * M_PI * step->f_rf;

    for (int i = 0; i < n_I; i++) {
        double I_bias = I_dc_start + i * I_step;
        rcsj_reset(&state);

        /* Transient evolution */
        for (int j = 0; j < n_transient; j++) {
            double t = j * dt;
            double I_total = I_bias + step->I_rf * sin(omega_rf * t);
            rcsj_step(&state, model, I_total, dt);
        }

        /* Measurement */
        double V_sum = 0.0;
        int n_measure = 200;
        for (int j = 0; j < n_measure; j++) {
            double t = (n_transient + j) * dt;
            double I_total = I_bias + step->I_rf * sin(omega_rf * t);
            rcsj_step(&state, model, I_total, dt);
            V_sum += state.V;
        }
        I_dc[i] = I_bias;
        V_dc[i] = V_sum / n_measure;
    }
}

/**
 * @brief Detect Shapiro steps from simulated I-V data
 *
 * Looking for regions where dV/dI ≈ 0 (voltage plateaus).
 * Returns number of steps found.
 */
int shapiro_detect_steps(const double *I_dc, const double *V_dc,
                          int n_points, double tolerance,
                          ShapiroStep *steps_found, int max_steps) {
    int n_found = 0;
    double step_V = QHW_PHI_0 * 0.0; /* Will be set by first detection */
    for (int i = 1; i < n_points - 1 && n_found < max_steps; i++) {
        double dVdI = (V_dc[i+1] - V_dc[i-1]) / (I_dc[i+1] - I_dc[i-1]);
        if (fabs(dVdI) < tolerance) {
            /* Possible step */
            if (n_found == 0) step_V = V_dc[i];
            steps_found[n_found].step_voltage = V_dc[i];
            steps_found[n_found].step_width = I_dc[i+1] - I_dc[i];
            steps_found[n_found].step_order = (int)(V_dc[i] / step_V + 0.5);
            n_found++;
            /* Skip past this step */
            while (i < n_points - 2 && fabs(
                   (V_dc[i+2] - V_dc[i]) / (I_dc[i+2] - I_dc[i])) < tolerance)
                i++;
        }
    }
    return n_found;
}

/* ==========================================================================
 * L5 — Thermal & Quantum Escape
 *
 * Kramers escape rate (thermal): Γ_th ∝ exp(−ΔU/k_B T)
 * Macroscopic quantum tunneling (MQT): Γ_q ∝ exp(−7.2·ΔU/(ħ·ω_p))
 *
 * Crossover temperature: T_cr = ħω_p/(2πk_B)
 * ========================================================================== */

JJThermalNoise jj_noise_init(const RCSJModel *model, double T, double BW) {
    JJThermalNoise noise;
    memset(&noise, 0, sizeof(noise));
    noise.T = T;
    noise.noise_current = sqrt(4.0 * QHW_KB * T * BW / model->R_N);
    noise.phase_diffusion = 2.0 * QHW_KB * T / (model->R_N * model->C_J * model->C_J);
    noise.escape_rate = jj_thermal_escape_rate(model, T, 0.0);
    noise.quantum_escape = jj_quantum_escape_rate(model, 0.0, 3);
    return noise;
}

double jj_thermal_escape_rate(const RCSJModel *model, double T,
                               double I_bias) {
    double barrier = jj_well_depth((JosephsonJunction*)model, I_bias);
    if (barrier < 1e-30) return 1e12; /* No barrier → instant escape */
    double kT = QHW_KB * T;
    if (kT < 1e-30) return 0.0;
    /* Kramers rate: Γ = (ω_p/2π)·exp(−ΔU/k_B T) */
    double attempt_freq = model->omega_p / (2.0 * M_PI);
    return attempt_freq * exp(-barrier / kT);
}

double jj_quantum_escape_rate(const RCSJModel *model,
                               double I_bias, int n_levels) {
    double barrier = jj_well_depth((JosephsonJunction*)model, I_bias);
    if (barrier < 1e-30) return 1e12;
    /* MQT rate: Γ_q ≈ (ω_p/2π)·exp(−7.2·ΔU/(ħω_p)·(1 + 0.87/Q)) */
    double attempt = model->omega_p / (2.0 * M_PI);
    /* Count levels with energy below barrier */
    double omega_p = model->omega_p;
    int levels_below = (int)(barrier / (QHW_HBAR * omega_p));
    if (levels_below > n_levels) levels_below = n_levels;
    if (levels_below < 1) levels_below = 1;
    /* Sum over levels */
    double rate = 0.0;
    for (int n = 0; n < levels_below; n++) {
        double E_n = QHW_HBAR * omega_p * (n + 0.5);
        double barrier_n = barrier - E_n;
        if (barrier_n < 0.0) barrier_n = 0.0;
        rate += attempt * exp(-7.2 * barrier_n / (QHW_HBAR * omega_p));
    }
    return rate;
}

double jj_crossover_temperature(const RCSJModel *model, double I_bias) {
    (void)I_bias;
    /* T_cr = ħω_p/(2πk_B) ≈ 7.6 GHz → 58 mK for typical JJ */
    return QHW_HBAR * model->omega_p / (2.0 * M_PI * QHW_KB);
}

double jj_MQT_crossover(const RCSJModel *model, double T, double I_bias) {
    double T_cr = jj_crossover_temperature(model, I_bias);
    double Gamma_th = jj_thermal_escape_rate(model, T, I_bias);
    double Gamma_q  = jj_quantum_escape_rate(model, I_bias, 5);

    /* Smooth crossover using exp(−T/T_cr) weighting */
    double weight_thermal = exp(-T / T_cr);
    double weight_quantum = 1.0 - weight_thermal;
    return weight_thermal * Gamma_th + weight_quantum * Gamma_q;
}

/* ==========================================================================
 * L3 — dc SQUID
 *
 * Two JJs in parallel form a quantum interferometer.
 * The critical current modulates with flux: I_c(Φ) = 2I_c0·|cos(πΦ/Φ₀)|
 * ========================================================================== */

DCSQUID dc_squid_init(const JosephsonJunction *jj1,
                      const JosephsonJunction *jj2, double L_loop) {
    DCSQUID squid;
    memset(&squid, 0, sizeof(squid));
    squid.jj1     = *jj1;
    squid.jj2     = *jj2;
    squid.L_loop  = L_loop;
    squid.I_c_max = jj1->I_c + jj2->I_c;
    /* β_L = 2I_c·L/Φ₀ */
    squid.beta_L  = 2.0 * squid.I_c_max * 0.5 * L_loop / QHW_PHI_0;
    squid.I_c_mod = squid.I_c_max;
    return squid;
}

double dc_squid_critical_current(const DCSQUID *squid, double Phi_ext) {
    double Ic1 = squid->jj1.I_c;
    double Ic2 = squid->jj2.I_c;
    double phi = M_PI * Phi_ext / QHW_PHI_0;
    /* Symmetric SQUID */
    if (fabs(Ic1 - Ic2) / (Ic1 + Ic2) < 0.01) {
        return (Ic1 + Ic2) * fabs(cos(phi));
    }
    /* Asymmetric: I_c(Φ) = √(Ic1² + Ic2² + 2Ic1Ic2·cos(2πΦ/Φ₀)) */
    double cos_term = cos(2.0 * M_PI * Phi_ext / QHW_PHI_0);
    return sqrt(Ic1*Ic1 + Ic2*Ic2 + 2.0*Ic1*Ic2*cos_term);
}

double dc_squid_voltage_modulation(const DCSQUID *squid,
                                    double I_bias, double Phi_ext) {
    double R_N = (squid->jj1.R_N + squid->jj2.R_N) * 0.5 / 2.0;
    double I_c = dc_squid_critical_current(squid, Phi_ext);
    if (I_bias <= I_c) return 0.0;
    /* Overdamped (β_c ≪ 1): V = R_N·√(I² − I_c²) */
    if (I_bias > I_c) {
        return R_N * sqrt(I_bias*I_bias - I_c*I_c);
    }
    return 0.0;
}

double dc_squid_flux_noise(const DCSQUID *squid, double T, double BW) {
    double R_dyn = (squid->jj1.R_N + squid->jj2.R_N) * 0.25;
    double V_Phi = dc_squid_transfer_function(squid, 0.5 * squid->I_c_max);
    if (fabs(V_Phi) < 1e-30) return 1e-6;
    double S_V = 4.0 * QHW_KB * T * R_dyn;
    return sqrt(S_V * BW) / fabs(V_Phi);
}

double dc_squid_transfer_function(const DCSQUID *squid, double I_bias) {
    /* V_Φ = ∂V/∂Φ at the optimal bias point */
    double I_c = squid->I_c_max;
    double dIc_dPhi = -I_c * M_PI / QHW_PHI_0;
    double R_N = (squid->jj1.R_N + squid->jj2.R_N) * 0.25;
    /* ∂V/∂Φ = (∂V/∂I_c)·(∂I_c/∂Φ) */
    if (I_bias <= I_c) return 0.0;
    double dV_dIc = -R_N * I_c / sqrt(I_bias*I_bias - I_c*I_c);
    return dV_dIc * dIc_dPhi;
}

double dc_squid_flux_to_voltage(const DCSQUID *squid,
                                 double Phi_signal, double I_bias) {
    return dc_squid_transfer_function(squid, I_bias) * Phi_signal;
}

/* ==========================================================================
 * L3 — RCSJ with added noise (Langevin equation)
 * ========================================================================== */

double jj_rsj_voltage(const JosephsonJunction *jj, double I_bias, double dt) {
    (void)dt;
    if (fabs(I_bias) <= jj->I_c) return 0.0;
    /* Overdamped limit (RSJ): V = R_N·√(I² − I_c²) */
    double R = jj->R_N;
    double Ic = jj->I_c;
    return R * sqrt(I_bias*I_bias - Ic*Ic);
}

double jj_current_phase(const JosephsonJunction *jj, double phi) {
    return jj_dc_current(jj, phi);
}

double jj_voltage_phase(const JosephsonJunction *jj, double dphi_dt) {
    (void)jj;
    return QHW_PHI_0 * dphi_dt / (2.0 * M_PI);
}
