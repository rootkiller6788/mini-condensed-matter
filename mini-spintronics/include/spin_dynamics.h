/**
 * @file spin_dynamics.h
 * @brief Magnetization dynamics — LLG equation, spin-transfer torque, spin waves
 *
 * The Landau-Lifshitz-Gilbert equation governs precessional motion of
 * magnetization. Spin-transfer torque (STT) enables current-driven
 * switching and auto-oscillations.
 *
 * Knowledge coverage:
 *   L1 — Magnetization precession, Gilbert damping
 *   L2 — LLG equation, STT concepts
 *   L4 — Slonczewski torque, spin wave dispersion (Kittel)
 *   L5 — RK4 solver for LLG
 *   L6 — STT switching, ferromagnetic resonance
 */

#ifndef SPIN_DYNAMICS_H
#define SPIN_DYNAMICS_H

#include "spin_core.h"

/* === L1/L4: Landau-Lifshitz-Gilbert Equation === */

typedef struct {
    Spin3 H_ext, H_ex, H_ani, H_demag, H_DMI, H_thermal, H_total;
} EffectiveField;

typedef struct {
    double gamma, alpha, Ms;
} LLGParams;

Spin3  llg_dmdt(Spin3 m, Spin3 H_eff, LLGParams *params);
Spin3  llg_precession_term(Spin3 m, Spin3 H_eff, double gamma);
Spin3  llg_damping_term(Spin3 m, Spin3 H_eff, double alpha, double gamma);
double llg_larmor_frequency(Spin3 H_eff, double gamma);
double llg_fmr_frequency(double H_ext, double Ms, double gamma, int in_plane);

/* === L1/L2/L4: Spin-Transfer Torque (STT) === */

typedef struct {
    double J, P, Lambda, epsilon_prime;
} STTParams;

Spin3  stt_slonczewski_torque(Spin3 m, Spin3 m_fixed, STTParams *params,
                               double t_free);
double stt_efficiency_factor(Spin3 m, Spin3 m_fixed, double Lambda);
Spin3  stt_field_like_torque(Spin3 m, Spin3 m_fixed, double epsilon_prime);
Spin3  stt_damping_like_torque(Spin3 m, Spin3 m_fixed);
double stt_critical_current(FerromagneticLayer *layer, double H_ext);

/* === L6: Spin Wave Dispersion === */

double spin_wave_dispersion(double k, double H_ext, double Ms,
                             double D_ex, double gamma);
double spin_wave_group_velocity(double k, double H_ext, double Ms,
                                 double D_ex, double gamma);

/* === L5: Numerical Integration of LLG === */

Spin3  llg_rk4_step(Spin3 m, LLGParams *params, double dt,
                     Spin3 (*H_eff_func)(Spin3 m, void *ctx),
                     void *H_eff_ctx);
void   llg_evolve(Spin3 m0, Spin3 m_fixed, STTParams *stt,
                   LLGParams *params, double dt, int n_steps,
                   Spin3 (*H_eff_func)(Spin3 m, void *ctx),
                   void *ctx, Spin3 *trajectory);
double llg_switching_time(FerromagneticLayer *layer, double J, double J_c0);

#endif /* SPIN_DYNAMICS_H */
