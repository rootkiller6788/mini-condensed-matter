/**
 * @file spin_applications.c
 * @brief Spintronic device applications: STT-MRAM, oscillators, racetrack
 *
 * Implements practical spintronic device models:
 *   - STT-MRAM: write/read operations, thermal stability
 *   - Spin-torque nano-oscillator (STNO): power spectrum, linewidth
 *   - Racetrack memory: domain wall motion, shift register model
 *
 * Knowledge coverage:
 *   L7 — STT-MRAM (non-volatile memory), STNO (microwave source),
 *         racetrack memory (3D magnetic memory)
 *   L8 — Thermal stability analysis, nonlinear auto-oscillation
 */

#include "spin_core.h"
#include "spin_dynamics.h"
#include "spin_transport.h"
#include "spin_interactions.h"
#include "spin_skyrmion.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* =================================================================
 * L7: STT-MRAM (Spin-Transfer Torque Magnetic RAM)
 * ================================================================ */

/**
 * @brief STT-MRAM memory cell parameters
 *
 * A typical STT-MRAM cell consists of:
 *   - A magnetic tunnel junction (MTJ) with a free layer and reference layer
 *   - An access transistor for cell selection
 *
 * The bit state is stored in the magnetization direction
 * of the free layer (parallel = 0, antiparallel = 1).
 */
typedef struct {
    FerromagneticLayer free_layer;
    FerromagneticLayer reference_layer;
    TunnelJunction  mtj;
    double          cell_area;       /* [m^2] */
    double          read_current;    /* [A] */
    double          write_current;   /* [A] */
    int             bit_state;       /* 0=parallel (low R), 1=antiparallel (high R) */
} STTMRAMCell;

/**
 * @brief Initialize an STT-MRAM cell with CoFeB/MgO/CoFeB MTJ
 *
 * Typical parameters for perpendicular MTJ:
 *   - Free layer: CoFeB, Ms ~ 1.1e6 A/m, Ku ~ 1e6 J/m^3, t ~ 1.5 nm
 *   - Barrier: MgO, t ~ 1 nm, RA ~ 10 ohm·um^2
 *   - Reference layer: CoFeB + SAF, fixed magnetization
 *
 * @return Initialized STT-MRAM cell in the parallel state
 */
STTMRAMCell sttmram_cell_init(void) {
    STTMRAMCell cell;

    /* Free layer: CoFeB */
    cell.free_layer.Ms = 1.1e6;           /* A/m */
    cell.free_layer.A_ex = 1.5e-11;       /* J/m */
    cell.free_layer.Ku = 1.0e6;           /* J/m^3 */
    cell.free_layer.easy_axis = spin3_make(0.0, 0.0, 1.0);
    cell.free_layer.alpha = 0.01;
    cell.free_layer.thickness = 1.5e-9;   /* m */
    cell.free_layer.spin_polarization = 0.65;

    /* Reference layer: CoFeB (fixed, not simulated dynamically) */
    cell.reference_layer.Ms = 1.1e6;
    cell.reference_layer.A_ex = 1.5e-11;
    cell.reference_layer.Ku = 1.5e6;      /* higher Ku for stability */
    cell.reference_layer.easy_axis = spin3_make(0.0, 0.0, 1.0);
    cell.reference_layer.alpha = 0.0;     /* fixed, no damping needed */
    cell.reference_layer.thickness = 1.5e-9;
    cell.reference_layer.spin_polarization = 0.65;

    /* MgO tunnel junction */
    cell.mtj.P1 = 0.65;
    cell.mtj.P2 = 0.65;
    cell.mtj.area = 50e-9 * 50e-9;       /* 50nm x 50nm */
    cell.mtj.thickness = 1.0e-9;          /* 1 nm MgO */
    cell.mtj.barrier_height = 0.4;        /* eV */
    cell.mtj.RA_product = 10.0;           /* ohm·um^2 */

    cell.cell_area = 50e-9 * 50e-9;
    cell.read_current = 10e-6;            /* 10 uA */
    cell.write_current = 50e-6;           /* 50 uA */
    cell.bit_state = 0;                   /* parallel state */

    return cell;
}

/**
 * @brief Read the MTJ resistance (sensing)
 *
 * The read operation distinguishes between:
 *   - Parallel state (bit = 0): R_P ~ 2-5 kohm
 *   - Antiparallel state (bit = 1): R_AP ~ 5-10 kohm (TMR ~ 100%)
 *
 * @param cell STT-MRAM cell
 * @return MTJ resistance [ohm]
 */
double sttmram_read_resistance(STTMRAMCell *cell) {
    double P_eff = tmr_estimate_polarization(
        tmr_julliere_ratio(cell->mtj.P1, cell->mtj.P2));

    /* Conductance in parallel state */
    double G_P = cell->mtj.area / cell->mtj.RA_product;

    if (cell->bit_state == 0) {
        /* Parallel: low resistance */
        return 1.0 / (G_P * (1.0 + P_eff * P_eff));
    } else {
        /* Antiparallel: high resistance */
        double TMR = tmr_julliere_ratio(cell->mtj.P1, cell->mtj.P2);
        double R_P = 1.0 / (G_P * (1.0 + P_eff * P_eff));
        return R_P * (1.0 + TMR);
    }
}

/**
 * @brief Write operation: switch the free layer using STT
 *
 * A current pulse through the MTJ exerts spin-transfer torque on
 * the free layer, switching it to the desired state.
 *
 * Current direction:
 *   - Positive current (electrons from free to reference):
 *     writes 0 (parallel) — free layer aligns with reference
 *   - Negative current (electrons from reference to free):
 *     writes 1 (antiparallel) — free layer anti-aligns
 *
 * @param cell   STT-MRAM cell
 * @param target_state 0 for parallel, 1 for antiparallel
 * @return 1 if successful (current exceeds critical), 0 otherwise
 */
int sttmram_write(STTMRAMCell *cell, int target_state) {
    /* Estimate critical current density */
    double J_c0 = stt_critical_current(&cell->free_layer, 0.0);
    double J_write = cell->write_current / cell->cell_area;

    if (fabs(J_write) > fabs(J_c0)) {
        cell->bit_state = target_state;
        return 1;  /* successful write */
    }
    return 0;  /* write failed */
}

/**
 * @brief Thermal stability factor Delta = E_b / (k_B T)
 *
 * The energy barrier between parallel and antiparallel states
 * determines the data retention time:
 *   tau_retention = tau0 * exp(Delta)
 *
 * For 10-year retention at room temperature, Delta > 60 is needed.
 *
 * @param cell STT-MRAM cell
 * @param T    Temperature [K]
 * @return Thermal stability factor Delta
 */
double sttmram_thermal_stability(STTMRAMCell *cell, double T) {
    /* Energy barrier: E_b = Ku * V for perpendicular MTJ */
    double V = cell->free_layer.thickness * cell->cell_area;
    double E_barrier = cell->free_layer.Ku * V;
    return E_barrier / (K_B * T);
}

/**
 * @brief Write error rate estimation
 *
 * In the thermally-activated regime, the switching probability
 * per pulse is: P_sw = 1 - exp(-tau_pulse/tau)
 *
 * where tau = tau0 * exp(Delta * (1 - I/I_c0))
 *
 * @param cell     STT-MRAM cell
 * @param T        Temperature [K]
 * @param I_write  Write current [A]
 * @param tau_pulse Pulse duration [s]
 * @return Write error rate (probability of failure)
 */
double sttmram_write_error_rate(STTMRAMCell *cell, double T,
                                 double I_write, double tau_pulse) {
    double Delta = sttmram_thermal_stability(cell, T);
    double I_c0 = stt_critical_current(&cell->free_layer, 0.0)
                  * cell->cell_area;
    double tau0 = 1e-9;  /* attempt time ~ 1 ns */

    double tau_switching = tau0 * exp(Delta * (1.0 - fabs(I_write / I_c0)));
    double P_sw = 1.0 - exp(-tau_pulse / tau_switching);

    return 1.0 - P_sw;  /* write error rate */
}

/* =================================================================
 * L7: Spin-Torque Nano-Oscillator (STNO)
 * ================================================================ */

/**
 * @brief Spin-torque nano-oscillator parameters
 *
 * STNOs generate microwave signals via persistent magnetization
 * precession driven by DC current. They are promising for
 * on-chip microwave sources and neuromorphic computing.
 */
typedef struct {
    FerromagneticLayer free_layer;
    FerromagneticLayer polarizer;
    double             J_dc;        /* DC current density [A/m^2] */
    double             H_ext;       /* applied field [A/m] */
    double             frequency;   /* oscillation frequency [Hz] */
    double             power;       /* microwave output power [W] */
    double             linewidth;   /* FWHM linewidth [Hz] */
} STNOscillator;

/**
 * @brief Initialize a spin-torque nano-oscillator
 *
 * Typical parameters for a nanocontact STNO based on Py/Cu/Co:
 *   - Free layer: Permalloy (Ni_80 Fe_20)
 *   - Polarizer: Co
 *   - Nanocontact diameter ~ 100 nm
 */
STNOscillator stno_init(void) {
    STNOscillator stno;

    /* Free layer: Permalloy */
    stno.free_layer.Ms = 8.0e5;           /* A/m */
    stno.free_layer.A_ex = 1.3e-11;       /* J/m */
    stno.free_layer.Ku = 5.0e3;           /* J/m^3 (very soft) */
    stno.free_layer.easy_axis = spin3_make(1.0, 0.0, 0.0);
    stno.free_layer.alpha = 0.01;
    stno.free_layer.thickness = 5.0e-9;   /* m */
    stno.free_layer.spin_polarization = 0.35;

    /* Polarizer: Co */
    stno.polarizer.Ms = 1.4e6;
    stno.polarizer.A_ex = 3.0e-11;
    stno.polarizer.Ku = 5.0e5;
    stno.polarizer.easy_axis = spin3_make(0.0, 0.0, 1.0);
    stno.polarizer.alpha = 0.0;
    stno.polarizer.thickness = 20e-9;
    stno.polarizer.spin_polarization = 0.40;

    stno.J_dc = 1.0e11;                   /* A/m^2 */
    stno.H_ext = 8.0e4;                   /* A/m (~1 kOe) */
    stno.frequency = 0.0;
    stno.power = 0.0;
    stno.linewidth = 0.0;

    return stno;
}

/**
 * @brief Estimate the STNO oscillation frequency
 *
 * In the macrospin approximation, the frequency is close to
 * the FMR frequency modified by STT:
 *
 * f_osc ~ f_FMR * sqrt(1 + (I_dc/I_c)^2 * (1 - (H/H_c)^2))
 *
 * Or approximately:
 *   f_osc = (gamma/2pi) * sqrt(H_ext * (H_ext + Ms_eff))
 *
 * where Ms_eff includes the perpendicular anisotropy.
 *
 * @param stno STNO parameters
 * @return Oscillation frequency [Hz]
 */
double stno_oscillation_frequency(STNOscillator *stno) {
    /* Effective saturation magnetization including perpendicular anisotropy */
    double H_k = 2.0 * stno->free_layer.Ku
               / (MU_0 * stno->free_layer.Ms);
    double Ms_eff = stno->free_layer.Ms - H_k;

    if (Ms_eff < 0.0) Ms_eff = 0.0;

    return llg_fmr_frequency(stno->H_ext, Ms_eff,
                              fabs(GYROMAGNETIC_RATIO), 1);
}

/**
 * @brief Estimate STNO microwave output power
 *
 * P_out ~ (Delta_R * I_dc)^2 * R_load / 8
 *
 * where Delta_R = R_AP - R_P is the magnetoresistance amplitude
 * and R_load is the load impedance (typically 50 ohm).
 *
 * @param stno STNO parameters
 * @return Output power [W]
 */
double stno_output_power(STNOscillator *stno) {
    (void)stno;
    /* Simplified model: based on magnetization precession amplitude */
    double delta_R_ratio = 0.02;  /* ~2% GMR ratio for typical STNO */
    double R_load = 50.0;         /* ohm */

    double P = delta_R_ratio * delta_R_ratio * R_load;
    /* Scale by DC current: P ~ I_dc^2 if the oscillation amplitude is current-dependent */
    double I_dc_per_area = stno->J_dc;
    double A = M_PI * (50e-9) * (50e-9);  /* ~100nm contact area */
    double I_dc = I_dc_per_area * A;

    return P * I_dc * I_dc / 8.0;
}

/**
 * @brief Estimate the STNO linewidth (frequency stability)
 *
 * In the linearized auto-oscillator theory (Slavin & Tiberkevich):
 *
 * Delta_f = (Gamma_eff * k_B * T) / (2 * pi * E_osc)
 *         = (alpha * omega * k_B * T) / (pi * P_out)
 *
 * where Gamma_eff is the effective nonlinear damping and
 * E_osc is the energy of oscillations.
 *
 * @param stno STNO parameters
 * @param T    Temperature [K]
 * @return Linewidth (FWHM) [Hz]
 */
double stno_linewidth(STNOscillator *stno, double T) {
    double omega = 2.0 * M_PI * stno->frequency;
    if (omega < 1.0) omega = 2.0 * M_PI * 5.0e9;  /* default ~5 GHz */

    double alpha = stno->free_layer.alpha;
    double P_out = stno_output_power(stno);
    if (P_out < 1e-30) P_out = 1e-9;  /* 1 nW minimum */

    /* Kim-Slavin-Tiberkevich model:
     * Delta_f = (Gamma_0 / 2pi) * (k_B T / E_osc)
     * Gamma_0 = alpha * omega is the linear relaxation rate
     */
    double Gamma_0 = alpha * omega;
    /* E_osc = P_out / (2 * Gamma_0 / ...) — approximate */
    double E_osc = P_out / Gamma_0;

    double Delta_f = Gamma_0 * K_B * T / (2.0 * M_PI * E_osc);
    return Delta_f;
}

/* =================================================================
 * L7: Racetrack Memory (Domain Wall Motion)
 * ================================================================ */

/**
 * @brief Racetrack memory element
 *
 * Consists of a magnetic nanowire (racetrack) where bits are
 * encoded as magnetic domains separated by domain walls.
 * Current pulses move all domain walls simultaneously,
 * enabling shift-register-like operation.
 *
 * Reference: Parkin et al., Science 320, 190 (2008)
 */
typedef struct {
    int      n_bits;           /* number of bits stored */
    int      *bits;            /* bit array: +1 = up, -1 = down */
    double   track_length;     /* total length [m] */
    double   bit_spacing;      /* distance between bits [m] */
    double   dw_position;      /* domain wall position [m] */
    double   dw_velocity;      /* domain wall velocity [m/s] */
    double   current_density;  /* driving current density [A/m^2] */
} RacetrackMemory;

/**
 * @brief Initialize a racetrack memory
 *
 * @param n_bits   Number of bits
 * @param length   Track length [m]
 * @return Initialized racetrack
 */
RacetrackMemory racetrack_init(int n_bits, double length) {
    RacetrackMemory rt;
    rt.n_bits = n_bits;
    rt.bits = (int *)malloc(n_bits * sizeof(int));
    for (int i = 0; i < n_bits; i++) {
        rt.bits[i] = (i % 2 == 0) ? 1 : -1;  /* alternating up/down */
    }
    rt.track_length = length;
    rt.bit_spacing = length / n_bits;
    rt.dw_position = 0.0;
    rt.dw_velocity = 0.0;
    rt.current_density = 0.0;
    return rt;
}

/** @brief Free racetrack memory */
void racetrack_free(RacetrackMemory *rt) {
    if (rt->bits) free(rt->bits);
    rt->bits = NULL;
}

/**
 * @brief Domain wall velocity from spin-transfer torque
 *
 * In the 1D model, the DW velocity is:
 *   v = (gamma * H_pin * Delta) / alpha
 *     + (mu_B * P * J) / (e * Ms) * (beta / alpha)
 *
 * where the first term is from field-driven motion and
 * the second from current-driven (STT) motion.
 *
 * beta is the non-adiabatic STT parameter and
 * Delta = sqrt(A_ex/Ku) is the DW width.
 *
 * @param J       Current density [A/m^2]
 * @param P       Spin polarization
 * @param Ms      Saturation magnetization [A/m]
 * @param alpha   Gilbert damping
 * @param beta    Non-adiabatic STT parameter
 * @param A_ex    Exchange stiffness [J/m]
 * @param Ku      Anisotropy constant [J/m^3]
 * @return Domain wall velocity [m/s]
 */
double racetrack_dw_velocity(double J, double P, double Ms,
                              double alpha, double beta,
                              double A_ex, double Ku) {
    double Delta = domain_wall_width(A_ex, Ku);
    double v_current = (MU_B * P * fabs(J)) / (fabs(E_CHARGE) * Ms) * (beta / alpha);

    /* Add small field-driven contribution (from any pinning field) */
    double H_pin = 100.0;  /* A/m — small pinning field */
    double v_field = fabs(GYROMAGNETIC_RATIO) * H_pin * Delta / alpha;

    return v_current + v_field;
}

/**
 * @brief Shift all domain walls by applying a current pulse
 *
 * @param rt        Racetrack memory
 * @param J         Current density [A/m^2]
 * @param duration  Pulse duration [s]
 * @param P, Ms, alpha, beta, A_ex, Ku  Material parameters
 * @return Total displacement [m]
 */
double racetrack_shift(RacetrackMemory *rt, double J, double duration,
                        double P, double Ms, double alpha, double beta,
                        double A_ex, double Ku) {
    double v = racetrack_dw_velocity(J, P, Ms, alpha, beta, A_ex, Ku);
    double dx = v * duration;

    rt->dw_position += dx;
    rt->dw_velocity = v;

    /* Wrap around (circular racetrack) */
    while (rt->dw_position >= rt->track_length) {
        rt->dw_position -= rt->track_length;
        /* Shift bits: last becomes first */
        int last = rt->bits[rt->n_bits - 1];
        for (int i = rt->n_bits - 1; i > 0; i--) {
            rt->bits[i] = rt->bits[i - 1];
        }
        rt->bits[0] = last;
    }

    return dx;
}

/**
 * @brief Read a bit at a specific position
 * @param rt Racetrack memory
 * @param index Bit index (0 to n_bits-1)
 * @return +1 or -1
 */
int racetrack_read_bit(RacetrackMemory *rt, int index) {
    if (index < 0 || index >= rt->n_bits) return 0;
    return rt->bits[index];
}

/**
 * @brief Estimate racetrack operating frequency
 *
 * f_op = v / bit_spacing
 *
 * For v ~ 100 m/s and bit_spacing ~ 100 nm, f_op ~ 1 GHz.
 *
 * @param rt Racetrack memory
 * @return Operating frequency [Hz]
 */
double racetrack_frequency(RacetrackMemory *rt) {
    if (rt->bit_spacing < 1e-30) return 0.0;
    return rt->dw_velocity / rt->bit_spacing;
}
