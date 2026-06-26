/**
 * @file example_stt_switching.c
 * @brief Example: STT-driven magnetization switching simulation
 *
 * Demonstrates L6: macrospin STT switching, precession dynamics,
 * and the LLG trajectory under spin-transfer torque.
 *
 * Physics: A spin-polarized current through a nanomagnet exerts
 * spin-transfer torque that can reverse its magnetization.
 * This is the write mechanism for STT-MRAM.
 *
 * Reference: Sun, PRB 62, 570 (2000)
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "spin_core.h"
#include "spin_dynamics.h"

/* Simple effective field: just external + anisotropy */
static Spin3 simple_Heff(Spin3 m, void *ctx) {
    double *params = (double *)ctx;
    double Hx = params[0];
    double Hz = params[1];
    double Hk = params[2];

    Spin3 H;
    H.x = Hx;
    H.y = 0.0;
    H.z = Hz + Hk * m.z;
    return H;
}

int main(void) {
    printf("=== STT Magnetization Switching Simulation ===\n\n");
    printf("Physical scenario: CoFeB nanomagnet, 50nm diameter, 1.5nm thick\n");
    printf("Switching by spin-polarized current through MgO tunnel barrier\n\n");

    /* Material parameters: CoFeB */
    double Ms   = 1.1e6;      /* A/m */
    double Ku   = 1.0e6;      /* J/m^3 */
    double alpha = 0.01;       /* Gilbert damping */
    double t_free = 1.5e-9;    /* m */
    double Hk   = 2.0 * Ku / (MU_0 * Ms);  /* anisotropy field */

    printf("Saturation magnetization Ms = %.2e A/m\n", Ms);
    printf("Anisotropy constant Ku = %.2e J/m^3\n", Ku);
    printf("Anisotropy field Hk = %.2e A/m (%.0f Oe)\n", Hk, Hk * 4e-3 * M_PI * 1e4);
    printf("Gilbert damping alpha = %.3f\n\n", alpha);

    /* Critical current */
    FerromagneticLayer layer;
    layer.Ms = Ms;
    layer.A_ex = 1.5e-11;
    layer.Ku = Ku;
    layer.easy_axis = spin3_make(0.0, 0.0, 1.0);
    layer.alpha = alpha;
    layer.thickness = t_free;
    layer.spin_polarization = 0.65;

    double J_c0 = stt_critical_current(&layer, 0.0);
    printf("Critical current density J_c0 = %.2e A/m^2\n", J_c0);
    printf("Critical current I_c0 = %.2e A (for 50nm diameter)\n\n",
           J_c0 * M_PI * (25e-9)*(25e-9));

    /* Simulation parameters */
    double J_applied = 2.0 * J_c0;  /* above threshold */
    printf("Applied current density J = %.2e A/m^2 (%.1f x J_c0)\n\n",
           J_applied, J_applied / J_c0);

    /* Initial state: m along +z (parallel) */
    Spin3 m0 = spin3_make(0.0, 0.0, 1.0);
    Spin3 m_fixed = spin3_make(0.0, 0.0, -1.0);  /* antiparallel switching */

    /* LLG parameters */
    LLGParams llg_params;
    llg_params.gamma = GYROMAGNETIC_RATIO;
    llg_params.alpha = alpha;
    llg_params.Ms = Ms;

    double dt = 1e-13;  /* 0.1 ps time step */
    int n_steps = 10000; /* 1 ns total */

    double Heff_params[3] = {0.0, 0.0, Hk};  /* just anisotropy */

    /* Allocate trajectory */
    int n_record = 200;
    int record_step = n_steps / n_record;
    Spin3 *traj = (Spin3 *)malloc((n_record + 1) * sizeof(Spin3));

    Spin3 m = m0;
    traj[0] = m;

    printf("Time evolution (every %d steps):\n", record_step);
    printf("%8s  %10s  %10s  %10s\n", "Step", "m_x", "m_y", "m_z");

    for (int step = 1; step <= n_steps; step++) {
        Spin3 H = simple_Heff(m, Heff_params);

        /* Add STT effective field */
        STTParams stt_p;
        stt_p.J = J_applied;
        stt_p.P = 0.65;
        stt_p.Lambda = 1.5;
        stt_p.epsilon_prime = 0.05;

        Spin3 stt_tau = stt_slonczewski_torque(m, m_fixed, &stt_p, t_free);
        Spin3 H_stt = spin3_scale(1.0 / llg_params.gamma, stt_tau);
        H = spin3_add(H, H_stt);

        m = llg_rk4_step(m, &llg_params, dt, simple_Heff, Heff_params);

        if (step % record_step == 0) {
            int idx = step / record_step;
            traj[idx] = m;
            if (idx % 20 == 0 || step == n_steps) {
                printf("%8d  %10.6f  %10.6f  %10.6f\n",
                       step, m.x, m.y, m.z);
            }
        }
    }

    printf("\nFinal magnetization: m = (%.4f, %.4f, %.4f)\n", m.x, m.y, m.z);
    printf("Switching: %s\n", (m.z < -0.9) ? "SUCCESS (antiparallel)" : "INCOMPLETE");
    printf("Number of precessions: ~%.1f\n", fabs(atan2(m.y, m.x)) / (2.0 * M_PI) * 20);

    free(traj);
    printf("\n=== Simulation Complete ===\n");
    return 0;
}
