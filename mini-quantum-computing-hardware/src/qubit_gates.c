/**
 * @file qubit_gates.c
 * @brief Single-qubit and two-qubit gate implementations
 *
 * Knowledge coverage:
 *   L3: SU(2) and SU(4) group representations
 *   L4: Quantum gate operations (fundamental gates)
 *   L5: Gate fidelity estimation (computational method)
 *   L6: Clifford group, universal gate sets
 *
 * Reference: Nielsen & Chuang, Quantum Computation (2010)
 *            Barends et al., Nature 508, 500 (2014) — Xmon gates
 */

#include "quantum_hardware.h"
#include "readout_control.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L3 — Single-Qubit Gates (SU(2) group elements)
 *
 * Each gate is a 2×2 unitary matrix U with det(U) = 1 (up to global phase).
 *
 * Pauli gates:
 *   X = [[0,1],[1,0]], Y = [[0,−i],[i,0]], Z = [[1,0],[0,−1]]
 *
 * Rotations:
 *   R_n(θ) = exp(−iθ/2·n̂·σ⃗) = cos(θ/2)I − i sin(θ/2) (n_x σ_x + n_y σ_y + n_z σ_z)
 * ========================================================================== */

SingleQubitGate sqgate_create(SingleQubitGateType type, double theta) {
    SingleQubitGate g;
    memset(&g, 0, sizeof(g));
    g.type = type;
    g.fidelity = 1.0;
    g.leakage  = 0.0;

    /* Typical transmon gate times: X(π) ~ 20ns, shorter for partial rotations */
    double base_time = 20e-9; /* 20 ns π-pulse */

    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);

    switch (type) {
        case GATE_X:
            g.u00 = 0.0; g.u01 = 1.0;
            g.u10 = 1.0; g.u11 = 0.0;
            g.gate_time = base_time;  /* π pulse ~ 20 ns */
            break;
        case GATE_Y:
            g.u00 = 0.0; g.u01 = 0.0 - 1.0*I;
            g.u10 = 0.0 + 1.0*I; g.u11 = 0.0;
            g.gate_time = base_time;
            break;
        case GATE_Z:
            g.u00 = 1.0; g.u01 = 0.0;
            g.u10 = 0.0; g.u11 = -1.0;
            g.gate_time = 0.0; /* Virtual-Z */
            break;
        case GATE_H:
            g.u00 = 1.0/sqrt(2.0); g.u01 = 1.0/sqrt(2.0);
            g.u10 = 1.0/sqrt(2.0); g.u11 = -1.0/sqrt(2.0);
            g.gate_time = base_time * 0.5; /* π/2 effective */
            break;
        case GATE_S:
            g.u00 = 1.0; g.u01 = 0.0;
            g.u10 = 0.0; g.u11 = 1.0*I;
            g.gate_time = 0.0; /* Virtual */
            break;
        case GATE_T:
            g.u00 = 1.0; g.u01 = 0.0;
            g.u10 = 0.0; g.u11 = cos(M_PI/4.0) + sin(M_PI/4.0)*I;
            g.gate_time = 0.0; /* Virtual */
            break;
        case GATE_SX:
            g.u00 = 0.5*(1.0+1.0*I); g.u01 = 0.5*(1.0-1.0*I);
            g.u10 = 0.5*(1.0-1.0*I); g.u11 = 0.5*(1.0+1.0*I);
            g.gate_time = base_time * 0.5;
            break;
        case GATE_RX:
            g.u00 = c;           g.u01 = 0.0 - s*I;
            g.u10 = 0.0 - s*I;   g.u11 = c;
            g.gate_time = base_time * fabs(theta) / M_PI;
            break;
        case GATE_RY:
            g.u00 = c;           g.u01 = -s;
            g.u10 = s;           g.u11 = c;
            g.gate_time = base_time * fabs(theta) / M_PI;
            break;
        case GATE_RZ:
            g.u00 = c - s*I;     g.u01 = 0.0;
            g.u10 = 0.0;         g.u11 = c + s*I;
            g.gate_time = 0.0; /* Virtual-Z */
            break;
        default: /* I */
            g.u00 = 1.0; g.u01 = 0.0;
            g.u10 = 0.0; g.u11 = 1.0;
            g.gate_time = 0.0;
            break;
    }
    return g;
}

SingleQubitGate sqgate_rx(double theta) {
    return sqgate_create(GATE_RX, theta);
}

SingleQubitGate sqgate_ry(double theta) {
    return sqgate_create(GATE_RY, theta);
}

SingleQubitGate sqgate_rz(double theta) {
    return sqgate_create(GATE_RZ, theta);
}

SingleQubitGate sqgate_hadamard(void) {
    return sqgate_create(GATE_H, 0.0);
}

SingleQubitGate sqgate_phase(void) {
    return sqgate_create(GATE_S, 0.0);
}

SingleQubitGate sqgate_t(void) {
    return sqgate_create(GATE_T, 0.0);
}

SingleQubitGate sqgate_sx(void) {
    return sqgate_create(GATE_SX, 0.0);
}

/**
 * @brief Apply single-qubit gate: |ψ'⟩ = U|ψ⟩
 * Complexity: O(1)
 */
QubitState sqgate_apply(const SingleQubitGate *gate, const QubitState *psi) {
    QubitState out;
    out.alpha = gate->u00 * psi->alpha + gate->u01 * psi->beta;
    out.beta  = gate->u10 * psi->alpha + gate->u11 * psi->beta;
    return out;
}

/**
 * @brief Gate fidelity due to decoherence during gate operation
 *
 * F_g ≈ 1 − t_g/(3·T1) − t_g/(3·T_phi)
 *
 * This estimates the average gate fidelity loss from
 * energy relaxation and pure dephasing during the gate.
 * Complexity: O(1)
 */
double sqgate_fidelity_estimate(const SingleQubitGate *gate,
                                 double T1, double T2) {
    double tg = gate->gate_time;
    if (tg < 1e-15) return 1.0;
    double T_phi;
    if (T2 > 0.0 && T1 > 0.0) {
        T_phi = 1.0 / (1.0/T2 - 1.0/(2.0*T1));
        if (T_phi < 0.0) T_phi = 1e99;
    } else {
        T_phi = T2;
    }
    double error = tg / (3.0 * T1) + tg / (3.0 * T_phi);
    if (error > 1.0) error = 1.0;
    return 1.0 - error;
}

/* ==========================================================================
 * L3 — Two-Qubit Gates (SU(4) group elements)
 *
 * CNOT = |0⟩⟨0|⊗I + |1⟩⟨1|⊗X
 * CZ   = diag(1, 1, 1, −1) in computational basis
 *
 * Cross-resonance (CR) gate: ZX interaction
 * iSWAP: swaps states and adds a phase
 * ========================================================================== */

TwoQubitGate tqgate_create(TwoQubitGateType type, double theta) {
    TwoQubitGate g;
    memset(&g, 0, sizeof(g));
    g.type = type;
    g.fidelity = 1.0;

    double c = cos(theta / 2.0);
    double s = sin(theta / 2.0);

    switch (type) {
        case TWOQ_GATE_CNOT:
            /* CNOT = |0⟩⟨0|⊗I + |1⟩⟨1|⊗X */
            g.U[0][0] = 1.0; g.U[0][1] = 0.0; g.U[0][2] = 0.0; g.U[0][3] = 0.0;
            g.U[1][0] = 0.0; g.U[1][1] = 1.0; g.U[1][2] = 0.0; g.U[1][3] = 0.0;
            g.U[2][0] = 0.0; g.U[2][1] = 0.0; g.U[2][2] = 0.0; g.U[2][3] = 1.0;
            g.U[3][0] = 0.0; g.U[3][1] = 0.0; g.U[3][2] = 1.0; g.U[3][3] = 0.0;
            g.gate_time = 50e-9;
            break;
        case TWOQ_GATE_CZ:
            /* CZ = diag(1, 1, 1, −1) */
            g.U[0][0] = 1.0; g.U[1][1] = 1.0;
            g.U[2][2] = 1.0; g.U[3][3] = -1.0;
            g.gate_time = 30e-9;
            g.conditional_phase = M_PI;
            break;
        case TWOQ_GATE_SWAP:
            g.U[0][0] = 1.0;
            g.U[1][2] = 1.0;
            g.U[2][1] = 1.0;
            g.U[3][3] = 1.0;
            g.gate_time = 100e-9;
            break;
        case TWOQ_GATE_iSWAP:
            /* iSWAP(θ): |01⟩→cos(θ/2)|01⟩−i·sin(θ/2)|10⟩ */
            g.U[0][0] = 1.0;
            g.U[1][1] = c;           g.U[1][2] = 0.0 - s*I;
            g.U[2][1] = 0.0 - s*I;   g.U[2][2] = c;
            g.U[3][3] = 1.0;
            g.gate_time = 30e-9;
            break;
        case TWOQ_GATE_CR:
            /* Cross-resonance: ZX(θ) = exp(−iθ/2·Z⊗X) */
            g.U[0][0] = c;           g.U[0][2] = 0.0 - s*I;
            g.U[1][1] = c;           g.U[1][3] = 0.0 + s*I;
            g.U[2][0] = 0.0 - s*I;   g.U[2][2] = c;
            g.U[3][1] = 0.0 + s*I;   g.U[3][3] = c;
            g.gate_time = 200e-9;
            break;
        case TWOQ_GATE_CZ_vZ:
            /* CZ with virtual-Z (same matrix as pure CZ) */
            g.U[0][0] = 1.0; g.U[1][1] = 1.0;
            g.U[2][2] = 1.0; g.U[3][3] = -1.0;
            g.gate_time = 40e-9;
            g.conditional_phase = M_PI;
            break;
        case TWOQ_GATE_ISWAP:
            /* √iSWAP: θ = π/2 */
            {
                double sqrt2 = 1.0 / sqrt(2.0);
                g.U[0][0] = 1.0;
                g.U[1][1] = sqrt2;        g.U[1][2] = 0.0 - sqrt2*I;
                g.U[2][1] = 0.0 - sqrt2*I; g.U[2][2] = sqrt2;
                g.U[3][3] = 1.0;
            }
            g.gate_time = 30e-9;
            break;
        case TWOQ_GATE_fSim:
            /* Fermionic simulation gate */
            g.U[0][0] = 1.0;
            g.U[1][1] = c;           g.U[1][2] = 0.0 - s*I;
            g.U[2][1] = 0.0 - s*I;   g.U[2][2] = c;
            g.U[3][3] = cos(theta) - sin(theta)*I;
            g.gate_time = 12e-9;
            break;
        case TWOQ_GATE_MS:
            /* Mølmer-Sørensen: XX(θ) = exp(−iθ/2·X⊗X) */
            g.U[0][0] = c;   g.U[0][3] = 0.0 - s*I;
            g.U[1][1] = c;   g.U[1][2] = 0.0 - s*I;
            g.U[2][1] = 0.0 - s*I; g.U[2][2] = c;
            g.U[3][0] = 0.0 - s*I; g.U[3][3] = c;
            g.gate_time = 50e-6;
            break;
        default:
            for (int i = 0; i < 4; i++) g.U[i][i] = 1.0;
            g.gate_time = 0.0;
            break;
    }
    return g;
}

TwoQubitGate tqgate_cnot(void) {
    return tqgate_create(TWOQ_GATE_CNOT, 0.0);
}

TwoQubitGate tqgate_cz(void) {
    return tqgate_create(TWOQ_GATE_CZ, 0.0);
}

TwoQubitGate tqgate_swap(void) {
    return tqgate_create(TWOQ_GATE_SWAP, 0.0);
}

TwoQubitGate tqgate_iswap(void) {
    return tqgate_create(TWOQ_GATE_iSWAP, M_PI);
}

/**
 * @brief Apply two-qubit gate: |ψ'⟩ = U|ψ⟩
 * Complexity: O(4²) = O(1)
 */
TwoQubitState tqgate_apply(const TwoQubitGate *gate,
                            const TwoQubitState *psi) {
    TwoQubitState out;
    double complex in[4] = {psi->c00, psi->c01, psi->c10, psi->c11};
    double complex out_arr[4] = {0.0, 0.0, 0.0, 0.0};

    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            out_arr[i] += gate->U[i][j] * in[j];
        }
    }

    out.c00 = out_arr[0];
    out.c01 = out_arr[1];
    out.c10 = out_arr[2];
    out.c11 = out_arr[3];
    return out;
}

/* ==========================================================================
 * L5 — Rabi Oscillations
 *
 * Under resonant drive: P_excited(t) = sin²(Ω_R·t/2)
 * Off-resonant (detuned Δ): P_excited(t) = (Ω/Ω_R')² sin²(Ω_R'·t/2)
 *   where Ω_R' = √(Ω² + Δ²) is the generalized Rabi frequency.
 * ========================================================================== */

double rabi_frequency(double dipole_moment, double E_field) {
    /* Ω_R = d·E/ħ */
    return dipole_moment * E_field / QHW_HBAR;
}

double rabi_population_excited(double Omega_R, double t, double detuning) {
    double Omega_gen = sqrt(Omega_R*Omega_R + detuning*detuning);
    if (Omega_gen < 1e-15) return 0.0;
    double amplitude = Omega_R / Omega_gen;
    return amplitude * amplitude * sin(Omega_gen * t / 2.0)
           * sin(Omega_gen * t / 2.0);
}

double rabi_generalized_population(double Omega_R, double t,
                                    double detuning, double gamma) {
    double Omega_gen = sqrt(Omega_R*Omega_R + detuning*detuning);
    if (Omega_gen < 1e-15) return 0.0;
    double amp2 = Omega_R*Omega_R / (Omega_gen*Omega_gen);
    /* Include exponential damping from decoherence */
    double damping = exp(-gamma * t);
    return amp2 * sin(Omega_gen * t / 2.0) * sin(Omega_gen * t / 2.0)
           * damping;
}

/* ==========================================================================
 * L6 — Qubit Driven Rotation (Rabi flopping in Bloch sphere)
 * ========================================================================== */

QubitDrive qubit_drive_init(double omega_q, double Omega_Rabi,
                             double phase_deg) {
    QubitDrive drive;
    memset(&drive, 0, sizeof(drive));
    drive.omega_d = omega_q;
    drive.Omega_Rabi = Omega_Rabi;
    drive.detuning = 0.0;
    drive.phase = phase_deg * M_PI / 180.0;
    drive.quadrature = 0;
    return drive;
}

/**
 * @brief Apply microwave drive to qubit state
 *
 * H_drive = (ħΩ_R/2)·(σₓ cos(ω_d t + φ) + σ_y sin(ω_d t + φ))
 *
 * In the rotating frame (RWA), the evolution is:
 * U(t) = exp(−i(Ω_R·t/2)(σₓ cos φ + σ_y sin φ))
 *      = R_{n̂}(Ω_R·t) where n̂ = (cos φ, sin φ, 0)
 */
void qubit_drive_apply(const QubitDrive *drive, double t, double dt,
                        QubitState *psi) {
    double Omega = drive->Omega_Rabi;
    double angle = Omega * dt;
    double c = cos(angle / 2.0);
    double s = sin(angle / 2.0);
    double ph = drive->phase;

    /* Rotation around axis n̂ = (cos φ, sin φ, 0) in Bloch sphere */
    double complex a = psi->alpha;
    double complex b = psi->beta;

    /* U = cos(θ/2)I − i·sin(θ/2)(σₓ cos φ + σ_y sin φ) */
    double complex u00 = c;
    double complex u01 = -s * (cos(ph) - sin(ph)*I) * I;
    double complex u10 = -s * (cos(ph) + sin(ph)*I) * I;
    double complex u11 = c;

    psi->alpha = u00 * a + u01 * b;
    psi->beta  = u10 * a + u11 * b;

    /* Include detuning-induced Z rotation */
    if (fabs(drive->detuning) > 1e-15) {
        double z_angle = drive->detuning * dt;
        double cz = cos(z_angle / 2.0);
        double sz = sin(z_angle / 2.0);
        a = psi->alpha;
        b = psi->beta;
        psi->alpha = (cz - sz*I) * a;
        psi->beta  = (cz + sz*I) * b;
    }
    (void)t;
}

void qubit_drive_pulse(const QubitDrive *drive, double duration,
                        int n_steps, QubitState *psi) {
    double dt = duration / n_steps;
    for (int i = 0; i < n_steps; i++) {
        qubit_drive_apply(drive, i * dt, dt, psi);
    }
}
