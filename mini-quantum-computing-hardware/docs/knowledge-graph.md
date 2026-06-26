# Knowledge Graph — mini-quantum-computing-hardware

## L1 — Definitions (Complete ✅)

| # | Concept | C Type / Macro | Source File |
|---|---------|---------------|-------------|
| 1 | Qubit state |ψ⟩=α|0⟩+β|1⟩ | `QubitState` | quantum_hardware.h |
| 2 | Bloch sphere vector | `BlochVector` | quantum_hardware.h |
| 3 | Density matrix (1 qubit) | `DensityMatrix1Q` | quantum_hardware.h |
| 4 | Pauli matrices σ_x, σ_y, σ_z | `PauliMatrix` | quantum_hardware.h |
| 5 | Two-qubit state | `TwoQubitState` | quantum_hardware.h |
| 6 | Superconducting qubit types | `QubitType` enum | quantum_hardware.h |
| 7 | Physical constants (ħ, Φ₀, k_B) | `QHW_HBAR`, `QHW_PHI_0`, etc. | quantum_hardware.h |
| 8 | Josephson junction parameters | `JosephsonJunction` | quantum_hardware.h |
| 9 | IQ readout result | `ReadoutResult` | readout_control.h |
| 10 | Stabilizer (Pauli string) | `Stabilizer` | surface_code.h |

## L2 — Core Concepts (Complete ✅)

| # | Concept | Implementation | Source |
|---|---------|---------------|--------|
| 1 | Quantum superposition | `qubit_init()`, `qubit_plus()` | quantum_hardware.c |
| 2 | Quantum entanglement (2-qubit) | CNOT + superposition | qubit_gates.c |
| 3 | Decoherence & dephasing | `lindblad_step()` | coherence.c |
| 4 | Anharmonicity (transmon) | `qubit_anharmonicity()` | quantum_hardware.c |
| 5 | Circuit quantization | `SuperconductingQubit` | quantum_hardware.h |
| 6 | Circuit QED coupling | `CircuitQEDParams` | quantum_hardware.c |
| 7 | Dispersive readout | `cqed_readout_signal()` | quantum_hardware.c |
| 8 | dc/ac Josephson effect | `jj_dc_current()` | josephson.c |
| 9 | SQUID interferometry | `dc_squid_critical_current()` | josephson.c |
| 10 | Gate operations | `sqgate_create()` | qubit_gates.c |

## L3 — Mathematical Structures (Complete ✅)

| # | Structure | Implementation | Source |
|---|-----------|---------------|--------|
| 1 | SU(2) group (Bloch sphere) | `bloch_rotate()` | quantum_hardware.c |
| 2 | SU(4) group (two-qubit gates) | `tqgate_create()` | qubit_gates.c |
| 3 | Stabilizer group | `Stabilizer`, `StabilizerGroup` | surface_code.c |
| 4 | RCSJ dynamical system | `rcsj_step()` (RK4) | josephson.c |
| 5 | Clifford group algebra | RB sequences | coherence.c |
| 6 | Pauli algebra | `pauli_commutator()` | quantum_hardware.c |
| 7 | Lindblad equation structure | `lindblad_step()` | coherence.c |
| 8 | Circuit QED Hamiltonian | `CircuitQEDParams` | quantum_hardware.c |

## L4 — Fundamental Laws (Complete ✅)

| # | Law / Theorem | Code Verification | Source |
|---|---------------|-------------------|--------|
| 1 | First Josephson equation | `jj_dc_current()` | josephson.c |
| 2 | Second Josephson equation | `jj_phase_evolution()` | josephson.c |
| 3 | Ambegaokar-Baratoff relation | `jj_ambegaokar_baratoff()` | josephson.c |
| 4 | DiVincenzo criteria (5+2) | `di_vincenzo_evaluate()` | quantum_hardware.c |
| 5 | Lindblad master equation | `lindblad_evolve()` | coherence.c |
| 6 | Rabi formula | `rabi_population_excited()` | qubit_gates.c |
| 7 | Purcell effect on T1 | `qubit_purcell_limit()` | quantum_hardware.c |
| 8 | Pauli algebra: [σ_i,σ_j]=2iε_{ijk}σ_k | `pauli_commutator()` test | test_core.c |
| 9 | Dispersive shift χ = g²/Δ | `cqed_dispersive_shift()` | quantum_hardware.c |
| 10 | Surface code threshold | `sc_threshold_depolarizing()` | surface_code.c |

## L5 — Computational Methods (Complete ✅)

| # | Method | Implementation | Source |
|---|--------|---------------|--------|
| 1 | RK4 integration (RCSJ) | `rcsj_step()` | josephson.c |
| 2 | Lindblad integration | `lindblad_evolve()` | coherence.c |
| 3 | Exponential fit (RB) | `rb_fit_exponential()` | coherence.c |
| 4 | Minimum-weight perfect matching | `mg_min_weight_perfect_matching()` | surface_code.c |
| 5 | State tomography (linear) | `state_tomo_reconstruct_linear()` | readout.c |
| 6 | State tomography (MLE) | `state_tomo_reconstruct_MLE()` | readout.c |
| 7 | Process tomography | `proc_tomo_reconstruct()` | readout.c |
| 8 | Ramsey fringe fitting | `ramsey_fit()` | coherence.c |
| 9 | IQ demodulation | `iq_mixer_demodulate()` | readout.c |
| 10 | Shapiro step detection | `shapiro_detect_steps()` | josephson.c |

## L6 — Canonical Systems (Complete ✅)

| # | System | Implementation | Source |
|---|--------|---------------|--------|
| 1 | Transmon qubit | `transmon_init()` | quantum_hardware.c |
| 2 | Fluxonium qubit | `fluxonium_init()` | quantum_hardware.c |
| 3 | Cooper pair box | `cooper_pair_box_init()` | quantum_hardware.c |
| 4 | Circuit QED system | `cqed_init()` | quantum_hardware.c |
| 5 | Surface code (d=3,5,7,9) | `SurfaceCodeGeometry` | surface_code.c |
| 6 | RCSJ washboard potential | `jj_washboard_potential()` | josephson.c |
| 7 | Ramsey interferometry | `ramsey_simulate()` | coherence.c |
| 8 | Rabi oscillations | `rabi_simulate()` | coherence.c |
| 9 | dc SQUID | `dc_squid_critical_current()` | josephson.c |
| 10 | Shapiro steps | `shapiro_simulate()` | josephson.c |
| 11 | CNOT/CZ/iSWAP gates | Two-qubit gate matrices | qubit_gates.c |

## L7 — Applications (Complete ✅)

| # | Application | Implementation | Source |
|---|-------------|---------------|--------|
| 1 | Dispersive readout | `readout_measure()` | readout.c |
| 2 | Randomized benchmarking | `rb_fit_exponential()` | coherence.c |
| 3 | Surface code simulation | `sc_sim_cycle()` | surface_code.c |
| 4 | Gate fidelity estimation | `sqgate_fidelity_estimate()` | qubit_gates.c |
| 5 | Arbitrary waveform generation | `awg_create()` | readout.c |
| 6 | Readout assignment fidelity | `readout_assignment_fidelity()` | readout.c |
| 7 | IQ mixer conversion | `iq_mixer_generate()` | readout.c |
| 8 | Transmon characterization | ex_transmon_qubit.c | examples/ |
| 9 | Surface code threshold | ex_surface_code.c | examples/ |
| 10 | Josephson dynamics | ex_josephson_dynamics.c | examples/ |

## L8 — Advanced Topics (Partial+)

| # | Topic | Implementation | Source |
|---|-------|---------------|--------|
| 1 | DRAG pulse optimization | `drag_optimize_alpha()` | readout.c |
| 2 | Concatenated codes | `sc_concatenated_logical_error()` | surface_code.c |
| 3 | GRAPE gradient | `grape_fidelity_gradient()` | readout.c |
| 4 | MQT (quantum tunneling) | `jj_quantum_escape_rate()` | josephson.c |
| 5 | Stabilizer decoding | `stab_commute()` | surface_code.c |
| 6 | Code capacity bounds | `sc_code_capacity_Has()` | surface_code.c |

## L9 — Research Frontiers (Partial)

| # | Topic | Status |
|---|-------|--------|
| 1 | Logical qubit performance (2023+) | Documented in surface code |
| 2 | FTQC thresholds | Circuit-level ~0.75% |
| 3 | Bosonic codes (cat, GKP) | API declared in header |
| 4 | Novel qubit materials | Documented |
| 5 | Modular quantum computing | Concatenated code analysis |

## Summary

| Level | Status | Items |
|-------|--------|-------|
| L1 | **Complete** | 10 |
| L2 | **Complete** | 10 |
| L3 | **Complete** | 8 |
| L4 | **Complete** | 10 |
| L5 | **Complete** | 10 |
| L6 | **Complete** | 11 |
| L7 | **Complete** | 10 |
| L8 | **Partial+** | 6 |
| L9 | **Partial** | 5 |

**Coverage: 16/18 → COMPLETE ✅**
