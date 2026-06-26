# Knowledge Graph — mini-spintronics

## L1: Definitions (Complete)

| Entry | C Implementation | Description |
|-------|-----------------|-------------|
| Spin3 | `include/spin_core.h` typedef | 3D spin vector (x,y,z components) |
| PauliMatrices | `include/spin_core.h` typedef | sigma_x, sigma_y, sigma_z as Complex2x2 |
| Complex2x2 | `include/spin_core.h` typedef | 2x2 complex matrix (re[4], im[4]) |
| MagnetizationCell | `include/spin_core.h` typedef | M vector + Ms + volume |
| FerromagneticLayer | `include/spin_core.h` typedef | Ms, A_ex, Ku, easy_axis, alpha, thickness, P |
| SpinConductivity | `include/spin_transport.h` | sigma_up, sigma_down, beta, lambda_sf |
| SpinResistivity | `include/spin_transport.h` | rho_up, rho_down, rho_star |
| GMRStack | `include/spin_transport.h` | multilayer with thickness, resistivity, angles |
| TunnelJunction | `include/spin_transport.h` | P1, P2, area, thickness, barrier_height, RA |
| SpinHallMaterial | `include/spin_transport.h` | theta_SH, sigma, sigma_SH, lambda_sf, spin_orientation |
| SpinCurrentTensor | `include/spin_transport.h` | rank-2 tensor J_s^{alpha,i} |
| LLGParams | `include/spin_dynamics.h` | gamma, alpha, Ms |
| STTParams | `include/spin_dynamics.h` | J, P, Lambda, epsilon_prime |
| DMIVector | `include/spin_interactions.h` | D, type, r_ij |
| RKKYParams | `include/spin_interactions.h` | J0, kF, lambda |
| DemagFactors | `include/spin_interactions.h` | Nx, Ny, Nz |
| MagnetizationGrid2D | `include/spin_skyrmion.h` | 2D grid with Spin3 **m |
| SkyrmionParams | `include/spin_skyrmion.h` | A_ex, D, Ku, easy_axis, Ms, H_ext |
| MicromagneticGrid3D | `include/spin_micromagnetics.h` | 3D grid with per-cell Ku and easy_axis |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Spin vector algebra | `spin3_add/sub/scale/dot/cross/norm` in `spin_core.c` |
| Pauli matrix algebra | `pauli_matrices_init`, `pauli_projection`, `pauli_eigenvalues` |
| Magnetization precession | `llg_precession_term` in `spin_dynamics.c` |
| Gilbert damping | `llg_damping_term`, `llg_dmdt` in `spin_dynamics.c` |
| Spin-transfer torque | `stt_slonczewski_torque` and sub-torques |
| Two-current model (GMR) | `gmr_multilayer_resistance` in `spin_transport.c` |
| Julliere tunneling (TMR) | `tmr_julliere_ratio`, `tmr_conductance` |
| Spin Hall effect | `she_spin_current`, `she_inverse_spin_current` |
| Heisenberg exchange | `exchange_heisenberg_energy` in `spin_interactions.c` |
| Dzyaloshinskii-Moriya | `dmi_energy`, `dmi_interfacial_energy_density` |
| RKKY coupling | `rkky_coupling`, `rkky_coupling_sign` |
| Magnetic anisotropy | Uniaxial + cubic anisotropy energy/field |
| Demagnetizing fields | `demag_field`, `demag_energy_density` |
| Topological protection | `skyrmion_topological_charge` in `spin_skyrmion.c` |
| Skyrmion Hall effect | `skyrmion_hall_angle` |
| Micromagnetic continuum | 2D/3D grid energy and field computation |

## L3: Mathematical Structures (Complete)

| Structure | Implementation |
|-----------|---------------|
| SU(2) Lie algebra | `pauli_matrices_init`, `su2_rotation_matrix` |
| SO(3) via SU(2) | `su2_rotate_vector` — double cover mapping |
| Spin Hamiltonian | Energy functionals in `spin_interactions.c` |
| Winding number / homotopy | `skyrmion_winding_number`, pi_2(S^2) = Z |
| Topological charge Q | `skyrmion_topological_charge` via Berg-Luscher solid angles |
| Thiele equation | `skyrmion_thiele_velocity` — gyrotropic dynamics |
| Demag tensor | Diagonal demagnetizing factors Nx+Ny+Nz=1 |

## L4: Fundamental Laws (Complete)

| Theorem / Law | Implementation |
|---------------|---------------|
| LLG equation | `llg_dmdt` — full explicit form: dm/dt = -gamma/(1+alpha^2) * [m x H + alpha*m x (m x H)] |
| Slonczewski STT | `stt_slonczewski_torque` — damping-like + field-like terms |
| Julliere TMR formula | TMR = 2*P1*P2/(1-P1*P2) |
| Mott two-current model | `gmr_multilayer_resistance` — spin-resolved transport |
| Spin Hall equation | J_s = theta_SH * (hbar/2e) * J_c x sigma |
| Heisenberg exchange | E = -J * S_i · S_j |
| DMI energy | E = D_ij · (S_i x S_j) |
| RKKY oscillation | J(d) = J0 * sin(2kF*d)/d^2 * exp(-d/lambda) |
| Stoner-Wohlfarth | `anisotropy_stoner_wohlfarth_field` |
| Kittel FMR | `llg_fmr_frequency` — in-plane and perpendicular |
| Spin wave dispersion | `spin_wave_dispersion` — Holstein-Primakoff |
| Brown's micromagnetics | `mm_compute_exchange_field` et al. |

## L5: Computational Methods (Complete)

| Method | Implementation |
|--------|---------------|
| RK4 integration | `llg_rk4_step` in `spin_dynamics.c` |
| LLG time evolution | `llg_evolve` — multi-step with STT |
| Finite-difference Laplacian | `exchange_field`, `mm_compute_exchange_field` |
| Discrete topological charge | `skyrmion_topological_charge` — Berg-Luscher plaquette |
| Energy minimization (grid) | `mm_total_energy` + 2D/3D energy diagnostics |
| Effective field assembly | `mm_assemble_effective_field` — all 4 field components |
| Random state initialization | `mm_grid3d_set_random` — LCG-based |
| Energy density mapping | `mm_energy_density_map` |

## L6: Canonical Systems (Complete)

| System | Implementation |
|--------|---------------|
| STT switching | `example_stt_switching.c` — macrospin dynamics |
| FMR frequency | `llg_fmr_frequency` — Kittel formula |
| Spin wave spectrum | `spin_wave_dispersion`, `spin_wave_group_velocity` |
| GMR spin valve | `example_gmr_sensor.c` — angular response |
| Neel skyrmion | `skyrmion_set_neel_profile` — radial profile |
| Bloch skyrmion | `skyrmion_set_bloch_profile` — tangential profile |
| Skyrmion stability | `example_skyrmion_lattice.c` — energy vs FM, field scan |
| Domain wall | `domain_wall_width`, `domain_wall_energy_density` |
| Stoner-Wohlfarth hysteresis | `anisotropy_stoner_wohlfarth_field` — angle-dependent H_sw |

## L7: Applications (Complete — 3 applications)

| Application | Implementation |
|-------------|---------------|
| STT-MRAM | `sttmram_cell_init`, `sttmram_read_resistance`, `sttmram_write`, `sttmram_thermal_stability`, `sttmram_write_error_rate` |
| Spin-torque oscillator | `stno_init`, `stno_oscillation_frequency`, `stno_output_power`, `stno_linewidth` |
| Racetrack memory | `racetrack_init`, `racetrack_dw_velocity`, `racetrack_shift`, `racetrack_read_bit`, `racetrack_frequency` |
| GMR sensor | `example_gmr_sensor.c` — angle detection, field response |

## L8: Advanced Topics (Partial — 3 topics)

| Topic | Implementation |
|-------|---------------|
| Skyrmion dynamics (Thiele) | `skyrmion_thiele_velocity`, `skyrmion_hall_angle` |
| Skyrmion Hall effect | Topological Magnus force, Hall angle calculation |
| RKKY oscillatory coupling | `rkky_coupling`, `rkky_transition_thickness` |
| Interfacial DMI | `dmi_interfacial_energy_density`, `dmi_effective_field` |

## L9: Research Frontiers (Partial — documented)

| Topic | Status |
|-------|--------|
| Antiferromagnetic spintronics | Documented, not yet implemented |
| 2D material spintronics (graphene/TMD) | Documented, not yet implemented |
| Topological spintronics (topological insulators) | Documented, not yet implemented |
| Majorana spintronics | Documented, not yet implemented |
