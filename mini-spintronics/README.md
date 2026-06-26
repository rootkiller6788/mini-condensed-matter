# mini-spintronics — Spin Electronics (Spintronics)

> Reference: MIT 8.511 (Theory of Solids) · Zutic et al., RMP 76, 323 (2004) · Chappert et al., Nature Mat. 6, 813 (2007)

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Complete (4 applications: STT-MRAM, STNO, Racetrack, GMR Sensor)
- **L8**: Partial (4/5 advanced topics: Thiele dynamics, Skyrmion Hall, RKKY, interfacial DMI)
- **L9**: Partial (documented: AFM spintronics, 2D spintronics, topological spintronics, Majorana)

**Line count**: include/ + src/ = 3659 lines ≥ 3000
**Tests**: 212+ assertions across 5 test suites, all passing
**Examples**: 3 end-to-end examples (STT switching, GMR sensor, skyrmion lattice)

---

## Nine-Level Knowledge Coverage

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | ✅ Complete | 19 structs: Spin3, PauliMatrices, GMRStack, TunnelJunction, LLGParams, SkyrmionParams, MicromagneticGrid3D... |
| **L2** | Core Concepts | ✅ Complete | Spin precession, Gilbert damping, STT, GMR/TMR/SHE, exchange, DMI, skyrmions, micromagnetics |
| **L3** | Math Structures | ✅ Complete | SU(2) algebra, SO(3) double cover, topological charge Q, winding number, Thiele equation |
| **L4** | Fundamental Laws | ✅ Complete | LLG equation, Slonczewski STT, Julliere TMR, Mott model, Heisenberg, DMI, RKKY, Stoner-Wohlfarth, Kittel FMR |
| **L5** | Algorithms | ✅ Complete | RK4 integration, finite-difference Laplacian, Berg-Luscher solid angle, energy diagnostics, effective field assembly |
| **L6** | Canonical Systems | ✅ Complete | STT switching, GMR spin valve, Neel/Bloch skyrmions, FMR, spin waves, domain walls |
| **L7** | Applications | ✅ Complete | STT-MRAM, Spin-torque oscillator, Racetrack memory, GMR field sensor |
| **L8** | Advanced Topics | ⚠️ Partial | Skyrmion dynamics (Thiele), Skyrmion Hall effect, RKKY oscillatory coupling, interfacial DMI |
| **L9** | Research Frontiers | ⚠️ Partial | AFM spintronics, 2D material spintronics, topological spintronics, Majorana spintronics (documented) |

---

## Core Definitions

| Struct | Header | Description |
|--------|--------|-------------|
| `Spin3` | `spin_core.h` | 3D spin/magnetization vector |
| `Complex2x2` | `spin_core.h` | 2x2 complex matrix for Pauli algebra |
| `PauliMatrices` | `spin_core.h` | sigma_x, sigma_y, sigma_z |
| `MagnetizationCell` | `spin_core.h` | Discretized magnetization element |
| `FerromagneticLayer` | `spin_core.h` | Material parameters for FM layer |
| `GMRStack` | `spin_transport.h` | Multilayer for GMR |
| `TunnelJunction` | `spin_transport.h` | MTJ parameters (TMR) |
| `SpinHallMaterial` | `spin_transport.h` | SHE material properties |
| `LLGParams` | `spin_dynamics.h` | LLG equation parameters |
| `STTParams` | `spin_dynamics.h` | Slonczewski STT parameters |
| `DMIVector` | `spin_interactions.h` | Dzyaloshinskii-Moriya vector |
| `RKKYParams` | `spin_interactions.h` | RKKY coupling parameters |
| `MagnetizationGrid2D` | `spin_skyrmion.h` | 2D discretized magnetization |
| `SkyrmionParams` | `spin_skyrmion.h` | Skyrmion material parameters |
| `MicromagneticGrid3D` | `spin_micromagnetics.h` | 3D micromagnetic grid |

---

## Core Theorems / Laws

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Landau-Lifshitz-Gilbert | dm/dt = -gamma/(1+alpha^2) * [m x H + alpha*m x (m x H)] | `llg_dmdt()` |
| Slonczewski STT | tau = a_J * [epsilon * m x (m x m_fixed) + epsilon' * m x m_fixed] | `stt_slonczewski_torque()` |
| Julliere TMR | TMR = 2*P1*P2 / (1 - P1*P2) | `tmr_julliere_ratio()` |
| Mott GMR | R = R_up*R_down / (R_up + R_down) | `gmr_multilayer_resistance()` |
| Spin Hall | J_s = theta_SH * (hbar/2e) * J_c x sigma | `she_spin_current()` |
| Heisenberg exchange | E = -J * S_i · S_j | `exchange_heisenberg_energy()` |
| DMI energy | E = D_ij · (S_i x S_j) | `dmi_energy()` |
| RKKY coupling | J(d) = J0 * sin(2kF*d)/d^2 * exp(-d/lambda) | `rkky_coupling()` |
| Stoner-Wohlfarth | H_sw = H_k / (sin^(2/3)theta + cos^(2/3)theta)^(3/2) | `anisotropy_stoner_wohlfarth_field()` |
| Kittel FMR | omega = gamma * sqrt(H*(H+Ms)) (in-plane) | `llg_fmr_frequency()` |
| Topological charge | Q = (1/4pi) * integral m · (dm/dx x dm/dy) dxdy | `skyrmion_topological_charge()` |
| Thiele equation | G x (v_s - v) + D · (beta*v_s - alpha*v) = 0 | `skyrmion_thiele_velocity()` |

---

## Core Algorithms

| Algorithm | Complexity | Implementation |
|-----------|-----------|---------------|
| RK4 (LLG integration) | O(N) per step | `llg_rk4_step()` |
| Berg-Luscher solid angle | O(N) per plaquette | `skyrmion_plaquette_solid_angle()` |
| 6-neighbor Laplacian | O(Nx*Ny*Nz) | `mm_compute_exchange_field()` |
| Finite-difference gradients | O(N) per cell | dmi_energy, exchange_energy, etc. |
| Thiele velocity solve | O(1) | `skyrmion_thiele_velocity()` |

---

## Canonical Problems / Examples

| Problem | Example File | Lines |
|---------|-------------|-------|
| STT magnetization switching | `examples/example_stt_switching.c` | 90+ |
| GMR spin valve sensor response | `examples/example_gmr_sensor.c` | 95+ |
| Skyrmion stability phase diagram | `examples/example_skyrmion_lattice.c` | 160+ |

---

## Nine-School Course Mapping

| School | Course | Key Coverage |
|--------|--------|-------------|
| **MIT** | 8.511 Theory of Solids | GMR/TMR, STT, LLG, skyrmions |
| **Stanford** | PHYSICS 370 CM | Exchange, spin waves, magnons |
| **Berkeley** | PHYS 242 CM Theory | DMI, topological textures, chiral magnetism |
| **Oxford** | CMT Spintronics | GMR, TMR, SHE, STNO |
| **ETH** | 402-0800 CM | Micromagnetics, domain structures |
| **Cambridge** | Part III Adv. QCM | Topological aspects, spin transport theory |
| **Princeton** | PHY 505 CM | Magnetic ordering, SOC effects |
| **Caltech** | Ph 106/125 | Spin dynamics, quantum magnetism |
| **Tokyo** | Quantum Mechanics / Stat Mech | Spin-1/2 systems, RKKY |

---

## Directory Structure

```
mini-spintronics/
├── Makefile                   # make test -> build + run all tests
├── README.md                  # This file
├── include/
│   ├── spin_core.h            # Spin3, Pauli, magnetization, physical constants
│   ├── spin_transport.h       # GMR, TMR, Spin Hall Effect
│   ├── spin_dynamics.h        # LLG equation, STT, spin waves
│   ├── spin_interactions.h    # Exchange, DMI, RKKY, anisotropy, demag
│   ├── spin_skyrmion.h        # 2D grid, topology, energy, profiles, dynamics
│   └── spin_micromagnetics.h  # 3D grid, effective fields, energy diagnostics
├── src/
│   ├── spin_core.c            # Spin algebra, Pauli, SU(2) rotations
│   ├── spin_transport.c       # GMR/TMR/SHE implementations
│   ├── spin_dynamics.c        # LLG, STT, RK4, spin waves
│   ├── spin_interactions.c    # Exchange, DMI, RKKY, anisotropy, demag
│   ├── spin_skyrmion.c        # Grid ops, topology, energy, profiles, Thiele
│   ├── spin_micromagnetics.c  # 3D grid, field computation, energy maps
│   └── spin_applications.c    # STT-MRAM, STNO, racetrack memory
├── tests/
│   ├── test_spin_core.c       # 47 tests
│   ├── test_spin_transport.c  # 25 tests
│   ├── test_spin_dynamics.c   # 22 tests
│   ├── test_spin_interactions.c # 18 tests
│   └── test_spin_skyrmion.c   # 122 tests
├── examples/
│   ├── example_stt_switching.c
│   ├── example_gmr_sensor.c
│   └── example_skyrmion_lattice.c
├── docs/
│   ├── knowledge-graph.md     # Full L1-L9 knowledge map
│   ├── coverage-report.md     # Coverage assessment per level
│   ├── gap-report.md          # Missing/partial items
│   ├── course-alignment.md    # Nine-school course mapping
│   └── course-tree.md         # Prerequisite tree
├── notebooks/                 # (reserved for Jupyter notebooks)
├── demos/                     # (reserved for visualization)
└── benches/                   # (reserved for benchmarks)
```

## Building and Testing

```bash
make test         # Build and run all 5 test suites
make examples     # Build all 3 examples
make run-examples # Build and run all examples
make clean        # Remove build artifacts
make count        # Print line counts
```

## References

- Zutic, Fabian, Sarma, Rev. Mod. Phys. 76, 323 (2004) — Spintronics review
- Chappert, Fert, Van Dau, Nature Materials 6, 813 (2007) — Emergence of spin electronics
- Landau & Lifshitz, Phys. Z. Sowjetunion 8, 153 (1935) — LL equation
- Gilbert, IEEE Trans. Magn. 40, 3443 (2004) — Gilbert damping
- Slonczewski, JMMM 159, L1 (1996) — STT theory
- Julliere, Phys. Lett. 54A, 225 (1975) — TMR model
- Baibich et al., PRL 61, 2472 (1988) — First GMR
- Muhlbauer et al., Science 323, 915 (2009) — Skyrmion lattice observation
- Nagaosa & Tokura, Nature Nano. 8, 899 (2013) — Skyrmion review
- Parkin et al., Science 320, 190 (2008) — Racetrack memory
- Kittel, Introduction to Solid State Physics (2004)
