# Course Alignment — mini-spintronics

## MIT 8.511: Theory of Solids (Spintronics Module)

| Topic | Implementation |
|-------|---------------|
| Spin transport in magnetic multilayers | `spin_transport.c` (GMR, TMR, SHE) |
| Landau-Lifshitz-Gilbert equation | `spin_dynamics.c` |
| Spin-transfer torque | `spin_dynamics.c` (Slonczewski model) |
| Magnetic anisotropy | `spin_interactions.c` |
| Domain walls and skyrmions | `spin_skyrmion.c` |

## Stanford PHYSICS 370: Condensed Matter Physics

| Topic | Implementation |
|-------|---------------|
| Exchange interactions | `spin_interactions.c` (Heisenberg, RKKY) |
| Spin waves / magnons | `spin_dynamics.c` (dispersion, group velocity) |
| Magnetic phase transitions | Documented in knowledge-graph.md |

## Berkeley PHYS 242: Condensed Matter Theory

| Topic | Implementation |
|-------|---------------|
| Dzyaloshinskii-Moriya interaction | `spin_interactions.c` (interfacial + bulk DMI) |
| Topological spin textures | `spin_skyrmion.c` (Q, Neel/Bloch profiles) |
| Chiral magnetism | `spin_skyrmion.c` (DMI-driven skyrmion stability) |

## Oxford CMT: Spintronics

| Topic | Implementation |
|-------|---------------|
| Giant/Tunnel magnetoresistance | `spin_transport.c` |
| Spin Hall effect | `spin_transport.c` (SHE + ISHE) |
| Spin-torque oscillators | `spin_applications.c` (STNO) |

## ETH 402-0800: Condensed Matter Physics

| Topic | Implementation |
|-------|---------------|
| Micromagnetic theory | `spin_micromagnetics.c` (3D grid, effective fields) |
| Magnetic domain structures | `spin_skyrmion.c` (domain wall, skyrmion profiles) |
| Magnetization dynamics | `spin_dynamics.c` (LLG + RK4 solver) |

## Cambridge Part III: Advanced Quantum Condensed Matter

| Topic | Implementation |
|-------|---------------|
| Topological aspects (skyrmions) | `spin_skyrmion.c` (topological charge, winding) |
| Spin-dependent transport theory | `spin_transport.c` (two-current model) |
| Spintronic devices | `spin_applications.c` (STT-MRAM, STNO, racetrack) |

## Princeton PHY 505: Condensed Matter

| Topic | Implementation |
|-------|---------------|
| Magnetic ordering | `spin_interactions.c` (FM/AFM/helical) |
| Spin-orbit coupling effects | DMI + SHE implementations |
| Nonequilibrium spin physics | STT, spin accumulation, spin diffusion |
