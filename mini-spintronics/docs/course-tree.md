# Course Dependency Tree — mini-spintronics

## Prerequisites

```
Quantum Mechanics (spin-1/2, Pauli matrices)
    └── Solid State Physics (band structure, Fermi surface)
            └── Electromagnetism (Maxwell equations, magnetostatics)
                    └── MINI-SPINTRONICS
                            ├── Spin Core (spin algebra, Pauli matrices, SU(2))
                            │       └── Spin Transport (GMR, TMR, SHE)
                            │       └── Spin Dynamics (LLG, STT)
                            │       └── Spin Interactions (exchange, DMI, RKKY)
                            │               └── Spin Skyrmions (topology, energy)
                            │                       └── Spin Micromagnetics (3D simulation)
                            │                               └── Spin Applications (STT-MRAM, STNO, racetrack)
                            └── Depends on: mini-quantum-mechanics, mini-solid-state-physics
```

## Internal Dependency Order

1. `spin_core.h/c` — No internal dependencies (standalone)
2. `spin_transport.h/c` — Depends on spin_core
3. `spin_dynamics.h/c` — Depends on spin_core
4. `spin_interactions.h/c` — Depends on spin_core
5. `spin_skyrmion.h/c` — Depends on spin_core, spin_interactions
6. `spin_micromagnetics.h/c` — Depends on spin_core, spin_interactions, spin_dynamics, spin_transport
7. `spin_applications.c` — Depends on spin_core, spin_dynamics, spin_transport, spin_interactions, spin_skyrmion

## Cross-Module Dependencies

- Uses physical constants from internal definitions (gamma, mu_B, hbar, e, k_B, mu_0)
- No external C library dependencies beyond math.h
- All data structures self-contained in the 6 header files
- Tests and examples link against all 7 source files

## L9 Research Frontiers (documented, not implemented)

These topics depend on the current module as prerequisite:
- Majorana spintronics (requires topological band theory + superconductivity)
- 2D material spintronics (requires 2D material physics + SOC)
- Antiferromagnetic spintronics (requires AFM order parameter theory)
- Topological spintronics (requires topological insulator theory)
