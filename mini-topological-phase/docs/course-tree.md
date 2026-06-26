# Course Tree — mini-topological-phase

## Prerequisites

```
Solid State Physics (band theory, Bloch theorem)
    |
    +-> Quantum Mechanics (Berry phase, adiabatic theorem)
    |       |
    |       +-> Differential Geometry (fibre bundles, Chern classes)
    |
    +-> Topological Phase Theory
            |
            +-> Integer Quantum Hall Effect (TKNN, 1982)
            |       |
            |       +-> Haldane Model (Chern Insulator, 1988)
            |
            +-> Z2 Topological Insulators
            |       |
            |       +-> Kane-Mele Model (2005)
            |       +-> BHZ Model / Quantum Spin Hall Effect (2006)
            |
            +-> Topological Superconductors
            |       |
            |       +-> Kitaev Chain / Majorana Zero Modes (2001)
            |
            +-> Topological Classification
                    |
                    +-> Altland-Zirnbauer Ten-fold Way
                    +-> K-theory / Homotopy Groups
```

## Dependency Graph (Within Module)

```
topological_phase.h (core types, Pauli algebra, BZ mesh, eigensystems)
    |
    +-> models.h/models.c (SSH, Haldane, Kane-Mele, BHZ, Kitaev)
    |
    +-> berry_phase.h/berry_phase.c (Berry connection, curvature, phase, Wilson loop)
    |       |
    |       +-> chern_number.h/chern_number.c (Chern number, TKNN, skyrmion density)
    |
    +-> edge_states.h/edge_states.c (edge spectrum, surface GF)
    |
    +-> majorana.h/majorana.c (MZMs, Pfaffian, Kitaev diagonalization)
```

## Topic Progression (Pedagogical Order)

1. Berry phase in simple 2-level system (adiabatic theorem)
2. Berry curvature and Chern number (TKNN, QHE)
3. SSH model — simplest topological insulator (1D, chiral)
4. Haldane model — Chern insulator without magnetic field
5. Kane-Mele model — Z2 insulator with spin-orbit coupling
6. BHZ model — experimental realization in HgTe
7. Kitaev chain — Majorana zero modes in 1D
8. Bulk-boundary correspondence — universal principle
9. AZ classification — periodic table of topological phases
