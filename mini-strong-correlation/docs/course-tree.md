# Course Dependency Tree — Strong Correlation

```
Strong Correlation (mini-strong-correlation)
│
├── Prerequisites
│   ├── Quantum Mechanics (Hilbert space, second quantization)
│   ├── Solid State Physics (band theory, tight-binding)
│   ├── Statistical Mechanics (Green's functions, partition functions)
│   └── Many-Body Theory (Feynman diagrams, self-energy)
│
├── Core Dependencies (within module)
│   ├── correlation.h → hubbard.h → mott.h
│   ├── heisenberg.h ← hubbard.h (superexchange J=4t²/U)
│   └── dmft.h ← correlation.h (Green's functions)
│
├── Build Order
│   1. correlation (Green's functions, Fermi liquid fundamentals)
│   2. hubbard (Hubbard model, exact diagonalization)
│   3. mott (Mott transition, depends on Hubbard)
│   4. heisenberg (spin model, superexchange from Hubbard)
│   5. dmft (DMFT, depends on Hubbard + correlation)
│
└── Downstream Modules
    ├── mini-topological-phase (spin liquids, fractionalization)
    ├── mini-quantum-many-body (DMRG, tensor networks)
    └── mini-superconductivity (pairing mechanism, cuprates)
```