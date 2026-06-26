# Mini Condensed Matter Physics

A collection of **from-scratch, zero-dependency C implementations** of university-level condensed matter physics and materials theory. Each module maps to MIT, Stanford, Princeton, and other top-tier university graduate courses, translating textbook equations into runnable, self-contained C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-2d-materials](mini-2d-materials/) | Berry curvature, Dirac fermions, graphene lattice, moiré superlattices, valleytronics, tight-binding, DOS/transport | MIT 6.730, MIT 6.732, Stanford PHYSICS 270 |
| [mini-quantum-computing-hardware](mini-quantum-computing-hardware/) | Josephson junctions (RCSJ model), superconducting qubits, dispersive readout, surface code, quantum error correction | MIT 6.443, Yale PHYS 479, ETH Quantum Engineering |
| [mini-quantum-hall](mini-quantum-hall/) | Landau level quantization, IQHE plateaus, FQHE (Laughlin states), composite fermions, TKNN invariant, hierarchy construction | MIT 8.511, Princeton PHY 525, Cambridge Part III QFT |
| [mini-quantum-many-body](mini-quantum-many-body/) | Second quantization, Green's functions, exact diagonalization (Lanczos), linear response (Lindhard/RPA), self-energy (Dyson/GW/Hartree-Fock) | MIT 8.514, Stanford PHYSICS 370, Berkeley PHYS 242 |
| [mini-soft-matter](mini-soft-matter/) | Liquid crystals (order parameters, elastic theory), polymers (single-chain statistics), colloids (DLVO, Brownian), membranes (Helfrich), gels (percolation) | MIT 8.231, Stanford PHYSICS 372, Harvard Applied Physics 225 |
| [mini-spintronics](mini-spintronics/) | LLG magnetization dynamics, exchange/DMI/RKKY interactions, micromagnetics, skyrmions, GMR/TMR, spin Hall effect, spin-transfer torque | MIT 6.731, Stanford PHYSICS 373, Cambridge Part III Magnetism |
| [mini-strong-correlation](mini-strong-correlation/) | Hubbard model, DMFT (dynamical mean-field theory), Heisenberg superexchange, Mott transition, strong-coupling expansion (t-J model) | MIT 8.511, MIT 8.514, Oxford CMT, Berkeley PHYS 242 |
| [mini-topological-phase](mini-topological-phase/) | Chern number, Z2 invariant, Berry phase/curvature, edge states (bulk-boundary correspondence), Majorana zero modes, Altland-Zirnbauer classification | MIT 8.511, Princeton PHY 525, Stanford PHYSICS 370 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `include/`, `src/`, `tests/` with standalone Makefile
- **Theory-to-code mapping** — every header file documents the physics textbook reference and course alignment
- **Graduate-level rigour** — implementations follow primary literature (Prange & Girvin, Jain, Hubbard, Bernevig & Hughes, etc.) with theorem-proof annotations in code

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-2d-materials
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-condensed-matter/
├── mini-2d-materials/              # 2D Materials & Dirac Fermion Physics
├── mini-quantum-computing-hardware/ # Superconducting Qubits & Surface Code
├── mini-quantum-hall/              # Integer & Fractional Quantum Hall Effect
├── mini-quantum-many-body/         # Quantum Many-Body Theory & Green's Functions
├── mini-soft-matter/               # Liquid Crystals, Polymers, Colloids, Membranes
├── mini-spintronics/               # Micromagnetics, Skyrmions, Spin Transport
├── mini-strong-correlation/        # Hubbard Model, DMFT, Mott Transition
└── mini-topological-phase/         # Chern Number, Z2 Invariant, Majorana Fermions

```

## License

MIT
