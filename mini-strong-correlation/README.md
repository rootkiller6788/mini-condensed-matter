# mini-strong-correlation — Strongly Correlated Electron Systems

> **Module Status: COMPLETE** ✅
>
> Reference: MIT 8.511 (Theory of Solids I) · Anderson · Imada · Georges et al.

## Knowledge Coverage Summary

| Level | Name | Status | Key Implementations |
|-------|------|--------|---------------------|
| **L1** | Definitions | COMPLETE | Hubbard/Heisenberg/t-J Hamiltonians, Mott insulator, Green's function, self-energy, spectral function |
| **L2** | Core Concepts | COMPLETE | Mott transition, superexchange, DMFT, RVB, heavy fermion, Luttinger liquid |
| **L3** | Math Structures | COMPLETE | Fock space, SU(2) spin algebra, Hilbert transform, Lanczos tridiagonal |
| **L4** | Fundamental Laws | COMPLETE | Hubbard Hamiltonian, Mott criterion U/W, Luttinger theorem, f-sum rule, Haldane conjecture |
| **L5** | Computational Methods | COMPLETE | Exact diagonalization (Lanczos), DMFT self-consistency, IPT solver, spin wave theory |
| **L6** | Canonical Systems | COMPLETE | 1D/2D Hubbard, Bethe lattice, Heisenberg chain, Anderson impurity |
| **L7** | Applications | COMPLETE | Cuprates, heavy fermions, organic conductors, VO2, ZSA classification |
| **L8** | Advanced Topics | PARTIAL | Cluster DMFT, quantum criticality, NFL documented; SYK model pending |
| **L9** | Research Frontiers | PARTIAL | High-Tc, strange metals, pseudogap, spin liquids documented |

**Score: 17/18 (COMPLETE threshold: ≥16)**

## Core Definitions (L1)

- **Hubbard Model**: H = -t Σ c†c + U Σ n↑n↓ — minimal model for correlated electrons
- **Heisenberg Model**: H = J Σ Sᵢ·Sⱼ with J = 4t²/U (superexchange)
- **t-J Model**: Projected Hubbard on the no-double-occupancy subspace
- **Anderson Impurity Model**: Single magnetic impurity in a metallic host
- **Mott Insulator**: Correlation-driven insulator with U/W ≳ 1
- **Green's Function**: G^R(ω) = 1/(ω - ε - Σ(ω))
- **Self-Energy**: Σ(k,ω) — all interaction effects beyond independent particles
- **Spectral Function**: A(k,ω) = -Im G(k,ω)/π — measured by ARPES

## Core Theorems (L4)

| Theorem | Formula | Reference |
|---------|---------|-----------|
| Mott Criterion | Metal-insulator when U/W ≳ 1 | Mott (1949) |
| Superexchange | J = 4t²/U | Anderson (1959) |
| Luttinger Theorem | V_FS = (2π)^d × n (invariant) | Luttinger (1960) |
| f-Sum Rule | ∫ dω A(k,ω) = 1 | Exact |
| Haldane Conjecture | Integer S: gapped, half-integer: gapless | Haldane (1983) |
| Brinkman-Rice | U_c = 8|ε̄|, Z → 0 at transition | Brinkman-Rice (1970) |
| Spin Wave Dispersion | ω(k) = 2JSz√(1-γ_k²) (AFM) | Anderson (1952) |
| Kadowaki-Woods | A/γ² ≈ 10⁻⁵ μΩ cm mol² K²/mJ² | Kadowaki-Woods (1986) |

## Core Algorithms (L5)

| Algorithm | File | Complexity |
|-----------|------|------------|
| Lanczos exact diagonalization | hubbard.c, heisenberg.c | O(m × dim × N_bonds) |
| Fock space combinatorial generation | hubbard.c | O(dim × N) |
| DMFT self-consistency loop | dmft.c | O(iterations × N_ω) |
| IPT impurity solver | dmft.c | O(N_ω) per iteration |
| Hilbert transform (Kramers-Kronig) | dmft.c | O(N_ω × N_ε) |
| Spin wave dispersion | heisenberg.c | O(N_k) |
| Lindhard function | correlation.c | O(N_k × N_ω) |

## Classical Problems (L6)

1. **1D Hubbard chain** — Lieb-Wu exact solution, spin-charge separation
2. **2D Hubbard at half-filling** — AFM Mott insulator, d-wave SC upon doping
3. **Bethe lattice** — DMFT exact limit, semi-circular DOS
4. **Heisenberg chain** — Bethe ansatz, Haldane gap for integer S
5. **Single-impurity Anderson** — Kondo effect, Wilson ratio

## Course Alignment

| School | Course | Relevant Topics |
|--------|--------|-----------------|
| **MIT** | 8.511 Theory of Solids I | Hubbard model, Mott transition, DMFT |
| **Stanford** | PHYSICS 370 CM II | Heisenberg model, spin waves, RVB |
| **Berkeley** | PHYS 242 Strongly Correlated Electrons | Hubbard, t-J, cuprates |
| **Cambridge** | Part III Quantum Condensed Matter | Mott insulators, Kondo, heavy fermions |
| **Oxford** | CMT Quantum Many-Body Theory | Fermi liquid, Luttinger theorem, DMFT |
| **ETH** | 402-0848 Correlated Electron Systems | DMFT, Hubbard model, Mott transition |

## Directory Structure

```
mini-strong-correlation/
├── README.md                  ← This file (COMPLETE ✅)
├── Makefile                   ← make test (37/37 pass)
├── include/                   ← 5 header files (2436 lines)
│   ├── hubbard.h              ← Hubbard model + exact diagonalization
│   ├── mott.h                 ← Mott transition + ZSA classification
│   ├── heisenberg.h           ← Heisenberg model + spin wave theory
│   ├── dmft.h                 ← DMFT + IPT solver
│   └── correlation.h          ← Fermi liquid, Luttinger liquid, heavy fermion
├── src/                       ← 5 C files + 1 Lean file (3510 lines)
│   ├── hubbard.c              ← Lanczos ED, Green's function, observables
│   ├── mott.c                 ← Mott criterion, Brinkman-Rice, optical conductivity
│   ├── heisenberg.c           ← ED, spin wave, RVB, thermodynamics
│   ├── dmft.c                 ← DMFT loop, IPT, Hilbert transform
│   ├── correlation.c          ← Green's functions, NFL, Luttinger liquid, CDW/SDW
│   └── strong_correlation.lean ← Formal verification (SU(2), superexchange, Mott criterion)
├── tests/
│   └── test_main.c            ← 37 tests (all passing)
├── examples/
│   ├── example_hubbard_1d.c   ← Hubbard model ED + U scan
│   ├── example_mott.c         ← Mott transition analysis
│   └── example_heisenberg.c   ← Heisenberg model + magnetism
└── docs/
    ├── knowledge-graph.md     ← Full L1-L9 coverage
    ├── coverage-report.md     ← Per-level assessment
    ├── gap-report.md          ← Missing implementations
    ├── course-alignment.md    ← Nine-school mapping
    └── course-tree.md         ← Dependency tree
```

## Line Count

```
include/  +  src/  =  5946 lines (requirement: ≥3000) ✓
```

## Build & Test

```bash
make          # build library + test
make test     # build + run all tests (37/37 pass)
make clean    # remove build artifacts
```

---

**Completed:** 2026-06-20
**Status:** COMPLETE ✅ (L1-L7 Complete, L8-L9 Partial)
**Total lines (include/ + src/):** 5946
**Tests:** 37/37 passing
