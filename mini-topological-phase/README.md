# mini-topological-phase — Topological Phases of Matter

> Reference: MIT 8.511 / Bernevig & Hughes / Hasan & Kane RMP 82, 3045

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Partial+ (topological quantum computing documented, spintronics API)
- **L8**: Partial+ (valley Chern, quantum metric, Majorana polarization)
- **L9**: Partial (documented: fractional Chern insulators, Majorana qubits)

**Line count**: `include/` + `src/` = **4550 lines** (threshold: 3000)

---

## Core Definitions (L1)

| Definition | Type/Function | Location |
|---|---|---|
| Chern number | `tp_chern_number_fhs()` | `chern_number.c` |
| Z2 invariant | `tp_kitaev_topological_invariant()`, `tp_bhz_z2()` | `models.c` |
| Berry phase | `tp_berry_phase_closed()` | `berry_phase.c` |
| Berry curvature | `tp_berry_curvature_2d()` | `berry_phase.c` |
| Berry connection | `tp_berry_connection_1d()` | `berry_phase.c` |
| Zak phase | `tp_zak_phase()` | `berry_phase.c` |
| Winding number | `tp_ssh_winding_number()` | `models.c` |
| Majorana zero mode | `tp_is_majorana_zero_mode()` | `majorana.c` |
| Pfaffian invariant | `tp_pfaffian_2x2()`, `tp_pfaffian_4x4()` | `majorana.c` |
| Skyrmion density | `tp_skyrme_density()` | `chern_number.c` |
| AZ symmetry classes | `tp_invariant_kind_t`, `tp_symmetry_class_t` | `topological_phase.h` |
| Quantum metric | `tp_quantum_metric()` | `berry_phase.c` |

## Core Theorems (L4)

1. **TKNN Formula** (Thouless et al., 1982):
   σ_xy = C · e²/h, where C = (1/2π) ∫_BZ F_xy d²k
   → `tp_hall_conductance()`, `tp_hall_conductance_si()`

2. **Bulk-Boundary Correspondence**: # edge modes = |Chern number|
   → `tp_edge_spectrum_ribbon()`, `tp_find_edge_states()`

3. **Kitaev's Z2 Invariant**: M = sgn(Pf[iH(0)]) · sgn(Pf[iH(π)])
   → `tp_kitaev_topological_invariant()`

4. **Band Inversion Criterion**: Z2 = 1 when M·B > 0 (BHZ model)
   → `tp_bhz_z2()`

## Core Algorithms (L5)

| Algorithm | Function | Complexity |
|---|---|---|
| Fukui-Hatsugai-Suzuki (Chern) | `tp_chern_number_fhs()` | O(Nx·Ny) |
| Skyrmion density integration | `tp_chern_number_winding()` | O(Nx·Ny) |
| King-Smith-Vanderbilt (Berry phase) | `tp_berry_phase_closed()` | O(N) |
| Jacobi eigenvalue (4x4 Hermitian) | `tp_herm_4x4_eigensystem()` | O(N³) per sweep |
| Iterative surface Green's function | `tp_surface_green_function()` | O(iter · N³) |
| Kitaev chain diagonalization (analytic) | `tp_kitaev_chain_diagonalize()` | O(N) |
| Wilson loop / Wannier centers | `tp_wilson_loop_1d()` | O(Nx·Ny) |

## Canonical Systems (L6)

| Model | Year | Invariant | Phase Condition |
|---|---|---|---|
| SSH | 1979 | Z (winding) | \|v\| < \|w\| |
| Haldane | 1988 | Z (Chern) | \|M\| < 3√3\|t₂ sin φ\| |
| Kane-Mele | 2005 | Z₂ | \|λ_v\| < 3√3\|λ_SO\| |
| BHZ (HgTe) | 2006 | Z₂ | M·B > 0 |
| Kitaev chain | 2001 | Z₂ | \|μ\| < 2\|t\| |

## API Reference

| Function | Description |
|---|---|
| `tp_chern_number_fhs()` | Chern number via lattice gauge theory |
| `tp_chern_number_winding()` | Chern number via skyrmion density |
| `tp_berry_phase_closed()` | Berry phase for closed loop |
| `tp_berry_curvature_2d()` | Berry curvature on 2D BZ mesh |
| `tp_zak_phase()` | Zak phase (1D Berry phase) |
| `tp_wilson_loop_1d()` | Hybrid Wannier charge centers |
| `tp_quantum_metric()` | Fubini-Study metric on Bloch bundle |
| `tp_ssh_hamiltonian()` | SSH model H(k) |
| `tp_ssh_winding_number()` | SSH winding number |
| `tp_haldane_hamiltonian()` | Haldane model H(k) |
| `tp_haldane_gap()` | Haldane model gap |
| `tp_kane_mele_hamiltonian()` | Kane-Mele model H(k) |
| `tp_kane_mele_z2()` | Kane-Mele Z2 invariant |
| `tp_bhz_hamiltonian()` | BHZ model H(k) (HgTe) |
| `tp_bhz_z2()` | BHZ Z2 invariant |
| `tp_bhz_edge_dispersion()` | Helical edge state energy |
| `tp_kitaev_hamiltonian()` | Kitaev chain BdG H(k) |
| `tp_kitaev_topological_invariant()` | Kitaev Z2 invariant |
| `tp_kitaev_chain_diagonalize()` | Real-space Kitaev diagonalization |
| `tp_is_majorana_zero_mode()` | MZM detection |
| `tp_majorana_polarization()` | Bulk polarization invariant |
| `tp_tsc_phase_diagram()` | Phase diagram scan |
| `tp_pfaffian_2x2()` | Pfaffian of 2x2 skew matrix |
| `tp_pfaffian_4x4()` | Pfaffian of 4x4 skew matrix |
| `tp_skyrme_density()` | Skyrmion density at k-point |
| `tp_hall_conductance()` | TKNN Hall conductance (e²/h) |
| `tp_valley_chern_number()` | Valley-resolved Chern number |
| `tp_edge_spectrum_ribbon()` | Edge spectrum for ribbon geometry |
| `tp_find_edge_states()` | Identify edge-localized states |
| `tp_surface_green_function()` | Iterative surface GF |
| `tp_surface_spectral_function()` | Surface spectral function |

## Nine-School Course Mapping

| School | Course | Topic Coverage |
|---|---|---|
| MIT | 8.511 Theory of Solids | Berry phase, TKNN, topological insulators |
| Stanford | PHYSICS 370 CM II | Topological phases, quantum spin Hall |
| Berkeley | PHYS 242 CM | Chern insulators, Z2 invariants |
| Caltech | Ph 223 CM | QHE, topological band theory |
| Princeton | PHY 525 CM II | Topological classification, edge states |
| Cambridge | Part III Topological Phases | SSH, Kitaev, AZ classification |
| Oxford | CMT Programme | Topological insulators & superconductors |
| ETH | 402-0885 Topological States | BHZ model, Weyl semimetals |
| U. Tokyo | Quantum Matter Physics | Majorana, topological SC |

## Directory Structure

```
mini-topological-phase/
├── README.md              ← This file
├── Makefile               ← Build system
├── include/
│   ├── topological_phase.h ← Core types, Pauli algebra, BZ mesh, eigensystems
│   ├── berry_phase.h       ← Berry connection, curvature, phase, Wilson loop
│   ├── chern_number.h      ← Chern number, TKNN, skyrmion, valley Chern
│   ├── edge_states.h       ← Edge spectrum, surface Green's function
│   ├── models.h            ← SSH, Haldane, Kane-Mele, BHZ, Kitaev
│   └── majorana.h          ← Majorana zero modes, Pfaffian, polarization
├── src/
│   ├── topological_phase.c ← Core utilities and BZ mesh
│   ├── models.c            ← All 5 canonical model Hamiltonians
│   ├── berry_phase.c       ← Berry phase, curvature, Wilson loop, metric
│   ├── chern_number.c      ← FHS, winding, skyrmion, valley Chern
│   ├── edge_states.c       ← Edge spectrum, surface Green's function
│   └── majorana.c          ← MZM detection, Kitaev diagonalization
├── tests/
│   └── test_topological_phase.c ← 14 tests, all passing
├── examples/
│   ├── example_ssh_transition.c  ← SSH phase transition scan
│   ├── example_haldane_chern.c   ← Haldane Chern number phase diagram
│   ├── example_kitaev_majorana.c ← Kitaev MZM wavefunctions
│   └── example_bhz_qshe.c        ← BHZ quantum spin Hall effect
└── docs/
    ├── knowledge-graph.md   ← L1-L9 knowledge map
    ├── coverage-report.md   ← Missing/Partial/Complete assessment
    ├── gap-report.md        ← Gap list with priorities
    ├── course-alignment.md  ← Nine-school curriculum mapping
    └── course-tree.md       ← Prerequisite dependency tree
```

## Build & Run

```bash
# Compile all source files (0 errors, 0 warnings)
make

# Run test suite (14 tests)
make test

# Run examples
make examples

# Clean build artifacts
make clean
```

## Reference Textbooks

- **Bernevig & Hughes**: *Topological Insulators and Topological Superconductors* (2013)
- **Hasan & Kane**: *Colloquium: Topological Insulators*, RMP 82, 3045 (2010)
- **Shen**: *Topological Insulators* (Springer, 2012)
- **Vanderbilt**: *Berry Phases in Electronic Structure Theory* (Cambridge, 2018)
- **Tong**: *Lectures on the Quantum Hall Effect* (arXiv:1606.06687)
- MIT 8.511 *Theory of Solids* Lecture Notes
