# mini-soft-matter — Soft Matter Physics

> Reference: MIT 8.511 / de Gennes "Scaling Concepts in Polymer Physics" /
> Jones "Soft Condensed Matter" / Rubinstein & Colby "Polymer Physics"

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all core definitions, concepts, math, laws, methods, systems)
- **L7**: Complete (4 applications: LCD display, colloidal stability, polymer scaling, vesicle mechanics)
- **L8**: Complete (5 advanced topics: reptation, ADE, bilayer couple, microrheology, WLF)
- **L9**: Partial (documented: polyelectrolytes, active nematics, DNA origami)

**include/ + src/ line count**: 4884 lines (≥3000 ✅)
**Test pass rate**: 44/44 ✅
**Lean theorems**: 24 verified statements ✅

---

## Directory Structure

```
mini-soft-matter/
├── Makefile              # make test / make examples / make count
├── README.md             # This file
├── include/              # 6 header files
│   ├── softmatter_common.h      # Types, vectors, Q-tensors, thermal physics
│   ├── softmatter_polymer.h     # Chain statistics, Flory-Huggins, dynamics
│   ├── softmatter_colloid.h     # DLVO, Brownian, depletion, structure
│   ├── softmatter_liquidcrystal.h # Order parameters, Frank-Oseen, Fredericks
│   ├── softmatter_membrane.h    # Helfrich, undulations, vesicles
│   └── softmatter_gel.h         # Gelation, percolation, viscoelasticity
├── src/                  # 6 C files + 1 Lean file
│   ├── softmatter_common.c      # Vector/matrix/Q-tensor implementation
│   ├── polymer.c                # Polymer physics implementation
│   ├── colloid.c                # Colloidal physics implementation
│   ├── liquidcrystal.c          # Liquid crystal implementation
│   ├── membrane.c               # Membrane physics implementation
│   ├── gel.c                    # Gel physics implementation
│   └── softmatter.lean          # Lean 4 formalization
├── tests/                # Test suite
│   └── test_all.c               # 44 assert-based tests
├── examples/             # End-to-end examples
│   ├── polymer_scaling.c        # Polymer scaling laws & blob model
│   ├── colloid_stability.c      # DLVO stability & depletion
│   ├── liquidcrystal_display.c  # TN LCD physics
│   └── membrane_vesicle.c       # Vesicle mechanics & undulations
├── docs/                 # Knowledge documentation
│   ├── knowledge-graph.md       # L1-L9 knowledge coverage
│   ├── coverage-report.md       # Per-level completeness assessment
│   ├── gap-report.md            # Gap analysis
│   ├── course-alignment.md      # Nine-school curriculum mapping
│   └── course-tree.md           # Prerequisite dependency graph
├── demos/                # Visualization/demos (reserved)
└── benches/              # Performance benchmarks (reserved)
```

---

## Nine-Layer Knowledge Summary

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | ✅ Complete | 13+ structs, 4 enums, 3 Lean structures |
| **L2** | Core Concepts | ✅ Complete | Ideal/WLC/SAW chains, Brownian, DLVO, depletion, nematic order, bending elasticity, rubber elasticity, sol-gel |
| **L3** | Math Structures | ✅ Complete | Vector algebra, Q-tensor, matrix ops, Monge gauge, Cardano eigenvalues |
| **L4** | Fundamental Laws | ✅ Complete | Flory-Huggins, DLVO, Maier-Saupe, LDG, Frank-Oseen, Helfrich, Flory-Stockmayer, Flory theorem |
| **L5** | Computational Methods | ✅ Complete | Newton-Raphson, fixed-point, bisection, Cardano, PY-S(q) |
| **L6** | Canonical Systems | ✅ Complete | 12 systems: FJC, SAW, WLC, hard-sphere, depletion, TN-LCD, vesicles, percolation, etc. |
| **L7** | Applications | ✅ Complete | LCD display, colloid stability, polymer rheology, vesicle mechanics |
| **L8** | Advanced Topics | ✅ Complete | Reptation, ADE, bilayer couple, microrheology (GSER), WLF |
| **L9** | Research Frontiers | ⚠️ Partial | Polyelectrolytes, active nematics, DNA origami (documented) |

---

## Core Theorems

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Kuhn chain | ⟨R²⟩ = N·a² | `sm_fjc_end_to_end_rms()` |
| WLC (Kratky-Porod) | ⟨R²⟩ = 2LpL[1−(Lp/L)(1−e^(−L/Lp))] | `sm_wlc_end_to_end_rms()` |
| Flory-Huggins | F/kT = (φ/N)lnφ+((1−φ)/N)ln(1−φ)+χφ(1−φ) | `sm_flory_huggins_free_energy()` |
| Flory theorem | ν = 3/(d+2) | `sm_flory_exponent()` |
| Stokes-Einstein | D = kT/(6πηR) | `sm_stokes_einstein()` |
| DLVO | V(h) = V_vdw(h) + V_edl(h) | `sm_dlvo_total()` |
| Asakura-Oosawa | V_dep = −n·kT·V_overlap(h) | `sm_depletion_energy()` |
| Maier-Saupe | T_NI = 0.22019·U/k | `sm_maier_saupe_T_NI()` |
| Frank-Oseen | f = ½K₁₁(∇·n)²+½K₂₂(n·∇×n)²+½K₃₃(n×∇×n)² | `sm_frank_oseen_energy_density()` |
| Landau-de Gennes | f = ½A·Tr(Q²)+⅓B·Tr(Q³)+¼C·Tr(Q²)² | `sm_ldg_bulk_free_energy_density()` |
| Fredericksz | V_th = π√(K_ii/(ε₀\|Δε\|)) | `sm_fredericks_threshold_voltage()` |
| Gooch-Tarry | T = 1−sin²(π√(1+u²)/2)/(1+u²) | `sm_lcd_tn_transmission()` |
| Helfrich | E = ∮[2κ(H−c₀)²+κ_G·K]dA | `sm_helfrich_energy_sphere()` |
| Flory-Stockmayer | p_c = 1/(f−1) | `sm_flory_stockmayer_gel_point()` |
| Carnahan-Starling | Z = (1+φ+φ²−φ³)/(1−φ)³ | `sm_hard_sphere_osmotic_pressure()` |
| Flory-Rehner | ln(1−φ)+φ+χφ²+ν_cv₁(φ^(1/3)φ₀^(2/3)−φ/2)=0 | `sm_flory_rehner_equilibrium()` |
| WLF | log₁₀(a_T) = −C₁(T−T_ref)/(C₂+T−T_ref) | `sm_wlf_shift_factor()` |

---

## Core Algorithms

| Algorithm | Function | Method |
|-----------|----------|--------|
| Self-consistent S | `sm_maier_saupe_S()` | Fixed-point iteration |
| Phase equilibrium | `sm_phase_equilibrium()` | Bisection on binodal |
| Q-tensor eigenvalues | `sm_qtensor_eigenvalues()` | Cardano's cubic method |
| DLVO barrier | `sm_dlvo_energy_barrier()` | Grid search over separations |
| Swelling equilibrium | `sm_flory_rehner_equilibrium()` | Newton-Raphson |
| Structure factor S(q) | `sm_hard_sphere_structure_factor()` | Percus-Yevick analytic |

---

## Quick Start

```bash
# Build all objects
make

# Run test suite (44 tests)
make test

# Run examples
make examples

# Check line counts
make count

# Clean
make clean
```

---

## Reference Textbooks

| Author | Title | Year |
|--------|-------|------|
| de Gennes | Scaling Concepts in Polymer Physics | 1979 |
| de Gennes & Prost | The Physics of Liquid Crystals | 1993 |
| Israelachvili | Intermolecular and Surface Forces | 2011 |
| Jones | Soft Condensed Matter | 2002 |
| Rubinstein & Colby | Polymer Physics | 2003 |
| Safran | Statistical Thermodynamics of Surfaces, Interfaces, and Membranes | 1994 |
| Stauffer & Aharony | Introduction to Percolation Theory | 1994 |
| Doi & Edwards | The Theory of Polymer Dynamics | 1986 |
| Boal | Mechanics of the Cell | 2012 |
| Flory | Principles of Polymer Chemistry | 1953 |

