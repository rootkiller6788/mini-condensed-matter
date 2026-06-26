# Course Alignment — mini-2d-materials

## Nine-School 2D Materials Curriculum Mapping

### MIT — 8.511 Theory of Solids
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Tight-binding method | LCAO on lattices | `src/tight_binding_2d.c` |
| Graphene band structure | Dirac cones | `src/graphene_lattice.c`, example_bandstructure |
| Berry curvature | TKNN invariant | `src/berry_curvature.c` |
| Quantum Hall effect | Graphene QHE | `graphene_qhe_conductivity()` |

### Stanford — PHYSICS 370 Condensed Matter
| Chapter | Topic | This Module |
|---------|-------|-------------|
| 2D electron systems | Graphene, TMDs | All source files |
| Topological insulators | Haldane model, Chern numbers | `src/berry_curvature.c` |
| Moire materials | Flat bands, magic angle | `src/moire_pattern.c` |

### Berkeley — PHYS 242 Condensed Matter Physics
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Graphene and Dirac materials | Linear dispersion, pseudospin | `src/dirac_2d.c` |
| Valleytronics | Valley polarization, valley Hall | `src/valleytronics.c` |
| Transport in 2D | DOS, conductivity, mobility | `src/dos_transport.c` |

### Caltech — Ph 106 Topics in Classical Physics / Ph 205 GR (analog)
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Effective field theories | Dirac equation in solids | `src/dirac_2d.c` |
| Topological field theory | Chern-Simons, Berry phase | `src/berry_curvature.c` |

### Princeton — PHY 505 Condensed Matter
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Graphene physics | Tight-binding, Dirac fermions | All modules |
| Topological phases | Haldane model, Chern numbers | `haldane_chern_number()` |

### Cambridge — Part III Condensed Matter
| Chapter | Topic | This Module |
|---------|-------|-------------|
| 2D crystals | Graphene, hBN, TMDs | Factory functions in `tight_binding_2d.c` |
| Moire superlattices | tBG, commensurate structures | `src/moire_pattern.c` |

### Oxford — CMT (Condensed Matter Theory)
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Dirac materials | Massless/massive Dirac | `src/dirac_2d.c` |
| Berry phase effects | Anomalous velocity, AHE | `src/berry_curvature.c` |

### ETH — 402-0841 Quantum Mechanics of Solids
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Band structure methods | Tight-binding, k·p theory | `src/tight_binding_2d.c` |
| 2D materials | Graphene, TMDs, moire | All modules |

### 东京大学 (U. Tokyo) — Quantum Matter
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Topological phases | Berry curvature, Chern numbers | `src/berry_curvature.c` |
| Flat band systems | Magic angle tBG | `src/moire_pattern.c` |

## Key Textbooks Mapped

| Textbook | Chapter | Coverage |
|----------|---------|----------|
| Katsnelson, "Graphene" (2012) | Ch.1-4, 6, 8 | Full |
| Castro Neto et al., RMP 81, 109 (2009) | All sections | Full |
| Xiao, Chang & Niu, RMP 82, 1959 (2010) | Berry phase, VHE | Full |
| Bistritzer & MacDonald, PNAS 108, 12233 (2011) | BM model | Full |
| Andrei & MacDonald, Nat. Mater. 19, 1265 (2020) | Moire | Partial |
| Kittel, "Solid State Physics" (2004) | Ch.8-9 | Partial |
