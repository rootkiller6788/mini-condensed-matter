# Knowledge Graph — mini-soft-matter

## L1: Definitions (Complete)

| Entry | C Type | Lean Def |
|-------|--------|----------|
| SMVec3 | `include/softmatter_common.h` | -- |
| SMQTensor | `include/softmatter_common.h` | -- |
| SMPolymer | `include/softmatter_polymer.h` | `Polymer` in `softmatter.lean` |
| SMColloidParticle | `include/softmatter_colloid.h` | -- |
| SMNematicState | `include/softmatter_liquidcrystal.h` | `NematicOrder` in `softmatter.lean` |
| SMHelfrichParams | `include/softmatter_membrane.h` | -- |
| SMPolymerNetwork | `include/softmatter_gel.h` | -- |
| SMDLVOParams | `include/softmatter_colloid.h` | -- |
| SMFloryStockmayer | `include/softmatter_gel.h` | -- |
| PercolationState | -- | `PercolationState` in `softmatter.lean` |
| ViscoelasticModel | -- | `ViscoelasticModel` in `softmatter.lean` |
| SMFredericksTransition | `include/softmatter_liquidcrystal.h` | -- |
| SMVesicleGeometry | `include/softmatter_membrane.h` | -- |

## L2: Core Concepts (Complete)

| Concept | Implementation |
|---------|---------------|
| Ideal chain statistics | `sm_fjc_end_to_end_rms()`, `sm_fjc_radius_of_gyration()` |
| Worm-like chain (WLC) | `sm_wlc_end_to_end_rms()`, `sm_wlc_force_extension()` |
| Self-avoiding walk | `sm_saw_radius_of_gyration()`, `sm_flory_exponent()` |
| Blob scaling (de Gennes) | `sm_blob_size()`, `sm_monomers_per_blob()` |
| Brownian motion | `sm_brownian_msd()`, `sm_brownian_step_1d()` |
| Debye screening | `sm_debye_length()` |
| Depletion force (Asakura-Oosawa) | `sm_depletion_energy()`, `sm_depletion_contact_energy()` |
| Nematic order parameter S | `sm_nematic_order_S()` |
| Cholesteric pitch | `sm_cholesteric_pitch_from_dopant()` |
| Membrane bending elasticity | `sm_helfrich_energy_density()` |
| Rubber elasticity | `sm_affine_modulus()`, `sm_phantom_modulus()` |
| Sol-gel transition | `sm_flory_stockmayer_gel_point()` |
| Gel swelling | `sm_flory_rehner_equilibrium()` |
| Viscoelastic relaxation | `sm_maxwell_stress_relaxation()`, `sm_sls_complex_modulus()` |

## L3: Mathematical Structures (Complete)

| Structure | Files |
|-----------|-------|
| 3D vector algebra | `src/softmatter_common.c` (`sm_vec3_*`) |
| Q-tensor algebra | `src/softmatter_common.c` (`sm_qtensor_*`), `src/softmatter.lean` |
| 3×3 matrix operations | `src/softmatter_common.c` (`sm_mat3_*`) |
| Monge gauge differential geometry | `src/membrane.c` (`sm_monge_*`) |
| Graph theory (percolation) | `src/gel.c` (`sm_percolation_*`) |
| Modified Bessel functions | `src/liquidcrystal.c` (static helper) |

## L4: Fundamental Laws (Complete)

| Law/Theory | C Implementation | Lean Theorem |
|-----------|-----------------|--------------|
| Flory-Huggins mixing theory | `src/polymer.c` (`sm_flory_huggins_*`) | -- |
| DLVO theory | `src/colloid.c` (`sm_dlvo_total()`) | `dlvo_decomposition`, `edl_symmetry` |
| Stokes-Einstein relation | `src/softmatter_common.c` (`sm_stokes_einstein()`) | -- |
| Maier-Saupe mean-field theory | `src/liquidcrystal.c` (`sm_maier_saupe_*`) | -- |
| Landau-de Gennes theory | `src/liquidcrystal.c` (`sm_ldg_*`) | -- |
| Frank-Oseen elasticity | `src/liquidcrystal.c` (`sm_frank_oseen_*`) | -- |
| Helfrich bending Hamiltonian | `src/membrane.c` (`sm_helfrich_*`) | `helfrich_sphere_symmetric` |
| Flory-Stockmayer gelation | `src/gel.c` (`sm_flory_stockmayer_*`) | `gel_point_f3`, `gel_point_f4` |
| Einstein relation | `src/softmatter_common.c` (`sm_einstein_relation()`) | -- |
| Flory theorem (ν = 3/(d+2)) | `src/polymer.c` (`sm_flory_exponent()`) | `flory_exponent_d3_value` |
| Q-tensor tracelessness | `src/softmatter_common.c` | `qtensor_uniaxial_trace_zero` |

## L5: Computational Methods (Complete)

| Method | Implementation |
|--------|---------------|
| Newton-Raphson (Flory-Rehner) | `src/gel.c` (`sm_flory_rehner_equilibrium()`) |
| Fixed-point iteration (Maier-Saupe) | `src/liquidcrystal.c` (`sm_maier_saupe_S()`) |
| Bisection (phase equilibrium) | `src/polymer.c` (`sm_phase_equilibrium()`) |
| Cardano's method (Q eigenvalues) | `src/softmatter_common.c` (`sm_qtensor_eigenvalues()`) |
| Smoluchowski aggregation kinetics | `src/colloid.c` (`sm_aggregation_kinetics()`) |
| Structure factor S(q) computation | `src/colloid.c` (`sm_hard_sphere_structure_factor()`) |
| Percolation scaling functions | `src/gel.c` (`sm_percolation_*`) |

## L6: Canonical Systems (Complete)

| System | Implementation |
|--------|---------------|
| Ideal chain (FJC) | `src/polymer.c` |
| Self-avoiding walk (3D) | `src/polymer.c` |
| Worm-like chain (DNA, F-actin) | `src/polymer.c` |
| Hard-sphere colloids | `src/colloid.c` |
| Charged colloids (DLVO) | `src/colloid.c` |
| Depletion system (colloid+polymer) | `src/colloid.c` |
| Nematic liquid crystal (5CB) | `src/liquidcrystal.c` |
| TN display cell | `src/liquidcrystal.c` |
| Lipid bilayer vesicle | `src/membrane.c` |
| Vulcanized rubber network | `src/gel.c` |
| Percolation on cubic lattice | `src/gel.c` |
| Swollen polymer gel | `src/gel.c` |

## L7: Applications (Partial+)

| Application | Implementation |
|-------------|---------------|
| LCD display physics (Fredericks cell) | `src/liquidcrystal.c` + `examples/liquidcrystal_display.c` |
| Colloidal stability (DLVO barrier) | `src/colloid.c` + `examples/colloid_stability.c` |
| Polymer solution rheology | `src/polymer.c` + `examples/polymer_scaling.c` |
| Drug delivery (vesicle encapsulation) | `examples/membrane_vesicle.c` |

## L8: Advanced Topics (Partial+)

| Topic | Implementation |
|-------|---------------|
| Reptation/tube model (de Gennes) | `src/polymer.c` (`sm_reptation_model()`) |
| Area-difference elasticity (ADE) | `src/membrane.c` (`sm_vesicle_ade_energy()`) |
| Bilayer couple model | `src/membrane.c` (`sm_bilayer_couple_energy()`) |
| Microrheology (GSER) | `src/gel.c` (`sm_microrheology_G()`) |
| Time-temperature superposition (WLF) | `src/gel.c` (`sm_wlf_shift_factor()`) |

## L9: Research Frontiers (Partial)

| Frontier | Status |
|----------|--------|
| Polyelectrolyte complexation | Documented, partial implementation |
| Active nematics (defect motion) | Documented in liquid crystal module |
| DNA nanotechnology (origami) | Referenced in polymer brush section |
