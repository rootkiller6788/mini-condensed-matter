# Course Tree — mini-2d-materials

## Prerequisite Knowledge Dependencies

This module depends on concepts from:

```
Solid State Physics (mini-4.solid-state-physics)
  ├── Crystal lattices, Bravais lattice, reciprocal space
  ├── Bloch theorem, band structure
  ├── Tight-binding method
  └── Density of states, Fermi surface

Quantum Mechanics (mini-3.quantum-mechanics)
  ├── Pauli matrices, spin-1/2 systems
  ├── Two-level system diagonalization
  ├── Berry phase (adiabatic theorem)
  └── Landau levels (harmonic oscillator in B field)

Electromagnetism (mini-1.electromagnetism)
  ├── Magnetic field effects
  └── Hall effect (classical)

Classical Mechanics (mini-0.classical-mechanics)
  ├── Lagrangian mechanics
  └── Normal modes (phonon analog)

Computational Physics (mini-17.computational-physics)
  ├── Matrix diagonalization (Jacobi, LAPACK)
  ├── Numerical integration (BZ sampling)
  └── Root finding (chemical potential)
```

## Internal Dependency Graph

```
graphene_lattice.h ─────────────────────────────────────────────┐
  │ (Vec2D, KVec2D, GrapheneLattice, GrapheneReciprocalLattice) │
  ├──> tight_binding_2d.h ──────────────────────────────────┐   │
  │      │ (TbOrbital, TbHopping, TbModel2D, BandStructure) │   │
  │      └──> tight_binding_2d.c (Jacobi diag, H(k), bands) │   │
  │                                                           │   │
  ├──> dirac_2d.h ───────────────────────────────────────┐   │   │
  │      │ (DiracHamiltonian2D, DiracEigenstate, etc.)    │   │   │
  │      └──> dirac_2d.c (eigenstates, Klein, LL, QHE)   │   │   │
  │                                                       │   │   │
  ├──> berry_curvature.h ─────────────────────────────┐   │   │   │
  │      │ (BerryConnection, BerryCurvature, Chern)    │   │   │   │
  │      └──> berry_curvature.c (plaquette, Haldane)   │   │   │   │
  │                                                    │   │   │   │
  ├──> moire_pattern.h ───────────────────────────┐    │   │   │   │
  │      │ (MoireSuperlattice, BMContinuumParams)   │    │   │   │   │
  │      └──> moire_pattern.c (BM model, magic)     │    │   │   │   │
  │                                                  │    │   │   │   │
  ├──> dos_transport.h ───────────────────────┐     │    │   │   │   │
  │      │ (DOS2D, Conductivity2D, scattering) │     │    │   │   │   │
  │      └──> dos_transport.c (DOS, sigma, T)  │     │    │   │   │   │
  │                                             │     │    │   │   │   │
  └──> valleytronics.c (valley physics) ────────┘─────┘────┘───┘───┘
         │ (uses graphene_lattice.h, berry_curvature.h)
         │
         └──> 2d_materials.lean (formal definitions + theorems)
```

## Knowledge Flow

1. **Start**: `graphene_lattice_init()` → crystal structure
2. **Build**: `tb_build_graphene()` → tight-binding model
3. **Compute**: `tb_compute_band_structure()` → band structure
4. **Analyze**: `graphene_f_k()` at K → Dirac points identified
5. **Low-energy**: `dirac_solve_eigenstate()` → effective Dirac theory
6. **Topology**: `berry_curvature_placket()` → Berry curvature → Chern
7. **Devices**: `klein_tunneling_transmission()` → transport properties
8. **Advanced**: `bm_continuum_init()` → moire → magic angle → flat bands
9. **Applications**: Valleytronics, QHE, valley filters

## Test Coverage Tree

```
test_2d_materials.c
  ├── test_graphene_lattice_init()          [L1: crystal geometry]
  ├── test_graphene_reciprocal()            [L1: reciprocal space]
  ├── test_graphene_f_k()                   [L2: Bloch H(k)]
  ├── test_graphene_diagonalize()           [L2: eigenstates]
  ├── test_bz_mesh()                        [L3: k-space sampling]
  ├── test_kpath()                          [L6: high-symmetry path]
  ├── test_tb_model_graphene()              [L1: factory model]
  ├── test_tb_model_mos2()                  [L1: TMD model]
  ├── test_tb_model_bilayer()               [L1: bilayer model]
  ├── test_tb_hamiltonian_k()               [L3: H(k) assembly]
  ├── test_tb_diag_hermitian()              [L5: diagonalization]
  ├── test_dirac_hamiltonian()              [L4: Dirac H init]
  ├── test_dirac_eigenstate()               [L2: Dirac solution]
  ├── test_berry_phase()                    [L2: topological phase]
  ├── test_klein_tunneling()                [L4: Klein paradox]
  ├── test_landau_levels()                  [L6: LL spectrum]
  ├── test_qhe()                            [L6: quantum Hall]
  ├── test_moire_superlattice()             [L1: moire structure]
  ├── test_commensurate_angles()            [L2: commensuration]
  ├── test_magic_angle()                    [L4/L8: magic angle]
  ├── test_dos_analytical()                 [L2: DOS formula]
  ├── test_chemical_potential()             [L5: mu from n]
  └── test_conductivity()                   [L4: transport]
```
