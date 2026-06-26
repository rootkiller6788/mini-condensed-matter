# Knowledge Graph — mini-2d-materials

## L1: Definitions (Complete)

| # | Definition | C Type/Struct | Lean Definition | Status |
|---|-----------|---------------|-----------------|--------|
| 1 | Graphene honeycomb lattice | `GrapheneLattice` | `HoneycombLattice` | Done |
| 2 | Reciprocal lattice, BZ | `GrapheneReciprocalLattice` | `ReciprocalLattice` | Done |
| 3 | Dirac point (K, K') | `DiracCone` | `DiracPoints` | Done |
| 4 | 2D vector (real space) | `Vec2D` | `Vec2D` | Done |
| 5 | k-space vector | `KVec2D` | `KVec2D` | Done |
| 6 | Tight-binding orbital | `TbOrbital` | — | Done |
| 7 | Hopping term | `TbHopping` | — | Done |
| 8 | TB model | `TbModel2D` | — | Done |
| 9 | Dirac Hamiltonian | `DiracHamiltonian2D` | `DiracHamiltonian2x2` | Done |
| 10 | Pseudospin vector | `Pseudospin` | — | Done |
| 11 | Dirac eigenstate | `DiracEigenstate` | — | Done |
| 12 | Berry connection | `BerryConnection` | — | Done |
| 13 | Berry curvature | `BerryCurvature` | — | Done |
| 14 | Chern number | `ChernNumber` | — | Done |
| 15 | Moire superlattice | `MoireSuperlattice` | `MoireSuperlattice` | Done |
| 16 | Commensurate angle | `CommensurateAngle` | `CommensurateTwist` | Done |
| 17 | Magic angle | `MagicAngle` | (implicit) | Done |
| 18 | Haldane model | `HaldaneModelParams` | `HaldaneModel` | Done |
| 19 | DOS (2D) | `DOS2D` | (function) | Done |
| 20 | Conductivity tensor | `Conductivity2D` | — | Done |
| 21 | Scattering parameters | `ScatteringParams` | — | Done |
| 22 | Valley polarization | `ValleyPolarization` | `ValleyIndex` | Done |
| 23 | Effective mass | — | `EffectiveMass` | Done |

## L2: Core Concepts (Complete)

| # | Concept | Implementation | Status |
|---|---------|---------------|--------|
| 1 | Bloch Hamiltonian H(k) | `graphene_f_k()`, `tb_build_hamiltonian_k()` | Done |
| 2 | Sublattice pseudospin | `dirac_pseudospin()` | Done |
| 3 | Chirality (helicity) | Pseudospin-momentum locking | Done |
| 4 | Dirac cone linear dispersion | `dirac_solve_eigenstate()` | Done |
| 5 | Klein tunneling | `klein_tunneling_transmission()` | Done |
| 6 | Anomalous quantum Hall effect | `graphene_qhe_conductivity()` | Done |
| 7 | Valley degree of freedom | `valley_hall_conductivity()` | Done |
| 8 | Moire flat bands | `bm_renormalized_velocity()` | Done |
| 9 | Optical valley selection rules | `valley_optical_selection()` | Done |
| 10 | Berry phase (topological phase) | `dirac_berry_phase_loop()` | Done |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation | Status |
|---|-----------|---------------|--------|
| 1 | 2x2 Hermitian matrices | graphene_diagonalize, haldane_hamiltonian_k | Done |
| 2 | Jacobi eigensolver | `tb_diag_hermitian()` | Done |
| 3 | BZ integration mesh | `bz_mesh_create()`, `BZMesh` | Done |
| 4 | U(1) Berry connection | `berry_connection_fd()` | Done |
| 5 | Plaquette Berry curvature | `berry_curvature_placket()` | Done |
| 6 | Fourier expansion (BM model) | `bm_compute_bands()` | Done |
| 7 | k-space topology (Chern) | `chern_number_grid()`, `haldane_chern_number()` | Done |

## L4: Fundamental Laws (Complete)

| # | Law/Theorem | Code/Lean | Status |
|---|-------------|-----------|--------|
| 1 | Bloch theorem | `tb_build_hamiltonian_k()` + Lean theorem | Done |
| 2 | Tight-binding Hamiltonian H = -t sum c_i^† c_j | `tb_build_graphene()` | Done |
| 3 | Dirac equation in 2+1D | `dirac_solve_eigenstate()` | Done |
| 4 | Klein tunneling T(phi=0)=1 | `klein_tunneling_transmission()` | Done |
| 5 | TKNN formula sigma_xy = (e^2/h) sum C_n | `graphene_qhe_conductivity()` + `chern_number_from_field()` | Done |
| 6 | Landau level spectrum E_N = sgn(N) sqrt(2eh v_F^2 B |N|) | `dirac_landau_levels()` | Done |
| 7 | Particle-hole symmetry E+(k)=-E-(k) | Lean `particle_hole_symmetry` | Done |
| 8 | Berry phase = pi per Dirac cone | `dirac_berry_phase_loop()` + Lean | Done |
| 9 | Haldane model phase diagram | `haldane_chern_number()` | Done |
| 10 | BM continuum model | `bm_continuum_init()`, `bm_renormalized_velocity()` | Done |

## L5: Computational Methods (Complete)

| # | Method | Implementation | Status |
|---|--------|---------------|--------|
| 1 | Jacobi diagonalization | `tb_diag_hermitian()` | Done |
| 2 | k-space Hamiltonian assembly | `tb_build_hamiltonian_k()` | Done |
| 3 | Band structure along k-path | `tb_compute_band_structure()` | Done |
| 4 | Monkhorst-Pack k-mesh | `bz_mesh_create()` | Done |
| 5 | DOS histogram with broadening | `dos_compute_histogram()` | Done |
| 6 | Fukui-Hatsugai-Suzuki plaquette method | `berry_curvature_placket()` | Done |
| 7 | Chern number grid integration | `chern_number_grid()` | Done |
| 8 | Temperature-broadened conductivity | `graphene_conductivity_T()` | Done |
| 9 | Magic angle scanning | `moire_find_magic_angle()` | Done |
| 10 | Commensurate angle enumeration | `commensurate_angles_list()` | Done |

## L6: Canonical Systems (Complete)

| # | System | Implementation | Status |
|---|--------|---------------|--------|
| 1 | Graphene band structure (Dirac cone) | `tb_build_graphene()`, example_bandstructure | Done |
| 2 | Graphene DOS (linear) | `dos_graphene_analytical()` | Done |
| 3 | Bilayer graphene (gapped) | `tb_build_bilayer_graphene()` | Done |
| 4 | MoS2 (direct gap TMD) | `tb_build_mos2_threeband()` | Done |
| 5 | Magic-angle tBG | example_moire_magic_angle | Done |
| 6 | Haldane model (QAH) | `haldane_hamiltonian_k()` | Done |
| 7 | Graphene QHE (half-integer) | `graphene_qhe_conductivity()` | Done |
| 8 | Graphene Landau levels | `dirac_landau_levels()` | Done |
| 9 | Klein tunneling | `klein_tunneling_transmission()`, example | Done |
| 10 | Valley Hall effect | `valley_hall_conductivity()`, example | Done |

## L7: Applications (Complete, 4/4)

| # | Application | File | Status |
|---|------------|------|--------|
| 1 | Graphene band structure visualization | examples/example_bandstructure.c | Done |
| 2 | Klein tunneling device simulation | examples/example_klein_tunneling.c | Done |
| 3 | Valleytronic device (valley filter/FET) | examples/example_valley_hall.c, src/valleytronics.c | Done |
| 4 | Magic angle / moire engineering | examples/example_moire_magic_angle.c | Done |

## L8: Advanced Topics (Partial, 3+)

| # | Topic | Implementation | Status |
|---|-------|---------------|--------|
| 1 | Topological bands (Chern number computation) | `haldane_chern_number()`, `chern_number_grid()` | Done |
| 2 | Flat band detection (moire systems) | `moire_find_magic_angle()`, `moire_flat_band_width()` | Done |
| 3 | Valley qubit coherence | `valley_qubit_init()`, `valley_qubit_evolve()` | Done |
| 4 | Many-body effects (orbital magnetization) | `orbital_magnetization_moire()` | Done |
| 5 | Stochastic/agent-based (covered in structure) | — | Doc |

## L9: Research Frontiers (Partial)

| # | Topic | Reference | Status |
|---|-------|-----------|--------|
| 1 | Correlated insulators in tBG | Cao et al., Nature 556, 43 (2018) | Documented |
| 2 | Superconductivity at magic angle | Cao et al., Nature 556, 80 (2018) | Documented |
| 3 | Moire excitons, Hubbard model physics | Andrei+MacDonald (2020) | Documented |
| 4 | Topological moire bands | Zou et al., PRL 121, 086801 (2018) | Documented |
