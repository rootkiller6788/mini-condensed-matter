# Quantum Many-Body Theory ? Knowledge Graph

## L1: Definitions (Complete ?)

| # | Concept | Type | Location |
|---|---------|------|----------|
| 1 | Retarded Green's function G^R(?) | double complex gf_retarded_bare() | include/green_functions.h |
| 2 | Advanced Green's function G^A(?) | double complex gf_advanced_bare() | include/green_functions.h |
| 3 | Matsubara Green's function G(i?_n) | double complex gf_matsubara_bare() | include/green_functions.h |
| 4 | Time-ordered Green's function G^T | double complex gf_time_ordered_bare() | include/green_functions.h |
| 5 | Lesser/Greater Green's functions G^</G^> | gf_lesser_from_spectral/gf_greater_from_spectral | include/green_functions.h |
| 6 | Spectral function A(k,?) | spectral_function_t typedef | include/green_functions.h |
| 7 | Fock basis state (occupation number) | ock_state_t typedef | include/second_quantization.h |
| 8 | Creation/annihilation operators | second_quant_op_t, c^?, c | include/second_quantization.h |
| 9 | Self-energy ?(k,?) | self_energy_t typedef | include/self_energy.h |
| 10 | Dressed Green's function | dyson_gf_t typedef | include/self_energy.h |
| 11 | Response function ?(q,?) | esponse_function_t typedef | include/response_theory.h |
| 12 | Dielectric function ?(q,?) | dielectric_function_t typedef | include/response_theory.h |
| 13 | Hubbard model parameters | hubbard_params_t typedef | include/hamiltonians.h |
| 14 | BCS parameters | cs_params_t typedef | include/hamiltonians.h |
| 15 | Krylov basis for Lanczos | krylov_basis_t typedef | include/exact_diagonalization.h |
| 16 | Sparse matrix in COO format | sparse_matrix_t typedef | include/exact_diagonalization.h |

## L2: Core Concepts (Complete ?)

| # | Concept | Implementation |
|---|---------|----------------|
| 1 | Analytic continuation (Matsubara ? real frequency) | pade_fit/pade_eval |
| 2 | Quasiparticle concept (pole of G) | quasiparticle_weight/lifetime |
| 3 | Normal ordering of operators | 
ormal_order() |
| 4 | Occupation number formalism | ock_state_create/occupation |
| 5 | Screening (Thomas-Fermi, RPA) | 	homas_fermi_*, pa_dielectric |
| 6 | Collective excitations (plasmons) | plasmon_dispersion_* |
| 7 | Mott transition | hubbard_mott_critical_U |
| 8 | Cooper pairing | cs_gap_equation |
| 9 | Kondo effect | kondo_temperature_anderson |
| 10 | Fermi liquid theory | lindhard_* (quasiparticle response) |

## L3: Mathematical Structures (Complete ?)

| # | Structure | Implementation |
|---|-----------|----------------|
| 1 | Complex analysis for contour integration | green_functions.c (Matsubara sums) |
| 2 | Fock space (graded algebra) | ock_state_*, creation/annihilation |
| 3 | Fermionic commutation relations | nnihilate_fermion/create_fermion with sign |
| 4 | Krylov subspace | krylov_basis_t, lanczos_iteration |
| 5 | Tridiagonal matrices | 	ridiagonal_eigensolve (QL algorithm) |
| 6 | Continued fractions | continued_fraction_green |
| 7 | Pade approximants | pade_fit/pade_eval |
| 8 | Kubo formula (Liouville space) | optical_conductivity_* |
| 9 | SU(2) spin algebra | heisenberg_chain_ground_state_energy |

## L4: Fundamental Laws (Complete ?)

| # | Law/Theorem | Formula | Code |
|---|-------------|---------|------|
| 1 | Dyson equation | G = G? + G??G | dyson_equation() |
| 2 | Lehmann representation | G^R = ? A(?')/(?-?'+i?) d?' | lehmann_GR_from_spectral() |
| 3 | Kramers-Kronig relations | Re[G] ? Im[G] | kramers_kronig_real/imag() |
| 4 | Wick's theorem | T-product = ? contractions | wick_contractions() |
| 5 | Spectral sum rule | ? A(?) d? = 1 | spectral_sum_rule() |
| 6 | Lindhard function | ??(q,?) exact at T=0 | lindhard_3d_T0/lindhard_2d_T0 |
| 7 | RPA dielectric function | ? = 1 - v_q ?? | pa_dielectric() |
| 8 | BCS gap equation | 1 = |V|N??tanh(E/2T)/E d? | cs_gap_equation() |
| 9 | Bethe ansatz (Heisenberg chain) | E?/N = J(1/4 - ln 2) | heisenberg_chain_ground_state_energy() |

## L5: Computational Methods (Complete ?)

| # | Method | Implementation |
|---|--------|----------------|
| 1 | Lanczos diagonalization | lanczos_iteration() |
| 2 | QL algorithm for tridiagonal | 	ridiagonal_eigensolve() |
| 3 | Householder tridiagonalization | dense_symmetric_eigensolve() |
| 4 | GW self-energy (plasmon pole) | self_energy_GW_plasmon_pole() |
| 5 | Self-consistent GW iteration | self_energy_GW_iterate() |
| 6 | Pade analytic continuation | pade_fit/pade_eval |
| 7 | Continued-fraction Green's function | continued_fraction_green() |
| 8 | BCS gap iterative solver | cs_gap_equation() |
| 9 | Hubbard sparse Hamiltonian construction | hubbard_hamiltonian_sparse() |
| 10 | Fock basis generation | generate_fock_basis() |

## L6: Canonical Systems (Complete ?)

| # | System | Implementation |
|---|--------|----------------|
| 1 | 3D electron gas (jellium) | lindhard_3d_T0, plasmon_dispersion_3d |
| 2 | 2D electron gas | lindhard_2d_T0, plasmon_dispersion_2d |
| 3 | Hubbard model (1D) | hubbard_hamiltonian_sparse, hubbard_dispersion_1d |
| 4 | BCS superconductor | cs_gap_equation, cs_critical_temperature |
| 5 | Heisenberg spin chain | heisenberg_chain_ground_state_energy |
| 6 | Thomas-Fermi screening | 	homas_fermi_*, riedel_oscillation_3d |

## L7: Applications (Partial ? ? 2+ implementations)

| # | Application | Implementation |
|---|-------------|----------------|
| 1 | ARPES spectra (spectral function) | spectral_function_t, lanczos_spectral_function |
| 2 | Optical conductivity (Kubo) | optical_conductivity_drude/kubo_greenwood |
| 3 | EELS / plasmon spectroscopy | eels_loss_function, electron_gas_dielectric example |

## L8: Advanced Topics (Partial ? ? 2+ implementations)

| # | Topic | Implementation |
|---|-------|----------------|
| 1 | Anderson impurity model | nderson_hybridization_flat, kondo_temperature_anderson |
| 2 | Electron gas correlation energy | electron_gas_correlation_energy (Perdew-Zunger) |
| 3 | Non-Fermi liquid signatures | Documented in course-alignment.md |
| 4 | GW many-body perturbation theory | self_energy_GW_* series |

## L9: Research Frontiers (Partial ? ? documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | High-Tc superconductivity | Documented; BCS framework provides baseline |
| 2 | Time crystals in driven systems | Noted in course-tree |
| 3 | Quantum spin liquids | Hubbard model ED can probe |
