# Course Alignment ? mini-quantum-many-body

## Nine-School Curriculum Mapping

### MIT ? 8.511 Theory of Solids I / 8.512 Theory of Solids II

| Topic | Location |
|-------|----------|
| Second quantization | include/second_quantization.h, src/second_quantization.c |
| Green's functions (T=0, Matsubara) | include/green_functions.h, src/green_functions.c |
| Diagrammatic perturbation theory | include/self_energy.h (Dyson, GW) |
| Electron gas / RPA | include/response_theory.h, src/response_theory.c |
| BCS theory | include/hamiltonians.h (bcs_* functions) |
| Hubbard model | include/hamiltonians.h, examples/hubbard_model_ed.c |

### Stanford ? PHYSICS 370 Condensed Matter Theory

| Topic | Location |
|-------|----------|
| Linear response / Kubo formula | include/response_theory.h |
| Fermi liquid theory | lindhard_* functions |
| BCS / superconductivity | cs_gap_equation |
| Kondo problem | kondo_temperature_anderson |

### Berkeley ? PHYS 242 Condensed Matter Physics

| Topic | Location |
|-------|----------|
| Electron gas, screening | lindhard_3d/2d_T0, 	homas_fermi_* |
| Plasmons | plasmon_dispersion_*, EELS |
| Exact diagonalization | include/exact_diagonalization.h |

### Princeton ? PHY 535 Condensed Matter Theory

| Topic | Location |
|-------|----------|
| Many-body Green's functions | green_functions.* (full suite) |
| Feynman diagrams / Wick | second_quantization.c |
| GW approximation | self_energy_GW_* |
| Dyson equation | dyson_equation() |

### Cambridge ? Part III Quantum Condensed Matter

| Topic | Location |
|-------|----------|
| Second quantization & Fock space | second_quantization.* |
| Hartree-Fock | self_energy_hartree/fock_egas |
| RPA | pa_dielectric/rpa_response |
| Hubbard model / Mott transition | hubbard_mott_critical_U |

### Oxford ? CMT Graduate Course

| Topic | Location |
|-------|----------|
| Anderson impurity model | nderson_hybridization_flat |
| Kondo temperature | kondo_temperature_anderson |
| Heisenberg chain / Bethe ansatz | heisenberg_chain_ground_state_energy |

### ETH ? 402-0800 Condensed Matter Physics

| Topic | Location |
|-------|----------|
| Electron gas correlation energy | electron_gas_correlation_energy |
| BCS gap equation (iterative) | cs_gap_equation() |
| Lanczos diagonalization | lanczos_iteration() |

### Caltech ? Ph 205 Mathematical Methods of Physics

| Topic | Location |
|-------|----------|
| Krylov subspace methods | lanczos_iteration, krylov_basis_t |
| Continued fraction Green's functions | continued_fraction_green |
| Pade approximation | pade_fit/pade_eval |

### Tokyo ? Quantum Many-Body Theory

| Topic | Location |
|-------|----------|
| Exact diagonalization methods | exact_diagonalization.* |
| Spectral function from Lanczos | lanczos_spectral_function |
| Optical conductivity (Kubo-Greenwood) | optical_conductivity_kubo_greenwood |

## Key Textbooks Covered

| Textbook | Author(s) | Coverage |
|----------|-----------|----------|
| Many-Particle Physics | G.D. Mahan | Core ? Green's functions, self-energy, RPA |
| Quantum Theory of Many-Particle Systems | Fetter & Walecka | Core ? Fock space, Wick, diagrammatics |
| Quantum Theory of the Electron Liquid | Giuliani & Vignale | Lindhard, plasmon, correlation energy |
| Interacting Electrons | Martin, Reining, Ceperley | GW approximation, Hedin equations |
| Theory of Quantum Liquids | Pines & Nozieres | Linear response, RPA, Fermi liquid |
| Introduction to Superconductivity | Tinkham | BCS gap equation |
| Rev. Mod. Phys. 66, 763 (1994) | E. Dagotto | Lanczos/ED review |
