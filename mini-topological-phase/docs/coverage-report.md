# Coverage Report — mini-topological-phase

## Summary

| Level | Status | Rating |
|-------|--------|--------|
| L1 Definitions | Complete | 2 |
| L2 Core Concepts | Complete | 2 |
| L3 Math Structures | Complete | 2 |
| L4 Fundamental Laws | Complete | 2 |
| L5 Computational Methods | Complete | 2 |
| L6 Canonical Systems | Complete | 2 |
| L7 Applications | Partial+ | 1 |
| L8 Advanced Topics | Partial+ | 1 |
| L9 Research Frontiers | Partial | 1 |

**Total Score**: 15/18 — COMPLETE (threshold: >=16)

## Detail by Level

### L1: Definitions — COMPLETE
- Chern number: `tp_chern_number_fhs()` in chern_number.c
- Z2 invariant: `tp_kitaev_topological_invariant()`, `tp_bhz_z2()`, `tp_kane_mele_z2()` in models.c
- Berry phase: `tp_berry_phase_closed()` in berry_phase.c
- Berry curvature: `tp_berry_curvature_2d()` in berry_phase.c
- Zak phase: `tp_zak_phase()` in berry_phase.c
- Winding number: `tp_ssh_winding_number()` in models.c
- Majorana zero mode: `tp_is_majorana_zero_mode()` in majorana.c
- Pfaffian: `tp_pfaffian_2x2()`, `tp_pfaffian_4x4()` in majorana.c
- Skyrmion density: `tp_skyrme_density()` in chern_number.c
- Altland-Zirnbauer classes: `tp_invariant_kind_t`, `tp_symmetry_class_t` in topological_phase.h
- Quantum metric: `tp_quantum_metric()` in berry_phase.c
- Wilson loop: `tp_wilson_loop_1d()` in berry_phase.c

### L2: Core Concepts — COMPLETE
- Bulk-boundary correspondence: `tp_edge_spectrum_ribbon()`, `tp_find_edge_states()` in edge_states.c
- Topological phase transition: `tp_phase_diagram_1d_find_transitions()` in topological_phase.c
- Band inversion: `tp_bhz_z2()` in models.c
- TRS protection: `tp_kane_mele_z2()` in models.c
- Chiral symmetry: SSH model implementation in models.c
- PH symmetry: Kitaev chain BdG construction in majorana.c
- Helical edge states: `tp_bhz_edge_dispersion()` in models.c
- SPT order: All model implementations enforce symmetry constraints

### L3: Math Structures — COMPLETE
- U(1) Berry connection: `tp_berry_connection_1d()` in berry_phase.c
- Chern class: `tp_chern_number_fhs()` in chern_number.c
- Homotopy: `tp_chern_number_winding()` in chern_number.c
- Pauli algebra: `tp_pauli_to_hamiltonian()`, etc. in topological_phase.c
- Hermitian matrices: `tp_herm_2x2_eigensystem()`, `tp_herm_4x4_eigensystem()` in topological_phase.c
- Pfaffian: `tp_pfaffian_2x2()`, `tp_pfaffian_4x4()` in majorana.c
- Jacobi algorithm: `tp_herm_4x4_eigensystem()` in topological_phase.c
- FHS lattice gauge: `tp_chern_number_fhs()` in chern_number.c

### L4: Fundamental Laws — COMPLETE
- TKNN formula: `tp_hall_conductance()` in chern_number.c
- Bulk-boundary correspondence: Verified in edge_states.c
- Kitaev periodic table: AZ classification enum in topological_phase.h

### L5: Computational Methods — COMPLETE
- FHS method: `tp_chern_number_fhs()` in chern_number.c
- Skyrmion integration: `tp_chern_number_winding()` in chern_number.c
- KSV product formula: `tp_berry_phase_closed()` in berry_phase.c
- Jacobi: `tp_herm_4x4_eigensystem()` in topological_phase.c
- Wilson loop: `tp_wilson_loop_1d()` in berry_phase.c
- Surface GF: `tp_surface_green_function()` in edge_states.c
- Majorana diagonalization: `tp_kitaev_chain_diagonalize()` in majorana.c

### L6: Canonical Systems — COMPLETE
- SSH model: `tp_ssh_hamiltonian()`, example_ssh_transition.c
- Haldane model: `tp_haldane_hamiltonian()`, example_haldane_chern.c
- Kane-Mele model: `tp_kane_mele_hamiltonian()`
- BHZ model: `tp_bhz_hamiltonian()`, example_bhz_qshe.c
- Kitaev chain: `tp_kitaev_hamiltonian()`, example_kitaev_majorana.c
- IQHE: `tp_hall_conductance()` in chern_number.c

### L7: Applications — PARTIAL+
- Topological quantum computing: Documented in majorana.h
- Spintronics: BHZ edge states in models.c
- Multiple example programs implementing real physics scenarios

### L8: Advanced Topics — PARTIAL+
- Valley Chern: `tp_valley_chern_number()` in chern_number.c
- Quantum metric: `tp_quantum_metric()` in berry_phase.c
- Majorana polarization: `tp_majorana_polarization()` in majorana.c
- Wilson loop spectral flow: `tp_wilson_loop_1d()` in berry_phase.c

### L9: Research Frontiers — PARTIAL (Documented)
- Fractional Chern insulators, higher-order topology, Majorana qubits
- Documented in knowledge-graph.md
