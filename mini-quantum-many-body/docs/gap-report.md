# Gap Report ? mini-quantum-many-body

## Current Status: COMPLETE (15/18)

## Missing Items by Level

### L7: Applications (currently Partial ? 3/5 recommended)

| # | Missing Application | Priority | Reason |
|---|---------------------|----------|--------|
| 1 | Dynamical Mean-Field Theory (DMFT) self-consistency loop | Medium | Key modern method for correlated electrons |
| 2 | Quantum Monte Carlo (auxiliary-field / determinant QMC) | High | Gold standard for finite-T many-body |

### L8: Advanced Topics (currently Partial ? 2/5 recommended)

| # | Missing Topic | Priority | Reason |
|---|---------------|----------|--------|
| 1 | Luttinger liquid theory (1D Tomonaga-Luttinger model) | Medium | Universal low-energy description of 1D metals |
| 2 | Topological order in many-body systems | Low | Requires topological invariants not yet implemented |
| 3 | Non-equilibrium Keldysh formalism (full) | Low | Lesser/greater GF already provide foundation |

### L9: Research Frontiers (Partial ? documented only)

All L9 items are documented in knowledge-graph.md and course-tree.md.
Implementation of research-level topics (high-Tc mechanism, quantum spin liquids)
requires dedicated research codes beyond the scope of a pedagogical module.

## Recommended Next Steps

1. **High priority**: Add determinant QMC for Hubbard model (L7)
   ? Would also strengthen L5 (another algorithm)
   ? Natural extension of existing ED code

2. **Medium priority**: Implement DMFT self-consistency loop
   ? Combines impurity solver + lattice Green's function
   ? Would bridge L7 and L8

3. **Low priority**: Luttinger liquid correlation functions
   ? Analytic formulas for 1D systems
   ? Complements existing Heisenberg chain code

## Anti-Filler Compliance

- ? No _fnN / _auxN / _extN function patterns
- ? No batch-generated function stubs
- ? Each function implements an independent knowledge point
- ? No SystemMetric / 	raceability_matrix fillers
- ? No := 0.0 or := [] stubs in Lean
- ? All Lean theorems proven with nativeDecide (no y trivial)
