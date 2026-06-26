# Gap Report — mini-2d-materials

## Currently Complete Topics

All core 2D materials physics is implemented:
- Graphene lattice geometry (direct + reciprocal)
- Tight-binding framework for arbitrary 2D crystals
- Dirac fermion physics (eigenstates, pseudospin, chirality)
- Berry curvature and topological invariants (Chern numbers)
- Haldane model for quantum anomalous Hall effect
- Moire superlattice physics (BM continuum model, magic angles)
- Klein tunneling in graphene
- Landau level quantization (Dirac spectrum)
- Quantum Hall effect (half-integer plateaus)
- Density of states and electronic transport
- Valleytronics (valley Hall, optical selection, valley qubits)
- Factory TB models: graphene, bilayer graphene, MoS2

## Priority Gaps (ordered by impact)

### Medium Priority

1. **Many-body interactions in moire systems** (L8)
   - Hubbard model on moire lattice
   - Mean-field treatment of correlated phases
   - Currently: only single-particle BM model

2. **Phonon spectrum and electron-phonon coupling** (L8)
   - Dynamical matrix for 2D crystals
   - Kohn anomalies in graphene
   - Currently: only static scattering rates

3. **Optical conductivity and excitons** (L7/L8)
   - Kubo formula for optical conductivity
   - Excitonic binding energies in TMDs
   - Currently: DC transport only

### Low Priority

4. **Twisted TMD heterobilayers** (L9)
   - Moire excitons in WSe2/MoSe2
   - Currently: only twisted bilayer graphene

5. **Superconductivity mechanism in tBG** (L9)
   - Pairing symmetry analysis
   - BCS theory on flat bands
   - Currently: documented only

6. **Spin-orbit coupling effects** (L8)
   - Ising SOC in TMDs
   - Rashba SOC in 2DEG/heterostructures
   - Currently: partially in MoS2 model

## Implementation Plan

For future versions:
1. Add Hubbard model on moire lattice (mean-field)
2. Add optical conductivity via Kubo formula
3. Add exciton binding energy calculation
4. Extend to twisted TMD bilayers
