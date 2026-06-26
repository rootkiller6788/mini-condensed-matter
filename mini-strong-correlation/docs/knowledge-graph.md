# Knowledge Graph — Strong Correlation Electron Systems

## L1: Definitions
- **Hubbard Model**: H = -t Σ c†c + U Σ n↑n↓ (Hubbard 1963)
- **Mott Insulator**: Correlation-driven insulator with U > W
- **Heisenberg Model**: H = J Σ S_i·S_j, J=4t²/U (superexchange)
- **t-J Model**: Projected Hubbard, no double occupancy
- **Anderson Impurity Model**: H_AIM = ε_d n_d + U n↑n↓ + Σ V_k(d†c+h.c.)
- **Green's Function**: G^R(ω) = 1/(ω - ε - Σ(ω))
- **Self-Energy**: Σ(k,ω) — encodes all interaction effects
- **Spectral Function**: A(k,ω) = -Im G(k,ω)/π
- **Luttinger Liquid**: 1D correlated system with power-law correlations
- **Charge Density Wave**: ρ(x) = ρ₀ + Δ cos(Q·x+φ)

## L2: Core Concepts
- **Mott Transition**: Metal-insulator transition driven by U/W
- **Superexchange**: Virtual hopping mechanism → AFM J=4t²/U
- **DMFT**: Lattice → effective impurity + self-consistency
- **RVB Theory**: Spin liquid as superposition of singlet dimers
- **Heavy Fermion**: Large effective mass from Kondo lattice coherence
- **Spin-Charge Separation**: Distinct charge (holon) and spin (spinon) excitations
- **Luttinger Theorem**: Fermi surface volume preserved by interactions
- **Strange Metal**: Linear-T resistivity, Planckian dissipation

## L3: Mathematical Structures
- **Hilbert Space**: 4^N dimensional Fock space for Hubbard model
- **SU(2) Spin Algebra**: [S^z, S^±] = ±S^±, [S^+, S^-] = 2S^z
- **Grassmann Algebra**: Path integral formulation of fermions
- **Hilbert Transform**: G(z) = ∫ ρ(ε)/(z-ε) dε — Kramers-Kronig
- **Padé Approximant**: Analytic continuation iω_n → ω+iδ
- **Continued Fraction**: Green's function from Lanczos coefficients

## L4: Fundamental Laws
- **Hubbard Hamiltonian**: Exact statement of kinetic + interaction energy
- **Mott-Hubbard Criterion**: U/W ≳ 1 for metal-insulator transition
- **Luttinger Theorem**: V_FS = (2π)^d × n (topological invariant)
- **Friedel Sum Rule**: Phase shift relates to impurity charge
- **f-Sum Rule**: ∫ dω A(k,ω) = 1 (exact)
- **Spin Wave Dispersion**: ω(k) = 2JSz√(1-γ_k²) for AFM
- **Superexchange Formula**: J = 4t²/U (Anderson 1959)
- **Haldane Conjecture**: Integer S gapped, half-integer S gapless

## L5: Computational Methods
- **Exact Diagonalization**: Lanczos algorithm for Hubbard/Heisenberg
- **DMFT Self-Consistency**: Iterative loop G_loc ↔ Σ ↔ G_imp
- **IPT Solver**: Iterated Perturbation Theory for DMFT
- **Hilbert Transform**: Numerical integration of ρ(ε)/(z-ε)
- **Kramers-Kronig**: Re G from Im G via principal value integral
- **Lanczos Algorithm**: Krylov subspace method for extremal eigenvalues
- **Spin Wave Theory**: Linearized Holstein-Primakoff bosons

## L6: Canonical Systems
- **1D Hubbard Chain**: Bethe ansatz exact solution, Lieb-Wu equations
- **2D Hubbard Square**: Half-filling AFM, doped d-wave SC
- **Bethe Lattice**: Infinite-d limit, DMFT exact, semi-circular DOS
- **Heisenberg Chain**: Bethe ansatz, spinon continuum
- **Single-Impurity Anderson**: Kondo effect, Wilson ratio
- **Half-Filled Mott Insulator**: Gap formation, spectral weight transfer

## L7: Applications
- **Cuprate Superconductors**: Doped Mott insulator, d-wave pairing
- **Heavy Fermion Compounds**: CeCoIn₅, URu₂Si₂, YbRh₂Si₂
- **Organic Conductors**: κ-(BEDT-TTF)₂X family
- **VO₂ Mott Transition**: Temperature-driven MIT at 340K
- **Nickelates**: RNiO₃ rare-earth nickelate MIT
- **Vanadates**: V₂O₃ pressure-driven Mott transition

## L8: Advanced Topics
- **Cluster DMFT**: Short-range correlations beyond single-site
- **Quantum Criticality**: QCP between AFM and heavy FL
- **Non-Fermi Liquid**: Marginal FL, Luttinger liquid, SYK model
- **Topological Spin Liquids**: Kitaev honeycomb, fractionalization
- **Orbital-Selective Mott Transition**: Multi-orbital Hubbard
- **Kohn-Luttinger Superconductivity**: Pairing from repulsive interactions

## L9: Research Frontiers
- **High-Tc Mechanism**: Still debated after 40 years
- **Strange Metal Phase**: Planckian dissipation in cuprates
- **Pseudogap Phase**: Precursor to superconductivity
- **Quantum Spin Liquids**: Experimental candidates (herbertsmithite, EtMe₃Sb[Pd(dmit)₂]₂)
- **Twisted Bilayer Graphene**: Correlation-driven superconductivity
- **SYK Model**: Solvable model of non-Fermi liquid, holographic dual