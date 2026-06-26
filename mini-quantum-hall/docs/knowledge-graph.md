# Knowledge Graph: mini-quantum-hall

## L1: Definitions — COMPLETE
- landau_level_t: Landau level (n, B, E_n, degeneracy)
- filling_factor_t: Filling factor nu = n_e*h/(eB)
- conductivity_tensor_t / resistivity_tensor_t: 2D transport tensors
- flux_quantum_t: Phi_0 = h/e
- Physical constants: e, h, hbar, m_e, k_B
- von Klitzing constant R_K = h/e^2
- Conductance quantum e^2/h
- Magnetic length ell_B = sqrt(hbar/(eB))

## L2: Core Concepts — COMPLETE
- Integer QHE (IQHE): nu in Z, sigma_xy = nu*e^2/h
- Fractional QHE (FQHE): nu = p/q (odd q), Laughlin sequence
- Chiral edge states: one-way propagation, no backscattering
- Anyon types: boson, fermion, semion, Laughlin, Moore-Read, Fibonacci
- Anyon statistics: exchange phase theta = pi*nu
- Quasiparticle charge: e* = nu*e (Laughlin), e* = e/q (CF)
- Composite fermions (CF): electron + 2m flux quanta
- Jain sequence: nu = p/(2p+1)

## L3: Mathematical Structures — COMPLETE
- Berry connection: A_mu(k) = i<u_k|d_mu|u_k>
- Berry curvature: Omega(k) = d_x A_y - d_y A_x
- Chern number: C = (1/2pi) integral_BZ Omega d^2k
- Hofstadter spectrum: Harper equation, butterfly
- Complex 2x2 matrices for spin/pseudospin
- Associated Laguerre polynomials
- Hermite polynomials
- Pfaffian computation

## L4: Fundamental Laws — COMPLETE
- TKNN formula: sigma_xy = C * e^2/h
- Kubo formula for Hall conductance
- Laughlin gauge argument (flux threading)
- Diophantine equation (Hofstadter gaps)
- Streda formula: sigma_xy = e*(dn/dB)_mu
- Edge-bulk correspondence: N_edge = |C|
- Chiral Luttinger liquid theory
- K-matrix classification of FQHE edges

## L5: Computational Methods — COMPLETE
- Fukui-Hatsugai-Suzuki discrete Chern number
- Pfaffian computation (recursive)
- Hofstadter spectrum generation
- Kubo formula numerical evaluation
- Gaussian elimination for Buttiker equations
- Plasma analogy for wavefunction normalization

## L6: Canonical Systems — COMPLETE
- Laughlin wavefunction: nu=1/m (m=3,5,7)
- Moore-Read Pfaffian state: nu=5/2, non-Abelian
- Jain CF wavefunctions: nu=p/(2p+1)
- Read-Rezayi Z_k parafermion states
- Halperin (m,m,n) bilayer states
- IQHE plateaus (nu=1,2,3,...)
- GaAs/AlGaAs heterostructure parameters
- Hofstadter butterfly spectrum

## L7: Applications — Partial+
- Quantum resistance standard: R_K = 25812.807 Ohm
- Metrology: SI unit calibration via QHE
- Anyon interferometry for topological qubit readout

## L8: Advanced Topics — Partial+
- Non-Abelian anyons: Ising (Moore-Read)
- Non-Abelian anyons: Fibonacci (Read-Rezayi)
- Fusion rules and F-matrices
- R-matrices for braiding
- Topological entanglement entropy
- Topological quantum computing primitives
- Modular S and T matrices
- Edge reconstruction (Chamon-Wen)

## L9: Research Frontiers — Partial (documented)
- Fractional Chern insulators (Haldane model)
- Twisted bilayer graphene FQHE
- Non-Abelian statistics experimental verification
- Topological quantum error correction
- Parafermion zero modes
