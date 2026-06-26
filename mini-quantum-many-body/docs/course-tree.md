# Course Tree ? mini-quantum-many-body

## Prerequisite Dependency Tree

`
Quantum Mechanics (mini-quantum-mechanics)
??? Schr?dinger equation, wavefunctions
??? Hilbert space, operators
??? Perturbation theory (stationary + time-dependent)
??? Second quantization basics
    ?
    ??? Statistical Mechanics (mini-thermodynamics-statphys)
    ?   ??? Fermi-Dirac / Bose-Einstein distributions
    ?   ??? Partition function, Matsubara formalism
    ?   ??? Phase transitions (Landau theory)
    ?
    ??? Solid State Physics (mini-solid-state-physics)
    ?   ??? Band theory, Bloch electrons
    ?   ??? Phonons, electron-phonon coupling
    ?   ??? Screening, dielectric function
    ?
    ??? Quantum Many-Body Theory (THIS MODULE)
        ?
        ??? Green's Functions ??????????????????????????????
        ?   ??? Retarded / Advanced / Matsubara / Keldysh  ?
        ?   ??? Spectral representation (Lehmann)          ?
        ?   ??? Kramers-Kronig relations                   ?
        ?                                                   ?
        ??? Second Quantization ???????????????????????????
        ?   ??? Fock space, occupation numbers            ?
        ?   ??? Wick's theorem                             ?
        ?   ??? Normal ordering                            ?
        ?                                                   ?
        ??? Self-Energy & Dyson Equation ??????????????????
        ?   ??? Hartree-Fock approximation                ?
        ?   ??? GW approximation (Hedin)                  ?
        ?   ??? Self-consistent iteration                  ?
        ?                                                   ?
        ??? Linear Response Theory ????????????????????????
        ?   ??? Lindhard function (3D/2D)                 ?
        ?   ??? RPA dielectric function                    ?
        ?   ??? Plasmons (3D/2D)                           ?
        ?   ??? Thomas-Fermi screening                     ?
        ?                                                   ?
        ??? Model Hamiltonians ????????????????????????????
        ?   ??? Hubbard model                              ?
        ?   ??? BCS superconductor                         ?
        ?   ??? Heisenberg chain (Bethe ansatz)            ?
        ?   ??? Anderson impurity model                    ?
        ?                                                   ?
        ??? Exact Diagonalization ?????????????????????????
            ??? Lanczos algorithm
            ??? Continued-fraction Green's function
            ??? Full dense diagonalization

Next in sequence:
    ??? mini-strong-correlation (DMFT, NCA, t-J model)
    ??? mini-quantum-hall (Chern numbers, edge states)
    ??? mini-topological-phase (topological insulators, Majorana)
    ??? mini-quantum-computing-hardware (superconducting qubits)
`

## Knowledge Dependencies (Internal)

`
green_functions.h/c  ???  self_energy.h/c
        ?                       ?
        ??? response_theory.h/c ?
        ?       ?               ?
        ?       ??? hamiltonians.h/c
        ?               ?
        ??? exact_diagonalization.h/c
                        ?
                second_quantization.h/c
`

## L9 Research Frontier Connections

| Frontier | Connection to This Module |
|----------|--------------------------|
| High-Tc superconductivity | BCS ? Eliashberg ? Hubbard/ED ? spin fluctuation pairing |
| Quantum spin liquids | Hubbard model ED ? spin structure factor ? RVB states |
| Time crystals | Floquet Green's functions ? driven Hubbard model |
| Topological quantum computing | Majorana zero modes ? Kitaev chain (extend Heisenberg) |
| Moir? heterostructures (twisted bilayer graphene) | Hubbard model on triangular/honeycomb lattice ? flat bands |
