# Course Tree — mini-soft-matter

## Prerequisite Dependency Graph

```
Statistical Mechanics (L. Boltzmann, J.W. Gibbs)
├── Partition functions, free energy, entropy
│
├── Classical Mechanics (Newton, Lagrange, Hamilton)
│   └── Continuum mechanics for rubber elasticity
│
├── Electromagnetism (Maxwell)
│   └── Poisson-Boltzmann equation for EDL
│
├── Fluid Dynamics (Navier-Stokes)
│   └── Stokes drag, hydrodynamic interactions
│
├── Quantum Mechanics (basic)
│   └── van der Waals (London dispersion)
│
└── Differential Geometry (Gauss, Riemann)
    └── Membrane curvature (Helfrich)

        ┌───────────────────────┐
        │  SOFT MATTER PHYSICS  │
        └───────┬───────────────┘
                │
    ┌───────────┼───────────┬───────────┬───────────┐
    │           │           │           │           │
[Polymers] [Colloids] [Liquid Crystals] [Membranes] [Gels]
    │           │           │           │           │
    ├─FJC       ├─Brownian  ├─S, Q      ├─Helfrich  ├─Affine
    ├─WLC       ├─DLVO      ├─Frank     ├─Undul.    ├─Phantom
    ├─SAW       ├─Depletion ├─Maier     ├─ADE       ├─Percol.
    ├─Flory-H.  ├─S(q)      ├─LDG       ├─Vesicles  ├─Flory-R.
    ├─Rouse     └─Smoluch.  ├─Freder.   └─Tethers   ├─Viscoel.
    └─Reptation             └─Defects               └─WLF
```

## Topic Dependency Order (Suggested Learning Path)

1. **Statistical Mechanics Foundations**
   - Partition function, free energy, equipartition
   - → Required for: all modules

2. **Polymer Chain Statistics**
   - Freely-jointed chain → Worm-like chain → Self-avoiding walk
   - → Required for: Flory-Huggins, rubber elasticity

3. **Polymer Solution Theory**
   - Flory-Huggins mixing → Phase equilibrium → Osmotic pressure
   - → Required for: gel swelling

4. **Colloidal Interactions**
   - Debye screening → van der Waals → DLVO → Depletion
   - → Required for: colloidal stability, structure

5. **Liquid Crystal Order**
   - Scalar order S → Q-tensor → Frank-Oseen → Maier-Saupe → LDG
   - → Required for: LCD physics, defect theory

6. **Membrane Elasticity**
   - Mean/Gaussian curvature → Helfrich → Undulations → Vesicles
   - → Required for: biophysics applications

7. **Polymer Dynamics**
   - Rouse → Zimm → Reptation
   - → Required for: rheology, microrheology

8. **Gelation & Networks**
   - Flory-Stockmayer → Percolation → Rubber elasticity → Swelling
   - → Required for: soft material design

9. **Viscoelasticity**
   - Maxwell → Kelvin-Voigt → SLS → WLF superposition
   - → Required for: material characterization

## Cross-Cutting Themes

| Theme | Modules Involved |
|-------|-----------------|
| Entropic forces | Polymer (entropic elasticity), Colloid (depletion), Gel (rubber) |
| Scaling laws | Polymer (blob model), Percolation (critical exponents) |
| Phase transitions | LC (NI), Polymer (UCST/LCST), Colloid (crystallization) |
| Fluctuation-dissipation | Colloid (Brownian), Membrane (undulations) |
| Mean-field theory | Maier-Saupe, LDG, Flory-Huggins, Flory-Stockmayer |
