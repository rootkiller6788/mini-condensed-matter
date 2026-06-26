/**
 * @file spin_interactions.h
 * @brief Magnetic interactions: exchange, DMI, RKKY, anisotropy, dipolar
 *
 * Spintronic phenomena are governed by competing energy scales:
 * Heisenberg exchange (direct/indirect), Dzyaloshinskii-Moriya
 * interaction (antisymmetric), RKKY (itinerant), anisotropy, dipolar.
 *
 * Knowledge coverage:
 *   L1 — Exchange J, DMI D, anisotropy K
 *   L2 — FM vs AFM coupling, domain walls
 *   L3 — Spin Hamiltonian, energy functionals
 *   L4 — Heisenberg model, DMI energy, RKKY oscillatory coupling
 *   L6 — Domain wall profiles, spin spirals
 *   L8 — Frustrated magnetism, chiral magnets
 */

#ifndef SPIN_INTERACTIONS_H
#define SPIN_INTERACTIONS_H

#include "spin_core.h"

/* === L1/L4: Heisenberg Exchange === */

double exchange_heisenberg_energy(double J, Spin3 S1, Spin3 S2);
double exchange_continuum_energy_density(double A_ex, Spin3 m_i,
    Spin3 m_neighbors[6], double dx);
Spin3  exchange_field(double A_ex, double Ms, Spin3 m_i,
    Spin3 m_neighbors[6], double dx);

/* === L1/L4: Dzyaloshinskii-Moriya Interaction (DMI) === */

typedef struct {
    double D;
    int    type;   /* 0=interfacial, 1=bulk */
    Spin3  r_ij;
} DMIVector;

double dmi_energy(DMIVector *dmi, Spin3 S1, Spin3 S2);
double dmi_interfacial_energy_density(double D, Spin3 m_i,
    Spin3 m_xp, Spin3 m_xn, Spin3 m_yp, Spin3 m_yn, double dx);
Spin3  dmi_effective_field(double D, double Ms, Spin3 m_i,
    Spin3 m_xp, Spin3 m_xn, Spin3 m_yp, Spin3 m_yn, double dx);

/* === L4/L8: RKKY Interaction === */

typedef struct {
    double J0, kF, lambda;
} RKKYParams;

double rkky_coupling(RKKYParams *params, double d);
int    rkky_coupling_sign(RKKYParams *params, double d);
double rkky_transition_thickness(RKKYParams *params, double d_start);

/* === L1/L4: Magnetic Anisotropy === */

double anisotropy_uniaxial_energy(double Ku, Spin3 m, Spin3 easy_axis);
Spin3  anisotropy_uniaxial_field(double Ku, Spin3 m, Spin3 easy_axis,
    double Ms);
double anisotropy_cubic_energy(double K1, double K2, Spin3 m);
double anisotropy_stoner_wohlfarth_field(double Ku, double Ms, double theta);

/* === L2/L4: Dipolar (Demagnetizing) Interaction === */

typedef struct {
    double Nx, Ny, Nz;
} DemagFactors;

Spin3  demag_field(Spin3 M, DemagFactors *N);
double demag_energy_density(Spin3 M, DemagFactors *N);
DemagFactors demag_factors_thin_film(void);
DemagFactors demag_factors_cylinder_z(void);

#endif /* SPIN_INTERACTIONS_H */
