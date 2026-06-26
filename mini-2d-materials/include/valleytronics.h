/**
 * @file valleytronics.h
 * @brief Valley degree of freedom in 2D materials — valley polarization,
 *        valley Hall effect, optical selection rules, valley qubits.
 *
 * L2: Valley polarization, valley Hall effect, optical selection rules
 * L6: Valley-polarized current in gapped graphene/TMDs
 * L7: Valleytronic device concepts
 * L8: Valley coherence, valley qubits
 */

#ifndef VALLEYTRONICS_H
#define VALLEYTRONICS_H

#include "graphene_lattice.h"
#include <complex.h>

typedef struct {
    double n_K;
    double n_Kp;
    double polarization;
} ValleyPolarization;

typedef struct {
    double complex alpha;
    double complex beta;
    double valley_splitting;
    double dephasing_time;
} ValleyQubit;

double valley_optical_selection(int valley, int sigma);
double valley_polarization_optical(double photon_energy, double gap, int sigma);
double valley_hall_conductivity(double gap, double mu, int valley);
double valley_polarization_decay(double P0, double t, double tau_v);
double valley_polarization_steady(double P_gen, double tau_v, double gen_rate);
double valley_filter_efficiency(double gap, double mu, double constriction_width,
                                 double T_K, double T_Kp, double *g_K, double *g_Kp);
double valley_current_density(double gap, double mu, double E_x);
void valley_qubit_init(ValleyQubit *qubit,
                        double complex alpha, double complex beta,
                        double delta, double T2);
void valley_qubit_evolve(ValleyQubit *qubit, double t);
double valley_qubit_measure(const ValleyQubit *qubit);
void tbg_valley_chern(double theta, double theta_magic,
                      int *band_chern_K, int *band_chern_Kp);
double orbital_magnetization_moire(int valley_chern, double n_carrier);

#endif
