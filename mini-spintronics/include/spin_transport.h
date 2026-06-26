/**
 * @file spin_transport.h
 * @brief Spin-dependent transport phenomena: GMR, TMR, Spin Hall Effect
 *
 * Implements models for the three major spin-transport effects
 * underpinning all spintronic devices.
 *
 * Knowledge coverage: L1 GMR/TMR/SHE ratios, L2 two-current model,
 * L3 spin-resolved conductivity, L4 Mott model/Julliere formula, L7 MRAM readout
 */

#ifndef SPIN_TRANSPORT_H
#define SPIN_TRANSPORT_H

#include "spin_core.h"

/* === L1: Spin-Resolved Conductivity === */

typedef struct {
    double sigma_up, sigma_down;
    double beta;
    double lambda_sf;
} SpinConductivity;

typedef struct {
    double rho_up, rho_down, rho_star;
} SpinResistivity;

/* === L1/L2: Giant Magnetoresistance (GMR) === */

typedef struct {
    int    n_layers;
    double *layer_thickness;
    int    *magnetic;
    SpinResistivity *rho;
    double *magnetization_angle;
} GMRStack;

GMRStack gmr_stack_make_spin_valve(double t_fm, double t_nm,
    double rho_fm_up, double rho_fm_down, double rho_nm);
void     gmr_stack_free(GMRStack *stack);
double   gmr_resistance(GMRStack *stack, int parallel);
double   gmr_ratio_from_resistances(double Rp, double Rap);
double   gmr_angular_resistance(double Rp, double Rap, double theta);
double   gmr_multilayer_resistance(GMRStack *stack);

/* === L1/L2: Tunnel Magnetoresistance (TMR) === */

typedef struct {
    double P1, P2;
    double area, thickness, barrier_height, RA_product;
} TunnelJunction;

double   tmr_julliere_ratio(double P1, double P2);
double   tmr_angular(double P1, double P2, double theta);
double   tmr_conductance(TunnelJunction *jt, int parallel);
double   tmr_estimate_polarization(double tmr_measured);

/* === L1/L2: Spin Hall Effect (SHE) === */

typedef struct {
    double theta_SH, sigma, sigma_SH, lambda_sf;
    Spin3  spin_orientation;
} SpinHallMaterial;

SpinHallMaterial she_material_make(double theta_SH, double sigma,
    double lambda_sf, Spin3 pol_dir);
Spin3   she_spin_current(SpinHallMaterial *mat, Spin3 Jc);
Spin3   she_inverse_spin_current(SpinHallMaterial *mat, Spin3 Js);
double  she_spin_accumulation(SpinHallMaterial *mat, double E, double x);
double  she_spin_hall_magnetoresistance(double R0, double deltaR1, Spin3 m);

/* === L2: Spin Current Tensor === */

typedef struct {
    double tensor[3][3];
} SpinCurrentTensor;

SpinCurrentTensor spin_current_make(double value, int spin_pol, int flow_dir);
double spin_current_trace(SpinCurrentTensor *J);
Spin3  spin_current_divergence(SpinCurrentTensor *J, double dx);

#endif /* SPIN_TRANSPORT_H */
