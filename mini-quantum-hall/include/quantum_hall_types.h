/**
 * quantum_hall_types.h -- Quantum Hall Effect Core Data Types
 *
 * Reference: Prange & Girvin "The Quantum Hall Effect" (1990)
 *            Jain "Composite Fermions" (2007)  
 *            MIT 8.511, Princeton PHY 525
 */

#ifndef QUANTUM_HALL_TYPES_H
#define QUANTUM_HALL_TYPES_H

#include <complex.h>
#include <stddef.h>
#include <stdint.h>

/* ============================================================
 * L1: Core Definitions
 * ============================================================ */

/* Fundamental physical constants (SI, CODATA 2018) */
#define QH_E_CHARGE        1.602176634e-19
#define QH_PLANCK          6.62607015e-34
#define QH_HBAR            1.054571817e-34
#define QH_E_MASS          9.1093837015e-31
#define QH_BOLTZMANN       1.380649e-23

#define QH_VON_KLITZING   25812.8074593045
#define QH_CONDUCTANCE_QUANTUM  3.8740458657e-5
#define QH_MAGNETIC_LENGTH_SQ(B)  (QH_HBAR / (QH_E_CHARGE * (B)))
#define QH_CYCLOTRON_FREQ(B)  (QH_E_CHARGE * (B) / QH_E_MASS)

typedef struct {
    int      n;
    double   B;
    double   energy;
    double   degeneracy;
    double   magnetic_length;
    double   cyclotron_freq;
} landau_level_t;

typedef struct {
    double   nu;
    double   electron_density;
    double   flux_density;
} filling_factor_t;

typedef struct {
    double   sigma_xx;
    double   sigma_xy;
} conductivity_tensor_t;

typedef struct {
    double   rho_xx;
    double   rho_xy;
} resistivity_tensor_t;

typedef struct {
    double   phi0;
} flux_quantum_t;

typedef struct {
    int      nu_integer;
    double   hall_conductance;
    double   plateau_width;
    double   activation_energy;
} iqhe_state_t;

typedef struct {
    int      numerator;
    int      denominator;
    double   nu;
    double   gap_energy;
    double   quasi_hole_charge;
    double   quasi_e_charge;
    double   correlation_length;
} fqhe_state_t;

typedef enum {
    ANYON_BOSON        = 0,
    ANYON_FERMION      = 1,
    ANYON_SEMION       = 2,
    ANYON_LAUGHLIN_1_3 = 3,
    ANYON_MOORE_READ   = 4,
    ANYON_FIBONACCI    = 5,
    ANYON_GENERIC      = 6
} anyon_type_t;

typedef struct {
    anyon_type_t type;
    double       statistical_angle;
    double       charge;
    double       topological_spin;
    int          fusion_channel;
} anyon_t;

typedef struct {
    double complex ax;
    double complex ay;
} berry_connection_t;

typedef struct {
    double   curvature;
    double   kx;
    double   ky;
} berry_curvature_t;

typedef struct {
    int      chern;
    double   numerical_value;
    int      num_bands;
    int      mesh_size;
} chern_number_t;

typedef struct {
    int      total_chern;
    int     *band_chern;
    int      num_occupied;
    int      total_bands;
} tknn_invariant_t;

typedef struct {
    double   alpha;
    int      p, q;
    double  *energies;
    int      num_states;
    double   band_gaps[32];
    int      num_gaps;
} hofstadter_spectrum_t;

typedef struct {
    double complex m11, m12;
    double complex m21, m22;
} complex_matrix_2x2;

typedef struct {
    int      num_eigenstates;
    double   fermi_energy;
    double   temperature;
    double   broadening;
} kubo_formula_t;

typedef struct {
    double   effective_mass;
    double   dielectric_const;
    double   g_factor;
    double   mobility;
} heterostructure_params_t;

typedef struct {
    double   magnetic_field;
    double   temperature;
    double   electron_density;
    double   current;
} experimental_config_t;

#endif /* QUANTUM_HALL_TYPES_H */
