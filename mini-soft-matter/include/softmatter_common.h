/**
 * @file softmatter_common.h
 * @brief Common types, constants, and utilities for soft matter physics.
 *
 * Reference: MIT 8.511 (Theory of Soft Matter), de Gennes "Scaling Concepts
 * in Polymer Physics" (1979), Jones "Soft Condensed Matter" (2002).
 *
 * Knowledge coverage:
 *   L1: Core typedefs/structs for soft matter entities
 *   L2: Energy scales (k_B T, thermal energy as natural unit)
 *   L3: Vector/tensor operations needed for order parameters
 *   L4: Fluctuation-dissipation relations
 */

#ifndef SOFTMATTER_COMMON_H
#define SOFTMATTER_COMMON_H

#include <stddef.h>
#include <math.h>

/* ============================================================
 * L1 — Physical Constants (CODATA 2018)
 * ============================================================ */

/** Boltzmann constant [J/K] */
#define SM_KB 1.380649e-23

/** Avogadro constant [1/mol] */
#define SM_NA 6.02214076e23

/** Elementary charge [C] */
#define SM_EC 1.602176634e-19

/** Vacuum permittivity [F/m] */
#define SM_EPS0 8.8541878128e-12

/** Room temperature default [K] */
#define SM_T_ROOM 298.15

/** pi */
#define SM_PI 3.14159265358979323846

/** Thermal energy k_B * T at room temperature [J] */
#define SM_KT_ROOM (SM_KB * SM_T_ROOM)

/* ============================================================
 * L1 — Core Geometry Types
 * ============================================================ */

/** 3D vector for positions, forces, director fields */
typedef struct {
    double x, y, z;
} SMVec3;

/** 3x3 symmetric traceless tensor (Q-tensor for liquid crystals) */
typedef struct {
    double xx, xy, xz;
    double yy, yz;
    double zz;
} SMQTensor;

/** 3x3 general matrix */
typedef struct {
    double m[3][3];
} SMMat3;

/* ============================================================
 * L1 — Common Soft Matter Enum Types
 * ============================================================ */

/** Polymer solvent quality */
typedef enum {
    SM_SOLVENT_GOOD,       /**< chi < 0.5, expanded coil */
    SM_SOLVENT_THETA,      /**< chi = 0.5, ideal chain statistics */
    SM_SOLVENT_POOR        /**< chi > 0.5, collapsed globule */
} SMSolventQuality;

/** Liquid crystal phase type */
typedef enum {
    SM_LC_ISOTROPIC,       /**< No orientational order, S = 0 */
    SM_LC_NEMATIC,         /**< Orientational order, no positional order */
    SM_LC_SMECTIC_A,       /**< 1D positional order, director normal to layers */
    SM_LC_SMECTIC_C,       /**< 1D positional order, director tilted */
    SM_LC_CHOLESTERIC,     /**< Chiral nematic with helical pitch */
    SM_LC_COLUMNAR         /**< 2D positional order */
} SMLCPhase;

/** Gelling system state */
typedef enum {
    SM_GEL_SOL,            /**< Below percolation threshold, finite clusters */
    SM_GEL_GEL_POINT,      /**< At critical gelation threshold */
    SM_GEL_GEL             /**< Above threshold, spanning network */
} SMGelState;

/* ============================================================
 * L3 — Vector Operations
 * ============================================================ */

/** Zero vector */
SMVec3 sm_vec3_zero(void);

/** Vector (x, y, z) */
SMVec3 sm_vec3_make(double x, double y, double z);

/** Vector addition: a + b */
SMVec3 sm_vec3_add(SMVec3 a, SMVec3 b);

/** Vector subtraction: a - b */
SMVec3 sm_vec3_sub(SMVec3 a, SMVec3 b);

/** Scalar multiplication: s * v */
SMVec3 sm_vec3_scale(double s, SMVec3 v);

/** Dot product: a · b */
double sm_vec3_dot(SMVec3 a, SMVec3 b);

/** Cross product: a × b */
SMVec3 sm_vec3_cross(SMVec3 a, SMVec3 b);

/** Euclidean norm |v| */
double sm_vec3_norm(SMVec3 v);

/** Normalize to unit vector */
SMVec3 sm_vec3_normalize(SMVec3 v);

/* ============================================================
 * L3 — Q-Tensor (Liquid Crystal Order) Operations
 * ============================================================ */

/** Scalar order parameter S from Q-tensor: S = 1.5 * largest eigenvalue */
double sm_qtensor_scalar_order(const SMQTensor *Q);

/** Biaxiality parameter: 0 for uniaxial, 1 for maximally biaxial */
double sm_qtensor_biaxiality(const SMQTensor *Q);

/** Make uniaxial Q-tensor from director n and scalar order S */
SMQTensor sm_qtensor_uniaxial(SMVec3 n, double S);

/** Principal values (eigenvalues) of Q-tensor, sorted descending */
void sm_qtensor_eigenvalues(const SMQTensor *Q, double *lambda1,
                             double *lambda2, double *lambda3);

/** Invariants of Q-tensor: Tr(Q), Tr(Q^2), Tr(Q^3) */
void sm_qtensor_invariants(const SMQTensor *Q, double *I1,
                            double *I2, double *I3);

/* ============================================================
 * L3 — Matrix Operations
 * ============================================================ */

/** 3x3 identity matrix */
SMMat3 sm_mat3_identity(void);

/** Matrix-vector multiplication: M * v */
SMVec3 sm_mat3_vec_mul(const SMMat3 *M, SMVec3 v);

/** Determinant of 3x3 matrix */
double sm_mat3_det(const SMMat3 *M);

/** Trace of 3x3 matrix */
double sm_mat3_trace(const SMMat3 *M);

/* ============================================================
 * L4 — Fluctuation-Dissipation & Thermal Relations
 * ============================================================ */

/** Einstein relation: diffusion coefficient D = k_B T / (friction coefficient) */
double sm_einstein_relation(double T, double friction_coefficient);

/** Stokes-Einstein: D = k_B T / (6 * pi * eta * R) for sphere in viscous fluid */
double sm_stokes_einstein(double T, double viscosity, double radius);

/** Equipartition: mean kinetic energy per degree of freedom = (1/2) k_B T */
double sm_equipartition_energy(double T);

/** Thermal de Broglie wavelength: lambda = h / sqrt(2 * pi * m * k_B * T) */
double sm_thermal_debroglie(double T, double mass);

/* ============================================================
 * L4 — van der Waals interaction constants
 * ============================================================ */

/** Hamaker constant default for hydrocarbons in water [J] */
#define SM_HAMAKER_HC_WATER 5.0e-21

/** Hamaker constant for polystyrene in water [J] */
#define SM_HAMAKER_PS_WATER 1.3e-20

/** Hamaker constant for silica in water [J] */
#define SM_HAMAKER_SIO2_WATER 8.0e-21

#endif /* SOFTMATTER_COMMON_H */
