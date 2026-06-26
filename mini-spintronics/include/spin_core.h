/**
 * @file spin_core.h
 * @brief Core spin definitions and algebraic structures for spintronics
 *
 * Defines fundamental spin-1/2 objects: spin vectors, Pauli matrices,
 * magnetization states, and basic spin algebra. These are the building
 * blocks for all spintronic phenomena — from giant magnetoresistance to
 * magnetic skyrmions.
 *
 * References:
 *   - MIT 8.511: Theory of Solids (Spintronics)
 *   - Zutic, Fabian, Sarma, Rev. Mod. Phys. 76, 323 (2004)
 *   - Chappert, Fert, Van Dau, Nature Materials 6, 813 (2007)
 *   - Sakurai, Modern Quantum Mechanics (2017), Ch.3: Spin
 *
 * Knowledge coverage:
 *   L1 — Spin vector struct, Pauli matrices struct
 *   L2 — Spin-1/2 algebra, magnetization
 *   L3 — SU(2) representation, SO(3) mapping
 */

#ifndef SPIN_CORE_H
#define SPIN_CORE_H

#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical constants (SI units) — L1 Definitions */
#define GS_LANDE_FACTOR       2.00231930436256   /* free electron g-factor */
#define MU_B                  9.274009994e-24    /* Bohr magneton [J/T] */
#define GYROMAGNETIC_RATIO    1.760859644e11     /* gamma_e [rad/(s·T)] */
#define HBAR                  1.054571817e-34    /* reduced Planck constant [J·s] */
#define E_CHARGE              1.602176634e-19    /* elementary charge [C] */
#define K_B                   1.380649e-23       /* Boltzmann constant [J/K] */
#define MU_0                  1.25663706212e-6   /* vacuum permeability [N/A^2] */

/* ---------------------------------------------------------------------------
 * L1: Core Data Structures — Spin, Pauli Matrices, Magnetization
 * ------------------------------------------------------------------------ */

/**
 * @brief 3D spin vector (classical representation)
 *
 * For a spin-S system, |S| = sqrt(S(S+1)) in quantum units.
 * In micromagnetic simulations, this is treated as a classical unit vector.
 */
typedef struct {
    double x, y, z;
} Spin3;

/**
 * @brief Pauli matrices as 2x2 complex matrix
 *
 * sigma[0] = [[0,1],[1,0]]   (sigma_x)
 * sigma[1] = [[0,-i],[i,0]]  (sigma_y)
 * sigma[2] = [[1,0],[0,-1]]  (sigma_z)
 *
 * Each matrix is stored as [a00, a01, a10, a11] where a_ij = Re + i*Im.
 */
typedef struct {
    double re[4];  /* real part of 2x2 matrix, row-major */
    double im[4];  /* imaginary part of 2x2 matrix, row-major */
} Complex2x2;

/**
 * @brief Full set of three Pauli matrices
 */
typedef struct {
    Complex2x2 sigma_x;
    Complex2x2 sigma_y;
    Complex2x2 sigma_z;
} PauliMatrices;

/**
 * @brief Magnetization state — the central object in micromagnetic theory
 *
 * In the continuum approximation (micromagnetics), the magnetization
 * is a continuous vector field M(r). At each point, |M| = M_s (saturation
 * magnetization). The reduced magnetization m = M / M_s is a unit vector.
 *
 * This struct holds a single cell of a discretized magnetization field.
 */
typedef struct {
    Spin3  M;        /* magnetization vector [A/m] */
    double Ms;       /* saturation magnetization [A/m] */
    double volume;   /* cell volume [m^3] */
} MagnetizationCell;

/**
 * @brief Material parameters for a ferromagnetic layer
 *
 * These characterize the magnetic material and determine its response
 * to external fields, currents, and internal interactions.
 */
typedef struct {
    double Ms;           /* saturation magnetization [A/m] */
    double A_ex;         /* exchange stiffness [J/m] */
    double Ku;           /* uniaxial anisotropy constant [J/m^3] */
    Spin3  easy_axis;    /* anisotropy easy axis (unit vector) */
    double alpha;        /* Gilbert damping parameter (dimensionless) */
    double thickness;    /* layer thickness [m] */
    double spin_polarization; /* current spin polarization P [0,1] */
} FerromagneticLayer;

/* ---------------------------------------------------------------------------
 * L1: Core Algebraic Operations on Spin Vectors
 * ------------------------------------------------------------------------ */

/** @brief Create a Spin3 from components */
Spin3  spin3_make(double x, double y, double z);

/** @brief Vector addition: c = a + b */
Spin3  spin3_add(Spin3 a, Spin3 b);

/** @brief Vector subtraction: c = a - b */
Spin3  spin3_sub(Spin3 a, Spin3 b);

/** @brief Scalar multiplication: c = s * a */
Spin3  spin3_scale(double s, Spin3 a);

/** @brief Dot product: a · b */
double spin3_dot(Spin3 a, Spin3 b);

/** @brief Cross product: c = a x b */
Spin3  spin3_cross(Spin3 a, Spin3 b);

/** @brief Euclidean norm: |a| */
double spin3_norm(Spin3 a);

/** @brief Normalize to unit vector. Returns original if norm < epsilon. */
Spin3  spin3_normalize(Spin3 a);

/** @brief Angle between two spin vectors in radians */
double spin3_angle(Spin3 a, Spin3 b);

/* ---------------------------------------------------------------------------
 * L2 / L3: Pauli Matrices and SU(2) Algebra
 * ------------------------------------------------------------------------ */

/**
 * @brief Initialize the three Pauli matrices
 *
 * sigma_x = [[0,1],[1,0]], sigma_y = [[0,-i],[i,0]], sigma_z = [[1,0],[0,-1]]
 * These generate the su(2) Lie algebra: [sigma_i/2, sigma_j/2] = i*eps_ijk * sigma_k/2
 */
PauliMatrices pauli_matrices_init(void);

/**
 * @brief Compute the spin operator along direction n: sigma·n = n_x sigma_x + n_y sigma_y + n_z sigma_z
 *
 * @param n Unit direction vector
 * @return The 2x2 complex matrix sigma·n
 */
Complex2x2 pauli_projection(Spin3 n);

/**
 * @brief Compute eigenvalues of a 2x2 Hermitian matrix
 * @param m Input matrix
 * @param lambda1 Output: first eigenvalue
 * @param lambda2 Output: second eigenvalue
 */
void    pauli_eigenvalues(Complex2x2 m, double *lambda1, double *lambda2);

/**
 * @brief SU(2) rotation matrix: U(theta,n) = exp(-i theta/2 sigma·n)
 *
 * Maps an SU(2) element to its 2x2 complex matrix representation.
 * This rotation maps to an SO(3) rotation by angle theta around axis n
 * via the double cover: SO(3) ~= SU(2)/Z_2
 *
 * @param theta Rotation angle [rad]
 * @param n     Rotation axis (unit vector)
 * @return SU(2) rotation matrix
 */
Complex2x2 su2_rotation_matrix(double theta, Spin3 n);

/**
 * @brief Rotate a 3D vector using SU(2) -> SO(3) mapping
 *
 * Given SU(2) element U, compute R_{ij} = 0.5 * Tr(sigma_i U sigma_j U^dag)
 * and apply R to vector v.
 *
 * @param v Vector to rotate
 * @param U SU(2) rotation matrix
 * @return Rotated vector
 */
Spin3  su2_rotate_vector(Spin3 v, Complex2x2 U);

/* ---------------------------------------------------------------------------
 * L2: Magnetization Operations
 * ------------------------------------------------------------------------ */

/** @brief Initialize a magnetization cell with given M vector and Ms */
MagnetizationCell mag_cell_make(Spin3 M, double Ms, double volume);

/** @brief Compute the Zeeman energy: E = -mu0 M · H_ext * V */
double mag_zeeman_energy(MagnetizationCell cell, Spin3 H_ext);

/** @brief Compute magnetic moment: mu = M * V [A·m^2] */
Spin3  mag_magnetic_moment(MagnetizationCell cell);

#endif /* SPIN_CORE_H */
