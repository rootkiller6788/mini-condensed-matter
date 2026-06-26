/**
 * @file softmatter_membrane.h
 * @brief Membrane and interface physics: Helfrich Hamiltonian, bending
 *        elasticity, undulations, and vesicle shapes.
 *
 * Reference: Helfrich (1973), Safran "Statistical Thermodynamics of Surfaces,
 *            Interfaces, and Membranes" (1994), Nelson, Piran & Weinberg (1989).
 *
 * Knowledge coverage:
 *   L1: Membrane geometry (mean/Gaussian curvature), surface descriptors
 *   L2: Bending elasticity, spontaneous curvature, surface tension
 *   L3: Differential geometry of surfaces, Monge gauge parameterization
 *   L4: Helfrich Hamiltonian, Canham-Evans bending energy
 *   L5: Membrane undulation spectrum, fluctuation analysis
 *   L6: Vesicle shapes, area-difference elasticity, bilayer couple model
 */

#ifndef SOFTMATTER_MEMBRANE_H
#define SOFTMATTER_MEMBRANE_H

#include "softmatter_common.h"

/* ============================================================
 * L1 — Membrane Geometry Types
 * ============================================================ */

/** Surface point in Monge gauge z = h(x, y) */
typedef struct {
    double x, y;              /**< In-plane coordinates [m] */
    double h;                 /**< Height displacement [m] */
} SMMembranePoint;

/** Local differential geometry at a surface point */
typedef struct {
    double H;                 /**< Mean curvature = (c1 + c2)/2 [1/m] */
    double K;                 /**< Gaussian curvature = c1 * c2 [1/m^2] */
    double c1, c2;            /**< Principal curvatures [1/m] */
} SMCurvature;

/** Helfrich bending energy parameters */
typedef struct {
    double kappa;             /**< Bending rigidity [J] (~10-20 k_B T for lipids) */
    double kappa_G;           /**< Gaussian (saddle-splay) modulus [J] */
    double c0;                /**< Spontaneous curvature [1/m] */
    double sigma;             /**< Surface tension [N/m = J/m^2] */
    double Delta_p;           /**< Pressure difference (inside - outside) [Pa] */
} SMHelfrichParams;

/** Vesicle geometry descriptor */
typedef struct {
    double volume;            /**< Enclosed volume [m^3] */
    double area;              /**< Surface area [m^2] */
    double reduced_volume;    /**< v = V / (4*pi/3 * (A/(4*pi))^{3/2}), max=1 for sphere */
    double equivalent_radius; /**< R_0 = sqrt(A/(4*pi)) [m] */
} SMVesicleGeometry;

/** Membrane fluctuation spectrum */
typedef struct {
    int    n_modes;           /**< Number of Fourier modes */
    double *q;                /**< Wavevectors [1/m] */
    double *h_q_sq;           /**< Mean square amplitude <|h_q|^2> [m^4] */
    double L;                 /**< System lateral size [m] */
    double kappa_eff;         /**< Effective bending rigidity from fluctuations */
} SMMembraneSpectrum;

/** Area-difference elasticity (ADE) model parameters */
typedef struct {
    double kappa;             /**< Bending rigidity [J] */
    double kappa_G;           /**< Gaussian modulus [J] */
    double alpha;             /**< Nonlocal bending rigidity [J] */
    double Delta_A0;          /**< Preferred area difference [m^2] */
    double D;                 /**< Membrane thickness [m] (typically ~4 nm) */
} SMADEParams;

/** Membrane surface triangulation for numerical shape */
typedef struct {
    int     n_vertices;       /**< Number of vertices */
    int     n_faces;          /**< Number of triangular faces */
    SMVec3 *vertices;         /**< Vertex positions (length n_vertices) */
    int    *faces;            /**< Face indices (length 3*n_faces), row-major */
} SMMembraneMesh;

/* ============================================================
 * L2 — Basic Membrane Geometry
 * ============================================================ */

/**
 * Area of spherical vesicle.
 * A = 4 * pi * R^2
 */
double sm_sphere_area(double radius);

/**
 * Volume of spherical vesicle.
 * V = (4/3) * pi * R^3
 */
double sm_sphere_volume(double radius);

/**
 * Spontaneous (preferred) curvature of lipid monolayer.
 * c0 = 1/R0 where R0 is the spontaneous radius of curvature.
 * Convention: positive c0 means curvature toward headgroups (L-alpha phase).
 */
double sm_spontaneous_curvature(double R0);

/* ============================================================
 * L2 — Helfrich Bending Energy (Local)
 * ============================================================ */

/**
 * Helfrich bending energy density at a point.
 * f = 2*kappa*(H - c0)^2 + kappa_G * K
 * where H is mean curvature, K is Gaussian curvature.
 * Reference: Helfrich (1973), Z. Naturforsch. 28c, 693
 *
 * @param curv  local curvature
 * @param hp    Helfrich parameters
 * @return      bending energy density [J/m^2]
 */
double sm_helfrich_energy_density(const SMCurvature *curv,
                                   const SMHelfrichParams *hp);

/**
 * Total Helfrich energy for a spherical vesicle of radius R.
 * H = 1/R (mean curvature), K = 1/R^2 (Gaussian curvature).
 * E = integral (f) dA = 8*pi*kappa*(1 - R*c0/2)^2 + 4*pi*kappa_G
 *
 * For symmetric bilayer (c0=0): E = 8*pi*kappa + 4*pi*kappa_G
 */
double sm_helfrich_energy_sphere(double R, const SMHelfrichParams *hp);

/**
 * Helfrich energy of cylindrical membrane tube.
 * H = 1/(2R) (one principal curvature), K = 0.
 * E per length = pi*kappa/R + 4*pi*kappa*c0^2*R - 4*pi*kappa*c0
 *
 * @param R       tube radius [m]
 * @param L       tube length [m]
 * @param hp      Helfrich parameters
 * @return        total bending energy [J]
 */
double sm_helfrich_energy_cylinder(double R, double L,
                                    const SMHelfrichParams *hp);

/* ============================================================
 * L3 — Monge Gauge Curvature Computation
 * ============================================================ */

/**
 * Mean curvature in Monge gauge h(x,y):
 * 2H = grad · (grad h / sqrt(1 + |grad h|^2))
 *
 * For small gradients: 2H ≈ h_xx + h_yy (Laplacian)
 *
 * @param h       height field values on 3x3 stencil
 * @param dx, dy  grid spacings [m]
 * @return        mean curvature H [1/m]
 */
double sm_monge_mean_curvature(double h[3][3], double dx, double dy);

/**
 * Gaussian curvature in Monge gauge (small gradient approximate):
 * K ≈ h_xx * h_yy - (h_xy)^2
 *
 * @param h       height field on 3x3 stencil
 * @param dx, dy  grid spacings [m]
 * @return        Gaussian curvature K [1/m^2]
 */
double sm_monge_gaussian_curvature(double h[3][3], double dx, double dy);

/**
 * Compute gradient squared |grad h|^2 from stencil.
 */
double sm_monge_grad_sq(double h[3][3], double dx, double dy);

/* ============================================================
 * L4 — Membrane Undulation Spectrum
 * ============================================================ */

/**
 * Membrane undulation spectrum (Helfrich undulation).
 * <|h_q|^2> = k_B T / (kappa * A * q^4 + sigma * A * q^2)
 * where A is the projected area.
 *
 * Reference: Helfrich & Servuss (1984), Milner & Safran (1987)
 *
 * @param q      wavevector [1/m]
 * @param kappa  bending rigidity [J]
 * @param sigma  surface tension [N/m]
 * @param area   projected area [m^2]
 * @param T      temperature [K]
 * @return       <|h_q|^2> [m^4]
 */
double sm_membrane_undulation_amplitude(double q, double kappa, double sigma,
                                         double area, double T);

/**
 * Effective bending rigidity from fluctuation measurements.
 * kappa_eff = kappa * q^4 / (q^4 + sigma*q^2/kappa)
 * At large q (q >> sqrt(sigma/kappa)): kappa_eff = kappa
 * At small q: kappa_eff > kappa due to tension stiffening.
 */
double sm_membrane_effective_kappa(double q, double kappa, double sigma);

/**
 * Mean squared fluctuation of membrane patch of size L.
 * <h^2> = (k_B T / (16*pi^3*kappa)) * L^2 for tensionless membrane.
 * With tension: <h^2> = (k_B T / (4*pi*sigma)) * ln(L/xi),
 * where xi = sqrt(kappa/sigma) is the capillary length.
 */
double sm_membrane_mean_sq_height(double L, double kappa, double sigma, double T);

/**
 * Capillary length: xi = sqrt(kappa / sigma).
 * Below this scale, bending dominates; above, tension dominates.
 */
double sm_membrane_capillary_length(double kappa, double sigma);

/* ============================================================
 * L5 — Vesicle Shape Classification
 * ============================================================ */

/**
 * Compute vesicle geometry from area and volume.
 */
SMVesicleGeometry sm_vesicle_geometry(double area, double volume);

/**
 * Reduced volume of a vesicle.
 * v = V / V_sphere where V_sphere = (4*pi/3) * (A/(4*pi))^{3/2}
 * v = 1 for sphere, v -> 0 for very deflated/crumpled.
 */
double sm_vesicle_reduced_volume(double volume, double area);

/**
 * Bending energy of oblate (discocyte) shape vs prolate (stomatocyte).
 * Simplified model using area-difference elasticity (ADE).
 *
 * For given reduced volume v and preferred area difference,
 * compute the energy for oblate and prolate branches.
 *
 * @param v           reduced volume
 * @param delta_a     normalized area difference delta_a = Delta_A/(8*pi*D*R_0)
 * @param ade         ADE model parameters
 * @param E_oblate    [out] energy of oblate branch [J]
 * @param E_prolate   [out] energy of prolate branch [J]
 */
void sm_vesicle_ade_energy(double v, double delta_a, const SMADEParams *ade,
                            double R_0, double *E_oblate, double *E_prolate);

/* ============================================================
 * L5 — Membrane Shape Equation (Axisymmetric)
 * ============================================================ */

/**
 * Pressure difference required to maintain spherical vesicle.
 * From Laplace-Young: Delta_p = 2*sigma/R
 * With bending: Delta_p = 2*sigma/R + 4*kappa*c0/R^2
 *   (for c0=0, no bending contribution to pressure for sphere)
 */
double sm_vesicle_laplace_pressure(double R, double sigma, double kappa,
                                    double c0);

/**
 * Critical pressure for vesicle lysis (bursting).
 * P_crit ≈ sigma_max * 2 / R where sigma_max is lysis tension (~5-10 mN/m).
 */
double sm_vesicle_lysis_pressure(double R, double sigma_max);

/**
 * Tubule pulling force from membrane reservoir.
 * f = 2*pi * sqrt(2*kappa*sigma)  (for tension-dominated)
 * f = 2*pi*kappa / R_tube          (for bending-dominated, zero tension)
 *
 * Reference: Evans & Yeung (1994), Derényi et al. (2002)
 *
 * @param R_tube    tubule radius [m]
 * @param kappa     bending rigidity [J]
 * @param sigma     membrane tension [N/m]
 * @return          pulling force [N]
 */
double sm_membrane_tether_force(double R_tube, double kappa, double sigma);

/* ============================================================
 * L6 — Canham-Evans Bending Energy
 * ============================================================ */

/**
 * Canham-Evans bending energy (one-constant).
 * E = (kappa/2) * integral (c1 + c2 - c0)^2 dA
 * This is equivalent to Helfrich with kappa_G = -kappa
 * (no Gaussian term due to Gauss-Bonnet theorem for fixed topology).
 *
 * Reference: Canham (1970), Evans (1974)
 */
double sm_canham_evans_energy(double H, double c0, double kappa, double area);

/* ============================================================
 * L6 — Bilayer Couple Model (Svetina-Zeks)
 * ============================================================ */

/**
 * Bilayer couple membrane energy.
 * E_BC = (kappa/2)*integral(2H - 2H_0)^2 dA
 *      + (k_r/2*A)*(Delta_A - Delta_A0)^2
 * where Delta_A = D * integral(2H) dA is area difference between leaflets.
 *
 * @param H_area    area-averaged mean curvature * area = integral(2H) dA [m]
 * @param Delta_A0  preferred area difference [m^2]
 * @param area      surface area [m^2]
 * @param kappa     bending rigidity [J]
 * @param k_r       non-local bending rigidity [J]
 * @return          bilayer couple energy [J]
 */
double sm_bilayer_couple_energy(double H_area, double Delta_A0, double area,
                                 double kappa, double k_r);

#endif /* SOFTMATTER_MEMBRANE_H */
