/**
 * @file membrane.c
 * @brief Membrane biophysics: Helfrich bending Hamiltonian, undulation
 *        spectrum, vesicle shapes, and membrane elasticity.
 *
 * Reference: Helfrich (1973), Safran (1994), Seifert (1997),
 *            Boal "Mechanics of the Cell" (2012).
 *
 * Knowledge mapping:
 *   L1: SMMembranePoint, SMCurvature, SMVesicleGeometry types
 *   L2: Bending energy, surface tension, Laplace pressure
 *   L3: Monge gauge curvature, differential geometry
 *   L4: Helfrich Hamiltonian, Canham-Evans energy
 *   L5: Undulation spectrum, fluctuation analysis
 *   L6: Vesicle shape classification, tether forces
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "softmatter_common.h"
#include "softmatter_membrane.h"

/* ============================================================
 * L2 — Basic Spherical Geometry
 * ============================================================ */

double sm_sphere_area(double radius)
{
    if (radius <= 0.0) return 0.0;
    return 4.0 * SM_PI * radius * radius;
}

double sm_sphere_volume(double radius)
{
    if (radius <= 0.0) return 0.0;
    return (4.0 / 3.0) * SM_PI * radius * radius * radius;
}

double sm_spontaneous_curvature(double R0)
{
    /* c0 = 1/R0
     * Positive c0: curvature toward headgroups.
     * For lipid bilayers, c0 ~ 0 for symmetric composition,
     * c0 ~ 1/(10-100 nm) for asymmetric or non-lamellar lipids. */
    if (R0 == 0.0) return 0.0;
    return 1.0 / R0;
}

/* ============================================================
 * L4 — Helfrich Bending Energy
 * ============================================================ */

double sm_helfrich_energy_density(const SMCurvature *curv,
                                   const SMHelfrichParams *hp)
{
    /* f = 2*kappa*(H - c0)^2 + kappa_G * K
     * H = (c1+c2)/2 is mean curvature, K = c1*c2 is Gaussian curvature.
     * Reference: Helfrich (1973), Z. Naturforsch. 28c, 693 */
    if (!curv || !hp) return 0.0;
    double dH = curv->H - hp->c0;
    return 2.0 * hp->kappa * dH * dH + hp->kappa_G * curv->K;
}

double sm_helfrich_energy_sphere(double R, const SMHelfrichParams *hp)
{
    /* For sphere: H = 1/R, K = 1/R^2, area A = 4*pi*R^2.
     * E = A * [2*kappa*(1/R - c0)^2 + kappa_G/R^2]
     *   = 8*pi*kappa*(1 - R*c0)^2 + 4*pi*kappa_G
     *
     * For symmetric bilayer (c0=0): E = 8*pi*kappa + 4*pi*kappa_G */
    if (R <= 0.0 || !hp) return 0.0;
    double A = 4.0 * SM_PI * R * R;
    double H = 1.0 / R;
    double K = 1.0 / (R * R);
    return A * (2.0 * hp->kappa * (H - hp->c0) * (H - hp->c0)
                + hp->kappa_G * K);
}

double sm_helfrich_energy_cylinder(double R, double L,
                                    const SMHelfrichParams *hp)
{
    /* For cylinder: H = 1/(2R) (c1 = 0 along axis, c2 = 1/R azimuthal)
     * K = 0 (one principal curvature is zero).
     * Area = 2*pi*R*L.
     * E = 2*pi*R*L * [2*kappa*(1/(2R) - c0)^2]
     *   = 2*pi*R*L * 2*kappa * [1/(4R^2) - c0/R + c0^2]
     *   = pi*L*kappa/R - 4*pi*R*L*kappa*c0 + 4*pi*R*L*kappa*c0^2 */
    if (R <= 0.0 || L <= 0.0 || !hp) return 0.0;
    double A = 2.0 * SM_PI * R * L;
    double H = 0.5 / R;
    return A * 2.0 * hp->kappa * (H - hp->c0) * (H - hp->c0);
}

/* ============================================================
 * L3 — Monge Gauge Curvature Computation
 * ============================================================ */

/**
 * Compute second derivative via central finite differences on 3x3 stencil.
 * h[i][j] corresponds to h(x0 + (i-1)*dx, y0 + (j-1)*dy).
 * Returns d^2h/dx^2 at the center point (1,1).
 */
static double monge_d2x(double h[3][3], double dx)
{
    return (h[2][1] - 2.0 * h[1][1] + h[0][1]) / (dx * dx);
}

static double monge_d2y(double h[3][3], double dy)
{
    return (h[1][2] - 2.0 * h[1][1] + h[1][0]) / (dy * dy);
}

static double monge_d2xy(double h[3][3], double dx, double dy)
{
    return (h[2][2] - h[2][0] - h[0][2] + h[0][0]) / (4.0 * dx * dy);
}

static double monge_d1x(double h[3][3], double dx)
{
    return (h[2][1] - h[0][1]) / (2.0 * dx);
}

static double monge_d1y(double h[3][3], double dy)
{
    return (h[1][2] - h[1][0]) / (2.0 * dy);
}

double sm_monge_mean_curvature(double h[3][3], double dx, double dy)
{
    /* Mean curvature in Monge gauge:
     * 2H = [(1+h_y^2)*h_xx + (1+h_x^2)*h_yy - 2*h_x*h_y*h_xy]
     *      / (1 + h_x^2 + h_y^2)^(3/2)
     *
     * For small gradients (|grad h| << 1):
     * 2H ≈ h_xx + h_yy (Laplacian approximation)
     *
     * Reference: do Carmo "Differential Geometry of Curves and Surfaces" (1976) */
    double h_xx = monge_d2x(h, dx);
    double h_yy = monge_d2y(h, dy);
    double h_xy = monge_d2xy(h, dx, dy);
    double h_x  = monge_d1x(h, dx);
    double h_y  = monge_d1y(h, dy);

    double grad_sq = h_x * h_x + h_y * h_y;
    double denom = pow(1.0 + grad_sq, 1.5);

    double numerator = (1.0 + h_y * h_y) * h_xx
                     + (1.0 + h_x * h_x) * h_yy
                     - 2.0 * h_x * h_y * h_xy;

    if (denom < 1e-15) return 0.0;
    return 0.5 * numerator / denom;
}

double sm_monge_gaussian_curvature(double h[3][3], double dx, double dy)
{
    /* Gaussian curvature in Monge gauge:
     * K = (h_xx * h_yy - h_xy^2) / (1 + h_x^2 + h_y^2)^2 */
    double h_xx = monge_d2x(h, dx);
    double h_yy = monge_d2y(h, dy);
    double h_xy = monge_d2xy(h, dx, dy);
    double h_x  = monge_d1x(h, dx);
    double h_y  = monge_d1y(h, dy);

    double grad_sq = h_x * h_x + h_y * h_y;
    double denom = (1.0 + grad_sq) * (1.0 + grad_sq);

    if (denom < 1e-15) return 0.0;
    return (h_xx * h_yy - h_xy * h_xy) / denom;
}

double sm_monge_grad_sq(double h[3][3], double dx, double dy)
{
    double h_x = monge_d1x(h, dx);
    double h_y = monge_d1y(h, dy);
    return h_x * h_x + h_y * h_y;
}

/* ============================================================
 * L4 — Membrane Undulation Spectrum
 * ============================================================ */

double sm_membrane_undulation_amplitude(double q, double kappa, double sigma,
                                         double area, double T)
{
    /* <|h_q|^2> = k_B T / (A * (kappa * q^4 + sigma * q^2))
     * Equipartition for membrane Fourier modes.
     * Reference: Helfrich & Servuss (1984), Nuovo Cimento D 3, 137;
     *            Milner & Safran (1987), Phys. Rev. A 36, 4371 */
    if (q <= 0.0 || kappa <= 0.0 || area <= 0.0 || T <= 0.0) return 0.0;
    double denom = area * (kappa * q * q * q * q + sigma * q * q);
    if (denom < 1e-30) return 0.0;
    return SM_KB * T / denom;
}

double sm_membrane_effective_kappa(double q, double kappa, double sigma)
{
    /* kappa_eff(q) = kappa * q^4 / (q^4 + sigma * q^2 / kappa)
     *              = kappa * q^2 / (q^2 + sigma / kappa)
     * At large q: kappa_eff → kappa (bare bending rigidity).
     * At small q: kappa_eff < kappa due to tension stiffening.
     * Reference: Lipowsky & Sackmann (1995) "Structure and Dynamics of Membranes" */
    if (kappa <= 0.0) return 0.0;
    if (q <= 0.0) return kappa; /* q→0 limit: membrane appears stiffer */
    double q2 = q * q;
    double xi_inv2 = sigma / kappa;
    return kappa * q2 / (q2 + xi_inv2);
}

double sm_membrane_mean_sq_height(double L, double kappa, double sigma, double T)
{
    /* <h^2> averaged over patch of size L.
     * For tensionless membrane:
     * <h^2> = (k_B T / (16*pi^3*kappa)) * L^2
     *
     * With tension:
     * <h^2> = (k_B T / (4*pi*sigma)) * ln(L / xi)
     * where xi = sqrt(kappa/sigma) is capillary length.
     *
     * Crossover when L ~ xi.
     * Reference: Helfrich & Servuss (1984), Safran (1994) §6.3 */
    if (L <= 0.0 || kappa <= 0.0 || T <= 0.0) return 0.0;

    if (sigma < 1e-15) {
        /* Tensionless */
        return SM_KB * T * L * L / (16.0 * SM_PI * SM_PI * SM_PI * kappa);
    }

    double xi = sqrt(kappa / sigma);
    if (L <= xi) {
        /* Bending-dominated */
        return SM_KB * T * L * L / (16.0 * SM_PI * SM_PI * SM_PI * kappa);
    } else {
        /* Tension-dominated */
        double ratio = L / xi;
        if (ratio < 1.0) ratio = 1.0;
        return SM_KB * T * log(ratio) / (4.0 * SM_PI * sigma);
    }
}

double sm_membrane_capillary_length(double kappa, double sigma)
{
    /* xi = sqrt(kappa / sigma).
     * Characteristic length where bending and tension energies are comparable.
     * Typical values for lipid membranes: kappa ~ 20 k_B T ~ 8e-20 J,
     * sigma ~ 1e-6 to 1e-3 N/m → xi ~ 10 nm - 10 μm */
    if (sigma <= 0.0 || kappa <= 0.0) return DBL_MAX;
    return sqrt(kappa / sigma);
}

/* ============================================================
 * L5 — Vesicle Geometry
 * ============================================================ */

SMVesicleGeometry sm_vesicle_geometry(double area, double volume)
{
    SMVesicleGeometry geo = {0};
    if (area <= 0.0 || volume <= 0.0) return geo;

    geo.area = area;
    geo.volume = volume;
    geo.equivalent_radius = sqrt(area / (4.0 * SM_PI));
    double R0 = geo.equivalent_radius;
    double V_sphere = (4.0/3.0) * SM_PI * R0 * R0 * R0;
    geo.reduced_volume = (V_sphere > 0.0) ? volume / V_sphere : 0.0;
    /* Reduced volume ≤ 1 (sphere = 1, deflated < 1) */
    return geo;
}

double sm_vesicle_reduced_volume(double volume, double area)
{
    /* v = V / V_sphere = V / ((4*pi/3)*(A/(4*pi))^{3/2}) */
    if (area <= 0.0 || volume <= 0.0) return 0.0;
    double R0 = sqrt(area / (4.0 * SM_PI));
    double V_sphere = (4.0/3.0) * SM_PI * R0 * R0 * R0;
    if (V_sphere <= 0.0) return 0.0;
    return volume / V_sphere;
}

void sm_vesicle_ade_energy(double v, double delta_a, const SMADEParams *ade,
                            double R_0, double *E_oblate, double *E_prolate)
{
    /* Area-difference elasticity (ADE) model.
     * E_ADE = (kappa/2) * integral(2H)^2 dA
     *       + (alpha*pi/(2*A*D^2)) * (Delta_A - Delta_A0)^2
     * For oblate shapes: Delta_A ~ 8*pi*D*R_0 * f_oblate(v)
     * For prolate shapes: Delta_A ~ 8*pi*D*R_0 * f_prolate(v)
     * delta_a: normalized area difference (reserved for full ADE solver).
     * Reference: Svetina & Zeks (1989), Seifert (1997) */
    (void)delta_a;
    if (!ade || R_0 <= 0.0) {
        if (E_oblate) *E_oblate = 0.0;
        if (E_prolate) *E_prolate = 0.0;
        return;
    }

    double A = 4.0 * SM_PI * R_0 * R_0;
    double D = ade->D;

    /* Bending energy baseline: 8*pi*kappa for any shape with same topology */
    double E_bend = 8.0 * SM_PI * ade->kappa;

    /* Area difference for oblate branch (v decreases from 1) */
    /* Approximate: Delta_A_oblate ≈ 8*pi*D*R_0 * (1 - 0.25*(1-v)^2) */
    double Delta_A_obl = 8.0 * SM_PI * D * R_0
                        * (1.0 - 0.25 * (1.0 - v) * (1.0 - v));
    double Delta_A_pro = 8.0 * SM_PI * D * R_0
                        * (1.0 + 0.5 * (1.0 - v));

    double nonlocal_factor = ade->alpha * SM_PI / (2.0 * A * D * D);

    if (E_oblate) {
        double dA_obl = Delta_A_obl - ade->Delta_A0;
        *E_oblate = E_bend + nonlocal_factor * dA_obl * dA_obl;
    }
    if (E_prolate) {
        double dA_pro = Delta_A_pro - ade->Delta_A0;
        *E_prolate = E_bend + nonlocal_factor * dA_pro * dA_pro;
    }
}

/* ============================================================
 * L5 — Laplace Pressure & Vesicle Mechanics
 * ============================================================ */

double sm_vesicle_laplace_pressure(double R, double sigma, double kappa,
                                    double c0)
{
    /* Pressure difference for a spherical vesicle.
     * Delta_p = 2*sigma/R + 4*kappa*c0/R^2
     * First term: Laplace (surface tension)
     * Second term: bending contribution (vanishes for c0=0)
     * Reference: Ou-Yang & Helfrich (1989), Phys. Rev. A 39, 5280 */
    if (R <= 0.0) return 0.0;
    return 2.0 * sigma / R + 4.0 * kappa * c0 / (R * R);
}

double sm_vesicle_lysis_pressure(double R, double sigma_max)
{
    /* Critical pressure for vesicle rupture.
     * P_lysis = 2 * sigma_max / R
     * Typical lipid bilayer lysis tension sigma_max ≈ 5-10 mN/m. */
    if (R <= 0.0) return 0.0;
    return 2.0 * sigma_max / R;
}

double sm_membrane_tether_force(double R_tube, double kappa, double sigma)
{
    /* Force to pull a membrane tether (tube).
     * For sigma > 0: f = 2*pi * sqrt(2*kappa*sigma)
     * Tether radius: R_tube = sqrt(kappa/(2*sigma))
     *
     * For sigma → 0: f = 2*pi*kappa / R_tube (bending-dominated)
     *
     * Reference: Evans & Yeung (1994), Chem. Phys. Lipids 73, 39;
     *            Derényi et al. (2002), Phys. Rev. Lett. 88, 238101 */
    if (kappa <= 0.0) return 0.0;

    if (sigma > 1e-15) {
        /* Tension-dominated regime, R_tube is determined by kappa and sigma */
        double f_tension = 2.0 * SM_PI * sqrt(2.0 * kappa * sigma);
        /* Also compute from R_tube if given */
        double f_from_R = (R_tube > 0.0) ? (2.0 * SM_PI * kappa / R_tube) : f_tension;
        return f_from_R;
    } else {
        /* Zero-tension, bending-dominated */
        if (R_tube <= 0.0) return 0.0;
        return 2.0 * SM_PI * kappa / R_tube;
    }
}

/* ============================================================
 * L6 — Canham-Evans Energy
 * ============================================================ */

double sm_canham_evans_energy(double H, double c0, double kappa, double area)
{
    /* Canham-Evans bending energy:
     * E = (kappa/2) * integral (c1 + c2 - c0)^2 dA
     *   = (kappa/2) * integral (2H - c0)^2 dA
     *
     * For fixed topology, the Gaussian curvature term integrates to
     * a constant (Gauss-Bonnet), so it can be dropped.
     * This is equivalent to Helfrich with kappa_G = -kappa.
     *
     * Reference: Canham (1970), J. Theor. Biol. 26, 61;
     *            Evans (1974), Biophys. J. 14, 923 */
    double dH = 2.0 * H - c0;
    return 0.5 * kappa * dH * dH * area;
}

/* ============================================================
 * L6 — Bilayer Couple Model
 * ============================================================ */

double sm_bilayer_couple_energy(double H_area, double Delta_A0, double area,
                                 double kappa, double k_r)
{
    /* E_BC = (kappa/2A)*integral(2H - 2H_0)^2 dA
     *      + (k_r/2*A)*Delta_A0^2*(integral 2H dA - Delta_A0)^2
     *
     * H_area = integral(2H) dA = area-averaged mean curvature × area.
     * Delta_A0 is the preferred area difference between leaflets.
     *
     * Reference: Svetina & Zeks (1989), Miao et al. (1994) */
    if (area <= 0.0) return 0.0;
    double delta = H_area - Delta_A0;
    /* Simplified form: E = (k_r / (2*A)) * (H_area - Delta_A0)^2
     * + bending contribution (kappa term) */
    double E_kappa = kappa * H_area * H_area / (2.0 * area);
    double E_nl = k_r * delta * delta / (2.0 * area);
    return E_kappa + E_nl;
}
