/**
 * @file moire_pattern.c
 * @brief Moire superlattice physics in twisted 2D materials.
 *
 * Implements: moire wavelength, commensurate angles,
 * BM continuum model, magic angle determination,
 * moire band structure computation.
 *
 * L1: moire_superlattice_init
 * L2: commensurate_angle_from_mr, commensurate_angles_list
 * L4: bm_continuum_init, bm_renormalized_velocity, moire_magic_angle
 * L5: bm_compute_bands, moire_flat_band_width, moire_find_magic_angle
 * L8: Magic angle flat band detection
 */

#include "moire_pattern.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

/* ========================================================================
 * Moire superlattice initialization
 * ======================================================================== */

void moire_superlattice_init(MoireSuperlattice *ms,
                              double theta, double a_mono)
{
    ms->theta = theta;
    ms->theta_degrees = theta * 180.0 / M_PI;
    ms->a_mono = a_mono;

    /* Moire wavelength: L_M = a / [2 sin(theta/2)]
     * For small theta: L_M ~ a / theta
     */
    if (fabs(sin(theta/2.0)) > 1e-15) {
        ms->L_M = a_mono / (2.0 * sin(theta / 2.0));
    } else {
        ms->L_M = 1e10;  /* effectively infinite at theta=0 */
    }

    /* Moire reciprocal lattice vectors:
     * The moire BZ is the difference between rotated BZs.
     *
     * For rotation theta, the K-points of the two layers differ by:
     *   DeltaK = 2|K| sin(theta/2) = (4*pi/(sqrt(3)*a)) * sin(theta/2)
     *
     * The moire reciprocal lattice vectors are:
     *   G_M1 = R(theta/2)*b1 - R(-theta/2)*b1
     *   G_M2 = R(theta/2)*b2 - R(-theta/2)*b2
     *
     * Simplified: for small theta,
     *   G_M1 ~ theta * b1 rotated by 30 deg
     */

    double a_lat = a_mono;  /* using a_mono as lattice constant */
    double delta_K = (4.0 * M_PI / (sqrt(3.0) * a_lat)) * sin(theta / 2.0);

    /* Moire BZ: reciprocal vectors of the moire superlattice
     * oriented at 30 degrees relative to monolayer */
    ms->G_M1.kx =  delta_K * sqrt(3.0) / 2.0;
    ms->G_M1.ky =  delta_K * 0.5;
    ms->G_M2.kx =  delta_K * sqrt(3.0) / 2.0;
    ms->G_M2.ky = -delta_K * 0.5;

    /* Moire unit cell area */
    ms->A_M = fabs(ms->G_M1.kx * ms->G_M2.ky
                 - ms->G_M1.ky * ms->G_M2.kx);
    /* Actually, in k-space: A_M_k * A_M_r = (2*pi)^2 */
    if (ms->A_M > 1e-15) {
        ms->A_M = (2.0 * M_PI) * (2.0 * M_PI) / ms->A_M;
    }

    /* Number of carbon atoms per moire unit cell:
     * N_atoms = (L_M/a)^2 * 2 = (a/theta / a)^2 * 2 = 2/theta^2
     * More precisely: N = 4/(3*theta^2) for small theta
     */
    double N_approx = 4.0 / (3.0 * theta * theta);
    ms->N_atoms_per_cell = (size_t)(N_approx + 0.5);
}

/* ========================================================================
 * Commensurate angles
 * ======================================================================== */

void commensurate_angle_from_mr(CommensurateAngle *ca,
                                 int m, int r, double a0)
{
    ca->m = m;
    ca->r = r;

    double m_d = (double)m;
    double r_d = (double)r;

    /* cos(theta) = (3*m^2 + 3*m*r + r^2/2) / (3*m^2 + 3*m*r + r^2) */
    double numer = 3.0 * m_d * m_d + 3.0 * m_d * r_d + 0.5 * r_d * r_d;
    double denom = 3.0 * m_d * m_d + 3.0 * m_d * r_d + r_d * r_d;
    ca->cos_theta = numer / denom;

    /* Handle numerical precision */
    if (ca->cos_theta > 1.0) ca->cos_theta = 1.0;
    if (ca->cos_theta < -1.0) ca->cos_theta = -1.0;

    ca->theta_degrees = acos(ca->cos_theta) * 180.0 / M_PI;

    /* Number of atoms in supercell: N = 4*(m^2 + m*r + r^2) */
    ca->N_atoms = 4 * (size_t)(m * m + m * r + r * r);

    /* Moire wavelength:
     * L_M ~ a0 * sqrt(3) / (2*sin(theta/2))
     * Using lattice constant a = sqrt(3)*a0
     */
    double theta = acos(ca->cos_theta);
    if (fabs(sin(theta/2.0)) > 1e-15) {
        double a_lat = a0 * sqrt(3.0);
        ca->L_M = a_lat / (2.0 * sin(theta / 2.0));
    } else {
        ca->L_M = 1e10;
    }
}

/**
 * Helper: greatest common divisor
 */
static int gcd_int(int a, int b)
{
    while (b != 0) {
        int t = b;
        b = a % b;
        a = t;
    }
    return a;
}

int commensurate_angles_list(CommensurateAngle *angles,
                              int max_n, double a0, double max_theta_deg)
{
    int found = 0;

    /* Generate commensurate angles by iterating over (m, r) pairs
     * with the condition gcd(r, 3) = 1.
     * We sort them by theta (want small theta first, up to max_theta_deg).
     */
    for (int m = 1; m < 30 && found < max_n; m++) {
        for (int r = 1; r < 10 && found < max_n; r++) {
            if (gcd_int(r, 3) != 1) continue;

            CommensurateAngle ca;
            commensurate_angle_from_mr(&ca, m, r, a0);

            if (ca.theta_degrees > 0.0
                && ca.theta_degrees <= max_theta_deg) {
                angles[found] = ca;
                found++;
            }
        }
    }

    return found;
}

/* ========================================================================
 * BM continuum model
 * ======================================================================== */

void bm_continuum_init(BMContinuumParams *params,
                       double theta, double hbar_vf,
                       double w_AA, double w_AB)
{
    params->theta   = theta;
    params->hbar_vf = hbar_vf;
    params->w_AA    = w_AA;
    params->w_AB    = w_AB;

    /* |DeltaK| = (8*pi/(3*a0)) * sin(theta/2)
     * But a0 in the formula is the monolayer lattice constant = sqrt(3)*a_cc
     * Actually: |K| = 4*pi/(3*a) where a = sqrt(3)*a0
     * So |DeltaK| = 2|K|*sin(theta/2) = (8*pi/(3a))*sin(theta/2)
     *
     * Using typical values: a = 2.46 A -> |K| ~ 1.70 1/A
     */
    double a_lat = GRAPHENE_LATTICE_CONSTANT_A;  /* 2.46 A */
    double K_mag = 4.0 * M_PI / (3.0 * a_lat);
    params->k_theta = 2.0 * K_mag * sin(theta / 2.0);

    /* Dimensionless coupling alpha = w / (hbar*v_F * k_theta) */
    if (fabs(hbar_vf * params->k_theta) > 1e-15) {
        params->alpha_coupling = w_AB
            / (hbar_vf * params->k_theta);
    } else {
        params->alpha_coupling = 1e6;  /* large coupling */
    }
}

double bm_renormalized_velocity(double alpha)
{
    /* BM Eq. 15: v_F* / v_F = (1 - 3*alpha^2) / (1 + 6*alpha^2)
     *
     * For alpha < 1/sqrt(3) ~ 0.577: velocity is renormalized but finite
     * For alpha = 1/sqrt(3): v_F* = 0 (magic angle)
     * For alpha > 1/sqrt(3): v_F* < 0 (band inversion)
     */
    double alpha2 = alpha * alpha;
    return (1.0 - 3.0 * alpha2) / (1.0 + 6.0 * alpha2);
}

double moire_magic_angle(double hbar_vf, double a0, double w)
{
    /* Magic condition: alpha = 1/sqrt(3)
     * alpha = w / (hbar*v_F * k_theta)
     * k_theta = 2|K| * sin(theta/2) ~ |K|*theta for small theta
     *
     * theta_magic = sqrt(3) * w / (hbar*v_F * |K|)
     * where |K| = 4*pi/(3*a) with a = sqrt(3)*a0
     *
     * theta_magic = sqrt(3) * w / (hbar*v_F * 4*pi/(3*sqrt(3)*a0))
     *             = 3*a0*w / (4*pi*hbar*v_F)
     */
    double theta_magic = 3.0 * a0 * w / (4.0 * M_PI * hbar_vf);
    return theta_magic;  /* radians */
}

/* ========================================================================
 * BM continuum model band structure
 * ======================================================================== */

void bm_compute_bands(const BMContinuumParams *params, int n_pw,
                      const double *kpath_x, const double *kpath_y,
                      int n_kpts, MoireBandStructure *mbs)
{
    /* BM Hamiltonian in the plane-wave basis:
     *
     * H_{G,G'}^{(l,l')}(k) = delta_{G,G'} * h^{(l)}(k+G)
     *                       + T^{(l,l')}(G-G')
     *
     * where l,l' = 1,2 label layers, G labels reciprocal lattice vectors,
     * h^{(l)}(k) is the monolayer Dirac Hamiltonian of layer l,
     * and T is the interlayer tunneling matrix.
     *
     * This implementation uses a simplified 0th harmonic approximation:
     * we compute the renormalized velocity analytically and produce
     * approximate bands.
     */

    double alpha = params->alpha_coupling;
    double vf_renorm = bm_renormalized_velocity(alpha) * params->hbar_vf;

    /* Number of bands to output (4: 2 layers x 2 sublattices) */
    int n_bands_total = 4;
    if (n_pw > 1) {
        n_bands_total = 4 * (2*n_pw + 1) * (2*n_pw + 1);
    }

    mbs->n_kpts  = n_kpts;
    mbs->n_bands = n_bands_total;
    mbs->band_width     = 0.0;
    mbs->fermi_velocity = vf_renorm * 1e10 / 6.582e-16;  /* eV*A -> m/s */
    mbs->is_flat_band   = 0;

    mbs->k_distance = (double *)malloc((size_t)n_kpts * sizeof(double));
    mbs->energies   = (double *)malloc(
        (size_t)(n_kpts * n_bands_total) * sizeof(double));

    if (!mbs->k_distance || !mbs->energies) {
        fprintf(stderr, "bm_compute_bands: allocation failed\n");
        return;
    }

    /* Simplified model: effective 2-band Dirac Hamiltonian with
     * renormalized velocity, plus an effective mass from lattice relaxation.
     *
     * H_eff = [Delta,     v_F* * (k_x - i k_y)   ]
     *         [v_F* * (k_x + i k_y),   -Delta    ]
     *
     * Bandwidth: W = 2 * v_F* * k_theta (for the first moire BZ)
     */

    double Delta_eff = 0.0;
    if (vf_renorm < 0.0) {
        /* Beyond magic angle: band inversion -> effective gap */
        Delta_eff = fabs(vf_renorm) * params->k_theta;
    }

    double Gamma_kx = 0.0, Gamma_ky = 0.0;

    double k_dist = 0.0;
    mbs->k_distance[0] = 0.0;

    double *band_0_energies = (double *)calloc((size_t)n_kpts, sizeof(double));
    if (!band_0_energies) {
        fprintf(stderr, "bm_compute_bands: band_0_energies alloc failed\n");
        return;
    }

    for (int ik = 0; ik < n_kpts; ik++) {
        if (ik > 0) {
            double dx = kpath_x[ik] - kpath_x[ik-1];
            double dy = kpath_y[ik] - kpath_y[ik-1];
            k_dist += sqrt(dx*dx + dy*dy);
            mbs->k_distance[ik] = k_dist;
        }

        /* k measured from moire Gamma point */
        double kx = kpath_x[ik] - Gamma_kx;
        double ky = kpath_y[ik] - Gamma_ky;
        double k_mag = sqrt(kx*kx + ky*ky);

        /* Effective Dirac dispersion with renormalized velocity */
        double abs_vf = fabs(vf_renorm);
        double E_upper = sqrt(Delta_eff*Delta_eff
                             + abs_vf*abs_vf * k_mag*k_mag);
        double E_lower = -E_upper;

        /* Store two bands per layer (2 layers x 2 bands = 4 bands) */
        for (int b = 0; b < n_bands_total; b++) {
            /* Degenerate layer copies with small splitting for clarity */
            double layer_split = (b / 2) * 0.001;  /* tiny splitting */
            int band_parity = b % 2;  /* 0=upper, 1=lower */
            if (band_parity == 0) {
                mbs->energies[ik * n_bands_total + b] = E_upper + layer_split;
            } else {
                mbs->energies[ik * n_bands_total + b] = E_lower + layer_split;
            }
        }

        /* Track the first upper band for bandwidth computation */
        band_0_energies[ik] = E_upper;
    }

    /* Compute bandwidth of the first band above CNP */
    double e_min = band_0_energies[0];
    double e_max = band_0_energies[0];
    for (int ik = 1; ik < n_kpts; ik++) {
        if (band_0_energies[ik] < e_min) e_min = band_0_energies[ik];
        if (band_0_energies[ik] > e_max) e_max = band_0_energies[ik];
    }
    mbs->band_width = e_max - e_min;
    mbs->is_flat_band = (mbs->band_width < 0.01) ? 1 : 0;

    free(band_0_energies);
}

void moire_band_structure_free(MoireBandStructure *mbs)
{
    free(mbs->k_distance);
    free(mbs->energies);
    mbs->k_distance = NULL;
    mbs->energies   = NULL;
    mbs->n_kpts = 0;
    mbs->n_bands = 0;
}

double moire_flat_band_width(const double *energies,
                              int n_kpts, int n_bands, int band_idx)
{
    if (band_idx >= n_bands || n_kpts < 2) return 0.0;

    double e_min = energies[0 * n_bands + band_idx];
    double e_max = e_min;

    for (int ik = 1; ik < n_kpts; ik++) {
        double e = energies[ik * n_bands + band_idx];
        if (e < e_min) e_min = e;
        if (e > e_max) e_max = e;
    }

    return e_max - e_min;
}

void moire_find_magic_angle(double hbar_vf, double w_AA, double w_AB,
                            int n_angles, const double *angles,
                            double *widths, MagicAngle *ma)
{
    double min_width = 1e10;
    int best_idx = 0;

    for (int i = 0; i < n_angles; i++) {
        double theta = angles[i];

        BMContinuumParams params;
        bm_continuum_init(&params, theta, hbar_vf, w_AA, w_AB);

        double vf_ratio = bm_renormalized_velocity(params.alpha_coupling);
        widths[i] = fabs(vf_ratio) * params.hbar_vf * params.k_theta;

        if (widths[i] < min_width) {
            min_width = widths[i];
            best_idx = i;
        }
    }

    double best_theta = angles[best_idx];
    ma->theta_radians = best_theta;
    ma->theta_degrees = best_theta * 180.0 / M_PI;
    ma->alpha = w_AB / (hbar_vf * (2.0 * M_PI / (3.0 * GRAPHENE_LATTICE_CONSTANT_A)
                                    * best_theta));
    ma->renormalized_vf = bm_renormalized_velocity(ma->alpha);
    ma->is_magic = (fabs(ma->renormalized_vf) < 0.01) ? 1 : 0;
}
