/**
 * @demo plasmon_dispersion_demo.c
 * @brief Demonstrate plasmon dispersion and particle-hole continuum
 *        for the 3D electron gas, generating data for plotting.
 *
 * Usage: ./plasmon_dispersion_demo > plasmon_data.csv
 */
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include "../include/response_theory.h"
#include "../include/green_functions.h"

int main(void) {
    double rs = 2.0;
    double kF = pow(9.0*M_PI/4.0, 1.0/3.0) / rs;
    double EF = kF * kF / 2.0;
    double n = kF*kF*kF / (3.0*M_PI*M_PI);
    double omega_p = sqrt(4.0*M_PI*n);
    double N0 = kF / (M_PI*M_PI);
    double eta = 0.02 * EF;

    printf("q/kF,omega/EF,Re_eps,Im_eps,EELS,chi0_re,chi0_im\n");
    int Nq = 40, Nw = 100;
    for (int iq = 0; iq < Nq; iq++) {
        double q = 0.02*kF + 2.8*kF * iq/(Nq-1);
        double vq = coulomb_potential_3d(q, 1.0);
        for (int iw = 0; iw < Nw; iw++) {
            double w = 3.0*EF * iw/(Nw-1) + 0.001*EF;
            double complex chi0 = lindhard_3d_T0(q, w, kF, N0, eta);
            double complex eps = rpa_dielectric(chi0, vq);
            double loss = eels_loss_function(eps);
            printf("%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                   q/kF, w/EF, creal(eps), cimag(eps),
                   loss, creal(chi0), cimag(chi0));
        }
    }
    return 0;
}
