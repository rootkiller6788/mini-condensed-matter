/**
 * bench_quantum_hall.c -- Performance Benchmarks
 *
 * Benchmarks wavefunction evaluation and Pfaffian computation.
 */
#include "quantum_hall_types.h"
#include "quantum_hall_wavefunctions.h"
#include "quantum_hall_anyons.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <complex.h>

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void) {
    printf("========================================\n");
    printf("  mini-quantum-hall Benchmarks\n");
    printf("========================================\n\n");
    
    double complex z_small[2] = {1.0, -1.0};
    
    /* Laughlin wavefunction benchmark */
    double t0 = get_time_sec();
    for (int iter = 0; iter < 10000; iter++) {
        volatile double complex psi = laughlin_wavefunction_value(2, z_small, 3, 1.0);
    }
    double t1 = get_time_sec();
    printf("Laughlin (N=2, m=3) x10000: %.3f ms\n", (t1-t0)*1000.0);
    
    /* Pfaffian benchmark */
    double complex A[16] = {0}; /* 4x4 antisymmetric */
    A[1] = 1.0; A[3] = 2.0; A[7] = 3.0;
    A[4] = -1.0; A[8] = -2.0; A[12] = -3.0;
    
    t0 = get_time_sec();
    for (int iter = 0; iter < 10000; iter++) {
        volatile double complex pf = pfaffian_compute(A, 4);
    }
    t1 = get_time_sec();
    printf("Pfaffian (N=4) x10000: %.3f ms\n", (t1-t0)*1000.0);
    
    /* Anyon operation benchmark */
    t0 = get_time_sec();
    for (int iter = 0; iter < 100000; iter++) {
        double complex R;
        ising_braiding_matrix_R(1, 1, 0, &R);
    }
    t1 = get_time_sec();
    printf("Ising R-matrix x100000: %.3f ms\n", (t1-t0)*1000.0);
    
    printf("\nBenchmarks complete.\n");
    return 0;
}
