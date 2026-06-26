/**
 * hofstadter_demo.c -- Hofstadter Butterfly Demo
 *
 * Generates and prints the Hofstadter butterfly spectrum
 * for rational flux values alpha = 1/q.
 */
#include "quantum_hall_types.h"
#include "quantum_hall_topology.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("========================================\n");
    printf("  Hofstadter Butterfly Demo\n");
    printf("========================================\n\n");
    
    double kx_vals[50];
    for (int i = 0; i < 50; i++) {
        kx_vals[i] = -M_PI + 2.0 * M_PI * i / 49.0;
    }
    
    printf("Flux alpha = p/q, generating spectra...\n\n");
    
    for (int q = 2; q <= 5; q++) {
        hofstadter_spectrum_t spec;
        hofstadter_spectrum_generate(1, q, kx_vals, 50, &spec);
        printf("alpha=1/%d: %d states, %d gaps\n", q, spec.num_states, spec.num_gaps);
        hofstadter_spectrum_free(&spec);
    }
    
    printf("\nDemo complete.\n");
    return 0;
}
