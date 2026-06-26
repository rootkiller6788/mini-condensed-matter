/**
 * @file second_quantization.h
 * @brief Second quantization formalism for many-body quantum systems
 *
 * Reference: A.L. Fetter & J.D. Walecka Chapters 1-3
 *            J.W. Negele & H. Orland "Quantum Many-Particle Systems" (1988)
 *            MIT 8.511, Stanford PHYSICS 370
 *
 * Knowledge Level Map:
 *   L1: Fock basis states, creation/annihilation operator actions
 *   L2: Occupation number representation, normal ordering
 *   L3: Fock space algebraic structure (commutation/anti-commutation)
 *   L4: Wick theorem for operator contractions
 */

#ifndef SECOND_QUANTIZATION_H
#define SECOND_QUANTIZATION_H

#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>
#include <complex.h>

/* L1: Occupation-number Fock basis for spin-1/2 fermions on N_sites */
typedef struct {
    uint64_t* occ;       /**< bit-packed occupation per site (2 spins/site) */
    size_t N_sites;      /**< number of lattice sites */
    size_t N_particles;  /**< total particle number */
} fock_state_t;

/* L3: Operator string: product of creation/annihilation operators */
typedef enum { OP_ANNIHILATE = -1, OP_IDENTITY = 0, OP_CREATE = 1 } op_type_t;

typedef struct {
    op_type_t type;      /**< create (+1), annihilate (-1), identity (0) */
    size_t site;         /**< lattice site index */
    int spin;            /**< spin: +1 = up, -1 = down */
} second_quant_op_t;

typedef struct {
    second_quant_op_t* ops;
    size_t N_ops;
} operator_string_t;

/* L2: Normal-ordered operator expectation */
typedef struct {
    double complex* matrix;  /**< matrix elements [dim x dim] */
    size_t dim;
} fock_matrix_t;

/**
 * L1: Create a Fock basis state with given occupation configuration.
 *
 * occupation[n] = 0 (empty), 1 (spin-up), 2 (spin-down), 3 (doubly-occupied).
 *
 * @param occupation  Occupation per site [N_sites]
 * @param N_sites     Number of lattice sites
 * @return            Allocated Fock state (caller must fock_state_free)
 */
fock_state_t* fock_state_create(const int* occupation, size_t N_sites);

/**
 * L1: Copy a Fock state.
 */
fock_state_t* fock_state_copy(const fock_state_t* fs);

/**
 * L1: Free a Fock state.
 */
void fock_state_free(fock_state_t* fs);

/**
 * L1: Particle number at a given site and spin.
 *
 * @return 0 or 1 (Pauli principle for fermions)
 */
int fock_state_occupation(const fock_state_t* fs, size_t site, int spin);

/**
 * L1: Total particle number.
 */
size_t fock_state_total_n(const fock_state_t* fs);

/**
 * L3: Action of annihilation operator c_{site, spin} on |psi>.
 *
 * Returns NULL if the state is annihilated (Pauli blocking).
 * Otherwise returns the resulting state * (-1)^{N_past} (fermion sign).
 *
 * @param fs     Input Fock state
 * @param site   Lattice site
 * @param spin   +1 (up) or -1 (down)
 * @param sign   Output: fermion exchange sign factor
 * @return       Resulting state (NULL if annihilated), caller must free
 *
 * Complexity: O(N_sites) for sign computation
 */
fock_state_t* annihilate_fermion(const fock_state_t* fs, size_t site,
                                  int spin, int* sign);

/**
 * L3: Action of creation operator c^?_{site, spin} on |psi>.
 *
 * Returns NULL if state already occupied (Pauli principle).
 *
 * @return Resulting state (NULL if blocked), caller must free
 *
 * Complexity: O(N_sites)
 */
fock_state_t* create_fermion(const fock_state_t* fs, size_t site,
                              int spin, int* sign);

/**
 * L3: Apply an operator string to a Fock state.
 *
 * |psi'> = c^?_{i_N}...c^?_{i_1} c_{j_1}...c_{j_M} |psi>
 *
 * @param opstr   Operator string (creation ops first, then annihilation)
 * @param fs      Input state
 * @return        Resulting state, NULL if annihilated; caller must free
 *
 * Complexity: O(N_ops * N_sites)
 */
fock_state_t* apply_operator_string(const operator_string_t* opstr,
                                     const fock_state_t* fs);

/**
 * L4: Wick's theorem ? expand T-ordered product into normal-ordered
 *     products plus all possible contractions.
 *
 * Given 2N operators O_1...O_{2N}, returns all possible full contractions
 * as a list of pairing permutations.
 *
 * Each pairing is an array of N index pairs {(a,b), (c,d), ...}
 *
 * @param N_pairs   Number of operator pairs (2N operators total)
 * @param n_contractions  Output: total number of full contractions = (2N-1)!!
 * @return          Array of pairings [n_contr * N_pairs * 2], caller must free
 *
 * Reference: Wick (1950), Phys. Rev. 80, 268.
 *
 * Complexity: O((2N-1)!!)
 */
int* wick_contractions(int N_pairs, size_t* n_contractions);

/**
 * L4: Evaluate a single Wick contraction as a product of bare propagators.
 *
 * For the contraction <c_{i} c^?_{j}> = delta_{ij}.
 * For general operators, returns the appropriate pairing value.
 *
 * @param pairs      Pair indices [N_pairs * 2]: (a,b) means contract O_a with O_b
 * @param N_pairs    Number of pairs
 * @param eps        Single-particle energies [N_modes]
 * @param beta       Inverse temperature
 * @param t          Time difference
 * @return           Product of contracted propagators
 *
 * Complexity: O(N_pairs)
 */
double complex wick_evaluate_contraction(const int* pairs, int N_pairs,
                                          const double* eps, double beta,
                                          double t);

/**
 * L2: Normal-order a product of creation/annihilation operators.
 *
 * Normal ordering moves all creation operators to the left of annihilation
 * operators, inserting the appropriate fermion sign.
 *
 * @param ops      Input operator sequence
 * @param N_ops    Number of operators
 * @param ordered  Output: normal-ordered sequence (caller allocates)
 * @param sign     Output: overall sign factor from reordering
 *
 * Complexity: O(N_ops^2)
 */
void normal_order(const second_quant_op_t* ops, size_t N_ops,
                  second_quant_op_t* ordered, int* sign);

/**
 * L1: Build the full Fock basis for N particles on M single-particle states.
 *
 * Generates all C(M, N) states with N particles in M modes.
 *
 * @param M          Number of single-particle modes
 * @param N          Number of particles
 * @param n_states   Output: C(M, N)
 * @return           Array of occupation configurations [n_states * M]
 *
 * Complexity: O(C(M, N) * M)
 */
int* generate_fock_basis(size_t M, size_t N, size_t* n_states);

/**
 * L5: Compute the matrix element <psi_a|H|psi_b> for a generic two-body
 *     Hamiltonian in second quantization.
 *
 * H = sum_{ij} t_{ij} c_i^? c_j + 1/2 sum_{ijkl} V_{ijkl} c_i^? c_j^? c_l c_k
 *
 * @param psi_a, psi_b  Fock basis states
 * @param t_ij          Hopping matrix [M * M] (row-major)
 * @param V_ijkl        Interaction tensor [M*M*M*M] (row-major)
 * @param M             Number of single-particle modes
 * @return              <psi_a|H|psi_b>
 *
 * Complexity: O(M^2) for hopping + O(M^4) for interaction (sparse opt.)
 */
double hamiltonian_matrix_element(const int* psi_a, const int* psi_b,
                                   const double* t_ij, const double* V_ijkl,
                                   size_t M);

/** Free operator string */
void operator_string_free(operator_string_t* os);

/** Create operator string from arrays */
operator_string_t* operator_string_create(const second_quant_op_t* ops,
                                           size_t N_ops);

#endif /* SECOND_QUANTIZATION_H */
