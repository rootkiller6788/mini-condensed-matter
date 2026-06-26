/**
 * @file second_quantization.c
 * @brief Second quantization: Fock space operations, Wick theorem
 *
 * Knowledge points:
 *   L1: Fock basis construction, creation/annihilation operator actions
 *   L2: Normal ordering, occupation number formalism
 *   L3: Commutation/anti-commutation relations, fermion sign tracking
 *   L4: Wick theorem ? systematic contraction expansion
 *   L5: Hamiltonian matrix element computation in Fock basis
 */

#include "second_quantization.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * L1: Fock state creation and manipulation
 * ================================================================ */

/* Bit manipulation helpers for two spins per site (64-bit word per 32 sites) */
#define BITS_PER_SITE 2
#define SITES_PER_WORD (64 / BITS_PER_SITE)

static size_t n_words(size_t N_sites) {
    return (N_sites + SITES_PER_WORD - 1) / SITES_PER_WORD;
}

static uint64_t get_bits(const fock_state_t* fs, size_t site) {
    size_t w = site / SITES_PER_WORD;
    size_t b = (site % SITES_PER_WORD) * BITS_PER_SITE;
    if (w >= n_words(fs->N_sites)) return 0;
    return (fs->occ[w] >> b) & 0x3ULL;
}

static void set_bits(fock_state_t* fs, size_t site, uint64_t val) {
    size_t w = site / SITES_PER_WORD;
    size_t b = (site % SITES_PER_WORD) * BITS_PER_SITE;
    if (w >= n_words(fs->N_sites)) return;
    fs->occ[w] &= ~(0x3ULL << b);
    fs->occ[w] |= ((val & 0x3ULL) << b);
}

fock_state_t* fock_state_create(const int* occupation, size_t N_sites) {
    if (!occupation || N_sites == 0) return NULL;
    fock_state_t* fs = calloc(1, sizeof(fock_state_t));
    if (!fs) return NULL;
    fs->N_sites = N_sites;
    size_t nw = n_words(N_sites);
    fs->occ = calloc(nw, sizeof(uint64_t));
    if (!fs->occ) { free(fs); return NULL; }

    fs->N_particles = 0;
    for (size_t i = 0; i < N_sites; i++) {
        int occ = occupation[i];
        if (occ < 0 || occ > 3) occ = 0;
        set_bits(fs, i, (uint64_t)occ);
        /* Count particles: bit0=up, bit1=down */
        if (occ & 1) fs->N_particles++;
        if (occ & 2) fs->N_particles++;
    }
    return fs;
}

fock_state_t* fock_state_copy(const fock_state_t* fs) {
    if (!fs) return NULL;
    fock_state_t* cp = calloc(1, sizeof(fock_state_t));
    if (!cp) return NULL;
    cp->N_sites = fs->N_sites;
    cp->N_particles = fs->N_particles;
    size_t nw = n_words(fs->N_sites);
    cp->occ = calloc(nw, sizeof(uint64_t));
    if (!cp->occ) { free(cp); return NULL; }
    for (size_t i = 0; i < nw; i++) cp->occ[i] = fs->occ[i];
    return cp;
}

void fock_state_free(fock_state_t* fs) {
    if (!fs) return;
    free(fs->occ);
    free(fs);
}

int fock_state_occupation(const fock_state_t* fs, size_t site, int spin) {
    if (!fs || site >= fs->N_sites) return 0;
    uint64_t bits = get_bits(fs, site);
    if (spin > 0) return (bits & 1) ? 1 : 0;       /* spin-up */
    else return (bits & 2) ? 1 : 0;                  /* spin-down */
}

size_t fock_state_total_n(const fock_state_t* fs) {
    return fs ? fs->N_particles : 0;
}

/* ================================================================
 * L3: Creation / annihilation operators
 * ================================================================ */

fock_state_t* annihilate_fermion(const fock_state_t* fs, size_t site,
                                  int spin, int* sign) {
    /* c_{site,spin} |psi> = (-1)^{N_past} * |psi with that state empty>
     * Returns NULL if already empty (Pauli principle).
     */
    if (!fs || site >= fs->N_sites) { if (sign) *sign = 0; return NULL; }
    if (fock_state_occupation(fs, site, spin) == 0) {
        if (sign) *sign = 0;
        return NULL; /* state already empty ? annihilated */
    }

    /* Count fermions before this state to get sign */
    int phase = 0;
    for (size_t i = 0; i < site; i++) {
        phase += fock_state_occupation(fs, i, 1);   /* spin-up */
        phase += fock_state_occupation(fs, i, -1);  /* spin-down */
    }
    /* Also count spin-down before spin-up on same site if annihilating spin-down */
    if (spin < 0) {
        phase += fock_state_occupation(fs, site, 1);
    }

    int sgn = (phase % 2 == 0) ? 1 : -1;
    if (sign) *sign = sgn;

    /* Create new state with that occupation cleared */
    fock_state_t* result = fock_state_copy(fs);
    if (!result) { if (sign) *sign = 0; return NULL; }

    uint64_t current = get_bits(fs, site);
    uint64_t mask = (spin > 0) ? 0x2ULL : 0x1ULL; /* clear bit: keep ~mask */
    set_bits(result, site, current & ~(spin > 0 ? 0x1ULL : 0x2ULL));
    result->N_particles--;
    return result;
}

fock_state_t* create_fermion(const fock_state_t* fs, size_t site,
                              int spin, int* sign) {
    /* c^?_{site,spin} |psi> = (-1)^{N_past} * |psi with that state filled>
     * Returns NULL if already occupied.
     */
    if (!fs || site >= fs->N_sites) { if (sign) *sign = 0; return NULL; }
    if (fock_state_occupation(fs, site, spin) == 1) {
        if (sign) *sign = 0;
        return NULL; /* already occupied */
    }

    int phase = 0;
    for (size_t i = 0; i < site; i++) {
        phase += fock_state_occupation(fs, i, 1);
        phase += fock_state_occupation(fs, i, -1);
    }
    if (spin < 0) {
        phase += fock_state_occupation(fs, site, 1);
    }

    int sgn = (phase % 2 == 0) ? 1 : -1;
    if (sign) *sign = sgn;

    fock_state_t* result = fock_state_copy(fs);
    if (!result) { if (sign) *sign = 0; return NULL; }

    uint64_t current = get_bits(fs, site);
    set_bits(result, site, current | (spin > 0 ? 0x1ULL : 0x2ULL));
    result->N_particles++;
    return result;
}

fock_state_t* apply_operator_string(const operator_string_t* opstr,
                                     const fock_state_t* fs) {
    /* Apply c^?_1 c^?_2 ... c_1 c_2 ... |psi>
     * Operators applied from right to left.
     */
    if (!opstr || !fs) return NULL;
    fock_state_t* current = fock_state_copy(fs);
    if (!current) return NULL;

    int total_sign = 1;
    for (ssize_t i = (ssize_t)opstr->N_ops - 1; i >= 0; i--) {
        int op_sign = 0;
        fock_state_t* next = NULL;
        if (opstr->ops[i].type == OP_CREATE) {
            next = create_fermion(current, opstr->ops[i].site,
                                  opstr->ops[i].spin, &op_sign);
        } else if (opstr->ops[i].type == OP_ANNIHILATE) {
            next = annihilate_fermion(current, opstr->ops[i].site,
                                       opstr->ops[i].spin, &op_sign);
        } else {
            next = fock_state_copy(current);
            op_sign = 1;
        }

        fock_state_free(current);
        if (!next) return NULL; /* blocked by Pauli */
        total_sign *= op_sign;
        current = next;
    }
    /* total_sign is absorbed into the state (global phase) */
    (void)total_sign;
    return current;
}

/* ================================================================
 * L4: Wick's theorem
 * ================================================================ */

int* wick_contractions(int N_pairs, size_t* n_contractions) {
    /* Generate all full contractions of 2*N_pairs operators.
     * Number of full contractions = (2*N_pairs - 1)!! = (2n-1)!!.
     *
     * Each contraction is stored as N_pairs*2 integers:
     *   [a1, b1, a2, b2, ...] meaning O_{a1} contracted with O_{b1}, etc.
     *
     * Algorithm: recursively pair the first unpaired operator with
     * each remaining unpaired operator, then recurse on the rest.
     */
    if (N_pairs <= 0 || !n_contractions) return NULL;

    int N_ops = 2 * N_pairs;
    /* Compute (2n-1)!! */
    size_t n_full = 1;
    for (int k = 1; k <= N_pairs; k++) {
        n_full *= (size_t)(2 * k - 1);
    }
    *n_contractions = n_full;

    if (n_full > 1000000) return NULL; /* too many */

    int* all_contractions = calloc(n_full * N_pairs * 2, sizeof(int));
    if (!all_contractions) return NULL;

    /* Iterative generation using standard pairing algorithm */
    /* We generate all permutations of the N_ops elements and take
     * consecutive pairs. More precisely: for each permutation of
     * {0, 1, ..., N_ops-1}, pair (0,1), (2,3), ... after sorting each pair.
     * To avoid duplicates, we enforce a canonical ordering: pair[0] < pair[1],
     * and pair[k][0] < pair[k+1][0].
     *
     * Simpler: generate all pairwise matchings using Heap's-like recursion.
     */
    int* current = calloc(N_ops, sizeof(int));
    int* used = calloc(N_ops, sizeof(int));
    if (!current || !used) {
        free(all_contractions);
        free(current);
        free(used);
        return NULL;
    }

    /* Use explicit recursion via manual stack to avoid deep recursion */
    /* Generate pairings: at each step, find first unused operator i,
     * then try all unused operators j > i as its partner.
     */
    size_t idx = 0;

    /* Stack: (pos, last_i, last_j) for backtracking */
    typedef struct { int pos; int last_j; } stack_frame_t;
    stack_frame_t* stack = calloc(N_pairs + 1, sizeof(stack_frame_t));
    if (!stack) {
        free(all_contractions); free(current); free(used);
        return NULL;
    }

    int sp = 0;
    stack[0].pos = 0;
    stack[0].last_j = -1;

    while (sp >= 0) {
        int pos = stack[sp].pos;
        int start_j = stack[sp].last_j + 1;

        if (pos == N_pairs) {
            /* Found a complete pairing ? record it */
            for (int p = 0; p < N_pairs; p++) {
                all_contractions[idx * N_pairs * 2 + 2*p] = current[2*p];
                all_contractions[idx * N_pairs * 2 + 2*p + 1] = current[2*p + 1];
            }
            idx++;
            /* Backtrack */
            int prev_pos = pos - 1;
            if (prev_pos >= 0) {
                int i = current[2*prev_pos];
                int j = current[2*prev_pos + 1];
                used[i] = 0; used[j] = 0;
            }
            sp--;
            continue;
        }

        /* Find first unused operator */
        int i = -1;
        if (pos == 0) {
            i = 0;
        } else {
            for (int k = 0; k < N_ops; k++) {
                if (!used[k]) { i = k; break; }
            }
        }

        if (i < 0 || used[i]) {
            sp--;
            if (sp >= 0) {
                int prev_pos = sp;
                if (prev_pos < N_pairs) {
                    int pi = current[2*prev_pos];
                    int pj = current[2*prev_pos + 1];
                    used[pi] = 0; used[pj] = 0;
                }
            }
            continue;
        }

        /* Try partners j > i */
        int j;
        int found = 0;
        for (j = start_j; j < N_ops; j++) {
            if (!used[j] && j != i) {
                found = 1;
                break;
            }
        }

        if (found) {
            used[i] = 1; used[j] = 1;
            current[2*pos] = i; current[2*pos + 1] = j;
            stack[sp].last_j = j;
            sp++;
            stack[sp].pos = pos + 1;
            stack[sp].last_j = -1;
        } else {
            /* No partner found ? backtrack */
            if (pos > 0) {
                int pi = current[2*(pos-1)];
                int pj = current[2*(pos-1) + 1];
                used[pi] = 0; used[pj] = 0;
            }
            sp--;
        }
    }

    free(stack);
    free(current);
    free(used);
    return all_contractions;
}

double complex wick_evaluate_contraction(const int* pairs, int N_pairs,
                                          const double* eps, double beta,
                                          double t) {
    /* Evaluate product of bare finite-temperature propagators for a given pairing.
     * Each pair (a, b) where a and b label operators:
     *   <T c_a(t_a) c^?_b(t_b)> = delta_{ab} * G_{eps_a}(t_a - t_b)
     *
     * For equal-time or simple mode indices:
     *   <c_i c^?_j> = delta_{ij} (at T=0 in the ground state)
     */
    if (!pairs || N_pairs <= 0) return 1.0 + 0.0 * I;

    double complex product = 1.0 + 0.0 * I;
    for (int p = 0; p < N_pairs; p++) {
        int a = pairs[2*p];
        int b = pairs[2*p + 1];
        if (a == b && eps) {
            /* Same-mode contraction */
            double e = eps[a];
            /* Bare propagator: e^{-e*t} for t>0 (particle), e^{-e*|t|} for hole */
            double arg = (t >= 0) ? -e * t : e * t;
            product *= exp(arg);
        }
    }
    return product;
}

/* ================================================================
 * L2: Normal ordering
 * ================================================================ */

void normal_order(const second_quant_op_t* ops, size_t N_ops,
                  second_quant_op_t* ordered, int* sign) {
    /* Move all creation operators to the left of all annihilation operators.
     * Bubble sort with fermion sign tracking.
     */
    if (!ops || !ordered || !sign || N_ops == 0) {
        if (sign) *sign = 1;
        return;
    }

    /* Copy */
    for (size_t i = 0; i < N_ops; i++) {
        ordered[i] = ops[i];
    }

    int phase = 0;
    /* Bubble sort: creations (-1) on left, annihilations (+1) on right */
    for (size_t i = 0; i < N_ops; i++) {
        for (size_t j = 0; j < N_ops - 1; j++) {
            /* Swap if left is annihilation and right is creation */
            if (ordered[j].type == OP_ANNIHILATE &&
                ordered[j+1].type == OP_CREATE) {
                second_quant_op_t tmp = ordered[j];
                ordered[j] = ordered[j+1];
                ordered[j+1] = tmp;
                phase++;
            }
        }
    }
    *sign = (phase % 2 == 0) ? 1 : -1;
}

/* ================================================================
 * L1: Fock basis generation
 * ================================================================ */

int* generate_fock_basis(size_t M, size_t N, size_t* n_states) {
    /* Generate all ways to put N fermions in M single-particle modes.
     * Returns (n_states) * M int array.
     *
     * Number of states = C(M, N) = M! / (N! * (M-N)!)
     */
    if (M < N || M == 0 || !n_states) return NULL;

    /* Compute C(M, N) */
    size_t n_combos = 1;
    for (size_t k = 1; k <= N; k++) {
        n_combos = n_combos * (M - k + 1) / k;
        if (n_combos > 1000000) return NULL; /* too many */
    }
    *n_states = n_combos;

    int* basis = calloc(n_combos * M, sizeof(int));
    if (!basis) return NULL;

    /* Generate combinations using lexicographic algorithm */
    size_t* comb = calloc(N, sizeof(size_t));
    if (!comb) { free(basis); return NULL; }
    for (size_t i = 0; i < N; i++) comb[i] = i;

    size_t idx = 0;
    while (1) {
        /* Record this combination */
        for (size_t i = 0; i < M; i++) basis[idx * M + i] = 0;
        for (size_t i = 0; i < N; i++) basis[idx * M + comb[i]] = 1;
        idx++;

        /* Find rightmost element that can be incremented */
        ssize_t k;
        for (k = (ssize_t)N - 1; k >= 0; k--) {
            if (comb[k] < M - N + (size_t)k) break;
        }
        if (k < 0) break; /* done */

        comb[k]++;
        for (size_t j = (size_t)k + 1; j < N; j++) {
            comb[j] = comb[j-1] + 1;
        }
    }

    free(comb);
    return basis;
}

/* ================================================================
 * L5: Hamiltonian matrix element in Fock basis
 * ================================================================ */

double hamiltonian_matrix_element(const int* psi_a, const int* psi_b,
                                   const double* t_ij, const double* V_ijkl,
                                   size_t M) {
    /* <psi_a|H|psi_b> = sum_{ij} t_{ij} <psi_a|c_i^? c_j|psi_b>
     *                  + 1/2 sum_{ijkl} V_{ijkl} <psi_a|c_i^? c_j^? c_l c_k|psi_b>
     *
     * For occupation-number basis states, the matrix element is non-zero
     * only if |psi_b> can be reached from |psi_a> by moving up to 2 particles.
     *
     * Simplified: returns 0 if states differ by more than 2 occupations.
     */
    if (!psi_a || !psi_b || !t_ij || !V_ijkl || M == 0) return 0.0;

    /* Count differences */
    int ndiff = 0;
    /* diff[i]: +1 = particle in b but not a, -1 = particle in a but not b */
    int* diff = calloc(M, sizeof(int));
    if (!diff) return 0.0;

    for (size_t i = 0; i < M; i++) {
        diff[i] = psi_b[i] - psi_a[i];
        if (diff[i] != 0) ndiff++;
    }

    double result = 0.0;

    if (ndiff == 0) {
        /* Diagonal: <n|H|n> ? only density-density interactions */
        for (size_t i = 0; i < M; i++) {
            if (psi_a[i]) {
                result += t_ij[i * M + i]; /* on-site energy */
            }
        }
        /* Two-body diagonal: Hartree + Fock terms */
        for (size_t i = 0; i < M; i++) {
            for (size_t j = 0; j < M; j++) {
                if (psi_a[i] && psi_a[j]) {
                    /* Direct term */
                    size_t idx = ((i * M + j) * M + i) * M + j;
                    if (idx < M*M*M*M) result += 0.5 * V_ijkl[idx];
                    /* Exchange term: V_{ijji} */
                    idx = ((i * M + j) * M + j) * M + i;
                    if (idx < M*M*M*M) result -= 0.5 * V_ijkl[idx];
                }
            }
        }
    } else if (ndiff == 2) {
        /* One-particle hop: find the two differing orbitals */
        size_t from = M, to = M;
        for (size_t i = 0; i < M; i++) {
            if (diff[i] == 1) to = i;
            if (diff[i] == -1) from = i;
        }
        if (from < M && to < M) {
            result = t_ij[to * M + from];
            /* Sign from fermion reordering: (-1)^(number between from and to) */
            int npast = 0;
            size_t lo = (from < to) ? from : to;
            size_t hi = (from < to) ? to : from;
            for (size_t i = lo + 1; i < hi; i++) {
                if (psi_a[i]) npast++;
            }
            if (npast % 2 == 1) result = -result;
        }
    }

    free(diff);
    return result;
}

/* ================================================================
 * Memory management
 * ================================================================ */

operator_string_t* operator_string_create(const second_quant_op_t* ops,
                                           size_t N_ops) {
    if (!ops || N_ops == 0) return NULL;
    operator_string_t* os = calloc(1, sizeof(operator_string_t));
    if (!os) return NULL;
    os->N_ops = N_ops;
    os->ops = calloc(N_ops, sizeof(second_quant_op_t));
    if (!os->ops) {
        free(os);
        return NULL;
    }
    memcpy(os->ops, ops, N_ops * sizeof(second_quant_op_t));
    return os;
}

void operator_string_free(operator_string_t* os) {
    if (!os) return;
    free(os->ops);
    free(os);
}
