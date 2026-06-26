/**
 * @file surface_code.h
 * @brief Surface code — topological quantum error correction
 *
 * Covers: L6 Canonical Systems — surface code,
 *   L7 Applications — fault-tolerant quantum computing,
 *   L8 Advanced — topological codes, stabilizer formalism
 *
 * Reference: Kitaev, Ann. Phys. 303, 2 (2003)
 *            Fowler et al., PRA 86, 032324 (2012)
 *            Dennis et al., J. Math. Phys. 43, 4452 (2002)
 *            MIT 8.511 — Quantum Error Correction
 */

#ifndef SURFACE_CODE_H
#define SURFACE_CODE_H

#include "quantum_hardware.h"

/* ==========================================================================
 * L3 — Stabilizer Formalism (for topological codes)
 * ========================================================================== */

/**
 * @brief Pauli operator string (stabilizer generator)
 *
 * A stabilizer S is a tensor product of Pauli operators:
 * S = P_1 ⊗ P_2 ⊗ ... ⊗ P_n
 * where P_i ∈ {I, X, Y, Z}
 */
typedef struct {
    int    n_qubits;      /**< Number of qubits in the code */
    int   *pauli_ops;     /**< pauli_ops[i] ∈ {0:I, 1:X, 2:Y, 3:Z} */
    int    sign;          /**< Sign ±1 (stabilizer eigenvalue) */
} Stabilizer;

typedef struct {
    Stabilizer *generators; /**< Array of stabilizer generators */
    int         n_generators;
    int         n_qubits;
    int         n_logical;  /**< Number of encoded logical qubits */
} StabilizerGroup;

/**
 * @brief Parity check matrix (binary symplectic representation)
 *
 * Paulis ≅ (X|Z) matrix over GF(2).
 * Each row is a stabilizer generator, split into X and Z parts.
 */
typedef struct {
    int     n_qubits;
    int     n_checks;
    int    *H_x;     /**< H_x[c][q] = 1 if X on qubit q in check c */
    int    *H_z;     /**< H_z[c][q] = 1 if Z on qubit q in check c */
} ParityCheckMatrix;

/* ==========================================================================
 * L6 — Surface Code Geometry
 * ========================================================================== */

/**
 * @brief Rotated surface code of distance d
 *
 * Layout: qubits on vertices of d×d grid
 * X-stabilizers on plaquettes, Z-stabilizers on vertices (or vice versa)
 *
 * n_qubits = d² + (d−1)² (rotated)  or n_qubits = d² (unrotated)
 * n_stabilizers = (d²−1) measurements per round
 */
typedef enum {
    SURFACE_CODE_ROTATED,   /**< Rotated layout: fewer qubits */
    SURFACE_CODE_UNROTATED, /**< Standard layout */
    SURFACE_CODE_HEAVY_HEX  /**< IBM's heavy-hex layout */
} SurfaceCodeLayout;

typedef struct {
    int              d;          /**< Code distance */
    int              n_qubits;   /**< Total data + syndrome qubits */
    int              n_data;     /**< Data qubits only */
    int              n_syndrome; /**< Syndrome (ancilla) qubits */
    int              n_X_stabs;  /**< Number of X-type stabilizers */
    int              n_Z_stabs;  /**< Number of Z-type stabilizers */
    SurfaceCodeLayout layout;
    int             *data_adjacency; /**< Adjacency list for data qubits */
    int             *stab_to_data;   /**< Which data qubits each stabilizer checks */
    int             *data_to_stab;   /**< Which stabilizers touch each data qubit */
    double          p_threshold;     /**< Pauli error threshold (depolarizing) */
    double          p_X_threshold;   /**< Threshold for pure X errors */
    double          p_Z_threshold;   /**< Threshold for pure Z errors */
} SurfaceCodeGeometry;

/**
 * @brief Decoding graph node (used in minimum-weight perfect matching)
 */
typedef struct {
    int    x, y;     /**< Coordinates on lattice */
    int    t;        /**< Time coordinate (for space-time decoding) */
    int    is_boundary;
    double weight_south;
    double weight_east;
    double weight_west;
    double weight_north;
} DecodingNode;

typedef struct {
    DecodingNode *nodes;
    int           n_nodes;
    int           n_edges;
    int          *edges_from;
    int          *edges_to;
    double       *edge_weights;
    int          *matching;  /**< 1 if edge is in matching */
    double        total_weight;
} MatchingGraph;

/* ==========================================================================
 * L3 — Logical Operators
 * ========================================================================== */

/**
 * @brief Logical X and Z operators for the surface code
 *
 * Logical X = string of X operators connecting two rough boundaries
 * Logical Z = string of Z operators connecting two smooth boundaries
 */
typedef struct {
    int     *X_path;     /**< Qubit indices for logical X path */
    int      X_path_len;
    int     *Z_path;     /**< Qubit indices for logical Z path */
    int      Z_path_len;
    int     *Y_path;     /**< Combined X·Z path for logical Y */
    int      Y_path_len;
    double   X_weight;    /**< Hamming weight of shortest logical X */
    double   Z_weight;    /**< Hamming weight of shortest logical Z */
} LogicalOperators;

/* ==========================================================================
 * L6 — Error Model
 * ========================================================================== */

typedef struct {
    double p_X;       /**< Pauli-X error probability per qubit per cycle */
    double p_Y;       /**< Pauli-Y error probability */
    double p_Z;       /**< Pauli-Z error probability */
    double p_depol;   /**< Depolarizing: p_X = p_Y = p_Z = p/3 */
    double p_meas;    /**< Measurement error probability */
    double p_idle;    /**< Idle error probability per cycle */
    double p_gate1;   /**< Single-qubit gate error probability */
    double p_gate2;   /**< Two-qubit gate error probability */
    double p_reset;   /**< Reset error probability */
    double p_leakage; /**< Leakage to non-computational states */
} ErrorModel;

/* ==========================================================================
 * L6 — Syndrome Extraction
 * ========================================================================== */

typedef struct {
    int    *syndrome;     /**< Measured syndrome bits */
    int     n_checks;
    int    *defects;      /**< Flips from previous round (defects) */
    int     n_defects;
    double  detection_fraction; /**< Fraction of errors detected */
    int    *correction;   /**< Suggested correction after decoding */
} SyndromeData;

/* ==========================================================================
 * L7 — Surface Code Simulator
 * ========================================================================== */

typedef struct {
    SurfaceCodeGeometry *geom;
    ErrorModel           error_model;
    int                 *logical_state;    /**< State of logical qubit(s) */
    int                 *physical_errors;  /**< Current X,Z errors on data qubits */
    int                  n_cycles;         /**< Number of QEC cycles simulated */
    int                  logical_errors;   /**< Number of logical errors */
    SyndromeData        *history;          /**< Syndrome history for decoding */
    int                  history_len;
    double               logical_error_rate;
} SurfaceCodeSim;

/* ==========================================================================
 * API Functions
 * ========================================================================== */

/* ---------- Stabilizer Operations (L3) ---------- */
Stabilizer       stab_create(int n_qubits, const int *pauli_ops, int sign);
void             stab_free(Stabilizer *s);
int              stab_commute(const Stabilizer *a, const Stabilizer *b);
int              stab_product(Stabilizer *result, const Stabilizer *a,
                              const Stabilizer *b);
int              stab_eigenvalue(const Stabilizer *stab, const int *state);
void             stab_random(int n_qubits, int code_type, Stabilizer *out);

/* ---------- Surface Code Geometry (L6) ---------- */
SurfaceCodeGeometry sc_geom_create(int d, SurfaceCodeLayout layout);
void                sc_geom_free(SurfaceCodeGeometry *geom);
int                 sc_geom_code_rate(const SurfaceCodeGeometry *geom);
int                 sc_geom_n_qubits(const SurfaceCodeGeometry *geom);
void                sc_get_plaquette_ops(const SurfaceCodeGeometry *geom,
                                          int p, int *X_ops, int *Z_ops);
void                sc_get_star_ops(const SurfaceCodeGeometry *geom,
                                     int s, int *X_ops, int *Z_ops);

/* ---------- Logical Operators (L3) ---------- */
LogicalOperators sc_logical_ops_create(const SurfaceCodeGeometry *geom);
void             sc_logical_ops_free(LogicalOperators *lo);
int              sc_logical_ops_weight(const LogicalOperators *lo);
double           sc_logical_ops_distance(const LogicalOperators *lo);

/* ---------- Error Model (L6) ---------- */
ErrorModel err_model_depolarizing(double p_physical);
ErrorModel err_model_biased(double p_X, double p_Y, double p_Z);
ErrorModel err_model_realistic(double p_gate1, double p_gate2,
                                double p_meas, double p_idle);
void       err_model_apply(ErrorModel *em, int *qubit_errors,
                           int n_qubits, int *new_errors);

/* ---------- Syndrome Extraction (L6) ---------- */
SyndromeData synd_create(const SurfaceCodeGeometry *geom);
void         synd_free(SyndromeData *sd);
int          synd_extract(const SurfaceCodeGeometry *geom,
                          const int *errors, SyndromeData *sd);
int          synd_detect(const SyndromeData *sd);
void         synd_compare_to_prev(const SyndromeData *prev,
                                   const SyndromeData *curr,
                                   int *defects);

/* ---------- Decoding — Perfect Matching (L5) ---------- */
MatchingGraph mg_create(int n_nodes);
void          mg_free(MatchingGraph *mg);
int           mg_add_edge(MatchingGraph *mg, int u, int v, double weight);
int           mg_min_weight_perfect_matching(MatchingGraph *mg);
int          *mg_get_matched(const MatchingGraph *mg);
double        mg_total_weight(const MatchingGraph *mg);

/* ---------- Surface Code Simulation (L7) ---------- */
SurfaceCodeSim sc_sim_create(SurfaceCodeGeometry *geom,
                             const ErrorModel *error_model);
void           sc_sim_free(SurfaceCodeSim *sim);
void           sc_sim_reset(SurfaceCodeSim *sim);
int            sc_sim_cycle(SurfaceCodeSim *sim);
void           sc_sim_run(SurfaceCodeSim *sim, int n_cycles);
int            sc_sim_decode_last(SurfaceCodeSim *sim);
double         sc_sim_logical_error_rate(SurfaceCodeSim *sim,
                                          int n_trials);
void           sc_sim_threshold_scan(SurfaceCodeSim *sim,
                                     double *p_values, int n_p,
                                     int n_cycles, int n_trials,
                                     double *logical_error_rates);

/* ---------- Threshold Estimation (L6) ---------- */
double sc_threshold_depolarizing(void);
double sc_threshold_phenomenological(void);
double sc_threshold_circuit_level(void);
double sc_threshold_from_sweep(const double *p_list,
                                const double *L_list,
                                int n_distances, int n_p);
void   sc_threshold_fit(double *p_values, const double *L_rates,
                         int n_distances, int n_p,
                         double *p_th, double *nu);

/* ---------- Code Capacity Analysis (L8) ---------- */
double sc_code_capacity_Has(void);     /**< Hashing bound h(p) */
double sc_code_capacity_depolarizing(double p);
int    sc_is_below_threshold(const SurfaceCodeGeometry *geom,
                              double p_physical);
int    sc_required_distance(double p_physical, double target_LER,
                             double threshold, int d_max);

/* ---------- L8 — Concatenated Codes ---------- */
int    sc_concatenated_n_qubits(int n_concatenations, int base_d);
double sc_concatenated_threshold(int n_concatenations, double base_threshold);
double sc_concatenated_logical_error(double p_physical, int n_concatenations);

#endif /* SURFACE_CODE_H */
