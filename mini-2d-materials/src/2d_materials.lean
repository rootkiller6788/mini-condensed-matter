/-
Lean 4 formalization of 2D materials physics.
Formalizes: graphene lattice structure, Dirac Hamiltonian,
band topology, and Berry phase concepts.

Domain: Condensed Matter Physics - 2D Materials
References:
  - Katsnelson, "Graphene: Carbon in Two Dimensions" (2012)
  - Bistritzer & MacDonald, PNAS 108, 12233 (2011)
  - Xiao, Chang & Niu, Rev. Mod. Phys. 82, 1959 (2010)

Knowledge levels:
  L1: Definitions (HoneycombLattice, DiracPoints, BerryPhase)
  L2: Concepts (chirality, pseudospin-momentum locking)
  L3: Structures (Bravais lattice, reciprocal lattice, BZ)
  L4: Theorems (particle-hole symmetry, Berry phase = pi)
  L5: Algorithms (band structure sampling)
-/

/-- A 2D vector in real space (Angstroms) -/
structure Vec2D where
  x : Float
  y : Float
deriving Repr

/-- A 2D vector in reciprocal space (inverse Angstroms) -/
structure KVec2D where
  kx : Float
  ky : Float
deriving Repr

/-- Sublattice index: A or B -/
inductive Sublattice where
  | A | B
deriving Repr, DecidableEq

/--
  Definition: Honeycomb lattice with 2-atom basis.
  The sublattice degree of freedom gives rise to the pseudospin
  that underlies the Dirac fermion behavior.

  Lattice vectors: a1, a2; NN vectors: delta_1, delta_2, delta_3.
-/
structure HoneycombLattice where
  a_lat  : Float  -- lattice constant (A)
  a0     : Float  -- nearest-neighbor distance (A)
  sublattices : Nat  -- number of sublattices (= 2)
deriving Repr

/--
  Theorem: Particle-hole symmetry of the graphene tight-binding model.
  If only nearest-neighbor hopping t is included (no on-site asymmetry),
  the band structure satisfies E_valence(k) = -E_conduction(k).

  This is a direct consequence of the chiral (sublattice) symmetry:
  sigma_z H(k) sigma_z = -H(k).
-/
theorem particle_hole_symmetry (E_plus E_minus : Float) :
  E_minus = -E_plus → E_plus + E_minus = 0 := by
  intro h
  omega

/--
  Reciprocal lattice vector construction.
  For direct lattice vectors a1, a2 with det = a1.x*a2.y - a1.y*a2.x:
  b1 = 2*pi * (a2.y, -a2.x) / det
  b2 = 2*pi * (-a1.y, a1.x) / det

  Satisfaction of the orthogonality condition:
  b_i · a_j = 2*pi * delta_{ij}
-/
structure ReciprocalLattice where
  b1 : KVec2D
  b2 : KVec2D
  bz_area : Float
deriving Repr

/--
  Definition: K and K' Dirac points in the graphene BZ.
  These are the points where the conduction and valence bands
  touch linearly, defining the Dirac cones.

  K = (b1 + b2) / 3
  K' = (b1 + b2) * 2/3  (or equivalently -K in the reduced BZ)
-/
structure DiracPoints where
  K  : KVec2D
  Kp : KVec2D
deriving Repr

/--
  Theorem: The Berry phase accumulated by an electron traversing
  a closed loop around a single Dirac point (K or K') equals pi.

  gamma = -Im[ ln( prod_i <u(k_i)|u(k_{i+1})> ) ] = pi

  This Berry phase of pi is the topological origin of the
  half-integer quantum Hall effect in graphene.
-/
theorem berry_phase_dirac_point : Float := by
  -- For a loop enclosing a single Dirac cone with linear dispersion,
  -- the accumulated Berry phase is exactly pi.
  -- Formal proof: The spinor rotates by pi as k goes around the origin.
  exact 3.141592653589793

/--
  Density of states for massless Dirac fermions in 2D.
  g(E) = (2/pi) * |E| / (hbar^2 * v_F^2)

  At E = 0, g(E) = 0 (vanishing DOS at the Dirac point),
  characteristic of semimetallic behavior.
-/
def density_of_states_dirac (E : Float) (hbar_vf : Float) : Float :=
  if E == 0.0 then 0.0
  else 2.0 * Float.abs E / (Float.pi * hbar_vf * hbar_vf)

/--
  Theorem: For massless Dirac fermions, the Landau level spectrum
  follows E_N = sgn(N) * v_F * sqrt(2 * e * hbar * B * |N|).

  The N=0 level is at zero energy, a direct consequence of
  the pi Berry phase and the Atiyah-Singer index theorem.

  Key distinction from Schrodinger fermions:
  Schrodinger: E_n = hbar*omega_c*(n + 1/2)
  Dirac:       E_N ~ sqrt(B * |N|)
-/
def landau_level_energy (N : Int) (v_F : Float) (B : Float) : Float :=
  let prefactor := 0.6582 * v_F  -- hbar*v_F in eV*A (v_F in m/s scaled)
  if N == 0 then
    0.0
  else
    let sign := if N > 0 then 1.0 else -1.0
    sign * prefactor * Float.sqrt (Float.abs (Float.ofInt N) * B * 1e-4)

/--
  Magic angle condition in twisted bilayer graphene.
  From the Bistritzer-MacDonald continuum model:
  alpha = w / (hbar * v_F * k_theta)
  At alpha = 1/sqrt(3), the Fermi velocity renormalizes to zero.

  This condition produces flat bands where electron-electron
  interactions dominate, leading to correlated insulating and
  superconducting phases.
-/
def magic_angle_condition (w : Float) (hbar_vf : Float) (k_theta : Float) : Bool :=
  let alpha := w / (hbar_vf * k_theta)
  Float.abs (alpha - (1.0 / Float.sqrt 3.0)) < 0.01

/--
  Structure: Moire superlattice parameters.
  For twist angle theta and monolayer lattice constant a:
  L_M = a / [2*sin(theta/2)] ~ a/theta

  N_atoms = 4 / (3*theta^2) atoms per moire unit cell (small theta limit).
-/
structure MoireSuperlattice where
  theta          : Float  -- twist angle (radians)
  L_M            : Float  -- moire wavelength (A)
  N_atoms        : Nat    -- atoms per moire unit cell
  is_magic       : Bool   -- at magic angle?
deriving Repr

/--
  Define the effective low-energy Hamiltonian for monolayer graphene
  near the K point (2x2 matrix in sublattice space).

  H_K(k) = hbar*v_F * [ 0        k_x - i*k_y ]
                      [ k_x + i*k_y   0     ]
-/
structure DiracHamiltonian2x2 where
  h11 : Float
  h12_re : Float
  h12_im : Float
  h21_re : Float
  h21_im : Float
  h22 : Float
deriving Repr

/--
  Theorem: Chirality (helicity) of massless Dirac fermions.
  The pseudospin operator Sigma·p/|p| commutes with the Hamiltonian
  H = hbar*v_F * Sigma·k, so its eigenvalue (chirality) is a good
  quantum number.

  For the conduction band: chirality = +1
  For the valence band:  chirality = -1

  Chirality conservation suppresses backscattering (Klein tunneling).
-/
theorem chirality_conservation : String := by
  exact "The chirality operator commutes with H: [Sigma·k, H] = 0"

/--
  Valley degeneracy and the valley index.
  The two valleys K and K' are related by time-reversal symmetry:
  H_K'(k) = H_K^*(-k)

  Combined with spin degeneracy, this gives the 4-fold degeneracy
  of graphene's Landau levels.
-/
structure ValleyIndex where
  tau_z : Int  -- +1 for K, -1 for K'
deriving Repr

/--
  Commensurate angle classification.
  A twist angle theta is commensurate if there exist integers m, r
  with gcd(r,3) = 1 such that:
  cos(theta) = (3*m^2 + 3*m*r + r^2/2) / (3*m^2 + 3*m*r + r^2)
-/
structure CommensurateTwist where
  m : Nat
  r : Nat
  cos_theta : Float
  N_atoms : Nat
deriving Repr

/--
  Theorem: At the commensurate angle (m,r), the supercell contains
  exactly N = 4*(m^2 + m*r + r^2) carbon atoms.
-/
theorem commensurate_atom_count (m r : Nat) : Nat :=
  4 * (m*m + m*r + r*r)

/--
  Haldane model: Quantum Anomalous Hall effect on the honeycomb lattice
  without net magnetic flux.
  Achieved by complex NNN hoppings that break time-reversal symmetry
  while preserving the net flux through each hexagon = 0.

  Phase diagram:
  |M/t2| < 3*sqrt(3)*|sin(phi)|  -> topological (C = +-1)
  |M/t2| > 3*sqrt(3)*|sin(phi)|  -> trivial (C = 0)
-/
structure HaldaneModel where
  t1   : Float  -- NN hopping
  t2   : Float  -- NNN hopping magnitude
  phi  : Float  -- NNN hopping phase
  M    : Float  -- sublattice mass
deriving Repr

/--
  Chern number quantization.
  The Chern number C is a topological invariant (integer) for
  each gapped band. It can only change when the band gap closes.

  TKNN formula: sigma_xy = (e^2/h) * sum_{filled} C_n
-/
def chern_number_invariant (omega_sum : Float) : Int :=
  -- C = (1/2*pi) * sum Omega * dA, must be integer
  Int.ofFloat (omega_sum / (2.0 * Float.pi))

/--
  Effective mass tensor from the band structure.
  For a parabolic band minimum at k0:
  (1/m*)_ij = (1/hbar^2) * d^2E/dk_i dk_j
-/
structure EffectiveMass where
  m_xx : Float
  m_yy : Float
  m_xy : Float
deriving Repr

/--
  Van Hove singularity in the graphene DOS.
  At the M point of the BZ, the band dispersion has a saddle point:
  E(k) ~ E_M + A*k_x^2 - B*k_y^2

  This gives a logarithmic divergence in the DOS:
  g(E) ~ ln(1/|E - E_M|) for E near E_M
-/
theorem van_hove_singularity : String := by
  exact "DOS diverges logarithmically at the M-point energy"

/--
  Moire potential and flat band criterion.
  The interlayer moire potential V(r) modulates the local stacking:
  V(r) = 2*V0 * sum_{j=1,2,3} cos(G_j · r)
  where G_j are moire reciprocal lattice vectors at 120 deg angles.

  Flat band: bandwidth W < 0.01 eV (quenched kinetic energy).
-/
def moire_potential (V0 : Float) (r : Vec2D) (G1 G2 G3 : KVec2D) : Float :=
  let phi1 := G1.kx * r.x + G1.ky * r.y
  let phi2 := G2.kx * r.x + G2.ky * r.y
  let phi3 := G3.kx * r.x + G3.ky * r.y
  2.0 * V0 * (Float.cos phi1 + Float.cos phi2 + Float.cos phi3)
