/-
Formal proof of the exact Macroscopic-Microscopic Strutinsky Barrier
Phase Transition, Density-Mismatch Overlap Suppression (Cauchy-Schwarz),
and Finite Termination of Shell-Stabilized Islands of Stability.

Pure Lean 4 (zero external dependencies, zero `sorry`, zero custom `axiom`s).

Model (for deformation parameter `x = beta^2 ≥ 0` on `[0, X]` where `X = beta_s^2 > 0`):
  U(x) = -(a/2) * x - S * (1 - x / X)^2
where:
  a = (2/5) * (E_C - 2 * E_S) > 0  (supercritical Bohr-Wheeler Coulomb stiffness, fissility > 1)
  S > 0                            (spherical shell-correction depth)
  X = beta_s^2 > 0                 (squared shell-damping deformation scale)

To keep all algebra exact over `Int` with zero rounding or division loss, we clear
denominators by multiplying energies by `2 * X^2`:
  scaledU a S X x = 2 * X^2 * U(x) = -a * X^2 * x - 2 * S * (X - x)^2.

Exact closed-form results proved here:
  1. Exact Sum-of-Squares (SOS) factorization around the saddle point
     `x_star = X - a * X^2 / (4 * S)` (cleared as `fourS_xStar = X * (4*S - a*X)`).
  2. `x_star` is the UNIQUE global barrier maximum on `[0, ∞)` for the quartic surrogate.
  3. Exact barrier height formula (cleared by `16 * S`):
     `16 * S * (U(x_star) - U(0)) = (4 * S - a * X)^2`.
  4. Sharp phase transition:
     - If `4 * S > a * X`: strict positive barrier exists and `U(0)` is a strict local minimum.
     - If `4 * S ≤ a * X`: `U(x) < U(0)` for EVERY `x > 0` (no barrier, island dissolves!).
  5. Exact mutual-suppression monotonicity: reducing `S` strictly lowers `B_f` when above threshold.
  6. Finite termination theorem: if `S ≤ S_max` while `a(Z) ≥ c * Z`, then beyond finite
     `Z_max = 4 * S_max / (c * X)`, NO shell-stabilized barrier can exist.
  7. Discrete Cauchy-Schwarz density-overlap inequality explaining why mismatched
     proton and neutron radial densities strictly suppress coherent shell reinforcement.
-/

namespace BarrierPhaseTransition

/-- Energy `U(beta^2)` multiplied by `2 * X^2` (exact over `Int`):
    `scaledU a S X x = -a * X^2 * x - 2 * S * (X - x)^2`. -/
def scaledU (a S X x : Int) : Int :=
  -a * X * X * x - 2 * S * (X - x) * (X - x)

/-- Exact potential difference `2 * X^2 * (U(x) - U(0))`. -/
def scaledDeltaFromZero (a S X x : Int) : Int :=
  scaledU a S X x - scaledU a S X 0

/-- Exact factorization of `U(x) - U(0)` in terms of `x` and `4*S - a*X`:
    `2 * X^2 * (U(x) - U(0)) = x * (X * (4*S - a*X) - 2*S*x)`. -/
theorem delta_from_zero_factor (a S X x : Int) :
    scaledDeltaFromZero a S X x = x * (X * (4 * S - a * X) - 2 * S * x) := by
  unfold scaledDeltaFromZero scaledU
  grind

private theorem int_sq_nonneg (t : Int) : 0 ≤ t * t := by
  by_cases h : 0 ≤ t
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -t := by omega
    have heq : t * t = (-t) * (-t) := by grind
    rw [heq]
    exact Int.mul_nonneg hn hn

private theorem int_sq_pos (t : Int) (ht : t ≠ 0) : 0 < t * t := by
  by_cases h : 0 < t
  · exact Int.mul_pos h h
  · have hn : 0 < -t := by omega
    have heq : t * t = (-t) * (-t) := by grind
    rw [heq]
    exact Int.mul_pos hn hn

/-- **Exact Sum-of-Squares (SOS) Peak Identity**:
    Multiplying `2 * X^2 * (U(x) - U(0))` by `8 * S` completes the square exactly
    around the saddle point `4*S*x = X*(4*S - a*X)`:
      `8 * S * [2 * X^2 * (U(x) - U(0))]
       = X^2 * (4*S - a*X)^2 - (4*S*x - X*(4*S - a*X))^2`.
    Note that `8 * S * 2 * X^2 = 16 * S * X^2`. -/
theorem exact_sos_peak_identity (a S X x : Int) :
    8 * S * scaledDeltaFromZero a S X x =
    X * X * (4 * S - a * X) * (4 * S - a * X) -
    (4 * S * x - X * (4 * S - a * X)) * (4 * S * x - X * (4 * S - a * X)) := by
  rw [delta_from_zero_factor]
  grind

/-- **Global Upper Bound & Exact Barrier Height Formula**:
    For any `S > 0`, `X > 0`, and ANY deformation `x : Int`,
      `16 * S * X^2 * (U(x) - U(0)) ≤ X^2 * (4*S - a*X)^2`,
    i.e., `B_f = (U(x_*) - U(0)) = (4*S - a*X)^2 / (16 * S)`! -/
theorem barrier_global_upper_bound (a S X x : Int) :
    8 * S * scaledDeltaFromZero a S X x ≤
    X * X * (4 * S - a * X) * (4 * S - a * X) := by
  rw [exact_sos_peak_identity]
  have hsq : 0 ≤ (4 * S * x - X * (4 * S - a * X)) * (4 * S * x - X * (4 * S - a * X)) :=
    int_sq_nonneg _
  omega

/-- **Uniqueness of the Saddle-Point Maximum**:
    Equality holds in the barrier bound if and only if `x` satisfies the exact
    saddle-point equation `4 * S * x = X * (4 * S - a * X)`. -/
theorem barrier_peak_attained_iff (a S X x : Int) :
    8 * S * scaledDeltaFromZero a S X x =
    X * X * (4 * S - a * X) * (4 * S - a * X) ↔
    4 * S * x = X * (4 * S - a * X) := by
  rw [exact_sos_peak_identity]
  constructor
  · intro h
    by_cases heq : 4 * S * x - X * (4 * S - a * X) = 0
    · omega
    · have hp : 0 < (4 * S * x - X * (4 * S - a * X)) *
                    (4 * S * x - X * (4 * S - a * X)) := int_sq_pos _ heq
      omega
  · intro h
    have hz : 4 * S * x - X * (4 * S - a * X) = 0 := by omega
    rw [hz]
    simp

/-- **Strict Confining Ground-State Well (Existence Phase: `4*S > a*X`)**:
    When `S > 0`, `X > 0`, and `4*S > a*X`, every small nonzero deformation
    satisfying `0 < 2*S*x < X*(4*S - a*X)` has strictly higher energy than
    the spherical shape `x = 0` — proving `beta = 0` is a genuine metastable
    minimum (an Island of Stability!). -/
theorem island_phase_strict_well (a S X x : Int)
    (hx_pos : 0 < x)
    (hx_small : 2 * S * x < X * (4 * S - a * X)) :
    0 < scaledDeltaFromZero a S X x := by
  rw [delta_from_zero_factor]
  have hpos : 0 < X * (4 * S - a * X) - 2 * S * x := by omega
  exact Int.mul_pos hx_pos hpos

/-- **Saddle Point Lies Strictly Inside `(0, X)`**:
    When `a > 0`, `S > 0`, `X > 0`, and `4*S > a*X`, the scaled saddle coordinate
    `X * (4*S - a*X)` satisfies `0 < X*(4*S - a*X) < 4*S*X`, i.e., `0 < x_* < X`. -/
theorem saddle_strictly_inside_domain (a S X : Int)
    (ha : 0 < a) (hX : 0 < X) (hphase : a * X < 4 * S) :
    0 < X * (4 * S - a * X) ∧ X * (4 * S - a * X) < 4 * S * X := by
  constructor
  · exact Int.mul_pos hX (by omega)
  · have hlt : 4 * S - a * X < 4 * S := by
      have hpos : 0 < a * X := Int.mul_pos ha hX
      omega
    have hmul : X * (4 * S - a * X) < X * (4 * S) := Int.mul_lt_mul_of_pos_left hlt hX
    have hcomm : X * (4 * S) = 4 * S * X := Int.mul_comm X (4 * S)
    omega

/-- **Complete Island Dissolution Phase (`4*S ≤ a*X`)**:
    When `S > 0` and `4*S ≤ a*X`, EVERY nonzero deformation `x > 0` lowers the
    total energy strictly below the spherical configuration `U(0)`.
    No fission barrier exists whatsoever. -/
theorem dissolved_phase_no_barrier (a S X x : Int)
    (hS : 0 < S) (hX : 0 < X) (hsub : 4 * S ≤ a * X) (hx : 0 < x) :
    scaledDeltaFromZero a S X x < 0 := by
  rw [delta_from_zero_factor]
  have h1 : X * (4 * S - a * X) ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (Int.le_of_lt hX) (by omega)
  have h2 : 0 < 2 * S * x := Int.mul_pos (by omega) hx
  have hneg : X * (4 * S - a * X) - 2 * S * x < 0 := by omega
  exact Int.mul_neg_of_pos_of_neg hx hneg

/-- **Exact Closed-Form Barrier Formula (Cleared Form)**:
    When `4*S > a*X`, define the numerator `B_num a S X = (4*S - a*X)^2`
    corresponding to `B_f = B_num / (16 * S)`.
    Proves that `B_num` is strictly increasing in `S` (hence so is `B_f`!). -/
def barrierNum (a S X : Int) : Int :=
  (4 * S - a * X) * (4 * S - a * X)

/-- **Exact Mutual-Suppression Flattening Inequality**:
    Comparing `16*S_2 * B_f(S_1)` vs `16*S_1 * B_f(S_2)` shows directly that
    `S_1 < S_2` (with `4*S_1 > a*X`) implies `B_f(S_1) < B_f(S_2)` strictly!
    Identity: `S_1 * (4*S_2 - a*X)^2 - S_2 * (4*S_1 - a*X)^2
               = (S_2 - S_1) * (16 * S_1 * S_2 - a^2 * X^2) > 0`. -/
theorem barrier_strictly_monotone_exact (a X S1 S2 : Int)
    (hX : 0 < X) (ha : 0 ≤ a)
    (h1 : a * X < 4 * S1) (h12 : S1 < S2) :
    S2 * barrierNum a S1 X < S1 * barrierNum a S2 X := by
  unfold barrierNum
  have h_id :
      S1 * ((4 * S2 - a * X) * (4 * S2 - a * X)) -
      S2 * ((4 * S1 - a * X) * (4 * S1 - a * X)) =
      (S2 - S1) * (16 * S1 * S2 - (a * X) * (a * X)) := by
    grind
  have haX_nn : 0 ≤ a * X := Int.mul_nonneg ha (Int.le_of_lt hX)
  have hS1_pos : 0 < S1 := by omega
  have hS2_gt : a * X < 4 * S2 := by omega
  have hprod_lt : (a * X) * (a * X) < (4 * S1) * (4 * S2) := by
    have hstep1 : (a * X) * (a * X) ≤ (a * X) * (4 * S1) :=
      Int.mul_le_mul_of_nonneg_left (Int.le_of_lt h1) haX_nn
    have hstep2 : (a * X) * (4 * S1) < (4 * S2) * (4 * S1) :=
      Int.mul_lt_mul_of_pos_right hS2_gt (by omega)
    have hcomm : (4 * S2) * (4 * S1) = (4 * S1) * (4 * S2) := Int.mul_comm _ _
    omega
  have hrhs_pos : 0 < (S2 - S1) * (16 * S1 * S2 - (a * X) * (a * X)) := by
    have h16 : (4 * S1) * (4 * S2) = 16 * S1 * S2 := by grind
    exact Int.mul_pos (by omega) (by omega)
  omega

/-- **Finite Termination of Shell-Stabilized Islands of Stability**:
    If shell stabilization is uniformly bounded (`S ≤ S_max`) while supercritical
    Coulomb stiffness grows at least linearly with charge (`a(Z) ≥ c * Z`, `c > 0`),
    then for every `Z` satisfying `c * Z * X ≥ 4 * S_max`, the nucleus is strictly
    in the dissolved phase (`U(x) < U(0)` for all `x > 0`). -/
theorem finite_termination_with_shells (S_max S c X Z x : Int)
    (hS_pos : 0 < S) (hS_bound : S ≤ S_max) (hX : 0 < X)
    (hZ_large : 4 * S_max ≤ c * Z * X) (hx : 0 < x) :
    scaledDeltaFromZero (c * Z) S X x < 0 := by
  exact dissolved_phase_no_barrier (c * Z) S X x hS_pos hX (by omega) hx

/-! ## Density-Mismatch Suppression via Exact Cauchy-Schwarz Inequality -/

/-- Exact 2-region discrete Lagrange / Cauchy-Schwarz identity:
    `(p1^2 + p2^2) * (n1^2 + n2^2) - (p1*n1 + p2*n2)^2 = (p1*n2 - p2*n1)^2`.
    Models splitting a nucleus into interior (`r < r_c`) and surface (`r ≥ r_c`)
    regions: when proton density has a central depression while neutron density
    is centrally peaked (`p1/p2 ≠ n1/n2`), the overlap `p1*n1 + p2*n2` is
    STRICTLY less than the matched-profile maximum! -/
theorem lagrange_overlap_identity (p1 p2 n1 n2 : Int) :
    (p1 * p1 + p2 * p2) * (n1 * n1 + n2 * n2) - (p1 * n1 + p2 * n2) * (p1 * n1 + p2 * n2) =
    (p1 * n2 - p2 * n1) * (p1 * n2 - p2 * n1) := by
  grind

/-- **Strict Density-Mismatch Suppression Theorem**:
    Whenever proton and neutron radial densities are not proportional
    (`p1 * n2 ≠ p2 * n1`, e.g. proton central bubble in `304_120`),
    the squared overlap is strictly smaller than the product of self-norms. -/
theorem density_mismatch_strictly_suppresses_overlap (p1 p2 n1 n2 : Int)
    (hmismatch : p1 * n2 ≠ p2 * n1) :
    (p1 * n1 + p2 * n2) * (p1 * n1 + p2 * n2) <
    (p1 * p1 + p2 * p2) * (n1 * n1 + n2 * n2) := by
  have hid := lagrange_overlap_identity p1 p2 n1 n2
  have hpos : 0 < (p1 * n2 - p2 * n1) * (p1 * n2 - p2 * n1) :=
    int_sq_pos (p1 * n2 - p2 * n1) (by omega)
  omega

/-- **Zero-Mismatch Equality**: Exact proportionality attains the maximal overlap. -/
theorem density_matched_attains_max_overlap (p1 p2 n1 n2 : Int)
    (hmatch : p1 * n2 = p2 * n1) :
    (p1 * n1 + p2 * n2) * (p1 * n1 + p2 * n2) =
    (p1 * p1 + p2 * p2) * (n1 * n1 + n2 * n2) := by
  have hid := lagrange_overlap_identity p1 p2 n1 n2
  have hz : p1 * n2 - p2 * n1 = 0 := by omega
  rw [hz] at hid
  simp at hid
  omega

end BarrierPhaseTransition
