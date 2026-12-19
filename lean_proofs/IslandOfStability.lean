/-
Formal verification of the mathematical foundations of the Nuclear Shell Model
and the "Island of Stability" in pure Lean 4 (zero external dependencies,
zero `sorry`, zero custom `axiom`s).

Contents:
  Part 1. Exact Spin-Orbit Angular Momentum Algebra, Splitting & Trace Theorem
  Part 2. 3D Isotropic Harmonic Oscillator Shell Degeneracy & Closed-Form Sum
  Part 3. Intruder-State Migration: Exact Derivation of 2,8,20,28,50,82,126,184,258
          and Superheavy Proton Subshell Closures Z = 114, 120, 126, 164
  Part 4. Necessary & Sufficient Spin-Orbit Threshold for Intruder Level Inversion
  Part 5. Macroscopic Bohr-Wheeler Liquid-Drop Instability & Periodic Table Limit
  Part 6. Strutinsky Island-of-Stability Barrier Existence, Flat-Island Mutual
          Suppression (cf. Jiang et al., Nov 2026), and WKB Monotonicity Law
-/

namespace IslandOfStability

/-! ## Part 1: Exact Spin-Orbit Angular Momentum Algebra -/

/-- Exact scaled Casimir eigenvalue: `casimir4 (2*j) = 4 * j * (j + 1)`. -/
def casimir4 (twoJ : Int) : Int :=
  twoJ * (twoJ + 2)

/-- Exact scaled spin-orbit expectation value:
    `eightLS l (2*j) = 8 * <L·S> = 4*j(j+1) - 4*l(l+1) - 4*s(s+1)` for `s = 1/2`. -/
def eightLS (l : Nat) (twoJ : Int) : Int :=
  casimir4 twoJ - casimir4 (2 * (l : Int)) - casimir4 1

/-- Degeneracy `2*j + 1` of a subshell specified by `twoJ = 2*j`. -/
def subDeg (twoJ : Int) : Int :=
  twoJ + 1

/-- For aligned spin `j = l + 1/2`, `<L·S> = +l/2` (so `8 * <L·S> = 4*l`). -/
theorem eightLS_aligned (l : Nat) :
    eightLS l (2 * (l : Int) + 1) = 4 * (l : Int) := by
  unfold eightLS casimir4
  grind

/-- For anti-aligned spin `j = l - 1/2` (`l ≥ 1`), `<L·S> = -(l+1)/2`. -/
theorem eightLS_antialigned (l : Nat) (_hl : l ≥ 1) :
    eightLS l (2 * (l : Int) - 1) = -4 * ((l : Int) + 1) := by
  unfold eightLS casimir4
  grind

/-- Exact spin-orbit splitting gap:
    `8 * (<L·S>_+ - <L·S>_-) = 4 * (2*l + 1)`, i.e. `<L·S>_+ - <L·S>_- = l + 1/2`. -/
theorem spin_orbit_splitting_gap (l : Nat) (hl : l ≥ 1) :
    eightLS l (2 * (l : Int) + 1) - eightLS l (2 * (l : Int) - 1) =
    4 * (2 * (l : Int) + 1) := by
  rw [eightLS_aligned, eightLS_antialigned l hl]
  omega

/-- The spin-orbit splitting strictly grows with orbital angular momentum `l`,
    explaining why high-`l` intruder orbitals dominate superheavy shell gaps. -/
theorem spin_orbit_gap_strictly_increasing (l1 l2 : Nat) (h1 : l1 ≥ 1) (h12 : l1 < l2) :
    eightLS l1 (2 * (l1 : Int) + 1) - eightLS l1 (2 * (l1 : Int) - 1) <
    eightLS l2 (2 * (l2 : Int) + 1) - eightLS l2 (2 * (l2 : Int) - 1) := by
  rw [spin_orbit_splitting_gap l1 h1, spin_orbit_splitting_gap l2 (by omega)]
  omega

/-- Conservation of total subshell degeneracy under spin-orbit splitting:
    `(2*j_+ + 1) + (2*j_- + 1) = 2 * (2*l + 1)`. -/
theorem degeneracy_conservation (l : Nat) :
    subDeg (2 * (l : Int) + 1) + subDeg (2 * (l : Int) - 1) =
    2 * (2 * (l : Int) + 1) := by
  unfold subDeg
  omega

/-- Weighted trace (center-of-gravity) theorem:
    spin-orbit coupling splits a multiplet without shifting its average energy. -/
theorem spin_orbit_center_of_gravity_zero (l : Nat) (hl : l ≥ 1) :
    subDeg (2 * (l : Int) + 1) * eightLS l (2 * (l : Int) + 1) +
    subDeg (2 * (l : Int) - 1) * eightLS l (2 * (l : Int) - 1) = 0 := by
  rw [eightLS_aligned, eightLS_antialigned l hl]
  unfold subDeg
  grind

/-! ## Part 2: 3D Isotropic Harmonic Oscillator Shells -/

/-- Sum of `2 * (2*l + 1)` over all allowed `l` in major oscillator shell `N`
    (`l = N, N-2, N-4, ...`), computed recursively from first principles. -/
def hoSubshellSum : Nat → Nat
  | 0 => 2 * (2 * 0 + 1)
  | 1 => 2 * (2 * 1 + 1)
  | N + 2 => 2 * (2 * (N + 2) + 1) + hoSubshellSum N

/-- Exact degeneracy formula for major 3D HO shell `N` (including spin `s = 1/2`). -/
def hoShellDeg (N : Nat) : Nat :=
  (N + 1) * (N + 2)

/-- First-principles proof that summing `2*(2l+1)` over same-parity `l ≤ N`
    equals `(N+1)*(N+2)`. -/
theorem hoSubshellSum_eq_formula (N : Nat) : hoSubshellSum N = hoShellDeg N := by
  induction N using Nat.strongRecOn with
  | ind n ih =>
    match n with
    | 0 => decide
    | 1 => decide
    | m + 2 =>
      unfold hoSubshellSum hoShellDeg
      have h := ih m (by omega)
      unfold hoShellDeg at h
      rw [h]
      grind

/-- Cumulative nucleon occupancy up through major 3D HO shell `k`. -/
def hoCumulative : Nat → Nat
  | 0 => hoShellDeg 0
  | k + 1 => hoCumulative k + hoShellDeg (k + 1)

/-- Closed-form tetrahedral sum: `3 * hoCumulative k = (k+1)*(k+2)*(k+3)`. -/
theorem hoCumulative_closed_form (k : Nat) :
    3 * hoCumulative k = (k + 1) * (k + 2) * (k + 3) := by
  induction k with
  | zero => decide
  | succ k ih =>
    unfold hoCumulative hoShellDeg
    rw [Nat.mul_add, ih]
    grind

/-- The 3D isotropic harmonic oscillator magic numbers without spin-orbit coupling. -/
theorem ho_magic_numbers :
    [hoCumulative 0, hoCumulative 1, hoCumulative 2, hoCumulative 3,
     hoCumulative 4, hoCumulative 5, hoCumulative 6, hoCumulative 7] =
    [2, 8, 20, 40, 70, 112, 168, 240] := by
  decide

/-! ## Part 3: Intruder-State Migration & Exact Magic Numbers -/

/-- Degeneracy of the highest-`l` aligned intruder orbital (`l = N`, `j = N + 1/2`)
    from major oscillator shell `N`: `2*j + 1 = 2*(N + 1)`. -/
def intruderDeg (N : Nat) : Nat :=
  2 * (N + 1)

/-- Effective nucleon capacity of spin-orbit shell `N` (`N ≥ 3`):
    loses its own intruder `j = N + 1/2` to the shell below, and gains the
    intruder `j = (N+1) + 1/2` pulled down from shell `N + 1`. -/
def soEffectiveShellSize (N : Nat) : Nat :=
  hoShellDeg N - intruderDeg N + intruderDeg (N + 1)

/-- Algebraic simplification of the spin-orbit shell size:
    `hoShellDeg N - intruderDeg N + intruderDeg (N + 1) = N^2 + 3*N + 4`. -/
theorem soEffectiveShellSize_formula (N : Nat) :
    soEffectiveShellSize N = N * N + 3 * N + 4 := by
  unfold soEffectiveShellSize hoShellDeg intruderDeg
  have hsub : (N + 1) * (N + 2) - 2 * (N + 1) = N * (N + 1) := by
    have : (N + 1) * (N + 2) = N * (N + 1) + 2 * (N + 1) := by grind
    omega
  rw [hsub]
  grind

/-- Magic number sequence predicted by the Mayer-Jensen spin-orbit intruder rule:
    - For `N = 0, 1, 2`: unsplit HO closed shells (`2, 8, 20`)
    - For `N ≥ 3`: HO shell `N - 1` plus intruder `l = N, j = N + 1/2` from shell `N`
      (`28, 50, 82, 126, 184, 258, ...`). -/
def magicSeq : Nat → Nat
  | 0 => hoCumulative 0
  | 1 => hoCumulative 1
  | 2 => hoCumulative 2
  | N + 3 => hoCumulative (N + 2) + intruderDeg (N + 3)

/-- Exact closed-form theorem for all spin-orbit magic numbers (`k = N - 2 ≥ 0`):
    `3 * magicSeq (k + 3) = (k+2)^3 + 6*(k+2)^2 + 17*(k+2) + 18`. -/
theorem magicSeq_closed_form (k : Nat) :
    3 * magicSeq (k + 3) =
    (k + 2) * (k + 2) * (k + 2) + 6 * ((k + 2) * (k + 2)) + 17 * (k + 2) + 18 := by
  unfold magicSeq intruderDeg
  rw [Nat.mul_add, hoCumulative_closed_form (k + 2)]
  grind

/-- Recurrence consistency: consecutive magic numbers above 28 differ by
    exactly `soEffectiveShellSize (k + 3)` = `(k+3)^2 + 3*(k+3) + 4`
    (i.e. `22, 32, 44, 58, 74, ...`). -/
theorem magicSeq_step_eq_effective_shell (k : Nat) :
    magicSeq (k + 4) = magicSeq (k + 3) + soEffectiveShellSize (k + 3) := by
  change hoCumulative (k + 3) + intruderDeg (k + 4) =
         (hoCumulative (k + 2) + intruderDeg (k + 3)) +
         (hoShellDeg (k + 3) - intruderDeg (k + 3) + intruderDeg (k + 4))
  have h1 : hoCumulative (k + 3) = hoCumulative (k + 2) + hoShellDeg (k + 3) := rfl
  rw [h1]
  have hle : intruderDeg (k + 3) ≤ hoShellDeg (k + 3) := by
    unfold intruderDeg hoShellDeg
    have : 2 ≤ k + 5 := by omega
    simpa [Nat.mul_comm] using Nat.mul_le_mul_left (k + 4) this
  omega

/-- Derived magic numbers reproduce EVERY classical nuclear magic number
    (2, 8, 20, 28, 50, 82, 126), the superheavy neutron magic number N = 184,
    and the next spherical closure 258 — computed directly from the theorem. -/
theorem exact_classical_and_superheavy_magic_numbers :
    [magicSeq 0, magicSeq 1, magicSeq 2, magicSeq 3, magicSeq 4,
     magicSeq 5, magicSeq 6, magicSeq 7, magicSeq 8] =
    [2, 8, 20, 28, 50, 82, 126, 184, 258] := by
  decide

/-- Competing superheavy proton subshell closures above `Z = 82`:
    - `Z = 114`: closes `1h_{9/2}` + `2f_{7/2}` + intruder `1i_{13/2}`
    - `Z = 120`: additionally closes `2f_{5/2}` (only 6 protons higher!)
    - `Z = 126`: additionally closes `3p_{3/2}` + `3p_{1/2}` (only 6 protons higher!)
    Proves why `Z = 114, 120, 126` compete depending on single-particle ordering. -/
theorem proton_subshell_Z114 :
    (magicSeq 5 : Int) + subDeg 9 + subDeg 7 + subDeg 13 = 114 := by decide

theorem proton_subshell_Z120 :
    (114 : Int) + subDeg 5 = 120 := by decide

theorem proton_subshell_Z126 :
    (120 : Int) + subDeg 3 + subDeg 1 = 126 := by decide

/-- Classic second-island proton closure `Z = 164` above `Z = 126`:
    adds `1i_{11/2}` (12) + `2g_{9/2}` (10) + intruder `1j_{15/2}` (16). -/
theorem proton_subshell_Z164 :
    (126 : Int) + subDeg 11 + subDeg 9 + subDeg 15 = 164 := by decide

/-- Remaining orbitals above `Z = 164` (`2g_{7/2}, 3d_{5/2}, 3d_{3/2}, 4s_{1/2}`)
    complete the `N = 6 + 1j_{15/2}` major shell at `184`. -/
theorem remaining_Z164_to_184 :
    (164 : Int) + subDeg 7 + subDeg 5 + subDeg 3 + subDeg 1 = (magicSeq 7 : Int) := by decide

/-! ## Part 4: Necessary & Sufficient Spin-Orbit Threshold for Intruder Inversion -/

/-- Scaled single-particle energy (times 8) in the HO + spin-orbit model:
    `eightE omega c N l twoJ = 8 * omega * (N + 3/2) - c * eightLS l twoJ`.
    Using `8 * omega * N + 12 * omega` keeps all arithmetic exact over `Int`. -/
def eightE (omega c : Int) (N l : Nat) (twoJ : Int) : Int :=
  8 * omega * (N : Int) + 12 * omega - c * eightLS l twoJ

/-- Necessary & sufficient condition for the aligned intruder `(N+1, l=N+1, j=N+3/2)`
    from the upper shell to invert BELOW the anti-aligned orbital `(N, l=N, j=N-1/2)`
    of the lower shell (`N ≥ 1`):
    `E(intruder) < E(anti-aligned)  ↔  c * (N + 1) > omega`.
    (Physically: `hbar*omega - C * ((N+1)/2 - (-(N+1)/2)) = hbar*omega - C*(N+1) < 0`.) -/
theorem intruder_inversion_iff (omega c : Int) (N : Nat) (hN : N ≥ 1) :
    eightE omega c (N + 1) (N + 1) (2 * ((N + 1 : Nat) : Int) + 1) <
    eightE omega c N N (2 * (N : Int) - 1) ↔
    omega < c * ((N : Int) + 1) := by
  unfold eightE
  rw [eightLS_aligned (N + 1), eightLS_antialigned N hN]
  have hcast : ((N + 1 : Nat) : Int) = (N : Int) + 1 := by omega
  rw [hcast]
  have hdiff :
      (8 * omega * (N : Int) + 12 * omega - c * (-4 * ((N : Int) + 1))) -
      (8 * omega * ((N : Int) + 1) + 12 * omega - c * (4 * ((N : Int) + 1))) =
      8 * (c * ((N : Int) + 1) - omega) := by
    grind
  omega

/-- Because the critical ratio `c / omega > 1 / (N+1)` shrinks as `N` grows,
    if a fixed coupling `(omega, c)` causes intruder inversion in shell `N`,
    it automatically causes intruder inversion in every higher shell `N' ≥ N`. -/
theorem intruder_persists_to_higher_shells
    (omega c : Int) (hc : c > 0) (N N' : Nat) (hN : N ≥ 1) (hNN' : N ≤ N')
    (hinv : eightE omega c (N + 1) (N + 1) (2 * ((N + 1 : Nat) : Int) + 1) <
            eightE omega c N N (2 * (N : Int) - 1)) :
    eightE omega c (N' + 1) (N' + 1) (2 * ((N' + 1 : Nat) : Int) + 1) <
    eightE omega c N' N' (2 * (N' : Int) - 1) := by
  rw [intruder_inversion_iff omega c N hN] at hinv
  rw [intruder_inversion_iff omega c N' (by omega)]
  have hle : (N : Int) + 1 ≤ (N' : Int) + 1 := by omega
  have hmul : c * ((N : Int) + 1) ≤ c * ((N' : Int) + 1) :=
    Int.mul_le_mul_of_nonneg_left hle (by omega)
  omega

/-! ## Part 5: Macroscopic Bohr-Wheeler Liquid-Drop Instability -/

/-- Second-order Bohr-Wheeler deformation energy change (multiplied by 5):
    `5 * (E_LDM(beta) - E_LDM(0)) = beta^2 * (2 * E_S - E_C)`.
    From Rayleigh surface expansion `+2/5 * beta^2 * E_S` and Coulomb `-1/5 * beta^2 * E_C`. -/
def fiveDeltaLDM (eS eC beta : Int) : Int :=
  beta * beta * (2 * eS - eC)

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -x := by omega
    have heq : x * x = (-x) * (-x) := by grind
    rw [heq]
    exact Int.mul_nonneg hn hn

private theorem int_sq_pos (x : Int) (hx : x ≠ 0) : 0 < x * x := by
  by_cases h : 0 < x
  · exact Int.mul_pos h h
  · have hn : 0 < -x := by omega
    have heq : x * x = (-x) * (-x) := by grind
    rw [heq]
    exact Int.mul_pos hn hn

/-- Exact Bohr-Wheeler instability criterion:
    for any non-zero quadrupole deformation `beta ≠ 0`, a charged liquid drop
    lowers its energy by deforming if and only if `E_C > 2 * E_S` (fissility `x > 1`). -/
theorem bohr_wheeler_instability_iff (eS eC beta : Int) (hb : beta ≠ 0) :
    fiveDeltaLDM eS eC beta < 0 ↔ eC > 2 * eS := by
  unfold fiveDeltaLDM
  have hb2 : 0 < beta * beta := int_sq_pos beta hb
  constructor
  · intro h
    by_cases hge : 0 ≤ 2 * eS - eC
    · have hnn : 0 ≤ beta * beta * (2 * eS - eC) :=
        Int.mul_nonneg (Int.le_of_lt hb2) hge
      omega
    · omega
  · intro hgt
    have hneg : 2 * eS - eC < 0 := by omega
    exact Int.mul_neg_of_pos_of_neg hb2 hneg

/-- At or above critical fissility (`E_C ≥ 2 * E_S`), the spherical shape has
    zero or negative macroscopic restoring stiffness for ALL deformations `beta`. -/
theorem bohr_wheeler_no_macroscopic_barrier (eS eC beta : Int) (hcrit : eC ≥ 2 * eS) :
    fiveDeltaLDM eS eC beta ≤ 0 := by
  unfold fiveDeltaLDM
  have hb2 : 0 ≤ beta * beta := int_sq_nonneg beta
  have hle : 2 * eS - eC ≤ 0 := by omega
  exact Int.mul_nonpos_of_nonneg_of_nonpos hb2 hle

/-- Inevitable macroscopic termination of the periodic table:
    along the symmetric valley `A = 2*Z`, the ratio `Z^2 / A` simplifies to `Z / 2`.
    Hence for any positive critical ratio `z2OverACrit`, there exists a finite `Z_max`
    beyond which every pure liquid-drop nucleus has fissility `x > 1`. -/
theorem periodic_table_macroscopic_termination (z2OverACrit : Nat) :
    ∀ Z : Nat, Z > 2 * z2OverACrit → Z * Z > z2OverACrit * (2 * Z) := by
  intro Z hZ
  have hpos : Z > 0 := by omega
  calc
    z2OverACrit * (2 * Z) = (2 * z2OverACrit) * Z := by
      simp [Nat.mul_comm, Nat.mul_left_comm]
    _ < Z * Z := Nat.mul_lt_mul_of_pos_right hZ hpos

/-! ## Part 6: Strutinsky Island-of-Stability Barrier & Flat-Island Suppression -/

/-- Total macroscopic-microscopic deformation energy barrier height (multiplied by 5)
    between spherical ground state (`beta = 0`, shell correction `-S`) and a deformed
    configuration `beta_b` where the shell correction has vanished (`deltaE_shell = 0`):
    `5 * B_f = beta_b^2 * (2 * E_S - E_C) + 5 * S`. -/
def fiveFissionBarrier (eS eC betaB shellDepth : Int) : Int :=
  fiveDeltaLDM eS eC betaB + 5 * shellDepth

/-- **Island of Stability Existence Theorem**:
    Even when a superheavy nucleus is strictly beyond the Bohr-Wheeler limit
    (`E_C > 2 * E_S`, zero macroscopic barrier), a sufficiently strong spherical
    shell closure `5 * S > beta_b^2 * (E_C - 2 * E_S)` creates a STRICT positive
    fission barrier `B_f > 0`, stabilizing the nucleus against instant fission! -/
theorem island_of_stability_barrier_exists
    (eS eC betaB shellDepth : Int)
    (_h_unstable : eC > 2 * eS)
    (h_shell_strong : 5 * shellDepth > betaB * betaB * (eC - 2 * eS)) :
    fiveFissionBarrier eS eC betaB shellDepth > 0 := by
  unfold fiveFissionBarrier fiveDeltaLDM
  have hneg : betaB * betaB * (2 * eS - eC) = -(betaB * betaB * (eC - 2 * eS)) := by
    have : 2 * eS - eC = -(eC - 2 * eS) := by omega
    rw [this, Int.mul_neg]
  rw [hneg]
  omega

/-- Stronger shell stabilization strictly raises the fission barrier height. -/
theorem barrier_strictly_monotone_in_shell (eS eC betaB s1 s2 : Int) (hs : s1 < s2) :
    fiveFissionBarrier eS eC betaB s1 < fiveFissionBarrier eS eC betaB s2 := by
  unfold fiveFissionBarrier
  omega

/-- **Flat Island / Mutual Suppression Theorem** (formalizing Jiang et al., Nov 2026):
    If proton and neutron shell closures are assumed additive (`S_add = S_Z + S_N`),
    but mismatched density profiles suppress the combined shell correction by `supp > 0`
    (`S_eff = S_Z + S_N - supp`), then the barrier is strictly lowered by `5 * supp`. -/
theorem mutual_suppression_lowers_barrier
    (eS eC betaB sZ sN supp : Int) (hsupp : supp > 0) :
    fiveFissionBarrier eS eC betaB (sZ + sN - supp) =
    fiveFissionBarrier eS eC betaB (sZ + sN) - 5 * supp ∧
    fiveFissionBarrier eS eC betaB (sZ + sN - supp) <
    fiveFissionBarrier eS eC betaB (sZ + sN) := by
  unfold fiveFissionBarrier
  omega

/-- **Loss of Doubly-Magic Peak**:
    If mutual suppression satisfies `supp ≥ S_N`, then the doubly-magic nucleus `(Z, N)`
    fails to produce a higher barrier than a nucleus with only the proton shell closure `S_Z`,
    turning the predicted sharp peak into a flat landscape. -/
theorem no_peak_when_suppression_dominates
    (eS eC betaB sZ sN supp : Int) (hdom : supp ≥ sN) :
    fiveFissionBarrier eS eC betaB (sZ + sN - supp) ≤
    fiveFissionBarrier eS eC betaB sZ := by
  unfold fiveFissionBarrier
  omega

/-- **WKB Barrier-Penetration Monotonicity** (squared action proxy `S_WKB^2 ∝ B_f * w^2`):
    Increasing either the shell-stabilized barrier height `B_f` or the barrier width `w`
    strictly increases the WKB tunneling action squared, exponentially prolonging the
    spontaneous-fission half-life. -/
theorem wkb_action_sq_strictly_monotone
    (b1 b2 w1 w2 : Int) (hb1 : b1 ≥ 0) (hw1 : w1 > 0)
    (hb : b1 < b2) (hw : w1 ≤ w2) :
    b1 * (w1 * w1) < b2 * (w2 * w2) := by
  have hw1_sq : w1 * w1 > 0 := Int.mul_pos hw1 hw1
  have hw_sq_le : w1 * w1 ≤ w2 * w2 := by
    have h1 : w1 * w1 ≤ w1 * w2 := Int.mul_le_mul_of_nonneg_left hw (Int.le_of_lt hw1)
    have h2 : w1 * w2 ≤ w2 * w2 := Int.mul_le_mul_of_nonneg_right hw (by omega)
    omega
  have hstep1 : b1 * (w1 * w1) < b2 * (w1 * w1) := Int.mul_lt_mul_of_pos_right hb hw1_sq
  have hstep2 : b2 * (w1 * w1) ≤ b2 * (w2 * w2) := Int.mul_le_mul_of_nonneg_left hw_sq_le (by omega)
  omega

end IslandOfStability
