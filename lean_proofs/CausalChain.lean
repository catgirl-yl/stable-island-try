/-
End-to-end compositional machine-verified proof of the causal chain:

  Stage 1: RMF density profile (mismatch + bubble-core gradient reversal)
           --> Effective shell correction S_eff
  Stage 2: Effective shell correction S_eff (+ triaxial gamma & octupole beta_3)
           --> Multidimensional deformation PES barrier B_MDC
  Stage 3: Multidimensional barrier B_MDC (+ barrier width w & pairing gap Delta)
           --> Squared WKB tunneling action S_WKB^2
  Stage 4: WKB action S_WKB^2
           --> Spontaneous-fission tunneling probability P_sf & half-life T_{1/2}

All four stages compose into a SINGLE master theorem `rmf_to_fission_tunneling_chain`.
Reuses verified theorems directly from `BarrierPhaseTransition` and `ExtendedSuperheavy`.

Pure Lean 4 (zero external dependencies, zero `sorry`, zero custom `axiom`s).
-/

import BarrierPhaseTransition
import ExtendedSuperheavy

namespace CausalChain

/-- Squared two-region proton-neutron density mismatch:
    `mismatchSq p1 p2 n1 n2 = (p1*n2 - p2*n1)^2 ≥ 0`.
    Directly equals the Cauchy-Schwarz deficit in `BarrierPhaseTransition.lagrange_overlap_identity`. -/
def mismatchSq (p1 p2 n1 n2 : Int) : Int :=
  (p1 * n2 - p2 * n1) * (p1 * n2 - p2 * n1)

/-- **Stage 1 (RMF Density Profile → Effective Shell Correction)**:
    Starting from an ideal matched-profile shell depth `sMax`, density mismatch
    and bubble-core spin-orbit gradient cancellation reduce the effective shell
    correction via `sEff = sMax - cMis * mismatchSq - cCore * coreRev`. -/
def shellFromRMFDensity (sMax cMis cCore : Int) (p1 p2 n1 n2 coreRev : Int) : Int :=
  sMax - cMis * mismatchSq p1 p2 n1 n2 - cCore * coreRev

/-- **Stage 1 Theorem (Mismatch & Core Reversal Strictly Suppress Shell Depth)**:
    Increasing density mismatch (`mismatchSq` strictly larger) and/or non-decreasing
    core gradient reversal (`coreRev2 ≥ coreRev1`) strictly lowers `S_eff`. -/
theorem stage1_density_suppresses_shell
    (sMax cMis cCore : Int)
    (p1 p2 n1 n2 p1' p2' n1' n2' coreRev coreRev' : Int)
    (hcMis : 0 < cMis) (hcCore : 0 ≤ cCore)
    (hmis : mismatchSq p1 p2 n1 n2 < mismatchSq p1' p2' n1' n2')
    (hcore : coreRev ≤ coreRev') :
    shellFromRMFDensity sMax cMis cCore p1' p2' n1' n2' coreRev' <
    shellFromRMFDensity sMax cMis cCore p1 p2 n1 n2 coreRev := by
  unfold shellFromRMFDensity
  have h1 : cMis * mismatchSq p1 p2 n1 n2 < cMis * mismatchSq p1' p2' n1' n2' :=
    Int.mul_lt_mul_of_pos_left hmis hcMis
  have h2 : cCore * coreRev ≤ cCore * coreRev' :=
    Int.mul_le_mul_of_nonneg_left hcore hcCore
  omega

/-- Connection to the exact Cauchy-Schwarz deficit proved in `BarrierPhaseTransition`:
    `mismatchSq = 0` iff proton and neutron profiles are exactly proportional,
    which maximizes `shellFromRMFDensity` (for fixed `coreRev`). -/
theorem stage1_matched_density_maximizes_shell
    (sMax cMis cCore p1 p2 n1 n2 coreRev : Int) (hcMis : 0 ≤ cMis) :
    shellFromRMFDensity sMax cMis cCore p1 p2 n1 n2 coreRev ≤
    sMax - cCore * coreRev ∧
    (cMis > 0 →
      (shellFromRMFDensity sMax cMis cCore p1 p2 n1 n2 coreRev = sMax - cCore * coreRev ↔
       p1 * n2 = p2 * n1)) := by
  have _hid := BarrierPhaseTransition.lagrange_overlap_identity p1 p2 n1 n2
  have hnn : 0 ≤ mismatchSq p1 p2 n1 n2 := by
    unfold mismatchSq
    by_cases h : 0 ≤ p1 * n2 - p2 * n1
    · exact Int.mul_nonneg h h
    · have hn : 0 ≤ -(p1 * n2 - p2 * n1) := by omega
      have heq : (p1 * n2 - p2 * n1) * (p1 * n2 - p2 * n1) =
                 (-(p1 * n2 - p2 * n1)) * (-(p1 * n2 - p2 * n1)) := by grind
      rw [heq]; exact Int.mul_nonneg hn hn
  have hterm : 0 ≤ cMis * mismatchSq p1 p2 n1 n2 := Int.mul_nonneg hcMis hnn
  unfold shellFromRMFDensity
  constructor
  · omega
  · intro hcPos
    constructor
    · intro heq
      have hz : cMis * mismatchSq p1 p2 n1 n2 = 0 := by omega
      have hm0 : mismatchSq p1 p2 n1 n2 = 0 := by
        by_cases h0 : mismatchSq p1 p2 n1 n2 = 0
        · exact h0
        · have hpos : 0 < mismatchSq p1 p2 n1 n2 := by omega
          have := Int.mul_pos hcPos hpos
          omega
      unfold mismatchSq at hm0
      by_cases hmatch : p1 * n2 = p2 * n1
      · exact hmatch
      · by_cases hpos : 0 < p1 * n2 - p2 * n1
        · have := Int.mul_pos hpos hpos; omega
        · have hn : 0 < -(p1 * n2 - p2 * n1) := by omega
          have heqs : (p1 * n2 - p2 * n1) * (p1 * n2 - p2 * n1) =
                      (-(p1 * n2 - p2 * n1)) * (-(p1 * n2 - p2 * n1)) := by grind
          rw [heqs] at hm0
          have := Int.mul_pos hn hn; omega
    · intro hmatch
      have hm0 : mismatchSq p1 p2 n1 n2 = 0 := by
        unfold mismatchSq
        have : p1 * n2 - p2 * n1 = 0 := by omega
        rw [this]; simp
      rw [hm0]; simp

/-- **Stage 2 (Shell Correction → Multidimensional Deformation PES Barrier)**:
    Exact denominator-cleared barrier height combining:
      - Axial quartic Strutinsky barrier `B_ax = (4*S - a*X)^2 / (16*S)`
      - Triaxial lowering `ΔB_γ = gG^2 / (2*kG)`
      - Octupole lowering `ΔB_3 = g3^2 / (2*k3)`
    Common denominator is `16 * S * kG * k3`:
      `bMdcNum = kG * k3 * (4*S - a*X)^2 - 8 * S * (k3 * gG^2 + kG * g3^2)`. -/
def bMdcNum (a X S kG gG k3 g3 : Int) : Int :=
  kG * k3 * BarrierPhaseTransition.barrierNum a S X -
  8 * S * (k3 * (gG * gG) + kG * (g3 * g3))

/-- Exact decomposition showing `bMdcNum` equals axial barrier minus transverse
    triaxial and octupole saddle lowerings (all multiplied by `16 * S * kG * k3`). -/
theorem stage2_mdc_exact_decomposition (a X S kG gG k3 g3 : Int) :
    bMdcNum a X S kG gG k3 g3 =
    kG * k3 * ((4 * S - a * X) * (4 * S - a * X)) -
    8 * S * k3 * (gG * gG) - 8 * S * kG * (g3 * g3) := by
  unfold bMdcNum BarrierPhaseTransition.barrierNum
  grind

/-- **Stage 2 Monotonicity Theorem (Lower Shell + Stronger γ/β₃ ⇒ Strictly Lower B_MDC)**:
    Cross-multiplied comparison proving `B_MDC(S', gG', g3') < B_MDC(S, gG, g3)`
    whenever `a*X < 4*S' < 4*S` and transverse lowering does not decrease. -/
theorem stage2_shell_to_mdc_barrier_strictly_lower
    (a X S S' kG k3 gG g3 gG' g3' : Int)
    (hX : 0 < X) (ha : 0 ≤ a) (hkG : 0 < kG) (hk3 : 0 < k3)
    (hphase' : a * X < 4 * S') (hS_lt : S' < S)
    (hdrop : k3 * (gG * gG) + kG * (g3 * g3) ≤ k3 * (gG' * gG') + kG * (g3' * g3')) :
    S * bMdcNum a X S' kG gG' k3 g3' < S' * bMdcNum a X S kG gG k3 g3 := by
  unfold bMdcNum
  have hax := BarrierPhaseTransition.barrier_strictly_monotone_exact a X S' S hX ha hphase' hS_lt
  have hS'_pos : 0 < S' := by
    have : 0 ≤ a * X := Int.mul_nonneg ha (Int.le_of_lt hX)
    omega
  have hS_pos : 0 < S := by omega
  have hK_pos : 0 < kG * k3 := Int.mul_pos hkG hk3
  have hterm1 :
      S * (kG * k3 * BarrierPhaseTransition.barrierNum a S' X) <
      S' * (kG * k3 * BarrierPhaseTransition.barrierNum a S X) := by
    have := Int.mul_lt_mul_of_pos_left hax hK_pos
    grind
  have hterm2 :
      S * (8 * S' * (k3 * (gG * gG) + kG * (g3 * g3))) ≤
      S' * (8 * S * (k3 * (gG' * gG') + kG * (g3' * g3'))) := by
    have hcoeff : 0 ≤ 8 * S * S' := by
      exact Int.mul_nonneg (Int.mul_nonneg (by omega) (Int.le_of_lt hS_pos)) (Int.le_of_lt hS'_pos)
    have hmul := Int.mul_le_mul_of_nonneg_left hdrop hcoeff
    grind
  grind

/-- **Stage 2 Dissolution Theorem (Multidimensional Bypass)**:
    Even when the axial barrier is strictly positive (`a*X < 4*S`), sufficiently
    strong triaxial and/or octupole softening collapses `B_MDC ≤ 0`. -/
theorem stage2_mdc_bypass_dissolves_barrier
    (a X S kG gG k3 g3 : Int)
    (hbypass : kG * k3 * BarrierPhaseTransition.barrierNum a S X ≤
               8 * S * (k3 * (gG * gG) + kG * (g3 * g3))) :
    bMdcNum a X S kG gG k3 g3 ≤ 0 := by
  unfold bMdcNum
  omega

/-- **Exact Quartic Escape Width Theorem**:
    From `BarrierPhaseTransition.delta_from_zero_factor`, `U(u) = U(0)` at `u = 0`
    and uniquely again at `2*S*u_out = X*(4*S - a*X)`, i.e. `u_out = 2 * u_*`.
    Hence a lower shell depth `S' < S` also strictly shrinks the barrier width `u_out`! -/
theorem stage2_escape_width_shrinks_with_shell
    (a X S S' : Int) (hX : 0 < X) (ha : 0 < a) (_hS' : 0 < S') (hS_lt : S' < S) :
    S * (X * (4 * S' - a * X)) < S' * (X * (4 * S - a * X)) := by
  have haX2 : 0 < a * X * X := Int.mul_pos (Int.mul_pos ha hX) hX
  have hdiff :
      S' * (X * (4 * S - a * X)) - S * (X * (4 * S' - a * X)) =
      (S - S') * (a * X * X) := by
    grind
  have hpos : 0 < (S - S') * (a * X * X) := Int.mul_pos (by omega) haX2
  omega

/-- **Stage 3 (Multidimensional Barrier → WKB Action Squared)**:
    Cross-multiplied WKB action-squared comparison proxy:
      `S_WKB^2 ∝ (B_MDC * w^2) / Delta^2`
    (since cranking inertia scales as `B_coll ∝ 1/Delta^2`).
    Proves that a strictly lower `B_MDC`, non-larger width `w' ≤ w`, and
    non-smaller dynamical pairing gap `Delta' ≥ Delta` strictly shrink `S_WKB^2`. -/
theorem stage3_barrier_to_wkb_action_strictly_lower
    (b b' w w' d d' : Int)
    (hb'_nn : 0 ≤ b') (hw'_pos : 0 < w') (hd_pos : 0 < d)
    (hb_lt : b' < b) (hw_le : w' ≤ w) (hd_le : d ≤ d') :
    b' * (w' * w') * (d * d) < b * (w * w) * (d' * d') := by
  have hw2_le : w' * w' ≤ w * w := by
    have h1 : w' * w' ≤ w' * w := Int.mul_le_mul_of_nonneg_left hw_le (Int.le_of_lt hw'_pos)
    have h2 : w' * w ≤ w * w := Int.mul_le_mul_of_nonneg_right hw_le (by omega)
    omega
  have hd2_le : d * d ≤ d' * d' := by
    have h1 : d * d ≤ d * d' := Int.mul_le_mul_of_nonneg_left hd_le (Int.le_of_lt hd_pos)
    have h2 : d * d' ≤ d' * d' := Int.mul_le_mul_of_nonneg_right hd_le (by omega)
    omega
  have hw'2_pos : 0 < w' * w' := Int.mul_pos hw'_pos hw'_pos
  have hd2_pos : 0 < d * d := Int.mul_pos hd_pos hd_pos
  have h1 : b' * (w' * w') < b * (w' * w') := Int.mul_lt_mul_of_pos_right hb_lt hw'2_pos
  have h2 : b * (w' * w') ≤ b * (w * w) := Int.mul_le_mul_of_nonneg_left hw2_le (by omega)
  have hbw_lt : b' * (w' * w') < b * (w * w) := by omega
  have h3 : b' * (w' * w') * (d * d) < b * (w * w) * (d * d) :=
    Int.mul_lt_mul_of_pos_right hbw_lt hd2_pos
  have hbw_nn : 0 ≤ b * (w * w) := Int.mul_nonneg (by omega) (by omega)
  have h4 : b * (w * w) * (d * d) ≤ b * (w * w) * (d' * d') :=
    Int.mul_le_mul_of_nonneg_left hd2_le hbw_nn
  omega

/-- **Stage 4 (WKB Action Squared → Tunneling Probability & Half-Life)**:
    For ANY strictly decreasing Hill-Wheeler / Gamow transmission map
    `pTunnel : Int → Int` (e.g. `s ↦ [1 + exp(2√s)]⁻¹` scaled to any precision)
    and any strictly increasing half-life map `tHalf : Int → Int`
    (e.g. `s ↦ ln 2 · f₀⁻¹ · [1 + exp(2√s)]`), strictly lower `S_WKB^2`
    implies strictly higher fission tunneling probability AND strictly shorter half-life. -/
theorem stage4_action_to_tunneling_and_halflife
    (pTunnel tHalf : Int → Int)
    (hp_dec : ∀ x y, x < y → pTunnel y < pTunnel x)
    (ht_inc : ∀ x y, x < y → tHalf x < tHalf y)
    (sSq' sSq : Int) (hlt : sSq' < sSq) :
    pTunnel sSq < pTunnel sSq' ∧ tHalf sSq' < tHalf sSq := by
  exact ⟨hp_dec sSq' sSq hlt, ht_inc sSq' sSq hlt⟩

/-- **MASTER COMPOSITIONAL THEOREM: RMF Density → Shell Correction → 3D PES → Fission Tunneling**

    Connects all four stages end-to-end in a single machine-verified deduction:
    Given two configurations (primed vs unprimed) where the primed nucleus has:
      1. Stronger RMF proton-neutron density mismatch (and non-smaller bubble-core reversal),
      2. Remaining in the shell-stabilized axial regime (`a*X < 4*S_eff'`),
      3. Non-smaller triaxial/octupole transverse softening,
      4. Non-larger effective barrier width `w' ≤ w`, and
      5. Non-smaller dynamical pairing gap `Δ' ≥ Δ > 0`,

    then simultaneously:
      - `S_eff' < S_eff`                           (Stage 1 → Stage 2)
      - `B_MDC' < B_MDC` (exact cross-multiplied)  (Stage 2 → Stage 3)
      - `S_WKB'^2 < S_WKB^2` (exact cross-mult.)   (Stage 3 → Stage 4)
      - `P_sf' > P_sf` AND `T_{1/2}' < T_{1/2}`    (Observable fission outcome). -/
theorem rmf_to_fission_tunneling_chain
    (sMax cMis cCore : Int)
    (p1 p2 n1 n2 p1' p2' n1' n2' coreRev coreRev' : Int)
    (a X kG k3 gG g3 gG' g3' : Int)
    (w w' d d' : Int)
    (pTunnel tHalf : Int → Int)
    (hcMis : 0 < cMis) (hcCore : 0 ≤ cCore)
    (hmis : mismatchSq p1 p2 n1 n2 < mismatchSq p1' p2' n1' n2')
    (hcore : coreRev ≤ coreRev')
    (hX : 0 < X) (ha : 0 ≤ a) (hkG : 0 < kG) (hk3 : 0 < k3)
    (hphase' : a * X < 4 * shellFromRMFDensity sMax cMis cCore p1' p2' n1' n2' coreRev')
    (hdrop : k3 * (gG * gG) + kG * (g3 * g3) ≤ k3 * (gG' * gG') + kG * (g3' * g3'))
    (hb'_nn : 0 ≤ shellFromRMFDensity sMax cMis cCore p1 p2 n1 n2 coreRev *
                  bMdcNum a X (shellFromRMFDensity sMax cMis cCore p1' p2' n1' n2' coreRev') kG gG' k3 g3')
    (hw'_pos : 0 < w') (hd_pos : 0 < d) (hw_le : w' ≤ w) (hd_le : d ≤ d')
    (hp_dec : ∀ x y, x < y → pTunnel y < pTunnel x)
    (ht_inc : ∀ x y, x < y → tHalf x < tHalf y) :
    let sEff  := shellFromRMFDensity sMax cMis cCore p1 p2 n1 n2 coreRev
    let sEff' := shellFromRMFDensity sMax cMis cCore p1' p2' n1' n2' coreRev'
    let bScaled  := sEff' * bMdcNum a X sEff  kG gG  k3 g3
    let bScaled' := sEff  * bMdcNum a X sEff' kG gG' k3 g3'
    let actSq  := bScaled  * (w  * w)  * (d' * d')
    let actSq' := bScaled' * (w' * w') * (d  * d)
    sEff' < sEff ∧
    bScaled' < bScaled ∧
    actSq' < actSq ∧
    pTunnel actSq < pTunnel actSq' ∧
    tHalf actSq' < tHalf actSq := by
  intro sEff sEff' bScaled bScaled' actSq actSq'
  have h1 : sEff' < sEff :=
    stage1_density_suppresses_shell sMax cMis cCore p1 p2 n1 n2 p1' p2' n1' n2'
      coreRev coreRev' hcMis hcCore hmis hcore
  have h2 : bScaled' < bScaled :=
    stage2_shell_to_mdc_barrier_strictly_lower a X sEff sEff' kG k3 gG g3 gG' g3'
      hX ha hkG hk3 hphase' h1 hdrop
  have h3 : actSq' < actSq :=
    stage3_barrier_to_wkb_action_strictly_lower bScaled bScaled' w w' d d'
      hb'_nn hw'_pos hd_pos h2 hw_le hd_le
  have h4 := stage4_action_to_tunneling_and_halflife pTunnel tHalf hp_dec ht_inc actSq' actSq h3
  exact ⟨h1, h2, h3, h4.1, h4.2⟩

end CausalChain
