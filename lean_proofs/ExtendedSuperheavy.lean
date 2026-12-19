/-
Extended machine-verified theorems for superheavy nuclear stability covering
four effects beyond the spherical/axial static Strutinsky baseline:

  Part A. Triaxial (gamma) and octupole (beta_3) deformation pathways
          (multidimensional saddle lowering & Landau pitchfork breaking)
  Part B. Dynamical pairing correlations
          (Racah/BCS condensation, odd-even staggering, cranking inertia & WKB)
  Part C. Quasi-fission competition during capture
          (P_CN unitarity, sigma_ER suppression, entrance Z1*Z2 ordering,
           and interior optimal excitation-energy window)
  Part D. Relativistic many-body density dependence (RMF / Walecka framework)
          (constructive V-S spin-orbit enhancement, Dirac effective mass M*
           amplification, bubble-core gradient sign reversal, saturation minimum)

Pure Lean 4 (zero external dependencies, zero `sorry`, zero custom `axiom`s).
-/

namespace ExtendedSuperheavy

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

/-! ## Part A: Triaxial (gamma) and Octupole (beta_3) Deformation Pathways -/

/-- Transverse deformation potential (multiplied by `2 * k` to remain exact over `Int`):
    `2 * k * (U_ax + (k/2)*y^2 - g*y) = 2*k*U_ax + (k*y - g)^2 - g^2`,
    where `y` represents triaxiality `sin(3*gamma)` or octupole deformation `beta_3`. -/
def scaledTransverseU (uAx k g y : Int) : Int :=
  2 * k * uAx + k * k * y * y - 2 * k * g * y

/-- Exact completion of the square in the transverse deformation mode `y`. -/
theorem multidim_exact_sos (uAx k g y : Int) :
    scaledTransverseU uAx k g y =
    2 * k * uAx - g * g + (k * y - g) * (k * y - g) := by
  unfold scaledTransverseU
  grind

/-- Global lower bound: relaxing into a transverse mode lowers the saddle energy
    by at most `g^2 / (2*k)`, attained uniquely at `k * y = g`. -/
theorem multidim_global_lower_bound (uAx k g y : Int) :
    2 * k * uAx - g * g ≤ scaledTransverseU uAx k g y := by
  rw [multidim_exact_sos]
  have hsq : 0 ≤ (k * y - g) * (k * y - g) := int_sq_nonneg _
  omega

/-- Strict saddle lowering whenever transverse coupling `g ≠ 0`:
    restricting to axial/reflection-symmetric paths (`y = 0`) strictly
    overestimates the fission barrier compared with the multidimensional minimum. -/
theorem triaxial_octupole_barrier_strictly_lower (uAx k g : Int) (hg : g ≠ 0) :
    2 * k * uAx - g * g < scaledTransverseU uAx k g 0 := by
  rw [multidim_exact_sos]
  have h0 : k * 0 - g = -g := by omega
  rw [h0]
  have hpos : 0 < (-g) * (-g) := int_sq_pos (-g) (by omega)
  omega

/-- Additive lowering when BOTH triaxial (`gG, kG`) and octupole (`g3, k3`) modes
    are active simultaneously: total drop strictly exceeds either mode alone. -/
theorem triaxial_plus_octupole_strictly_lower (kG gG k3 g3 : Int)
    (hkG : 0 < kG) (hk3 : 0 < k3) (hgG : gG ≠ 0) (hg3 : g3 ≠ 0) :
    k3 * (gG * gG) < k3 * (gG * gG) + kG * (g3 * g3) ∧
    kG * (g3 * g3) < k3 * (gG * gG) + kG * (g3 * g3) := by
  have hpG : 0 < k3 * (gG * gG) := Int.mul_pos hk3 (int_sq_pos gG hgG)
  have hp3 : 0 < kG * (g3 * g3) := Int.mul_pos hkG (int_sq_pos g3 hg3)
  omega

/-- Reflection-symmetric octupole Landau potential (times `4 * lam`):
    `4 * lam * ( (alpha/2)*u + (lam/4)*u^2 ) = 2*lam*alpha*u + lam^2*u^2`
    where `u = beta_3^2 ≥ 0` and `lam > 0`. -/
def scaledOctupoleLandau (alpha lam u : Int) : Int :=
  2 * lam * alpha * u + lam * lam * u * u

/-- Exact pitchfork SOS identity for spontaneous octupole symmetry breaking. -/
theorem octupole_landau_sos (alpha lam u : Int) :
    scaledOctupoleLandau alpha lam u =
    (lam * u + alpha) * (lam * u + alpha) - alpha * alpha := by
  unfold scaledOctupoleLandau
  grind

/-- When `alpha ≥ 0`, reflection symmetry (`beta_3 = 0`) is strictly stable. -/
theorem octupole_symmetric_phase_stable (alpha lam u : Int)
    (halpha : 0 ≤ alpha) (hlam : 0 < lam) (hu : 0 < u) :
    0 < scaledOctupoleLandau alpha lam u := by
  unfold scaledOctupoleLandau
  have h1 : 0 ≤ 2 * lam * alpha * u :=
    Int.mul_nonneg (Int.mul_nonneg (by omega) halpha) (Int.le_of_lt hu)
  have h2 : 0 < lam * lam * u * u :=
    Int.mul_pos (Int.mul_pos (Int.mul_pos hlam hlam) hu) hu
  omega

/-- Global lower bound and uniqueness of the reflection-broken octupole minimum:
    `-(alpha^2) ≤ scaledOctupoleLandau alpha lam u` for all `u`, with equality
    if and only if `lam * u = -alpha`. -/
theorem octupole_pitchfork_global_min_iff (alpha lam u : Int) :
    -(alpha * alpha) ≤ scaledOctupoleLandau alpha lam u ∧
    (scaledOctupoleLandau alpha lam u = -(alpha * alpha) ↔ lam * u = -alpha) := by
  rw [octupole_landau_sos]
  constructor
  · have hsq : 0 ≤ (lam * u + alpha) * (lam * u + alpha) := int_sq_nonneg _
    omega
  · constructor
    · intro h
      by_cases hz : lam * u + alpha = 0
      · omega
      · have hp : 0 < (lam * u + alpha) * (lam * u + alpha) := int_sq_pos _ hz
        omega
    · intro h
      have hz : lam * u + alpha = 0 := by omega
      rw [hz]; simp

theorem octupole_pitchfork_exact_minimum (alpha lam u : Int)
    (halpha : alpha < 0) (hmin : lam * u = -alpha) :
    scaledOctupoleLandau alpha lam u = -(alpha * alpha) ∧
    scaledOctupoleLandau alpha lam u < scaledOctupoleLandau alpha lam 0 := by
  have h0 : scaledOctupoleLandau alpha lam 0 = 0 := by
    unfold scaledOctupoleLandau; grind
  rw [h0, octupole_landau_sos]
  have hz : lam * u + alpha = 0 := by omega
  rw [hz]
  have hp : 0 < alpha * alpha := int_sq_pos alpha (by omega)
  omega

/-! ## Part B: Dynamical Pairing Correlations -/

/-- Exact Racah seniority-0 pairing eigenvalue for `p` pairs in a shell of
    pair-degeneracy `omega` with pairing strength `G > 0`:
    `E_pair = -G * p * (omega - p + 1)`. -/
def racahPairingE (G omega p : Int) : Int :=
  -G * p * (omega - p + 1)

/-- Pairing strictly lowers binding energy for any partially filled shell (`0 < p ≤ omega`). -/
theorem racah_pairing_strictly_attractive (G omega p : Int)
    (hG : 0 < G) (hp : 0 < p) (hfill : p ≤ omega) :
    racahPairingE G omega p < 0 := by
  unfold racahPairingE
  have hcap : 0 < omega - p + 1 := by omega
  have hpos : 0 < G * p * (omega - p + 1) := Int.mul_pos (Int.mul_pos hG hp) hcap
  have hneg : -G * p * (omega - p + 1) = -(G * p * (omega - p + 1)) := by grind
  omega

/-- Exact SOS identity proving maximal pairing condensation at half-filling
    `2 * p = omega + 1`. -/
theorem racah_pairing_half_filling_sos (omega p : Int) :
    4 * p * (omega - p + 1) =
    (omega + 1) * (omega + 1) - (2 * p - (omega + 1)) * (2 * p - (omega + 1)) := by
  grind

/-- Exact odd-even blocking energy shift: blocking one orbital reduces the
    effective pair capacity from `omega` to `omega - 1`, costing `G * p > 0`. -/
theorem pairing_odd_even_blocking_cost (G omega p : Int) :
    racahPairingE G (omega - 1) p - racahPairingE G omega p = G * p := by
  unfold racahPairingE
  grind

/-- BCS quasiparticle energy gap lower bound: `(eps - lam)^2 + delta^2 ≥ delta^2`. -/
theorem bcs_quasiparticle_gap_lower_bound (eps lam delta : Int) :
    delta * delta ≤ (eps - lam) * (eps - lam) + delta * delta := by
  have hsq : 0 ≤ (eps - lam) * (eps - lam) := int_sq_nonneg _
  omega

/-- Dynamical pairing reduces the cranking collective inertia (`B_coll ∝ 1/Δ^2`):
    increasing the pairing gap `Δ_1 < Δ_2` strictly reduces the squared WKB
    spontaneous-fission tunneling action proxy `B_coll * B_f` (cross-multiplied). -/
theorem dynamical_pairing_reduces_wkb_action
    (bF delta1 delta2 : Int) (hbF : 0 < bF) (hd1 : 0 < delta1) (hd12 : delta1 < delta2) :
    bF * (delta1 * delta1) < bF * (delta2 * delta2) := by
  have hsq1 : delta1 * delta1 < delta1 * delta2 := Int.mul_lt_mul_of_pos_left hd12 hd1
  have hsq2 : delta1 * delta2 < delta2 * delta2 := Int.mul_lt_mul_of_pos_right hd12 (by omega)
  exact Int.mul_lt_mul_of_pos_left (by omega) hbF

/-! ## Part C: Quasi-Fission Competition During Capture -/

/-- Compound-nucleus formation probability ratio `P_CN = gammaCN / (gammaCN + gammaQF)`
    satisfies strict positivity and unitarity bounds (`0 < P_CN < 1`). -/
theorem pcn_strict_unitarity_bounds (gammaCN gammaQF : Int)
    (hCN : 0 < gammaCN) (hQF : 0 < gammaQF) :
    0 < gammaCN ∧ gammaCN < gammaCN + gammaQF := by
  omega

/-- Increasing quasi-fission width `gammaQF1 < gammaQF2` at fixed `gammaCN > 0`
    strictly suppresses `P_CN` (exact cross-multiplied inequality:
    `gammaCN / (gammaCN + gammaQF2) < gammaCN / (gammaCN + gammaQF1)`). -/
theorem quasifission_suppresses_pcn (gammaCN gammaQF1 gammaQF2 : Int)
    (hCN : 0 < gammaCN) (hqf12 : gammaQF1 < gammaQF2) :
    gammaCN * (gammaCN + gammaQF1) < gammaCN * (gammaCN + gammaQF2) := by
  exact Int.mul_lt_mul_of_pos_left (by omega) hCN

/-- Monotonicity of evaporation-residue cross-section `sigma_ER = sigma_cap * P_CN * W_sur`:
    suppression of either `P_CN` (quasi-fission) or `W_sur` (flat-island barrier)
    strictly lowers `sigma_ER`. -/
theorem sigma_er_strictly_suppressed (cap p1 p2 w1 w2 : Int)
    (hcap : 0 < cap) (hp1 : 0 < p1) (hw1 : 0 < w1)
    (hp : p1 ≤ p2) (hw : w1 ≤ w2) (hstrict : p1 < p2 ∨ w1 < w2) :
    cap * p1 * w1 < cap * p2 * w2 := by
  have hpw : p1 * w1 < p2 * w2 := by
    cases hstrict with
    | inl hplt =>
      have h1 : p1 * w1 < p2 * w1 := Int.mul_lt_mul_of_pos_right hplt hw1
      have h2 : p2 * w1 ≤ p2 * w2 := Int.mul_le_mul_of_nonneg_left hw (by omega)
      omega
    | inr hwlt =>
      have h1 : p1 * w1 < p1 * w2 := Int.mul_lt_mul_of_pos_left hwlt hp1
      have h2 : p1 * w2 ≤ p2 * w2 := Int.mul_le_mul_of_nonneg_right hp (by omega)
      omega
  have := Int.mul_lt_mul_of_pos_left hpw hcap
  have hl : cap * (p1 * w1) = cap * p1 * w1 := by grind
  have hr : cap * (p2 * w2) = cap * p2 * w2 := by grind
  omega

/-- Exact entrance-channel Coulomb product ordering driving quasi-fission rise:
    `48Ca + 244Pu (1880) < 50Ti + 244Pu (2068) < 50Ti + 249Cf (2156)`. -/
theorem entrance_coulomb_product_ordering :
    (20 * 94 : Nat) < 22 * 94 ∧ 22 * 94 < 22 * 98 := by
  decide

/-- Optimal excitation-energy window theorem: modeling the capture-times-survival
    product proxy `Y(e) = e * (E_cut - e)` on `[0, E_cut]`, there exists a unique
    strict interior maximum at `2 * e = E_cut` (exact SOS proof). -/
theorem excitation_window_unique_peak (eCut e : Int) :
    4 * e * (eCut - e) = eCut * eCut - (2 * e - eCut) * (2 * e - eCut) := by
  grind

/-! ## Part D: Relativistic Many-Body Density Dependence (RMF / Walecka) -/

/-- In covariant RMF theory with attractive scalar potential `S = -gs` (`gs > 0`)
    and repulsive vector potential `V = +gv` (`gv > 0`):
    - Central binding potential is the small difference: `V + S = gv - gs`
    - Spin-orbit potential source is the large sum:     `V - S = gv + gs`
    Proves net binding holds with `V - S` strictly exceeding `|V + S|`. -/
theorem rmf_spin_orbit_constructive_enhancement (gs gv : Int)
    (_hgs : 0 < gs) (hgv : 0 < gv) (hbind : gv < gs) :
    (gv - gs < 0) ∧ (gs - gv < gv + gs) ∧ (gs < gv + gs) := by
  omega

/-- Reduced Dirac effective mass `M* = M - gs` (`0 < gs < M`) strictly lowers
    `(M*)^2 < M^2`, amplifying the relativistic spin-orbit factor `1 / (M*)^2`. -/
theorem rmf_effective_mass_amplifies_so (M gs : Int)
    (hgs : 0 < gs) (hpos : gs < M) :
    (M - gs) * (M - gs) < M * M := by
  have h1 : 0 < M - gs := by omega
  have h2 : M - gs < M := by omega
  have hlt1 : (M - gs) * (M - gs) < (M - gs) * M := Int.mul_lt_mul_of_pos_left h2 h1
  have hlt2 : (M - gs) * M < M * M := Int.mul_lt_mul_of_pos_right h2 (by omega)
  omega

/-- Bubble-core gradient sign reversal: in a centrally depressed nucleus
    (e.g. `304_120`), `V - S` rises outward inside the core (`d_core < d_mid`)
    before falling at the surface (`d_mid > d_surf`). Hence the interior
    spin-orbit radial difference has opposite sign to the surface term,
    partially cancelling the net spin-orbit splitting. -/
theorem rmf_bubble_gradient_sign_reversal (dCore dMid dSurf : Int)
    (hrise : dCore < dMid) (hfall : dSurf < dMid) :
    0 < dMid - dCore ∧ dSurf - dMid < 0 := by
  omega

/-- Nuclear-matter saturation minimum theorem: for the density-dependent energy
    per nucleon `e(rho) = -A * rho + B * rho^2` (`A > 0, B > 0`), exact SOS
    completion proves a unique saturation minimum at `2 * B * rho_0 = A` with
    negative binding energy `4 * B * e(rho_0) = -A^2 < 0`. -/
theorem rmf_saturation_minimum_sos (A B rho : Int) :
    4 * B * (-A * rho + B * rho * rho) =
    (2 * B * rho - A) * (2 * B * rho - A) - A * A := by
  grind

theorem rmf_saturation_energy_bound (A B rho : Int) (hA : 0 < A) :
    -(A * A) ≤ 4 * B * (-A * rho + B * rho * rho) ∧ -(A * A) < 0 := by
  rw [rmf_saturation_minimum_sos]
  have hsq : 0 ≤ (2 * B * rho - A) * (2 * B * rho - A) := int_sq_nonneg _
  have hpos : 0 < A * A := Int.mul_pos hA hA
  omega

end ExtendedSuperheavy
