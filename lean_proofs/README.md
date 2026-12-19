# Island of Stability — Lean 4 Formal Proof Package

Self-contained, zero-dependency **Lean 4.37.1** formalization accompanying:

> *Machine-verified theory of superheavy islands of stability, barrier phase transitions and density-mismatch flattening*

## Contents

- `lean-toolchain` — Pins `leanprover/lean4:v4.37.1`
- `lakefile.toml` / `lake-manifest.json` — Lake package configuration (zero external dependencies)
- `IslandOfStability.lean` — **28 theorems** (spin–orbit algebra, 3D HO closed-form sum, intruder magic numbers `2,8,20,28,50,82,126,184,258`, competing subshells `Z=114,120,126,164`, inversion threshold `omega < c*(N+1)`, Bohr–Wheeler instability, barrier existence & WKB monotonicity)
- `BarrierPhaseTransition.lean` — **12 theorems** (quartic Strutinsky SOS exact barrier `B_f = (4*S - a*X)^2 / (16*S)`, phase boundary `kappa = 1`, finite termination `Z_max`, Lagrange/Cauchy–Schwarz density-mismatch overlap bound)
- `ExtendedSuperheavy.lean` — **23 theorems**:
  - Part A (8): Triaxial ($\gamma$) & octupole ($\beta_3$) saddle lowering and Landau pitchfork breaking
  - Part B (5): Dynamical pairing (Racah/BCS condensation, half-filling SOS, odd–even blocking `+G*p`, cranking inertia & WKB action reduction)
  - Part C (5): Quasi-fission competition ($P_{\mathrm{CN}}$ unitarity, $\sigma_{\mathrm{ER}}$ suppression, $Z_1Z_2$ ordering, optimal $E^*$ window)
  - Part D (5): Relativistic many-body density dependence (RMF $V-S$ constructive spin–orbit enhancement, Dirac $M^*$ amplification, bubble-core gradient sign reversal, saturation minimum)
- `CausalChain.lean` — **9 theorems** composing all four stages into the master theorem `rmf_to_fission_tunneling_chain`: RMF density mismatch & bubble reversal $\to$ effective shell correction $S_{\mathrm{eff}}$ $\to$ multidimensional PES barrier $B_{\mathrm{MDC}}$ & escape width $\to$ WKB action squared $S_{\mathrm{WKB}}^2$ $\to$ spontaneous-fission tunneling probability $P_{\mathrm{sf}}$ and half-life $T_{1/2}$
- `VerifyAxioms.lean` — `#print axioms` audit script for all **72 theorems**
- `AXIOMS_REPORT.txt` — Captured output of the axiom audit
- `verify.sh` — One-command build, forbidden-token check, and axiom audit

## Quick Start

```bash
chmod +x verify.sh
./verify.sh
```

Expected output: `=== Audit passed: 72 theorems verified (0 sorryAx, 0 custom axioms) ===` (all depend exclusively on `[propext, Classical.choice, Quot.sound]`, with 9 finite-decidable / axiom-free theorems).
