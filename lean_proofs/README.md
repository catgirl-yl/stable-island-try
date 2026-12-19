# Island of Stability — Lean 4 Formal Proof Package

Self-contained, zero-dependency **Lean 4.37.1** formalization accompanying:

> *Machine-verified theory of superheavy islands of stability, barrier phase transitions and density-mismatch flattening*

## Contents

- `lean-toolchain` — Pins `leanprover/lean4:v4.37.1`
- `lakefile.toml` / `lake-manifest.json` — Lake package configuration (zero external dependencies)
- `IslandOfStability.lean` — **28 theorems** covering:
  1. Exact spin–orbit angular momentum algebra, splitting gap (`l + 1/2`), degeneracy conservation, and zero weighted trace
  2. 3D isotropic harmonic oscillator subshell sum and closed-form cumulative occupancy
  3. Intruder-state migration closed-form magic numbers (`[2, 8, 20, 28, 50, 82, 126, 184, 258]`) and competing proton subshells (`Z = 114, 120, 126, 164`)
  4. Necessary and sufficient spin–orbit intruder-inversion threshold (`omega < c * (N + 1)`) and persistence to higher shells
  5. Bohr–Wheeler macroscopic liquid-drop instability (`E_C > 2 * E_S`) and finite macroscopic termination
  6. Strutinsky barrier existence at `x > 1`, mutual suppression / flat-island loss of peak, and WKB tunneling action monotonicity
- `BarrierPhaseTransition.lean` — **12 theorems** covering:
  1. Exact sum-of-squares (SOS) factorization of the quartic Strutinsky effective potential `U(u) = -(a/2)*u - S*(1 - u/X)^2`
  2. Unique saddle-point barrier maximum and exact closed-form barrier height `B_f = (4*S - a*X)^2 / (16*S)`
  3. Sharp phase transition (`4*S > a*X` island phase vs `4*S <= a*X` dissolved phase)
  4. Exact suppression monotonicity and finite termination under bounded shell depth (`Z >= 4*S_max / (c*X)`)
  5. Discrete Lagrange / Cauchy–Schwarz density-mismatch overlap inequality
- `VerifyAxioms.lean` — `#print axioms` audit script for all **40 theorems**
- `AXIOMS_REPORT.txt` — Captured output of the axiom audit
- `verify.sh` — One-command build, forbidden-token check, and axiom audit

## Quick Start

Requires [elan](https://github.com/leanprover/elan) (Lean 4 toolchain manager). No Mathlib download is needed.

```bash
chmod +x verify.sh
./verify.sh
```

Expected output:
- `Build completed successfully`
- Zero `sorry`, `admit`, or custom `axiom` declarations
- All **40 theorems** depend exclusively on Lean's standard logical foundation (`[propext, Classical.choice, Quot.sound]`), with 7 finite-decidable magic-number / subshell theorems depending on no axioms at all.
