> ⚠️ Warning: This repo did not verified by human, so there might be mistakes !

# Island of Stability — Publication & Reproducibility Bundle (`dist-pub`)

Self-contained archive of the *Nature*-style manuscript, **Lean 4.37.1** machine-verified proofs (40 theorems, 0 `sorry`, 0 custom axioms), **Woods–Saxon + Strutinsky** numerical Schrödinger solver, and **Geant4 11.3.2** Monte Carlo simulation.

## Structure

- `paper/`
  - `island_of_stability_nature.pdf` — Compiled *Nature*-style manuscript (7 pages)
  - `island_of_stability_nature.tex` — LaTeX source (compiles directly in place via sibling `../physics_models/figures/` and `../geant4_she_sim/figures/`)
  - `references.bib` — Verified BibTeX references with DOIs / arXiv IDs
  - `PAPER.md` — Concise Chinese theoretical paper
  - `REPORT.md` — Technical research & verification report
- `lean_proofs/`
  - `IslandOfStability.lean` (28 theorems), `BarrierPhaseTransition.lean` (12 theorems)
  - `VerifyAxioms.lean`, `AXIOMS_REPORT.txt`, `lean-toolchain`, `lakefile.toml`, `lake-manifest.json`, `verify.sh`, `README.md`
- `physics_models/`
  - `shell_and_barrier.py`, `verify_paper_formula.py`, `results/`, `figures/`
- `geant4_she_sim/`
  - `CMakeLists.txt`, `she_sim.cc`, `run_all.sh`, `analyze_g4.py`, `results/`, `figures/`
- `archives/`
  - `island_of_stability_lean4.tar.gz` / `.zip` — Standalone Lean 4 package
  - `island_of_stability_full_package.tar.gz` — Full bundle archive

## Quick Reproduction

```bash
# 1. Verify all 40 Lean 4 theorems (no Mathlib required)
cd lean_proofs && ./verify.sh

# 2. Rebuild paper PDF (preserves relative figure paths)
cd ../paper && pdflatex island_of_stability_nature && bibtex island_of_stability_nature && pdflatex island_of_stability_nature && pdflatex island_of_stability_nature

# 3. Re-run numerical solver & phase diagram
cd ../physics_models && python3 shell_and_barrier.py && python3 verify_paper_formula.py

# 4. Build & run Geant4 simulation (with Geant4 11.3.2 environment active)
cd ../geant4_she_sim && mkdir -p build && cd build && cmake .. -DCMAKE_BUILD_TYPE=Release && cmake --build . && cd .. && ./run_all.sh && python3 analyze_g4.py
```
