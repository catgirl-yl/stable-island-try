> High School Project, might contain some mistakes.

# Island of Stability — Complete Self-Contained Publication Bundle (`dist-pub`)

Everything is unified in a **single self-contained PDF** (`paper/island_of_stability_nature.pdf`), including the full *Nature*-style article, all figures (`Fig. 1–10`), all tables (`Table 1–5`), research status report (`2024–2026`), complete Woods–Saxon / NL3 RMF / calibration / convergence / 2D WKB / Geant4 / ML-reference-only data tables, raw CSV manifest, and the full 72-theorem Lean 4.37.1 kernel axiom audit log.

- `paper/` — `island_of_stability_nature.pdf`, `.tex`, `appendix_data.tex`, `generate_appendix_tex.py`, `references.bib`, `PAPER.md`, `REPORT.md`
- `lean_proofs/` — 72 verified theorems (0 `sorry`, 0 custom axioms), `verify.sh`, `AXIOMS_REPORT.txt`
- `physics_models/` — `shell_and_barrier.py`, `verify_paper_formula.py`, `extended_effects.py`, `causal_chain_demo.py`, `rmf_solver.py`, `unified_calibration_and_2dwkb.py`, `diagnose_calibration_and_convergence.py`, `results/`, `figures/`
- `geant4_she_sim/` — `CMakeLists.txt`, `she_sim.cc`, `run_all.sh`, `analyze_g4.py`, `results/`, `figures/`
- `ml_analysis/` — `nuclide_ml_pipeline.py`, `REPORT_ML.md`, `results/`, `figures/` (explicitly **for reference only**)
- `archives/` — `island_of_stability_lean4.tar.gz`/`.zip`, `island_of_stability_full_package.tar.gz`
