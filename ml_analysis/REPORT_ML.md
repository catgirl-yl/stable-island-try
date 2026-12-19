# Machine Learning Analysis on Real Geant4 11.3.2 Nuclear Data Packages

All datasets were parsed directly from the local Geant4 11.3.2 installation (`/Users/blackfruithouse/miniforge3/envs/g4/share/Geant4/data/`), with **zero mock data** and **strict interpolation-vs-extrapolation splits**:

- **`ABLA3.3/mass2020.dat`**: 3,555 real AME2020 nuclides (up to $^{295}\mathrm{Og}$, $Z=118$)
- **`ABLA3.3/frldm.dat`**: 5,476 real FRLDM spherical shell corrections (`shape = 99×154`, min `-12.80 MeV` at $^{208}\mathrm{Pb}$; `corr(-FRLDM, B_AME2020 - B_LDM) = +0.6017` across 3,159 overlapping nuclides)
- **`ABLA3.3/defo.dat`**: 8,983 real ground-state deformations $(\beta_2, \beta_4)$
- **`RadioactiveDecay6.1.2/`**: 2,538 real unstable nuclides (up to $^{294}\mathrm{Ts}$, $Z=117$, including 95 superheavy isotopes with $Z\ge 104$)

## 1. Key Results: Random CV Interpolation vs. Strict $Z\ge 104$ Extrapolation

### Task 1 — Binding Residual $B_{\mathrm{AME2020}} - B_{\mathrm{LDM}}$ ($N=3{,}462$; 3,274 train / 188 SHE test)
| Model | 5-Fold CV MAE (MeV) | 5-Fold CV RMSE (MeV) | 5-Fold CV $R^2$ | SHE Extrap MAE | SHE Extrap RMSE | SHE Extrap $R^2$ |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ridge` | 1.352 | 1.734 | 0.9839 | **2.974** | **3.392** | **−0.415** |
| `RandomForest` | 0.547 | 0.724 | 0.9972 | 3.197 | 3.707 | −0.689 |
| `HistGBT` | **0.363** | **0.490** | **0.9987** | 3.231 | 3.771 | −0.749 |
| `MLP` | 0.550 | 0.761 | 0.9969 | 3.668 | 4.497 | −1.487 |

*Takeaway*: Tree models achieve sub-0.5 MeV interpolation accuracy yet **flatten out and lose to simple linear `Ridge`** on true $Z\ge 104$ extrapolation (`Fig. a`).

### Task 2a — Half-Life $\log_{10}(T_{1/2}/\mathrm{s})$ ($N=2{,}538$; 2,443 train / 95 SHE test)
| Model | 5-Fold CV MAE (dec) | 5-Fold CV RMSE (dec) | 5-Fold CV $R^2$ | SHE Extrap MAE | SHE Extrap RMSE | SHE Extrap $R^2$ |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Ridge` | 2.054 | 3.347 | 0.2049 | 2.196 | 2.670 | −1.527 |
| `RandomForest` | **0.980** | 2.096 | 0.6881 | 2.372 | 2.747 | −1.673 |
| `HistGBT` | 1.097 | **2.082** | **0.6922** | 3.173 | 3.833 | −4.207 |
| `MLP` | 1.271 | 2.156 | 0.6702 | **1.939** | **2.282** | **−0.844** |

### Task 2b — Dominant Decay Mode (`Alpha`: 522, `BetaMinus`: 1,137, `EC/B+`: 879)
- `HistGBT` 5-fold CV: **Accuracy = 94.64%**, **Macro-F1 = 0.9348**.
- SHE extrapolation ($Z\ge 104, n=95$): **Accuracy = 98.95%** (reflects strong `Alpha` class dominance in known $Z\ge 104$ entries — stated explicitly to avoid overclaiming).

## 2. Critical Anti-Bias Ablation: Removing the `114, 184` Feature Prior

The initial exploratory map (`Fig. d`) showed a sharp spot at `(114, 184)` (`298Fl`: `log10(T_1/2) = +3.27 ± 1.06`). Removing `114, 184` from `MAGIC_Z / MAGIC_N` (retaining **only** classical magic numbers up to `82, 126`) immediately revealed that the sharp peak was **prior-induced**:

| Model (NO `114, 184` prior) | SHE Extrap MAE | SHE Extrap RMSE | `289Fl` (exp `+0.38`) | `298Fl` | `294Og` | `304_120` |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| `HistGBT` | **2.579** *(was 3.173)* | **3.171** *(was 3.833)* | +0.22 | +0.87 | −1.79 | −1.08 |
| `RandomForest` | **2.040** *(was 2.372)* | **2.416** *(was 2.747)* | +0.35 | +0.93 | −1.64 | −0.24 |

Removing the assumed `114, 184` prior **improved** real superheavy extrapolation accuracy on both tree models and collapsed the artificial `+3.27` spike down to `~+0.9 dec` (~8 s) — reinforcing that **pure ML without self-consistent nuclear physics cannot independently locate or prove the Island of Stability**.

## Files
- Pipeline: `ml_analysis/nuclide_ml_pipeline.py`
- Summary JSON: `ml_analysis/results/ml_nuclide_summary.json`
- Figure: `ml_analysis/figures/ml_geant4_nuclide_analysis.png`
