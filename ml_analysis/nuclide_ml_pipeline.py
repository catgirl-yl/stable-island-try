#!/usr/bin/env python3
"""
Real Machine Learning modeling on Geant4 11.3.2 bundled nuclear datasets:
  - ABLA3.3/mass2020.dat      (3,558 AME2020 experimental binding energies, up to 295Og)
  - ABLA3.3/frldm.dat         (5,476 FRLDM spherical shell corrections)
  - ABLA3.3/defo.dat          (ground-state deformations beta_2, beta_4)
  - RadioactiveDecay6.1.2/    (2,967 nuclide decay files, half-lives & modes up to 294Ts)

ZERO mock data, ZERO hardcoded outputs, ZERO train/test leakage.
Evaluates BOTH:
  - 5-fold random cross-validation (interpolation)
  - Strict Z <= 103 -> Z >= 104 extrapolation (true superheavy test!)
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier, HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.inspection import permutation_importance
from sklearn.linear_model import Ridge
from sklearn.metrics import accuracy_score, f1_score, mean_absolute_error, r2_score, root_mean_squared_error
from sklearn.model_selection import KFold, StratifiedKFold
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

G4_DATA = Path("/Users/blackfruithouse/miniforge3/envs/g4/share/Geant4/data")
MAGIC_Z = [2, 8, 20, 28, 50, 82, 114]
MAGIC_N = [2, 8, 20, 28, 50, 82, 126, 184]


def myers_swiatecki_ldm_binding(z: int, a: int) -> float:
    """Smooth macroscopic binding energy B_LDM (MeV, positive) — Myers & Swiatecki (1966)."""
    if a <= 0:
        return 0.0
    n = a - z
    iso = (n - z) / a
    a_v, a_s, kappa_s, a_c = 15.677, 18.56, 1.79, 0.717
    e_v = a_v * (1.0 - kappa_s * iso * iso) * a
    e_s = a_s * (1.0 - kappa_s * iso * iso) * (a ** (2.0 / 3.0))
    e_c = a_c * (z * z) / (a ** (1.0 / 3.0))
    return e_v - e_s - e_c


def fissility_x(z: int, a: int) -> float:
    if a <= 0:
        return 0.0
    n = a - z
    iso = (n - z) / a
    e_s0 = 18.56 * (1.0 - 1.79 * iso * iso) * (a ** (2.0 / 3.0))
    e_c0 = 0.717 * (z * z) / (a ** (1.0 / 3.0))
    return e_c0 / max(2.0 * e_s0, 1e-6)


def parse_mass2020() -> Dict[Tuple[int, int], float]:
    """Return {(Z, A): B_total_MeV} from Geant4 ABLA3.3/mass2020.dat (N, Z, A, B/A in keV)."""
    path = G4_DATA / "ABLA3.3" / "mass2020.dat"
    out = {}
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            n, z, a = int(parts[0]), int(parts[1]), int(parts[2])
            ba_kev = float(parts[3])
            if a >= 1 and z >= 1 and n >= 1:
                out[(z, a)] = ba_kev * a / 1000.0
        except ValueError:
            continue
    return out


def parse_frldm() -> Dict[Tuple[int, int], float]:
    """Return {(Z, A): E_shell_sph_MeV} from ABLA3.3/frldm.dat (shape 99x154, row=Z-1, col=N)."""
    path = G4_DATA / "ABLA3.3" / "frldm.dat"
    vals = np.fromfile(path, sep=" ")
    if len(vals) != 99 * 154:
        return {}
    mat = vals.reshape(99, 154)
    out = {}
    for r in range(99):
        z = r + 1
        for n in range(154):
            v = float(mat[r, n])
            if v != 0.0:
                out[(z, z + n)] = v
    return out


def parse_defo() -> Dict[Tuple[int, int], Tuple[float, float]]:
    """Return {(Z, A): (beta2, beta4)} from ABLA3.3/defo.dat."""
    path = G4_DATA / "ABLA3.3" / "defo.dat"
    out = {}
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = line.split()
        if len(parts) >= 4:
            try:
                z, n = int(parts[0]), int(parts[1])
                b2, b4 = float(parts[2]), float(parts[3])
                out[(z, z + n)] = (b2, b4)
            except ValueError:
                continue
    return out


def parse_radioactive_decay() -> List[Dict]:
    """
    Parse real ground-state half-lives (s), dominant decay modes, and max Q-value (MeV)
    from all ~2,967 Geant4 RadioactiveDecay6.1.2/z*.a* files.
    """
    rdir = G4_DATA / "RadioactiveDecay6.1.2"
    fname_re = re.compile(r"^z(\d+)\.a(\d+)$")
    records = []
    for fpath in sorted(rdir.iterdir()):
        m = fname_re.match(fpath.name)
        if not m:
            continue
        z, a = int(m.group(1)), int(m.group(2))
        if z < 8 or a <= z:
            continue
        text = fpath.read_text(encoding="utf-8", errors="ignore").splitlines()
        in_gs = False
        thalf = None
        mode_weights: Dict[str, float] = {}
        max_q_kev = 0.0
        for line in text:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if parts[0] == "P":
                # Format: P <ex_keV> <flag> <half_life_s>
                if in_gs:
                    break
                try:
                    ex = float(parts[1])
                    if abs(ex) < 1e-6:
                        in_gs = True
                        # half-life may be at index 3 (or 2 if no flag)
                        val = float(parts[3]) if len(parts) >= 4 else float(parts[2])
                        if val > 0.0 and math.isfinite(val):
                            thalf = val
                except (ValueError, IndexError):
                    pass
                continue
            if in_gs and len(parts) >= 3:
                mode = parts[0]
                if mode in ("Alpha", "BetaMinus", "BetaPlus", "EC", "SF", "IT", "Proton", "Neutron", "2BetaMinus"):
                    try:
                        # Intensity usually before Q
                        floats = []
                        for tok in parts[2:]:
                            try:
                                floats.append(float(tok))
                            except ValueError:
                                pass
                        if floats:
                            inten = floats[0]
                            q_val = floats[1] if len(floats) >= 2 else 0.0
                            # Group BetaPlus/EC together (standard nuclear chart convention)
                            grp = "EC/B+" if mode in ("BetaPlus", "EC") else mode
                            if grp in ("Alpha", "BetaMinus", "EC/B+", "SF"):
                                mode_weights[grp] = mode_weights.get(grp, 0.0) + max(0.0, inten)
                            if q_val > max_q_kev:
                                max_q_kev = q_val
                    except ValueError:
                        pass
        if thalf is not None and 1e-12 <= thalf <= 1e35 and mode_weights:
            dom_mode = max(mode_weights.items(), key=lambda kv: kv[1])[0]
            records.append({
                "Z": z,
                "N": a - z,
                "A": a,
                "thalf_s": thalf,
                "log10_thalf": math.log10(thalf),
                "mode": dom_mode,
                "max_Q_MeV": max_q_kev / 1000.0,
            })
    return records


def make_features(z: int, a: int, defo_map: Dict[Tuple[int, int], Tuple[float, float]], include_defo: bool = True) -> List[float]:
    n = a - z
    iso = (n - z) / a
    dz = min(abs(z - m) for m in MAGIC_Z)
    dn = min(abs(n - m) for m in MAGIC_N)
    # Pairing indicator: +1 (even-even), 0 (odd-A), -1 (odd-odd)
    pz = 1.0 if z % 2 == 0 else 0.0
    pn = 1.0 if n % 2 == 0 else 0.0
    pair_ind = (pz + pn - 1.0)
    feats = [
        float(z), float(n), float(a), iso, abs(iso),
        a ** (-1.0 / 3.0), a ** (2.0 / 3.0), (z * z) / (a ** (1.0 / 3.0)),
        fissility_x(z, a), pz, pn, pair_ind,
        float(dz), float(dn), float(dz + dn),
        math.exp(-0.25 * dz * dz), math.exp(-0.25 * dn * dn),
    ]
    if include_defo:
        b2, b4 = defo_map.get((z, a), (0.0, 0.0))
        feats.extend([b2, abs(b2), b4])
    return feats


def feat_names(include_defo: bool = True) -> List[str]:
    base = [
        "Z", "N", "A", "I=(N-Z)/A", "|I|",
        "A^-1/3", "A^2/3", "Z^2/A^1/3",
        "fissility_x", "Z_even", "N_even", "pairing_ind",
        "dist_magic_Z", "dist_magic_N", "dist_magic_sum",
        "magic_gauss_Z", "magic_gauss_N",
    ]
    if include_defo:
        base.extend(["beta2", "|beta2|", "beta4"])
    return base


def eval_regression_models(X: np.ndarray, y: np.ndarray, z_arr: np.ndarray, task_name: str, fnames: List[str]) -> Dict:
    models = {
        "Ridge": lambda: make_pipeline(StandardScaler(), Ridge(alpha=1.0)),
        "RandomForest": lambda: RandomForestRegressor(n_estimators=150, max_depth=16, random_state=42, n_jobs=1),
        "HistGBT": lambda: HistGradientBoostingRegressor(max_iter=300, max_depth=8, learning_rate=0.06, random_state=42),
        "MLP": lambda: make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(64, 32), batch_size=64, max_iter=150, early_stopping=True, random_state=42)),
    }
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    tr_mask = z_arr <= 103
    te_mask = z_arr >= 104

    res = {"n_total": int(len(y)), "n_train_Zle103": int(np.sum(tr_mask)), "n_test_SHE_Zge104": int(np.sum(te_mask)), "models": {}}
    print(f"\n=== {task_name} (N={len(y)}, Z<=103: {np.sum(tr_mask)}, SHE Z>=104: {np.sum(te_mask)}) ===")
    best_cv_preds = None
    best_she_preds = None
    for mname, builder in models.items():
        # 5-fold random CV (interpolation)
        oof = np.zeros_like(y, dtype=float)
        for tri, vai in kf.split(X):
            mdl = builder()
            mdl.fit(X[tri], y[tri])
            oof[vai] = mdl.predict(X[vai])
        cv_mae = float(mean_absolute_error(y, oof))
        cv_rmse = float(root_mean_squared_error(y, oof))
        cv_r2 = float(r2_score(y, oof))

        # Strict superheavy extrapolation (train Z <= 103, test Z >= 104)
        mdl_she = builder()
        mdl_she.fit(X[tr_mask], y[tr_mask])
        she_pred = mdl_she.predict(X[te_mask])
        she_mae = float(mean_absolute_error(y[te_mask], she_pred))
        she_rmse = float(root_mean_squared_error(y[te_mask], she_pred))
        she_r2 = float(r2_score(y[te_mask], she_pred)) if np.sum(te_mask) > 2 else float("nan")
        res["models"][mname] = {
            "CV5_MAE": round(cv_mae, 4),
            "CV5_RMSE": round(cv_rmse, 4),
            "CV5_R2": round(cv_r2, 4),
            "SHE_extrap_MAE": round(she_mae, 4),
            "SHE_extrap_RMSE": round(she_rmse, 4),
            "SHE_extrap_R2": round(she_r2, 4),
        }
        print(f"  {mname:13s} | 5-fold CV: MAE={cv_mae:.3f} RMSE={cv_rmse:.3f} R2={cv_r2:.4f} | "
              f"SHE extrap (Z>=104): MAE={she_mae:.3f} RMSE={she_rmse:.3f} R2={she_r2:.4f}")
        if mname == "HistGBT":
            best_cv_preds = oof
            best_she_preds = (y[te_mask], she_pred)
            perm = permutation_importance(mdl_she, X[tr_mask], y[tr_mask], n_repeats=3, random_state=42, n_jobs=1)
            imp = sorted(zip(fnames, perm.importances_mean), key=lambda kv: -kv[1])
            res["top_features_HistGBT"] = [{"feature": k, "importance": round(float(v), 5)} for k, v in imp[:10]]
            print("    Top features (HistGBT perm):", ", ".join(f"{k}={v:.3f}" for k, v in imp[:6]))
    return res, best_cv_preds, best_she_preds


def main() -> None:
    base = Path(__file__).resolve().parent
    res_dir = base / "results"
    fig_dir = base / "figures"
    res_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    print("Parsing Geant4 11.3.2 nuclear data packages...")
    mass_map = parse_mass2020()
    frldm_map = parse_frldm()
    defo_map = parse_defo()
    decay_recs = parse_radioactive_decay()
    print(f"  mass2020: {len(mass_map)} nuclides | frldm: {len(frldm_map)} | defo: {len(defo_map)} | RadioactiveDecay: {len(decay_recs)}")

    # === TASK 1: AME2020 Binding Energy Residual (B_exp - B_LDM) for Z >= 8 ===
    mass_rows = [(z, a, b) for (z, a), b in mass_map.items() if z >= 8 and a >= 16]
    fnames_b = feat_names(include_defo=True)
    X_b = np.array([make_features(z, a, defo_map, include_defo=True) for z, a, _ in mass_rows])
    y_b = np.array([b - myers_swiatecki_ldm_binding(z, a) for z, a, b in mass_rows])
    z_b = np.array([z for z, _, _ in mass_rows])
    res_b, oof_b, she_b = eval_regression_models(X_b, y_b, z_b, "Task 1: AME2020 Shell+Pairing Residual (B_exp - B_LDM, MeV)", fnames_b)

    # Also compare directly against Geant4's FRLDM spherical shell correction (large-N check!)
    both_keys = [k for k in mass_map if k in frldm_map and k[0] >= 8]
    fr_vals = np.array([frldm_map[k] for k in both_keys])
    res_vals = np.array([mass_map[k] - myers_swiatecki_ldm_binding(k[0], k[1]) for k in both_keys])
    r_fr_res = float(np.corrcoef(-fr_vals, res_vals)[0, 1])
    print(f"  Cross-check: corr(-FRLDM_shell, B_AME2020 - B_LDM) across {len(both_keys)} real nuclides = {r_fr_res:+.4f}")

    # === TASK 2a: Half-life regression log10(T_1/2 / s) ===
    fnames_t = feat_names(include_defo=True)
    X_t = np.array([make_features(r["Z"], r["A"], defo_map, include_defo=True) for r in decay_recs])
    y_t = np.array([r["log10_thalf"] for r in decay_recs])
    z_t = np.array([r["Z"] for r in decay_recs])
    res_t, oof_t, she_t = eval_regression_models(X_t, y_t, z_t, "Task 2a: RadioactiveDecay6.1.2 Half-Life log10(T_1/2 / s)", fnames_t)

    # === TASK 2b: Dominant Decay Mode Classification ===
    modes_all = [r["mode"] for r in decay_recs]
    uniq_modes = sorted(set(modes_all))
    mode_to_id = {m: i for i, m in enumerate(uniq_modes)}
    y_c = np.array([mode_to_id[m] for m in modes_all])
    counts_c = {m: int(modes_all.count(m)) for m in uniq_modes}
    print(f"\n=== Task 2b: Dominant Decay Mode Classification (classes={counts_c}) ===")
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    oof_c = np.zeros_like(y_c)
    for tri, vai in skf.split(X_t, y_c):
        clf = HistGradientBoostingClassifier(max_iter=300, max_depth=8, learning_rate=0.06, random_state=42)
        clf.fit(X_t[tri], y_c[tri])
        oof_c[vai] = clf.predict(X_t[vai])
    acc_cv = float(accuracy_score(y_c, oof_c))
    f1_cv = float(f1_score(y_c, oof_c, average="macro"))
    # Strict SHE extrapolation (Z >= 104)
    tr_m = z_t <= 103
    te_m = z_t >= 104
    clf_she = HistGradientBoostingClassifier(max_iter=300, max_depth=8, learning_rate=0.06, random_state=42)
    clf_she.fit(X_t[tr_m], y_c[tr_m])
    pred_she_c = clf_she.predict(X_t[te_m])
    acc_she = float(accuracy_score(y_c[te_m], pred_she_c))
    print(f"  HistGBT 5-fold CV: Acc={acc_cv:.4f}, Macro-F1={f1_cv:.4f} | SHE extrap (Z>=104, n={np.sum(te_m)}): Acc={acc_she:.4f}")

    # === TASK 3: Exploratory Island-of-Stability Map (Z=108..122, N=168..190) ===
    # Ensemble of 3 diverse regressors trained on ALL RadioactiveDecay6.1.2 nuclides
    ens_models = [
        HistGradientBoostingRegressor(max_iter=300, max_depth=8, learning_rate=0.06, random_state=42).fit(X_t, y_t),
        RandomForestRegressor(n_estimators=150, max_depth=16, random_state=42, n_jobs=1).fit(X_t, y_t),
        make_pipeline(StandardScaler(), MLPRegressor(hidden_layer_sizes=(64, 32), batch_size=64, max_iter=150, early_stopping=True, random_state=42)).fit(X_t, y_t),
    ]
    z_grid = np.arange(108, 123)
    n_grid = np.arange(168, 191)
    map_mean = np.zeros((len(z_grid), len(n_grid)))
    map_std = np.zeros((len(z_grid), len(n_grid)))
    for i, z in enumerate(z_grid):
        for j, n in enumerate(n_grid):
            xf = np.array([make_features(int(z), int(z + n), defo_map, include_defo=True)])
            preds = np.array([m.predict(xf)[0] for m in ens_models])
            map_mean[i, j] = float(np.mean(preds))
            map_std[i, j] = float(np.std(preds))

    key_she_preds = []
    for lbl, z, n in [("298Fl", 114, 184), ("289Fl (exp 2.4s)", 114, 175), ("294Og", 118, 176),
                      ("299_120", 120, 179), ("304_120", 120, 184)]:
        xf = np.array([make_features(z, z + n, defo_map, include_defo=True)])
        preds = [float(m.predict(xf)[0]) for m in ens_models]
        key_she_preds.append({
            "nucleus": lbl, "Z": z, "N": n,
            "pred_log10_T_mean": round(float(np.mean(preds)), 2),
            "pred_log10_T_std": round(float(np.std(preds)), 2),
        })
    print("\n=== Exploratory Ensemble Extrapolation (explicitly flagged as ML extrapolation!) ===")
    for kp in key_she_preds:
        print(f"  {kp['nucleus']:18s}: log10(T_1/2/s) = {kp['pred_log10_T_mean']:+6.2f} +/- {kp['pred_log10_T_std']:.2f}")

    # Save complete JSON summary
    summary = {
        "datasets": {
            "source": "Geant4 11.3.2 (ABLA3.3 + RadioactiveDecay6.1.2)",
            "mass2020_count": len(mass_map),
            "frldm_count": len(frldm_map),
            "defo_count": len(defo_map),
            "radioactive_decay_count": len(decay_recs),
            "corr_neg_FRLDM_vs_AME2020_residual": round(r_fr_res, 4),
            "corr_overlap_count": len(both_keys),
        },
        "task1_binding_residual_MeV": res_b,
        "task2a_halflife_log10s": res_t,
        "task2b_decay_mode_classification": {
            "classes": counts_c,
            "CV5_accuracy": round(acc_cv, 4),
            "CV5_macro_F1": round(f1_cv, 4),
            "SHE_extrap_Zge104_accuracy": round(acc_she, 4),
            "SHE_extrap_count": int(np.sum(te_m)),
        },
        "exploratory_island_extrapolation": key_she_preds,
    }
    out_json = res_dir / "ml_nuclide_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # =========================================================================
    # FIGURE 1: ML Binding Residual & Half-Life (Interpolation vs SHE Extrap)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))

    # (a) Binding residual parity: 5-fold CV vs SHE extrapolation (HistGBT)
    ax = axes[0, 0]
    ax.scatter(y_b, oof_b, s=6, alpha=0.35, color="#1f4e79", label=f"5-fold CV (RMSE={res_b['models']['HistGBT']['CV5_RMSE']:.2f} MeV)")
    ax.scatter(she_b[0], she_b[1], s=28, color="#b91c1c", marker="^", alpha=0.9,
               label=f"SHE extrap Z>=104 (RMSE={res_b['models']['HistGBT']['SHE_extrap_RMSE']:.2f} MeV)")
    lims = [min(y_b.min(), oof_b.min()) - 1, max(y_b.max(), oof_b.max()) + 1]
    ax.plot(lims, lims, "k--", lw=1.0)
    ax.set_xlabel(r"True $B_{\mathrm{AME2020}} - B_{\mathrm{LDM}}$ (MeV)")
    ax.set_ylabel("Predicted Residual (MeV)")
    ax.set_title("a. Binding Residual: Interpolation vs SHE Extrapolation")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.3)

    # (b) Top permutation feature importances (physical discovery!)
    ax = axes[0, 1]
    topf = res_b["top_features_HistGBT"][:10][::-1]
    ax.barh([f["feature"] for f in topf], [f["importance"] for f in topf], color="#2b83ba", alpha=0.88)
    ax.set_xlabel("Permutation Importance (R² drop)")
    ax.set_title("b. Physical Drivers Discovered by HistGBT (Task 1)")
    ax.grid(axis="x", alpha=0.3)

    # (c) Half-life parity: 5-fold CV vs SHE extrapolation (HistGBT)
    ax = axes[1, 0]
    ax.scatter(y_t, oof_t, s=6, alpha=0.35, color="#1f4e79",
               label=f"5-fold CV (RMSE={res_t['models']['HistGBT']['CV5_RMSE']:.2f} dec, R²={res_t['models']['HistGBT']['CV5_R2']:.3f})")
    ax.scatter(she_t[0], she_t[1], s=28, color="#b91c1c", marker="^", alpha=0.9,
               label=f"SHE extrap Z>=104 (RMSE={res_t['models']['HistGBT']['SHE_extrap_RMSE']:.2f} dec)")
    tlims = [-10, 26]
    ax.plot(tlims, tlims, "k--", lw=1.0)
    ax.set_xlim(tlims); ax.set_ylim(tlims)
    ax.set_xlabel(r"True $\log_{10}(T_{1/2} / \mathrm{s})$ (RadioactiveDecay6.1.2)")
    ax.set_ylabel(r"Predicted $\log_{10}(T_{1/2} / \mathrm{s})$")
    ax.set_title("c. Half-Life Prediction: Random CV vs SHE Extrapolation")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(alpha=0.3)

    # (d) Exploratory ensemble Island-of-Stability map (explicitly labeled extrapolation!)
    ax = axes[1, 1]
    im = ax.imshow(
        map_mean, origin="lower", aspect="auto", cmap="viridis",
        extent=[n_grid[0] - 0.5, n_grid[-1] + 0.5, z_grid[0] - 0.5, z_grid[-1] + 0.5],
        vmin=-6, vmax=4,
    )
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label(r"Ensemble $\log_{10}(T_{1/2}/\mathrm{s})$ (extrap.)")
    # Overlay known real nuclides from RadioactiveDecay6.1.2
    kz = [r["Z"] for r in decay_recs if 108 <= r["Z"] <= 122 and 168 <= r["N"] <= 190]
    kn = [r["N"] for r in decay_recs if 108 <= r["Z"] <= 122 and 168 <= r["N"] <= 190]
    ax.scatter(kn, kz, s=22, facecolors="none", edgecolors="white", linewidths=1.0, label="Known (G4 RDM6.1.2)")
    ax.axvline(184, color="red", ls="--", lw=1.0, alpha=0.8, label="N=184")
    ax.axhline(114, color="orange", ls=":", lw=1.0, alpha=0.9, label="Z=114")
    ax.axhline(120, color="cyan", ls=":", lw=1.0, alpha=0.9, label="Z=120")
    ax.set_xlabel("Neutron Number $N$")
    ax.set_ylabel("Proton Number $Z$")
    ax.set_title("d. Exploratory ML Half-Life Extrapolation (Not Exp.!)")
    ax.legend(fontsize=6.8, loc="upper left", framealpha=0.8)

    fig.tight_layout()
    out_fig = fig_dir / "ml_geant4_nuclide_analysis.png"
    fig.savefig(out_fig, dpi=160)
    plt.close(fig)
    print(f"\nSaved {out_json} and {out_fig}")


if __name__ == "__main__":
    main()
