#!/usr/bin/env python3
"""
1. Unconstrained statistical diagnosis of the Stage-1 calibration conflict
   (Simpson's paradox / omitted-variable confounding by isospin asymmetry,
   A^(-1/3) shell spacing, and local Fermi-surface gaps — ZERO sign forcing!).
2. Systematic numerical convergence tests for:
   - Woods-Saxon radial grid (n_grid) and box radius (r_max) on 304_120
   - Self-consistent NL3 RMF basis/grid (n_shells, n_grid) on 208Pb and 304_120
   - 2D (beta_2, beta_3) Dijkstra least-action WKB grid on 304_120 and 310_126

Outputs JSON diagnostics and two publication-grade figures. Zero mock data.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from shell_and_barrier import WoodsSaxonParams, liquid_drop_fissility, solve_spherical_levels
from rmf_solver import RMFParams, solve_rmf_spherical
from unified_calibration_and_2dwkb import solve_2d_least_action_wkb


def ols_full(X: np.ndarray, y: np.ndarray, names: List[str]) -> Dict:
    """Unconstrained OLS with SEs, R^2, adj-R^2, RMSE, and LOO-CV RMSE."""
    n, k = X.shape
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    res = y - yhat
    ss_res = float(np.sum(res ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / max(1, n - k)
    rmse = math.sqrt(ss_res / n)
    dof = max(1, n - k)
    cov = (ss_res / dof) * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    loo = []
    for i in range(n):
        m = np.ones(n, dtype=bool)
        m[i] = False
        bi, _, _, _ = np.linalg.lstsq(X[m], y[m], rcond=None)
        loo.append(float(y[i] - X[i] @ bi))
    rmse_loo = math.sqrt(float(np.mean(np.array(loo) ** 2)))
    # Condition number of X (excluding trivial scale via column norms)
    norms = np.linalg.norm(X, axis=0)
    Xn = X / np.where(norms > 0, norms, 1.0)
    cond = float(np.linalg.cond(Xn))
    return {
        "params": {nm: {"est": round(float(b), 4), "se": round(float(s), 4)} for nm, b, s in zip(names, beta, se)},
        "R2": round(r2, 4),
        "adj_R2": round(adj_r2, 4),
        "RMSE": round(rmse, 4),
        "LOO_RMSE": round(rmse_loo, 4),
        "cond": round(cond, 2),
        "_beta": beta,
    }


def main() -> None:
    base = Path(__file__).resolve().parent
    res_dir = base / "results"
    fig_dir = base / "figures"
    res_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    rmf_data = json.loads((res_dir / "rmf_nl3_results.json").read_text(encoding="utf-8"))
    p_uni = WoodsSaxonParams.universal_cwiok_1987()

    # =========================================================================
    # 1. UNCONSTRAINED CALIBRATION DIAGNOSIS (NO FORCED POSITIVITY!)
    # =========================================================================
    print("=== 1. Unconstrained Calibration Conflict Diagnosis ===")
    train_names = ["16O", "40Ca", "48Ca", "56Ni", "90Zr", "100Sn", "132Sn", "208Pb"]
    test_names = ["298Fl", "304_120", "310_126"]

    def build_row(row: Dict) -> Dict:
        z, a = row["Z"], row["A"]
        n = a - z
        hw = 41.0 * (a ** (-1.0 / 3.0))
        rp = solve_spherical_levels(z, a, "p", p_uni)
        rn = solve_spherical_levels(z, a, "n", p_uni)
        s_ws = -(rp["strutinsky_dE_MeV"] + rn["strutinsky_dE_MeV"])
        gp = row["proton_gaps"]["target_gap_MeV"] or 0.0
        gn = row["neutron_gaps"]["target_gap_MeV"] or 0.0
        return {
            "Z": z, "N": n, "A": a,
            "hw_MeV": hw,
            "asym": (n - z) / a,
            "d_mis": row["mismatch_1_minus_O2"],
            "core_rev": row["core_rev_ratio"],
            "gap_sum_norm": (gp + gn) / hw,
            "S_ws_MeV": s_ws,
            "S_ws_norm": s_ws / hw,
            "S_rmf_ldm_MeV": row["B_over_A_MeV"] * a - liquid_drop_fissility(z, a)["B_LDM_MeV"],
        }

    tr_rows = [build_row(rmf_data["benchmarks"][nm]) for nm in train_names]
    te_rows = [build_row(rmf_data["superheavy"][nm]) for nm in test_names]

    # Check exact pairwise correlations exposing Simpson's paradox!
    def corr(k1: str, k2: str, rows: List[Dict]) -> float:
        a = np.array([r[k1] for r in rows])
        b = np.array([r[k2] for r in rows])
        return float(np.corrcoef(a, b)[0, 1])

    corrs = {
        "d_mis_vs_asym": round(corr("d_mis", "asym", tr_rows), 4),
        "d_mis_vs_S_ws": round(corr("d_mis", "S_ws_MeV", tr_rows), 4),
        "d_mis_vs_S_ws_norm": round(corr("d_mis", "S_ws_norm", tr_rows), 4),
        "asym_vs_S_ws": round(corr("asym", "S_ws_MeV", tr_rows), 4),
        "core_rev_vs_S_ws": round(corr("core_rev", "S_ws_MeV", tr_rows), 4),
        "gap_sum_norm_vs_S_ws_norm": round(corr("gap_sum_norm", "S_ws_norm", tr_rows), 4),
        "A_vs_S_rmf_ldm": round(corr("A", "S_rmf_ldm_MeV", tr_rows), 4),
    }
    print("  Pairwise correlations on 8 benchmarks (exposing confounding!):")
    for k, v in corrs.items():
        print(f"    {k:28s}: r = {v:+.4f}")

    # Test 5 unconstrained model specifications
    models = {}

    def eval_spec(label: str, feat_fn, feat_names: List[str], y_key: str):
        Xtr = np.array([feat_fn(r) for r in tr_rows])
        ytr = np.array([r[y_key] for r in tr_rows])
        fit = ols_full(Xtr, ytr, feat_names)
        b = fit.pop("_beta")
        oos = []
        for nm, r in zip(test_names, te_rows):
            yp = float(np.array(feat_fn(r)) @ b)
            yt = r[y_key]
            oos.append({"nucleus": nm, "true": round(yt, 4), "pred": round(yp, 4), "err": round(yp - yt, 4)})
        fit["target"] = y_key
        fit["oos"] = oos
        fit["oos_RMSE"] = round(math.sqrt(float(np.mean([(o["err"]) ** 2 for o in oos]))), 4)
        models[label] = fit
        p_str = ", ".join(f"{k}={v['est']:+.2f}±{v['se']:.2f}" for k, v in fit["params"].items())
        print(f"  [{label}] R2={fit['R2']:.3f} adjR2={fit['adj_R2']:.3f} LOO={fit['LOO_RMSE']:.3f} OOS={fit['oos_RMSE']:.3f} | {p_str}")

    eval_spec("M1_orig_S", lambda r: [1.0, -r["d_mis"], -r["core_rev"]],
              ["S_max", "c_mis", "c_core"], "S_ws_MeV")
    eval_spec("M2_dimless_S_hw", lambda r: [1.0, -r["d_mis"], -r["core_rev"]],
              ["s_max", "c_mis", "c_core"], "S_ws_norm")
    eval_spec("M3_deconf_asym", lambda r: [1.0, -r["d_mis"], -r["core_rev"], r["asym"]],
              ["s_max", "c_mis", "c_core", "c_asym"], "S_ws_norm")
    eval_spec("M4_fermi_gap_only", lambda r: [1.0, r["gap_sum_norm"]],
              ["s0", "c_gap"], "S_ws_norm")
    eval_spec("M5_gap_plus_density", lambda r: [1.0, r["gap_sum_norm"], -r["d_mis"], -r["core_rev"]],
              ["s0", "c_gap", "c_mis", "c_core"], "S_ws_norm")
    # Also test N=Z vs N>Z subset diagnostic (why M1 flipped sign!)
    nz_eq = [r for r in tr_rows if r["N"] == r["Z"]]
    nz_gt = [r for r in tr_rows if r["N"] > r["Z"]]
    subset_diag = {
        "N_eq_Z_nuclei": [nm for nm, r in zip(train_names, tr_rows) if r["N"] == r["Z"]],
        "N_eq_Z_mean_dmis": round(float(np.mean([r["d_mis"] for r in nz_eq])), 6),
        "N_eq_Z_mean_S_ws": round(float(np.mean([r["S_ws_MeV"] for r in nz_eq])), 3),
        "N_gt_Z_nuclei": [nm for nm, r in zip(train_names, tr_rows) if r["N"] > r["Z"]],
        "N_gt_Z_mean_dmis": round(float(np.mean([r["d_mis"] for r in nz_gt])), 6),
        "N_gt_Z_mean_S_ws": round(float(np.mean([r["S_ws_MeV"] for r in nz_gt])), 3),
    }
    print(f"  [Subset] N=Z mean d_mis={subset_diag['N_eq_Z_mean_dmis']:.5f}, mean S={subset_diag['N_eq_Z_mean_S_ws']:.2f} MeV")
    print(f"  [Subset] N>Z mean d_mis={subset_diag['N_gt_Z_mean_dmis']:.5f}, mean S={subset_diag['N_gt_Z_mean_S_ws']:.2f} MeV")

    # =========================================================================
    # 2. THREE-WAY NUMERICAL CONVERGENCE TESTS
    # =========================================================================
    print("\n=== 2a. Woods-Saxon Radial Grid & Box Size Convergence (304_120, Univ-1987) ===")
    ws_conv = []
    for ng in [300, 500, 800, 1100, 1600, 2200]:
        rp = solve_spherical_levels(120, 304, "p", p_uni, r_max=22.0, n_grid=ng)
        rn = solve_spherical_levels(120, 304, "n", p_uni, r_max=22.0, n_grid=ng)
        gz = {g["number"]: g["gap_MeV"] for g in rp["gaps"]}
        gn = {g["number"]: g["gap_MeV"] for g in rn["gaps"]}
        rr = np.array(rp["density_profile"]["r_fm"]); rh = np.array(rp["density_profile"]["rho_fm3"])
        dr = np.gradient(rh, rr)
        cm = (rr >= 2.0) & (rr <= 4.5); sm = (rr >= 6.0) & (rr <= 9.0)
        rev = abs(max(0.0, float(np.max(dr[cm]))) / float(np.min(dr[sm])))
        row = {
            "n_grid": ng, "dr_fm": round(22.0 / (ng + 1), 5),
            "S_MeV": round(-(rp["strutinsky_dE_MeV"] + rn["strutinsky_dE_MeV"]), 5),
            "dZ114": gz.get(114, 0.0), "dZ120": gz.get(120, 0.0), "dN184": gn.get(184, 0.0),
            "core_rev": round(rev, 5),
        }
        ws_conv.append(row)
        print(f"  n_grid={ng:4d} (dr={row['dr_fm']:.4f} fm) | S={row['S_MeV']:.4f} dZ114={row['dZ114']:.4f} dZ120={row['dZ120']:.4f} dN184={row['dN184']:.4f} coreRev={row['core_rev']:.4f}")

    ws_box_conv = []
    for rmax in [18.0, 22.0, 26.0]:
        ng = int(round(50 * rmax))  # keep dr = 0.02 fm fixed
        rp = solve_spherical_levels(120, 304, "p", p_uni, r_max=rmax, n_grid=ng)
        rn = solve_spherical_levels(120, 304, "n", p_uni, r_max=rmax, n_grid=ng)
        ws_box_conv.append({
            "r_max_fm": rmax, "n_grid": ng,
            "S_MeV": round(-(rp["strutinsky_dE_MeV"] + rn["strutinsky_dE_MeV"]), 5),
            "dZ120": {g["number"]: g["gap_MeV"] for g in rp["gaps"]}.get(120, 0.0),
            "dN184": {g["number"]: g["gap_MeV"] for g in rn["gaps"]}.get(184, 0.0),
        })
        print(f"  box r_max={rmax:4.1f} fm (n_grid={ng:4d}) | S={ws_box_conv[-1]['S_MeV']:.4f} dZ120={ws_box_conv[-1]['dZ120']:.4f} dN184={ws_box_conv[-1]['dN184']:.4f}")

    print("\n=== 2b. Self-Consistent NL3 RMF Basis & Grid Convergence (304_120 & 208Pb) ===")
    rmf_p = RMFParams.nl3()
    rmf_conv_304 = []
    rmf_conv_208 = []
    for nsh, ng, rm in [(10, 400, 17.0), (12, 520, 18.0), (14, 640, 18.0), (16, 760, 19.0)]:
        r304 = solve_rmf_spherical(120, 304, rmf_p, n_shells=nsh, r_max=rm, n_grid=ng, max_iter=350, mix=0.30, tol=5e-4)
        rmf_conv_304.append({
            "n_shells": nsh, "n_grid": ng, "r_max": rm, "conv": r304["converged"],
            "B_over_A": r304["B_over_A_MeV"], "r_ch": r304["r_ch_fm"],
            "M_star_over_M": r304["M_star_over_M_center"],
            "dZ120": r304["proton_gaps"]["target_gap_MeV"],
            "dN184": r304["neutron_gaps"]["target_gap_MeV"],
            "core_rev": r304["core_rev_ratio"],
        })
        print(f"  304_120 (Nsh={nsh:2d}, Ng={ng:3d}, R={rm:.0f}) | conv={str(r304['converged']):5s} B/A={r304['B_over_A_MeV']:.4f} r_ch={r304['r_ch_fm']:.4f} dZ={r304['proton_gaps']['target_gap_MeV']} dN={r304['neutron_gaps']['target_gap_MeV']} coreRev={r304['core_rev_ratio']:.4f}")
        r208 = solve_rmf_spherical(82, 208, rmf_p, n_shells=nsh, r_max=rm, n_grid=ng, max_iter=350, mix=0.35, tol=5e-4)
        rmf_conv_208.append({
            "n_shells": nsh, "n_grid": ng, "r_max": rm, "conv": r208["converged"],
            "B_over_A": r208["B_over_A_MeV"], "r_ch": r208["r_ch_fm"],
            "M_star_over_M": r208["M_star_over_M_center"],
        })

    print("\n=== 2c. 2D (beta_2, beta_3) Dijkstra Least-Action WKB Grid Convergence ===")
    ld_304 = liquid_drop_fissility(120, 304)
    a_304 = 0.4 * (ld_304["E_C0_MeV"] - 2.0 * ld_304["E_S0_MeV"])
    s_304 = 4.91  # Univ-1987
    ld_310 = liquid_drop_fissility(126, 310)
    a_310 = 0.4 * (ld_310["E_C0_MeV"] - 2.0 * ld_310["E_S0_MeV"])
    s_310 = 1.77  # Univ-1987
    wkb_conv = []
    for nb2, nb3 in [(41, 29), (61, 41), (91, 61), (121, 81), (161, 107)]:
        o304 = solve_2d_least_action_wkb(s_304, a_304, n_b2=nb2, n_b3=nb3)["stats"]
        o310 = solve_2d_least_action_wkb(s_310, a_310, n_b2=nb2, n_b3=nb3)["stats"]
        row = {
            "grid": f"{nb2}x{nb3}", "n_b2": nb2, "n_b3": nb3,
            "304_B2D": o304["B_2D_least_action_MeV"], "304_SWKB_1D": o304["S_WKB_1D"], "304_SWKB_2D": o304["S_WKB_2D"],
            "310_B2D": o310["B_2D_least_action_MeV"], "310_SWKB_1D": o310["S_WKB_1D"], "310_SWKB_2D": o310["S_WKB_2D"],
        }
        wkb_conv.append(row)
        print(f"  {nb2:3d}x{nb3:3d} | 304_120: B2D={row['304_B2D']:.3f} S1D={row['304_SWKB_1D']:.3f} S2D={row['304_SWKB_2D']:.3f} | 310_126: B2D={row['310_B2D']:.3f} S1D={row['310_SWKB_1D']:.3f} S2D={row['310_SWKB_2D']:.3f}")

    # Save complete JSON report
    out = {
        "calibration_diagnosis": {
            "correlations": corrs,
            "subset_simpsons_paradox": subset_diag,
            "models": models,
        },
        "convergence": {
            "woods_saxon_grid_304_120": ws_conv,
            "woods_saxon_box_304_120": ws_box_conv,
            "rmf_nl3_304_120": rmf_conv_304,
            "rmf_nl3_208Pb": rmf_conv_208,
            "wkb_2d_grid": wkb_conv,
        },
    }
    out_json = res_dir / "calibration_and_convergence.json"
    out_json.write_text(json.dumps(out, indent=2), encoding="utf-8")

    # =========================================================================
    # FIGURE A: Calibration Conflict Diagnosis (Simpson's Paradox & Models)
    # =========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.3))
    ax = axes[0]
    for grp, col, mk, lbl in [(nz_eq, "#1f4e79", "o", "N = Z (0 skin, small d_mis)"),
                               (nz_gt, "#d95f02", "s", "N > Z (neutron skin, larger d_mis)")]:
        ax.scatter([r["d_mis"] for r in grp], [r["S_ws_norm"] for r in grp], s=65, c=col, marker=mk, label=lbl, zorder=4)
    for nm, r in zip(train_names, tr_rows):
        ax.annotate(nm, (r["d_mis"], r["S_ws_norm"]), textcoords="offset points", xytext=(4, 3), fontsize=7.2)
    # Also plot held-out superheavy nuclei
    ax.scatter([r["d_mis"] for r in te_rows], [r["S_ws_norm"] for r in te_rows], s=75, c="#b91c1c", marker="^", label="Held-out SHE", zorder=5)
    for nm, r in zip(test_names, te_rows):
        ax.annotate(nm, (r["d_mis"], r["S_ws_norm"]), textcoords="offset points", xytext=(4, -9), fontsize=7.0, color="#b91c1c")
    ax.set_xlabel(r"Density Mismatch $\delta_{\mathrm{mis}} = 1 - \mathcal{O}_{pn}^2$")
    ax.set_ylabel(r"Dimensionless Shell Depth $S / \hbar\omega_0$")
    ax.set_ylim(-0.08, 2.65)
    ax.set_title(f"a. Simpson's Paradox Confounding ($r_{{\\delta,I}}={corrs['d_mis_vs_asym']:+.2f}$)")
    ax.legend(fontsize=7.0, loc="upper left", ncol=1)
    ax.grid(alpha=0.3)

    ax = axes[1]
    mlabs = ["M1\norig S", "M2\nS/hw", "M3\n+asym", "M4\ngap only", "M5\ngap+dens"]
    mkeys = ["M1_orig_S", "M2_dimless_S_hw", "M3_deconf_asym", "M4_fermi_gap_only", "M5_gap_plus_density"]
    r2s = [models[k]["R2"] for k in mkeys]
    adj = [models[k]["adj_R2"] for k in mkeys]
    xp = np.arange(len(mlabs))
    ax.bar(xp - 0.18, r2s, 0.35, label=r"$R^2$ (train)", color="#2b6cb0")
    ax.bar(xp + 0.18, adj, 0.35, label=r"Adjusted $R^2$", color="#90cdf4", edgecolor="#2b6cb0")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.set_xticks(xp); ax.set_xticklabels(mlabs, fontsize=8)
    ax.set_ylim(-0.6, 1.05)
    ax.set_ylabel("Goodness of Fit")
    ax.set_title("b. Unconstrained Model Comparison (n=8 Benchmarks)")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(fig_dir / "calibration_diagnosis.png", dpi=160)
    plt.close(fig)

    # =========================================================================
    # FIGURE B: 3-Way Numerical Convergence (WS, RMF NL3, 2D WKB)
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.1))

    # (a) Woods-Saxon radial grid convergence on 304_120
    ax = axes[0]
    ngs = [r["n_grid"] for r in ws_conv]
    s_ref = ws_conv[-1]["S_MeV"]
    ax.semilogy(ngs[:-1], [max(1e-6, abs(r["S_MeV"] - s_ref)) for r in ws_conv[:-1]], "o-", label=r"$|S - S_{2200}|$ (MeV)")
    ax.semilogy(ngs[:-1], [max(1e-6, abs(r["dZ120"] - ws_conv[-1]["dZ120"])) for r in ws_conv[:-1]], "s--", label=r"$|\Delta Z_{120} - \Delta Z_{120,2200}|$")
    ax.semilogy(ngs[:-1], [max(1e-6, abs(r["dN184"] - ws_conv[-1]["dN184"])) for r in ws_conv[:-1]], "^:", label=r"$|\Delta N_{184} - \Delta N_{184,2200}|$")
    ax.set_xlabel(r"Woods--Saxon Grid Points $N_{\mathrm{grid}}$")
    ax.set_ylabel("Abs. Error vs Finest Grid (MeV)")
    ax.set_title(r"a. WS Radial Grid Convergence ($^{304}120$)")
    ax.legend(fontsize=7.2)
    ax.grid(True, which="both", alpha=0.3)

    # (b) RMF NL3 basis/grid convergence on 304_120
    ax = axes[1]
    nshs = [r["n_shells"] for r in rmf_conv_304]
    ba_ref = rmf_conv_304[-1]["B_over_A"]
    ax.plot(nshs, [r["B_over_A"] for r in rmf_conv_304], "o-", lw=1.8, color="#1f4e79", label=r"$B/A$ (MeV/nuc)")
    ax2 = ax.twinx()
    ax2.plot(nshs, [r["core_rev"] * 100.0 for r in rmf_conv_304], "s--", lw=1.7, color="#d95f02", label="Core reversal (%)")
    ax.set_xticks(nshs)
    ax.set_xlabel(r"Dirac--HO Basis Shells $N_{\mathrm{sh}}$")
    ax.set_ylabel(r"$B/A$ (MeV/nucleon)", color="#1f4e79")
    ax2.set_ylabel("Core / Surface $|d\\rho_p/dr|$ (%)", color="#d95f02")
    ax.set_title(r"b. NL3 RMF Basis Convergence ($^{304}120$)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, fontsize=7.2, loc="center right")
    ax.grid(alpha=0.3)

    # (c) 2D Dijkstra WKB grid convergence
    ax = axes[2]
    nb2s = [r["n_b2"] for r in wkb_conv]
    ax.plot(nb2s, [r["304_SWKB_2D"] for r in wkb_conv], "o-", lw=1.8, color="#2b83ba", label=r"$^{304}120$: $S_{\mathrm{WKB}}^{\mathrm{2D}}$")
    ax.plot(nb2s, [r["304_B2D"] for r in wkb_conv], "s--", lw=1.6, color="#4d9221", label=r"$^{304}120$: $B_{\mathrm{2D}}$ (MeV)")
    ax.plot(nb2s, [r["310_B2D"] for r in wkb_conv], "^:", lw=1.6, color="#b91c1c", label=r"$^{310}126$: $B_{\mathrm{2D}}$ (MeV)")
    ax.set_xticks(nb2s)
    ax.set_xlabel(r"2D PES Grid Resolution $N_{\beta_2}$ ($N_{\beta_3}\approx 0.67 N_{\beta_2}$)")
    ax.set_ylabel("Action $S_{\\mathrm{WKB}}$ / Barrier (MeV)")
    ax.set_title("c. 2D Least-Action WKB Grid Convergence")
    ax.legend(fontsize=7.2, loc="center right")
    ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(fig_dir / "numerical_convergence_3panel.png", dpi=160)
    plt.close(fig)

    print(f"\nSaved {out_json} and both diagnostic figures!")


if __name__ == "__main__":
    main()
