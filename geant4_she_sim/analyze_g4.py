#!/usr/bin/env python3
"""
Analyze real Geant4 11.3.2 Monte Carlo CSV outputs from she_sim and produce
quantitative summary JSON + publication-quality plots. Zero hardcoded data.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def load_csv(path: Path) -> Dict[str, np.ndarray]:
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows: List[Dict[str, str]] = list(reader)
    if not rows:
        raise ValueError(f"Empty CSV: {path}")
    return {k: np.array([float(r[k]) for r in rows], dtype=float) for k in rows[0].keys()}


def main() -> None:
    base = Path(__file__).resolve().parent
    res_dir = base / "results"
    fig_dir = base / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = {}

    # 1. Beam slowing & straggling
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    for idx, (fname, label, e0, m1, m2, q_fus) in enumerate([
        ("beam_50Ti_244Pu.csv", "50Ti + 244PuO2 (LBNL Benchmark)", 285.0, 49.94479, 244.0642, -179.77),
        ("beam_50Ti_249Cf.csv", "50Ti + 249Cf2O3 (Element 120)", 300.0, 49.94479, 249.0748, -196.91),
    ]):
        p = res_dir / fname
        if not p.exists():
            continue
        d = load_csv(p)
        mask = d["survived"] > 0.5
        e_ti = d["E_after_Ti_MeV"][mask]
        e_mid = d["E_mid_target_MeV"][mask]
        e_exit = d["E_exit_target_MeV"][mask]
        e_he = d["E_after_He_MeV"][mask]
        th = d["theta_exit_deg"][mask]

        # Convert lab center energy to exact CM and excitation energy E*
        e_cm_mid = e_mid * (m2 / (m1 + m2))
        e_star_mid = e_cm_mid + q_fus

        summary[fname.replace(".csv", "")] = {
            "n_total": int(len(d["event_id"])),
            "n_survived": int(np.sum(mask)),
            "E0_MeV": e0,
            "dE_Ti_mean_MeV": round(float(e0 - np.mean(e_ti)), 3),
            "dE_Ti_std_MeV": round(float(np.std(e_ti)), 3),
            "E_mid_mean_MeV": round(float(np.mean(e_mid)), 3),
            "E_mid_std_MeV": round(float(np.std(e_mid)), 3),
            "dE_target_mean_MeV": round(float(np.mean(e_ti - e_exit)), 3),
            "E_exit_mean_MeV": round(float(np.mean(e_exit)), 3),
            "E_after_He_mean_MeV": round(float(np.mean(e_he)), 3) if np.any(e_he > 0) else 0.0,
            "E_cm_mid_mean_MeV": round(float(np.mean(e_cm_mid)), 3),
            "E_cm_mid_std_MeV": round(float(np.std(e_cm_mid)), 3),
            "E_star_mid_mean_MeV": round(float(np.mean(e_star_mid)), 3),
            "E_star_mid_std_MeV": round(float(np.std(e_star_mid)), 3),
            "theta_exit_mean_deg": round(float(np.mean(th)), 3),
            "theta_exit_std_deg": round(float(np.std(th)), 3),
        }

        ax = axes[idx]
        ax.hist(e_ti, bins=40, alpha=0.55, label=f"After 2.1 um Ti ({np.mean(e_ti):.1f} MeV)")
        ax.hist(e_mid, bins=40, alpha=0.65, label=f"Mid-target ({np.mean(e_mid):.1f} MeV)")
        ax.hist(e_exit, bins=40, alpha=0.55, label=f"Exit target ({np.mean(e_exit):.1f} MeV)")
        ax.set_xlabel("50Ti Kinetic Energy (MeV)")
        ax.set_ylabel("Counts (Geant4 Events)")
        ax.set_title(f"{label}\nE_cm={np.mean(e_cm_mid):.2f}+/-{np.std(e_cm_mid):.2f} MeV, E*={np.mean(e_star_mid):.2f} MeV")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(fig_dir / "g4_beam_energy_loss.png", dpi=160)
    plt.close(fig)

    # 2. Recoil implantation depth + Alpha detection spectrum
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
    pr = res_dir / "recoil_296_120.csv"
    if pr.exists():
        dr = load_csv(pr)
        m = dr["stopped_in_dssd"] > 0.5
        depth = dr["depth_um"][m]
        lat = dr["lateral_um"][m]
        edep = dr["E_dep_Si_MeV"][m]
        summary["recoil_296_120"] = {
            "n_total": int(len(dr["event_id"])),
            "n_stopped": int(np.sum(m)),
            "depth_mean_um": round(float(np.mean(depth)), 3),
            "depth_std_um": round(float(np.std(depth)), 3),
            "lateral_mean_um": round(float(np.mean(lat)), 3),
            "E_dep_Si_mean_MeV": round(float(np.mean(edep)), 3),
        }
        ax = axes[0]
        ax.hist(depth, bins=40, color="#2b6cb0", alpha=0.8)
        ax.axvline(float(np.mean(depth)), color="red", linestyle="--", label=f"Mean = {np.mean(depth):.2f} +/- {np.std(depth):.2f} um")
        ax.set_xlabel("Implantation Depth in Si DSSD (um)")
        ax.set_ylabel("Counts (Geant4 Events)")
        ax.set_title("296_120 Recoil Stopping Range in Silicon (Geant4)")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)

    pa = res_dir / "alpha_11p4MeV_dssd.csv"
    if pa.exists():
        da = load_csv(pa)
        st = da["status"]
        n_tot = len(st)
        n_full = int(np.sum(st == 1))
        n_rec = int(np.sum(st == 2))
        n_miss = int(np.sum(st == 0))
        e_dssd = da["E_dssd_MeV"]
        e_sum = da["E_sum_MeV"]
        summary["alpha_11p4MeV_dssd"] = {
            "n_total": n_tot,
            "full_peak_pct": round(100.0 * n_full / n_tot, 3),
            "box_recon_pct": round(100.0 * n_rec / n_tot, 3),
            "total_eff_pct": round(100.0 * (n_full + n_rec) / n_tot, 3),
            "missed_pct": round(100.0 * n_miss / n_tot, 3),
            "full_peak_mean_MeV": round(float(np.mean(e_dssd[st == 1])), 4),
            "full_peak_std_MeV": round(float(np.std(e_dssd[st == 1])), 4),
        }
        ax = axes[1]
        ax.hist(e_dssd[e_dssd > 0.2], bins=80, alpha=0.65, label="DSSD only", log=True)
        ax.hist(e_sum[(st == 2) & (e_sum > 0.2)], bins=80, alpha=0.75, label="Box-reconstructed escapes", log=True)
        ax.set_xlabel("Detected Alpha Energy (MeV)")
        ax.set_ylabel("Counts (log scale)")
        ax.set_title(
            f"11.4 MeV Alpha in DSSD + Box Array\n"
            f"Full={100*n_full/n_tot:.1f}%, Recon={100*n_rec/n_tot:.1f}%, Total={100*(n_full+n_rec)/n_tot:.1f}%"
        )
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(fig_dir / "g4_recoil_and_alpha_dssd.png", dpi=160)
    plt.close(fig)

    # 3. 241Am Calibration
    pc = res_dir / "calib_241Am.csv"
    if pc.exists():
        dc = load_csv(pc)
        e_dssd = dc["E_dssd_MeV"]
        mask = (e_dssd > 5.3) & (e_dssd < 5.6)
        summary["calib_241Am"] = {
            "n_total": int(len(e_dssd)),
            "n_in_5p3_5p6_peak": int(np.sum(mask)),
            "peak_mean_MeV": round(float(np.mean(e_dssd[mask])), 4) if np.any(mask) else 0.0,
            "peak_std_MeV": round(float(np.std(e_dssd[mask])), 4) if np.any(mask) else 0.0,
        }

    out_json = res_dir / "g4_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    print(f"Saved Geant4 figures to {fig_dir}")


if __name__ == "__main__":
    main()
