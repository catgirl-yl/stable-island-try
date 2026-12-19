#!/usr/bin/env python3
"""
Cross-check the Lean-verified exact closed-form quartic Strutinsky barrier
formula against our actual numerical Woods-Saxon / Strutinsky / Myers-Swiatecki
outputs, and render the Island-of-Stability Phase Diagram figure.

Zero hardcoded shell corrections: reads physics_models/results/physics_summary.json.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def exact_bf(S: float, a: float, beta_s: float) -> tuple[float, float, float]:
    """
    Exact barrier height B_f, saddle deformation beta_*, and dimensionless
    stiffness ratio kappa = 4*S / (a*beta_s^2) for:
      U(beta) = -(a/2)*beta^2 - S*(1 - beta^2/beta_s^2)^2   (0 <= beta <= beta_s)
    Note: for subcritical nuclei (a <= 0), macroscopic restoring force adds +|a|*beta^2/2.
    """
    X = beta_s ** 2
    if a <= 0.0:
        # Subcritical LDM (x < 1): spherical shape already stable macroscopically;
        # barrier to beta_s is strictly S + |a|*X/2.
        return S + 0.5 * (-a) * X, beta_s, float("inf")
    kappa = (4.0 * S) / (a * X)
    if kappa <= 1.0:
        return 0.0, 0.0, kappa
    beta_star = beta_s * np.sqrt(1.0 - 1.0 / kappa)
    bf = S * ((1.0 - 1.0 / kappa) ** 2)
    return bf, beta_star, kappa


def main() -> None:
    base = Path(__file__).resolve().parent
    data = json.loads((base / "results" / "physics_summary.json").read_text(encoding="utf-8"))
    ld_map = {row["name"]: row for row in data["liquid_drop_fissility"]}

    beta_s_grid = [0.25, 0.30, 0.35]
    print("=== Exact Quartic Strutinsky Barrier Check (using real WS + MS numbers) ===")
    results = {}
    for nuc in ["298Fl", "304_120", "310_126"]:
        ld = ld_map[nuc]
        eS, eC, x = ld["E_S0_MeV"], ld["E_C0_MeV"], ld["fissility_x"]
        a = 0.4 * (eC - 2.0 * eS)  # (2/5)*(E_C - 2*E_S)
        results[nuc] = {"x": x, "a_MeV": round(a, 3), "models": {}}
        for mname in ["Bohr-Mottelson (1969)", "Universal (Cwiok 1987)", "Blomqvist-Wahlborn (1960)"]:
            S = -data["she_shell_gaps"][nuc][mname]["total_dE_shell_MeV"]
            entries = {}
            for bs in beta_s_grid:
                bf, bstar, kappa = exact_bf(S, a, bs)
                entries[f"bs_{bs:.2f}"] = {
                    "B_f_MeV": round(bf, 3),
                    "beta_star": round(bstar, 4),
                    "kappa": round(kappa, 3) if np.isfinite(kappa) else "inf",
                }
            results[nuc]["models"][mname] = {"S_MeV": round(S, 3), "barriers": entries}
            b30 = entries["bs_0.30"]
            print(f"  {nuc:7s} [{mname[:10]:10s}] x={x:.4f} a={a:+7.2f} S={S:5.2f} MeV | "
                  f"bs=0.30 -> B_f={b30['B_f_MeV']:5.2f} MeV, beta*={b30['beta_star']:.3f}, kappa={b30['kappa']}")

    # Plot 1: Phase diagram in (a*beta_s^2, S) plane + U(beta) profiles
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    # Left: exact phase diagram
    ax = axes[0]
    ax_vals = np.linspace(0.0, 25.0, 200)
    S_vals = np.linspace(0.0, 12.0, 200)
    AX, SS = np.meshgrid(ax_vals, S_vals)
    BF = np.where(4.0 * SS > AX, SS * ((1.0 - AX / np.maximum(4.0 * SS, 1e-9)) ** 2), 0.0)
    cs = ax.contourf(AX, SS, BF, levels=np.linspace(0, 12, 25), cmap="viridis")
    cbar = fig.colorbar(cs, ax=ax)
    cbar.set_label("Exact Barrier Height $B_f$ (MeV)")
    ax.plot(ax_vals, 0.25 * ax_vals, "r--", lw=2, label=r"Phase boundary: $4S = a\beta_s^2$ ($\kappa=1$)")

    # Plot real nuclei points (Universal WS and BM-1969, beta_s = 0.30)
    for nuc, marker, col in [("304_120", "o", "white"), ("310_126", "^", "orange")]:
        ld = ld_map[nuc]
        a = max(0.0, 0.4 * (ld["E_C0_MeV"] - 2.0 * ld["E_S0_MeV"]))
        ax_pt = a * (0.30 ** 2)
        for mname, short in [("Universal (Cwiok 1987)", "Univ"), ("Bohr-Mottelson (1969)", "BM")]:
            S_pt = -data["she_shell_gaps"][nuc][mname]["total_dE_shell_MeV"]
            ax.scatter([ax_pt], [S_pt], s=70, marker=marker, edgecolor="black", facecolor=col, zorder=5)
            ax.annotate(f"{nuc} ({short})", (ax_pt, S_pt), textcoords="offset points", xytext=(6, 4),
                        fontsize=7.5, color="white" if nuc == "304_120" else "yellow", fontweight="bold")
    ax.set_xlabel(r"Supercritical Coulomb Term $a\beta_s^2$ (MeV)")
    ax.set_ylabel(r"Shell-Correction Depth $S$ (MeV)")
    ax.set_title(r"Island-of-Stability Phase Diagram ($\kappa = 4S / a\beta_s^2$)")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_xlim(0, 18)
    ax.set_ylim(0, 12)

    # Right: Exact deformation energy curves U(beta) - U(0) for 310_126 (x=1.055, a>0!)
    ax = axes[1]
    beta = np.linspace(0.0, 0.36, 300)
    bs = 0.30
    ld_126 = ld_map["310_126"]
    a_126 = 0.4 * (ld_126["E_C0_MeV"] - 2.0 * ld_126["E_S0_MeV"])  # +35.28 MeV
    for label, S, ls in [
        (r"BM-1969 ($S=4.53$ MeV, $\kappa=5.71$)", -data["she_shell_gaps"]["310_126"]["Bohr-Mottelson (1969)"]["total_dE_shell_MeV"], "-"),
        (r"Univ-1987 ($S=1.77$ MeV, $\kappa=2.23$)", -data["she_shell_gaps"]["310_126"]["Universal (Cwiok 1987)"]["total_dE_shell_MeV"], "-."),
        (r"Critical threshold ($S_c=a\beta_s^2/4=0.79$ MeV)", 0.25 * a_126 * bs * bs, "--"),
        (r"Dissolved ($S=0.40$ MeV, $\kappa=0.50$)", 0.40, ":"),
    ]:
        phi = np.where(beta <= bs, (1.0 - (beta / bs) ** 2) ** 2, 0.0)
        U = -0.5 * a_126 * (beta ** 2) - S * phi
        ax.plot(beta, U - U[0], linestyle=ls, lw=1.8, label=label)
    ax.axhline(0.0, color="gray", lw=0.8, alpha=0.6)
    ax.set_xlabel(r"Quadrupole Deformation $\beta$")
    ax.set_ylabel(r"$U(\beta) - U(0)$ (MeV)")
    ax.set_title(r"Exact Quartic Strutinsky Curves: $^{310}126$ ($x=1.055, a=+35.3$ MeV)", fontsize=10.5)
    ax.legend(fontsize=7.5, loc="lower left")
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out_fig = base / "figures" / "island_phase_diagram.png"
    fig.savefig(out_fig, dpi=160)
    plt.close(fig)

    out_json = base / "results" / "paper_formula_check.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved {out_fig} and {out_json}")


if __name__ == "__main__":
    main()
