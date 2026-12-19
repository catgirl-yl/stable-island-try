#!/usr/bin/env python3
"""
Quantitative diagnostics and 4-panel figure illustrating the four newly
formalized physical extensions in lean_proofs/ExtendedSuperheavy.lean:
  (a) Triaxial (gamma) / octupole (beta_3) saddle lowering & Landau pitchfork
  (b) Dynamical pairing (Racah/BCS condensation & cranking WKB reduction)
  (c) Quasi-fission competition (real Z1*Z2 / Bass parameters & E* window model)
  (d) RMF density dependence & real radial gradient sign reversal in 304_120

Zero mock experimental data: 304_120 density & Bass parameters are computed
directly from the radial Woods-Saxon solver and physics_summary.json.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from shell_and_barrier import WoodsSaxonParams, solve_spherical_levels


def main() -> None:
    base = Path(__file__).resolve().parent
    fig_dir = base / "figures"
    res_dir = base / "results"
    fig_dir.mkdir(parents=True, exist_ok=True)

    phys = json.loads((res_dir / "physics_summary.json").read_text(encoding="utf-8"))
    pf = json.loads((res_dir / "paper_formula_check.json").read_text(encoding="utf-8"))
    b_ax_304 = pf["304_120"]["models"]["Universal (Cwiok 1987)"]["barriers"]["bs_0.30"]["B_f_MeV"]

    # Recompute real radial density of 304_120 (Univ-1987) to evaluate exact d(rho)/dr
    p_uni = WoodsSaxonParams.universal_cwiok_1987()
    res_p = solve_spherical_levels(120, 304, "p", p_uni)
    r = np.array(res_p["density_profile"]["r_fm"], dtype=float)
    rho_p = np.array(res_p["density_profile"]["rho_fm3"], dtype=float)
    drho_dr = np.gradient(rho_p, r)
    # Identify interior sign-reversal peak (r in [2.0, 4.5] fm) vs surface peak (r in [6.0, 9.0] fm)
    core_mask = (r >= 2.0) & (r <= 4.5)
    surf_mask = (r >= 6.0) & (r <= 9.0)
    max_core_grad = float(np.max(drho_dr[core_mask]))
    r_core_grad = float(r[core_mask][np.argmax(drho_dr[core_mask])])
    min_surf_grad = float(np.min(drho_dr[surf_mask]))
    r_surf_grad = float(r[surf_mask][np.argmin(drho_dr[surf_mask])])

    # Entrance-channel Coulomb repulsion Z1*Z2 and effective fissility proxy
    # chi_eff = Z1*Z2 / (A1^(1/3) + A2^(1/3))
    reactions = [
        ("48Ca+244Pu", 20, 48, 94, 244, "48Ca+244Pu->292Fl*"),
        ("50Ti+244Pu", 22, 50, 94, 244, "50Ti+244Pu->294Lv*"),
        ("50Ti+249Cf", 22, 50, 98, 249, "50Ti+249Cf->299_120*"),
    ]
    rx_stats = []
    for label, z1, a1, z2, a2, key in reactions:
        z1z2 = z1 * z2
        chi_eff = z1z2 / (a1 ** (1.0 / 3.0) + a2 ** (1.0 / 3.0))
        rk = phys["reaction_kinematics"][key]
        rx_stats.append({
            "reaction": label,
            "Z1Z2": z1z2,
            "chi_eff": round(chi_eff, 3),
            "V_Bass_MeV": rk["V_Bass_MeV"],
            "E_star_Bass_MeV": rk["E_star_at_Bass_MeV"],
        })

    # Racah seniority-0 pairing on a high-j shell (1j_15/2, pair degeneracy Omega = 8)
    omega = 8
    G = 0.25  # MeV representative pairing constant for A ~ 300 (~75/A)
    p_vals = np.arange(0, omega + 1)
    e_even = -G * p_vals * (omega - p_vals + 1)
    e_odd_block = -G * p_vals * (omega - p_vals)  # one blocked orbital -> Omega - 1

    # Summary JSON
    ext_summary = {
        "triaxial_octupole_baseline": {
            "nucleus": "304_120 (Univ-1987)",
            "B_axial_MeV": b_ax_304,
            "example_lowering_g1p5_k1p0_MeV": round(b_ax_304 - (1.5 ** 2) / (2.0 * 1.0), 3),
            "example_lowering_g2p0_k1p5_MeV": round(b_ax_304 - (2.0 ** 2) / (2.0 * 1.5), 3),
        },
        "pairing_racah_1j15_2": {
            "Omega": omega,
            "G_MeV": G,
            "max_condensation_at_p": int(np.argmin(e_even)),
            "max_condensation_MeV": round(float(np.min(e_even)), 4),
            "blocking_cost_at_half_fill_MeV": round(float(e_odd_block[4] - e_even[4]), 4),
        },
        "quasifission_entrance_channels": rx_stats,
        "rmf_304_120_gradient_reversal": {
            "r_core_max_fm": round(r_core_grad, 3),
            "max_positive_drho_dr_fm4": round(max_core_grad, 5),
            "r_surf_min_fm": round(r_surf_grad, 3),
            "min_negative_drho_dr_fm4": round(min_surf_grad, 5),
            "ratio_core_to_surf_abs": round(abs(max_core_grad / min_surf_grad), 4),
        },
    }
    out_json = res_dir / "extended_effects_summary.json"
    out_json.write_text(json.dumps(ext_summary, indent=2), encoding="utf-8")
    print(json.dumps(ext_summary, indent=2))

    # Build 4-panel Nature-style figure
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # (a) Octupole Landau pitchfork & triaxial barrier lowering
    ax = axes[0, 0]
    b3 = np.linspace(-0.45, 0.45, 300)
    lam = 60.0
    for alpha, label, ls in [
        (4.0, r"Symmetric ($\alpha_3 = +4 > 0$)", "--"),
        (0.0, r"Critical ($\alpha_3 = 0$)", ":"),
        (-4.0, r"Broken ($\alpha_3 = -4 < 0$, $\Delta B_3 = \alpha_3^2/4\lambda$)", "-"),
    ]:
        V = 0.5 * alpha * (b3 ** 2) + 0.25 * lam * (b3 ** 4)
        ax.plot(b3, V, ls=ls, lw=1.9, label=label)
    ax.axhline(0.0, color="gray", lw=0.7, alpha=0.6)
    ax.set_xlabel(r"Octupole Deformation $\beta_3$")
    ax.set_ylabel(r"Landau Energy $V(\beta_3)$ (MeV)")
    ax.set_title(r"a. Octupole Symmetry Breaking ($\beta_3$ Pitchfork)")
    ax.legend(fontsize=7.5, loc="upper center")
    ax.grid(alpha=0.3)

    # (b) Racah pairing condensation & odd-even blocking
    ax = axes[0, 1]
    ax.plot(p_vals, e_even, "o-", lw=1.8, label=r"Even ($v=0$): $-Gp(\Omega-p+1)$")
    ax.plot(p_vals, e_odd_block, "s--", lw=1.6, label=r"Odd blocked ($v=1$): $-Gp(\Omega-p)$")
    ax.set_xlabel(r"Number of Nucleon Pairs $p$ ($\Omega = 8$, $1j_{15/2}$)")
    ax.set_ylabel(r"Pairing Energy $E_{\mathrm{pair}}$ (MeV)")
    ax.set_title(r"b. Racah Pairing & Odd-Even Blocking ($G=0.25$ MeV)", fontsize=10.5)
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.3)

    # (c) Entrance-channel quasi-fission parameter Z1*Z2 & effective fissility
    ax = axes[1, 0]
    labels = [s["reaction"] for s in rx_stats]
    z1z2_vals = [s["Z1Z2"] for s in rx_stats]
    chi_vals = [s["chi_eff"] for s in rx_stats]
    xpos = np.arange(len(labels))
    bars = ax.bar(xpos, z1z2_vals, width=0.52, color=["#2b6cb0", "#d97706", "#b91c1c"], alpha=0.88)
    for b, zval, cval in zip(bars, z1z2_vals, chi_vals):
        ax.text(b.get_x() + b.get_width() / 2.0, zval + 18,
                f"$Z_1Z_2={zval}$\n($\\chi_{{\\mathrm{{eff}}}}={cval:.1f}$)",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylim(1500, 2380)
    ax.set_ylabel(r"Entrance Coulomb Product $Z_1 Z_2$")
    ax.set_title("c. Entrance-Channel Repulsion Driving Quasi-Fission")
    ax.grid(axis="y", alpha=0.3)

    # (d) REAL radial density gradient sign reversal in 304_120 (Univ-1987)
    ax = axes[1, 1]
    ax.plot(r, drho_dr, color="#1f4e79", lw=2.0, label=r"$d\rho_p/dr$ in $^{304}120$ (Univ-1987)")
    ax.axhline(0.0, color="black", lw=0.8, ls="--")
    ax.fill_between(r, 0, drho_dr, where=(drho_dr > 0), color="#d95f02", alpha=0.28,
                    label=f"Core reversal (+{max_core_grad:.4f} at {r_core_grad:.1f} fm)")
    ax.fill_between(r, 0, drho_dr, where=(drho_dr < 0) & (r > 5.0), color="#2b83ba", alpha=0.22,
                    label=f"Surface SO ({min_surf_grad:.4f} at {r_surf_grad:.1f} fm)")
    ax.set_xlim(0.5, 10.5)
    ax.set_xlabel(r"Radius $r$ (fm)")
    ax.set_ylabel(r"Proton Density Gradient $d\rho_p/dr$ ($\mathrm{fm}^{-4}$)")
    ax.set_title(r"d. $^{304}120$ Bubble-Core Spin-Orbit Gradient Reversal")
    ax.legend(fontsize=7.3, loc="lower left")
    ax.grid(alpha=0.3)

    fig.tight_layout()
    out_fig = fig_dir / "extended_effects_4panel.png"
    fig.savefig(out_fig, dpi=160)
    plt.close(fig)
    print(f"Saved {out_fig}")


if __name__ == "__main__":
    main()
