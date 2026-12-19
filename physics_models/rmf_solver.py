#!/usr/bin/env python3
"""
Genuine self-consistent spherical Relativistic Mean-Field (RMF) Dirac-Hartree
solver with the NL3 effective interaction (Lalazissis, Konig & Ring, PRC 55,
540 (1997)).

Solves the coupled radial Dirac equation (in an exact spherical harmonic
oscillator basis, free of fermion doubling / spurious states) and nonlinear
Klein-Gordon meson field equations (sigma, omega, rho, Coulomb) iteratively
to full self-consistency.

NO Woods-Saxon ansatz, NO ad hoc spin-orbit parameter, NO hardcoded energies:
effective mass M*(r), spin-orbit splitting, central density depressions
(bubbles), binding energies, charge radii, and single-particle shell gaps
emerge directly from covariant self-consistency.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import eigh, solve_banded
from scipy.special import eval_genlaguerre, gammaln

HBARC = 197.3269804  # MeV * fm
E2 = 1.439964547842567  # MeV * fm


@dataclass(frozen=True)
class RMFParams:
    name: str
    m_nuc: float     # MeV
    m_sigma: float   # MeV
    m_omega: float   # MeV
    m_rho: float     # MeV
    g_sigma: float
    g_omega: float
    g_rho: float
    g2_fm1: float    # fm^-1
    g3: float        # dimensionless

    @classmethod
    def nl3(cls) -> "RMFParams":
        # Lalazissis, Konig & Ring, Phys. Rev. C 55, 540 (1997)
        return cls(
            name="NL3",
            m_nuc=939.0,
            m_sigma=508.194,
            m_omega=782.501,
            m_rho=763.000,
            g_sigma=10.217,
            g_omega=12.868,
            g_rho=4.474,
            g2_fm1=-10.431,
            g3=-28.885,
        )


def _ho_radial_and_deriv(n_max: int, l: int, r: np.ndarray, b0: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Normalized 3D isotropic harmonic oscillator radial functions R_{nl}(r) and
    exact derivatives dR_{nl}/dr on radial grid r (fm) with length scale b0 (fm).
    Normalization: int_0^inf r^2 R_{nl}(r)^2 dr = 1.
    """
    xi = r / b0
    xi2 = xi * xi
    exp_half = np.exp(-0.5 * xi2)
    alpha = l + 0.5

    R = np.zeros((n_max + 1, len(r)), dtype=float)
    dR = np.zeros((n_max + 1, len(r)), dtype=float)
    for n in range(n_max + 1):
        log_norm = 0.5 * (math.log(2.0) + gammaln(n + 1.0) - gammaln(n + l + 1.5)) - 1.5 * math.log(b0)
        norm = math.exp(log_norm)
        L_n = eval_genlaguerre(n, alpha, xi2)
        dL_dxi = (-2.0 * xi * eval_genlaguerre(n - 1, alpha + 1.0, xi2)) if n >= 1 else np.zeros_like(xi)
        # R = norm * xi^l * exp(-xi^2/2) * L_n
        xi_l = xi ** l if l > 0 else np.ones_like(xi)
        R[n] = norm * xi_l * exp_half * L_n
        # dR/dxi = norm * exp(-xi^2/2) * [ l*xi^(l-1)*L_n - xi^(l+1)*L_n + xi^l * dL_dxi ]
        term1 = (l * (xi ** (l - 1)) * L_n) if l > 0 else np.zeros_like(xi)
        dR_dxi = norm * exp_half * (term1 - (xi_l * xi) * L_n + xi_l * dL_dxi)
        dR[n] = dR_dxi / b0
    return R, dR


def _solve_meson_kg(
    r: np.ndarray,
    dr: float,
    mass_fm1: float,
    rhs: np.ndarray,
    bc_r_inf: float = 0.0,
) -> np.ndarray:
    """
    Solve (-d^2/dr^2 + mass^2) u(r) = r * rhs(r) with u(0) = 0 and u(r_max) = bc_r_inf,
    returning phi(r) = u(r) / r.
    """
    n = len(r)
    inv_dr2 = 1.0 / (dr * dr)
    diag = np.full(n, 2.0 * inv_dr2 + mass_fm1 * mass_fm1)
    off = np.full(n - 1, -inv_dr2)
    b = r * rhs
    if bc_r_inf != 0.0:
        b[-1] += inv_dr2 * bc_r_inf

    ab = np.zeros((3, n), dtype=float)
    ab[0, 1:] = off
    ab[1, :] = diag
    ab[2, :-1] = off
    u = solve_banded((1, 1), ab, b, overwrite_ab=True, overwrite_b=True)
    return u / r


def _orbital_label(n_rad: int, kappa: int) -> str:
    letters = "spdfghijklmnoq"
    l = kappa if kappa > 0 else -kappa - 1
    j_two = 2 * abs(kappa) - 1
    l_ch = letters[l] if l < len(letters) else f"l{l}"
    return f"{n_rad}{l_ch}_{j_two}/2"


def solve_rmf_spherical(
    z: int,
    a: int,
    params: RMFParams | None = None,
    n_shells: int = 12,
    r_max: float = 16.0,
    n_grid: int = 640,
    max_iter: int = 120,
    mix: float = 0.28,
    tol: float = 2e-4,
    verbose: bool = False,
) -> Dict:
    """
    Self-consistently solve the spherical NL3 RMF equations for nucleus (Z, A).
    Uses uniform spherical occupation for partially filled last subshell
    (equal-filling approximation, standard for spherical RMF).
    """
    if params is None:
        params = RMFParams.nl3()
    n_neut = a - z
    M = params.m_nuc

    dr = r_max / n_grid
    r = np.linspace(dr, r_max, n_grid)
    # HO basis length scale (standard RING prescription: hbar*omega = 41 * A^(-1/3))
    hbar_w = 41.0 * (a ** (-1.0 / 3.0))
    b0 = HBARC / math.sqrt(M * hbar_w)

    mu_s = params.m_sigma / HBARC
    mu_w = params.m_omega / HBARC
    mu_r = params.m_rho / HBARC

    # Precompute HO basis & exact kinetic Dirac coupling blocks D_kappa for each kappa
    k_max = 10 if a >= 180 else 7
    kappas = [k for k in range(-k_max, k_max + 1) if k != 0]

    # Weight for trapezoidal integration of g*g' with dr
    w_r2 = (r * r) * dr
    w_r2[-1] *= 0.5

    basis = {}
    for kappa in kappas:
        l_up = kappa if kappa > 0 else -kappa - 1
        l_dn = kappa - 1 if kappa > 0 else -kappa
        # Exact kinetic balance: match lower-component oscillator shell to upper-component
        # (prevents spurious Dirac intruder states such as ghost 2i_13/2!).
        # For kappa < 0: l_dn = l_up + 1 => N_dn = 2*n_dn + l_up + 1, so n_dn = n_up.
        # For kappa > 0: l_dn = l_up - 1 => N_dn = 2*n_dn + l_up - 1, so n_dn = n_up + 1.
        n_up = max(6, (n_shells - l_up) // 2 + 2)
        n_dn = n_up if kappa < 0 else (n_up + 1)
        R_up, _ = _ho_radial_and_deriv(n_up, l_up, r, b0)
        R_dn, dR_dn = _ho_radial_and_deriv(n_dn, l_dn, r, b0)
        # Normalize R_up and R_dn on the discrete radial grid to eliminate any finite-box
        # Laguerre tail leakage at high n.
        n_up_norm = np.sqrt(np.sum((R_up * R_up) * w_r2[None, :], axis=1))
        n_dn_norm = np.sqrt(np.sum((R_dn * R_dn) * w_r2[None, :], axis=1))
        R_up = R_up / n_up_norm[:, None]
        R_dn = R_dn / n_dn_norm[:, None]
        dR_dn = dR_dn / n_dn_norm[:, None]
        # Operator on lower component f_m = r * R_dn:
        # -hbarc * (d/dr - kappa/r) (r * R_dn) = -hbarc * (r * dR_dn + (1 - kappa) * R_dn)
        op_f = -HBARC * (r[None, :] * dR_dn + (1.0 - kappa) * R_dn)
        # Matrix D_{nm} = int_0^inf r * R_up * op_f dr
        D = (R_up * (r * dr)[None, :]) @ op_f.T
        basis[kappa] = {
            "l_up": l_up,
            "l_dn": l_dn,
            "n_up_sz": n_up + 1,
            "n_dn_sz": n_dn + 1,
            "R_up": R_up,
            "R_dn": R_dn,
            "D": D,
            "deg": 2 * abs(kappa),
        }

    # Initial Woods-Saxon guess for scalar S(r) and vector V(r) potentials (MeV)
    r0 = 1.20 * (a ** (1.0 / 3.0))
    f_ws = 1.0 / (1.0 + np.exp(np.clip((r - r0) / 0.55, -50.0, 50.0)))
    S = -400.0 * f_ws
    V_w = +330.0 * f_ws
    V_r = np.zeros_like(r)
    # Initial Coulomb guess (uniform sphere)
    V_c = np.where(r <= r0, (z * E2 / (2.0 * r0)) * (3.0 - (r / r0) ** 2), z * E2 / r)
    sigma_fm1 = S / (params.g_sigma * HBARC)

    # Track convergence
    converged = False
    it_done = 0
    for it in range(1, max_iter + 1):
        it_done = it
        V_p = V_w - V_r + V_c
        V_n = V_w + V_r

        levels_p = []
        levels_n = []
        for isospin, V_tot, store in [("p", V_p, levels_p), ("n", V_n, levels_n)]:
            u_up = M + S + V_tot
            u_dn = -M - S + V_tot
            for kappa in kappas:
                b = basis[kappa]
                nu, nd = b["n_up_sz"], b["n_dn_sz"]
                R_up, R_dn, D = b["R_up"], b["R_dn"], b["D"]
                A_up = (R_up * (u_up * w_r2)[None, :]) @ R_up.T
                A_dn = (R_dn * (u_dn * w_r2)[None, :]) @ R_dn.T
                H = np.zeros((nu + nd, nu + nd), dtype=float)
                H[:nu, :nu] = A_up
                H[nu:, nu:] = A_dn
                H[:nu, nu:] = D
                H[nu:, :nu] = D.T
                evals, evecs = eigh(H)
                # Positive-energy (nucleon) spectrum has E > 0 (above Dirac sea at ~-M)
                pos_idx = np.where(evals > 0.0)[0]
                n_rad = 0
                for idx in pos_idx:
                    e_val = float(evals[idx])
                    # Keep bound states and quasi-bound proton states below the Coulomb barrier
                    if isospin == "n" and e_val > M + 2.0:
                        continue
                    if isospin == "p" and e_val > M + 22.0:
                        continue
                    n_rad += 1
                    vec = evecs[:, idx]
                    store.append({
                        "e": e_val,
                        "e_bind": e_val - M,
                        "kappa": kappa,
                        "deg": b["deg"],
                        "n_rad": n_rad,
                        "c_up": vec[:nu],
                        "c_dn": vec[nu:],
                    })

        levels_p.sort(key=lambda lv: lv["e"])
        levels_n.sort(key=lambda lv: lv["e"])

        # Build densities with equal-filling for any partially open last subshell
        def build_densities(levels: List[Dict], n_part: int):
            rho_v = np.zeros_like(r)
            rho_s = np.zeros_like(r)
            rem = float(n_part)
            e_sp_sum = 0.0
            occ_list = []
            for lv in levels:
                occ = min(float(lv["deg"]), rem)
                if occ <= 0.0:
                    break
                b = basis[lv["kappa"]]
                R_g = lv["c_up"] @ b["R_up"]  # G(r)/r
                R_f = lv["c_dn"] @ b["R_dn"]  # F(r)/r
                fac = occ / (4.0 * math.pi)
                rho_v += fac * (R_g * R_g + R_f * R_f)
                rho_s += fac * (R_g * R_g - R_f * R_f)
                e_sp_sum += occ * lv["e_bind"]
                occ_list.append((lv, occ))
                rem -= occ
            return rho_v, rho_s, e_sp_sum, occ_list

        rho_p, rho_sp, e_sp_p, occ_p = build_densities(levels_p, z)
        rho_n, rho_sn, e_sp_n, occ_n = build_densities(levels_n, n_neut)
        rho_v = rho_p + rho_n
        rho_s = rho_sp + rho_sn
        rho_3 = rho_n - rho_p

        # Solve Klein-Gordon equations for meson fields (exact NL3 nonlinear terms)
        rhs_s = -(params.g_sigma * rho_s + params.g2_fm1 * (sigma_fm1 ** 2) + params.g3 * (sigma_fm1 ** 3))
        sigma_new = _solve_meson_kg(r, dr, mu_s, rhs_s)
        omega_new = _solve_meson_kg(r, dr, mu_w, params.g_omega * rho_v)
        rho_new = _solve_meson_kg(r, dr, mu_r, params.g_rho * rho_3)
        # Coulomb: -d^2(r A0)/dr^2 = r * 4*pi*e^2 * rho_p -> V_c(r_max) = Z * e^2 / r_max
        # Wait: factor 4*pi because -nabla^2 A0 = 4*pi * e * rho_p in Gaussian units (e^2 = alpha*hbarc)
        V_c_new = _solve_meson_kg(r, dr, 0.0, 4.0 * math.pi * E2 * rho_p, bc_r_inf=z * E2)

        S_new = params.g_sigma * HBARC * sigma_new
        V_w_new = params.g_omega * HBARC * omega_new
        V_r_new = params.g_rho * HBARC * rho_new

        diff = float(np.max(np.abs(S_new - S)) + np.max(np.abs(V_w_new - V_w)) + np.max(np.abs(V_r_new - V_r)))
        if verbose and (it % 10 == 0 or it == 1):
            print(f"    iter {it:3d}: diff={diff:.5f} MeV, S(0)={S_new[0]:.1f}, V_w(0)={V_w_new[0]:.1f}")

        # Linear field mixing
        S = (1.0 - mix) * S + mix * S_new
        V_w = (1.0 - mix) * V_w + mix * V_w_new
        V_r = (1.0 - mix) * V_r + mix * V_r_new
        V_c = (1.0 - mix) * V_c + mix * V_c_new
        sigma_fm1 = S / (params.g_sigma * HBARC)

        if diff < tol and it >= 8:
            converged = True
            break

    # Final energies (standard NL3 functional)
    d3r = 4.0 * math.pi * w_r2
    e_field = -0.5 * float(np.sum(d3r * (S * rho_s + V_w * rho_v + V_r * rho_3 + V_c * rho_p)))
    e_nl = -HBARC * float(np.sum(d3r * ((1.0 / 6.0) * params.g2_fm1 * (sigma_fm1 ** 3) + 0.25 * params.g3 * (sigma_fm1 ** 4))))
    e_cm = 0.75 * hbar_w  # harmonic-oscillator center-of-mass correction
    e_tot = e_sp_p + e_sp_n + e_field + e_nl - e_cm
    b_per_a = -e_tot / a

    # RMS radii
    norm_p = float(np.sum(d3r * rho_p))
    norm_n = float(np.sum(d3r * rho_n))
    r_p = math.sqrt(float(np.sum(d3r * rho_p * r * r)) / norm_p)
    r_n = math.sqrt(float(np.sum(d3r * rho_n * r * r)) / norm_n)
    # Charge radius: r_ch = sqrt(r_p^2 + 0.64 fm^2) (standard proton finite size)
    r_ch = math.sqrt(r_p * r_p + 0.64)

    # Extract largest shell gaps & Fermi gaps
    def extract_gaps(levels: List[Dict], target: int) -> Dict:
        cum = 0
        gaps = []
        target_gap = None
        for i, lv in enumerate(levels):
            cum += lv["deg"]
            if i + 1 < len(levels):
                g = levels[i + 1]["e_bind"] - lv["e_bind"]
                entry = {
                    "number": cum,
                    "gap_MeV": round(float(g), 4),
                    "below": _orbital_label(lv["n_rad"], lv["kappa"]),
                    "above": _orbital_label(levels[i + 1]["n_rad"], levels[i + 1]["kappa"]),
                }
                gaps.append(entry)
                if cum == target:
                    target_gap = float(g)
        return {
            "target_gap_MeV": round(target_gap, 4) if target_gap is not None else None,
            "top_gaps": sorted(gaps, key=lambda x: -x["gap_MeV"])[:6],
        }

    gaps_p = extract_gaps(levels_p, z)
    gaps_n = extract_gaps(levels_n, n_neut)

    # Continuous proton-neutron density overlap cosine & core gradient reversal
    ip = float(np.sum(d3r * rho_p * rho_p))
    in_ = float(np.sum(d3r * rho_n * rho_n))
    ipn = float(np.sum(d3r * rho_p * rho_n))
    overlap_cos = ipn / math.sqrt(ip * in_)
    mismatch_deficit = 1.0 - overlap_cos * overlap_cos

    drho_p = np.gradient(rho_p, r)
    core_mask = (r >= 1.5) & (r <= 4.5)
    surf_mask = (r >= max(2.0, r_p - 0.5)) & (r <= r_p + 2.5)
    core_rev = max(0.0, float(np.max(drho_p[core_mask]))) if np.any(core_mask) else 0.0
    surf_min = float(np.min(drho_p[surf_mask])) if np.any(surf_mask) else -1e-9
    rev_ratio = abs(core_rev / surf_min) if surf_min < 0 else 0.0

    # Strutinsky-like effective mass & V-S spin-orbit source
    m_star_0 = (M + float(S[0])) / M
    v_minus_s = V_w - S
    v_plus_s = V_w + S

    # Subsample radial profile for JSON storage
    step = 8
    return {
        "nucleus": f"Z={z}, N={n_neut}, A={a}",
        "Z": z,
        "N": n_neut,
        "A": a,
        "model": params.name,
        "converged": converged,
        "iterations": it_done,
        "E_tot_MeV": round(e_tot, 4),
        "B_over_A_MeV": round(b_per_a, 4),
        "r_p_fm": round(r_p, 4),
        "r_n_fm": round(r_n, 4),
        "r_ch_fm": round(r_ch, 4),
        "skin_fm": round(r_n - r_p, 4),
        "M_star_over_M_center": round(m_star_0, 4),
        "S_0_MeV": round(float(S[0]), 2),
        "V_w_0_MeV": round(float(V_w[0]), 2),
        "V_plus_S_0_MeV": round(float(v_plus_s[0]), 2),
        "V_minus_S_0_MeV": round(float(v_minus_s[0]), 2),
        "rho_p_0_fm3": round(float(rho_p[0]), 5),
        "rho_n_0_fm3": round(float(rho_n[0]), 5),
        "overlap_O_pn": round(overlap_cos, 6),
        "mismatch_1_minus_O2": round(mismatch_deficit, 6),
        "core_rev_ratio": round(rev_ratio, 5),
        "proton_gaps": gaps_p,
        "neutron_gaps": gaps_n,
        "proton_levels_MeV": [
            {"label": _orbital_label(lv["n_rad"], lv["kappa"]), "deg": lv["deg"], "e_bind": round(lv["e_bind"], 4)}
            for lv in levels_p[:28]
        ],
        "neutron_levels_MeV": [
            {"label": _orbital_label(lv["n_rad"], lv["kappa"]), "deg": lv["deg"], "e_bind": round(lv["e_bind"], 4)}
            for lv in levels_n[:34]
        ],
        "profile": {
            "r_fm": r[::step].round(3).tolist(),
            "rho_p_fm3": rho_p[::step].round(6).tolist(),
            "rho_n_fm3": rho_n[::step].round(6).tolist(),
            "S_MeV": S[::step].round(3).tolist(),
            "V_w_MeV": V_w[::step].round(3).tolist(),
            "M_star_over_M": ((M + S) / M)[::step].round(4).tolist(),
        },
    }


def main() -> None:
    base = Path(__file__).resolve().parent
    res_dir = base / "results"
    fig_dir = base / "figures"
    res_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    params = RMFParams.nl3()
    # Benchmark set (published NL3 B/A and r_ch!) + Superheavy candidates
    benchmarks = [
        ("16O",   8,  16, 7.98, 2.70),
        ("40Ca", 20,  40, 8.55, 3.48),
        ("48Ca", 20,  48, 8.67, 3.48),
        ("56Ni", 28,  56, 8.64, 3.75),
        ("90Zr", 40,  90, 8.71, 4.27),
        ("100Sn",50, 100, 8.25, 4.49),
        ("132Sn",50, 132, 8.35, 4.71),
        ("208Pb",82, 208, 7.87, 5.50),
    ]
    she_targets = [
        ("298Fl",   114, 298),
        ("304_120", 120, 304),
        ("310_126", 126, 310),
    ]

    output = {"model": params.name, "benchmarks": {}, "superheavy": {}}
    print("=== 1. Self-Consistent NL3 RMF Benchmarks ===")
    for name, z, a, ba_ref, rch_ref in benchmarks:
        n_sh = 12 if a <= 56 else 14
        rm = 19.0 if a >= 180 else 16.0
        ng = 760 if a >= 180 else 560
        res = solve_rmf_spherical(z, a, params, n_shells=n_sh, r_max=rm, n_grid=ng, max_iter=350, mix=0.35, tol=5e-4)
        res["B_over_A_ref_MeV"] = ba_ref
        res["r_ch_ref_fm"] = rch_ref
        output["benchmarks"][name] = res
        print(
            f"  {name:6s} | conv={str(res['converged']):5s} ({res['iterations']:3d}) | "
            f"B/A={res['B_over_A_MeV']:.3f} (ref {ba_ref:.2f}) | "
            f"r_ch={res['r_ch_fm']:.3f} (ref {rch_ref:.2f}) | "
            f"M*/M={res['M_star_over_M_center']:.3f} | "
            f"O_pn={res['overlap_O_pn']:.4f} | coreRev={res['core_rev_ratio']:.3f}"
        )

    print("\n=== 2. Self-Consistent NL3 RMF Superheavy Candidates ===")
    for name, z, a in she_targets:
        res = solve_rmf_spherical(z, a, params, n_shells=16, r_max=18.0, n_grid=640, max_iter=400, mix=0.30, tol=5e-4)
        output["superheavy"][name] = res
        print(
            f"  {name:8s} | conv={str(res['converged']):5s} ({res['iterations']:3d}) | "
            f"B/A={res['B_over_A_MeV']:.3f} | r_ch={res['r_ch_fm']:.3f} | "
            f"M*/M={res['M_star_over_M_center']:.3f} | "
            f"rho_p(0)={res['rho_p_0_fm3']:.4f} rho_n(0)={res['rho_n_0_fm3']:.4f} | "
            f"dZ={res['proton_gaps']['target_gap_MeV']} dN={res['neutron_gaps']['target_gap_MeV']} | "
            f"O_pn={res['overlap_O_pn']:.4f} coreRev={res['core_rev_ratio']:.3f}"
        )

    out_json = res_dir / "rmf_nl3_results.json"
    out_json.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
