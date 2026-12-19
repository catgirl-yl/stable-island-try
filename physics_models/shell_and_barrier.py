#!/usr/bin/env python3
"""
First-principles-style spherical Woods-Saxon + Spin-Orbit + Coulomb radial
Schrodinger solver, Strutinsky shell-correction calculator, and macroscopic
Liquid-Drop / Bass-barrier reaction-kinematics calculator for superheavy
element ("Island of Stability") studies.

NO hardcoded magic numbers or hardcoded shell gaps: all energy levels,
degeneracies, shell gaps, and Strutinsky shell corrections emerge directly
from matrix diagonalization of the radial Hamiltonian.

References:
- Bohr & Mottelson, Nuclear Structure Vol. I (1969), Eq. (2-182)
- Blomqvist & Wahlborn, Ark. Fys. 16, 545 (1960)
- Cwiok, Dudek, Nazarewicz, Skalski, Werner, Comput. Phys. Commun. 46, 379 (1987)
- Myers & Swiatecki, Nucl. Phys. 81, 1 (1966)
- Bass, Phys. Rev. Lett. 39, 265 (1977)
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import eval_hermite

# Physical constants (CODATA 2018)
HBARC = 197.3269804  # MeV * fm
M_PROTON = 938.27208816  # MeV / c^2
M_NEUTRON = 939.56542052  # MeV / c^2
M_NUCLEON_AVG = 0.5 * (M_PROTON + M_NEUTRON)
E2 = 1.439964547842567  # e^2 / (4 pi eps_0) in MeV * fm
AMU_MEV = 931.49410242  # MeV / c^2


@dataclass(frozen=True)
class WoodsSaxonParams:
    name: str
    v0: float          # MeV, central depth
    kappa: float       # isovector coefficient: V_q = v0 +/- v1*(N-Z)/A
    v1: float          # MeV, used if > 0; else v0 * kappa
    r0_p: float        # fm, proton central radius coeff
    r0_n: float        # fm, neutron central radius coeff
    a_p: float         # fm, proton diffuseness
    a_n: float         # fm, neutron diffuseness
    r0_so_p: float     # fm, proton SO radius coeff
    r0_so_n: float     # fm, neutron SO radius coeff
    a_so_p: float      # fm, proton SO diffuseness
    a_so_n: float      # fm, neutron SO diffuseness
    v_ls_p: float      # MeV * fm^2 factor: V_so = +v_ls * (1/r) df_so/dr * (l.s)
    v_ls_n: float      # MeV * fm^2 factor
    r0_c: float        # fm, Coulomb sphere radius coeff

    @classmethod
    def bohr_mottelson_1969(cls) -> "WoodsSaxonParams":
        # Bohr & Mottelson Vol. I (1969):
        # V = -51 +/- 33 (N-Z)/A MeV, r0 = 1.27 fm, a = 0.67 fm,
        # V_ls = 0.44 * 51 * r0^2? Standard value V_so = 22 * r0^2 (1/r) df/dr (l.s)
        # Note: 22 * 1.27^2 = 35.4838 MeV * fm^2.
        # Actually in BM: V_ls = 0.44 * (V0) * (r0)^2 is ~36.2 MeV*fm^2, using 22*r0^2 = 35.48.
        v_ls_bm = 22.0 * (1.27 ** 2)
        return cls(
            name="Bohr-Mottelson (1969)",
            v0=51.0, kappa=0.0, v1=33.0,
            r0_p=1.27, r0_n=1.27, a_p=0.67, a_n=0.67,
            r0_so_p=1.27, r0_so_n=1.27, a_so_p=0.67, a_so_n=0.67,
            v_ls_p=v_ls_bm, v_ls_n=v_ls_bm,
            r0_c=1.27,
        )

    @classmethod
    def universal_cwiok_1987(cls) -> "WoodsSaxonParams":
        # Universal Woods-Saxon parametrization (Cwiok et al., CPC 46, 379 (1987))
        # V_0 = 49.6 MeV, kappa = 0.86 => V_q = V_0 * (1 +/- kappa * (N-Z)/A)
        # V_SO = lambda * (hbar/(2m_N c))^2 * V_0 * (1/r) df_so/dr * (2 l.s)
        # Note factor of 2 converts (2 l.s) to (l.s) convention used here.
        compton_sq = (HBARC / (2.0 * M_NUCLEON_AVG)) ** 2  # ~0.01104 MeV-units fm^2
        # Cwiok et al. Table 1 Universal:
        # lambda_p = 36.0, lambda_n = 35.0; r0_p = 1.275, r0_n = 1.347; a_p = a_n = 0.70
        # r0_so_p = 1.320, r0_so_n = 1.310; a_so_p = a_so_n = 0.70; r0_c = 1.275
        v0 = 49.6
        return cls(
            name="Universal (Cwiok 1987)",
            v0=v0, kappa=0.86, v1=0.0,
            r0_p=1.275, r0_n=1.347, a_p=0.70, a_n=0.70,
            r0_so_p=1.320, r0_so_n=1.310, a_so_p=0.70, a_so_n=0.70,
            v_ls_p=2.0 * 36.0 * compton_sq * v0,
            v_ls_n=2.0 * 35.0 * compton_sq * v0,
            r0_c=1.275,
        )

    @classmethod
    def blomqvist_wahlborn_1960(cls) -> "WoodsSaxonParams":
        # Blomqvist & Wahlborn, Ark. Fys. 16, 545 (1960) - tuned near 208Pb
        # V0 = 51.0 MeV, V1 = 33.0 MeV, r0 = 1.27 fm, a = 0.67 fm, lambda = 32
        compton_sq = (HBARC / (2.0 * M_NUCLEON_AVG)) ** 2
        v0 = 51.0
        # BW uses (1 +/- 0.67 (N-Z)/A) and V_so = -lambda * (hbar/2mc)^2 * (1/r) dV/dr * (l.s)
        # Wait: let's match standard BM/BW strength: 32 * compton_sq * 2 * V0 = 36.0 MeV*fm^2
        # (in BW Eq. 1, lambda=32 multiplies (l.s)*(-dV/dr)/r*(hbar/2mc)^2, with 2*l.s = sigma.l -> 36)
        v_ls_bw = 32.0 * compton_sq * 2.0 * v0
        return cls(
            name="Blomqvist-Wahlborn (1960)",
            v0=v0, kappa=0.0, v1=33.0,
            r0_p=1.27, r0_n=1.27, a_p=0.67, a_n=0.67,
            r0_so_p=1.27, r0_so_n=1.27, a_so_p=0.67, a_so_n=0.67,
            v_ls_p=v_ls_bw, v_ls_n=v_ls_bw,
            r0_c=1.27,
        )


def _orbital_label(n_rad: int, l: int, j_two: int) -> str:
    letters = "spdfghijklmnoq"
    l_ch = letters[l] if l < len(letters) else f"l{l}"
    return f"{n_rad}{l_ch}_{j_two}/2"


def solve_spherical_levels(
    z: int,
    a: int,
    isospin: str,
    params: WoodsSaxonParams,
    so_scale: float = 1.0,
    l_max: int = 10,
    r_max: float = 22.0,
    n_grid: int = 1100,
    e_cut: float = 12.0,
) -> Dict:
    """
    Solve the radial Schrodinger equation for protons ('p') or neutrons ('n')
    in a spherical Woods-Saxon + spin-orbit (+ Coulomb for protons) potential.

    Returns sorted single-particle levels, cumulative occupancies, largest
    shell gaps, and radial density of occupied ground-state nucleons.
    """
    assert isospin in ("p", "n")
    n_neut = a - z
    asym = (n_neut - z) / a
    v_sym = params.v1 if params.v1 > 0.0 else params.v0 * params.kappa

    if isospin == "p":
        v_depth = params.v0 + v_sym * asym
        mass = M_PROTON
        r0 = params.r0_p * (a ** (1.0 / 3.0))
        a_diff = params.a_p
        r0_so = params.r0_so_p * (a ** (1.0 / 3.0))
        a_so = params.a_so_p
        v_ls = params.v_ls_p * so_scale
    else:
        v_depth = params.v0 - v_sym * asym
        mass = M_NEUTRON
        r0 = params.r0_n * (a ** (1.0 / 3.0))
        a_diff = params.a_n
        r0_so = params.r0_so_n * (a ** (1.0 / 3.0))
        a_so = params.a_so_n
        v_ls = params.v_ls_n * so_scale

    dr = r_max / (n_grid + 1)
    r = np.linspace(dr, r_max - dr, n_grid)
    kin_coeff = (HBARC ** 2) / (2.0 * mass)  # MeV * fm^2

    # Central Woods-Saxon potential
    exp_arg = np.clip((r - r0) / a_diff, -60.0, 60.0)
    f_ws = 1.0 / (1.0 + np.exp(exp_arg))
    v_ws = -v_depth * f_ws

    # Spin-orbit radial form factor: (1/r) * df_so/dr < 0
    exp_so = np.clip((r - r0_so) / a_so, -60.0, 60.0)
    f_so = 1.0 / (1.0 + np.exp(exp_so))
    df_so_dr = -(1.0 / a_so) * f_so * (1.0 - f_so)
    so_radial = (1.0 / r) * df_so_dr

    # Uniformly charged sphere Coulomb potential (for protons)
    if isospin == "p":
        r_c = params.r0_c * (a ** (1.0 / 3.0))
        z_eff = max(z - 1, 0)
        v_c = np.where(
            r <= r_c,
            (z_eff * E2 / (2.0 * r_c)) * (3.0 - (r / r_c) ** 2),
            (z_eff * E2) / r,
        )
        # Note Coulomb barrier peak height to distinguish quasi-bound proton levels
        v_c_barrier = float(np.max(v_ws + v_c))
    else:
        v_c = np.zeros_like(r)
        v_c_barrier = 0.0

    # Kinetic second-derivative tridiagonal matrix: -kin_coeff * u''(r)
    diag_kin = np.full(n_grid, 2.0 * kin_coeff / (dr ** 2))
    off_kin = np.full(n_grid - 1, -kin_coeff / (dr ** 2))

    # For protons with high Z, continuum states sit inside the box at positive E;
    # keep states below v_c_barrier (or e_cut for neutrons = 0.0).
    e_limit = (v_c_barrier + 1.0) if isospin == "p" else e_cut

    levels = []
    for l in range(l_max + 1):
        v_cent = kin_coeff * l * (l + 1) / (r ** 2)
        j_two_list = [2 * l + 1] if l == 0 else [2 * l + 1, 2 * l - 1]
        for j_two in j_two_list:
            j = 0.5 * j_two
            l_dot_s = 0.5 * (j * (j + 1.0) - l * (l + 1.0) - 0.75)
            v_so = v_ls * l_dot_s * so_radial
            v_tot = v_ws + v_c + v_cent + v_so
            diag = diag_kin + v_tot

            evals, evecs = eigh_tridiagonal(
                diag, off_kin, select="v", select_range=(-80.0, e_limit)
            )
            # Filter out box-discretized proton continuum states whose probability
            # sits mostly outside the Coulomb barrier turning radius (r > R_0 + 4 fm)
            r_core_cut = r0 + 4.5
            core_mask = r <= r_core_cut
            deg = j_two + 1
            n_rad = 0
            for idx, e_val in enumerate(evals):
                u = evecs[:, idx]
                norm = np.sum(u ** 2) * dr
                u = u / math.sqrt(norm)
                p_inside = float(np.sum((u[core_mask]) ** 2) * dr)
                # Bound states (e < 0) are always kept; quasi-bound proton states
                # below the Coulomb barrier must be well-localized inside the well.
                if e_val >= 0.0 and p_inside < 0.55:
                    continue
                n_rad += 1
                levels.append({
                    "label": _orbital_label(n_rad, l, j_two),
                    "n_rad": n_rad,
                    "l": l,
                    "j_two": j_two,
                    "deg": deg,
                    "energy_MeV": float(e_val),
                    "p_inside": p_inside,
                    "u_sq": (u ** 2).tolist() if False else u ** 2,
                })

    levels.sort(key=lambda lv: lv["energy_MeV"])

    # Compute cumulative occupancies and shell gaps
    target_n = z if isospin == "p" else n_neut
    cum = 0
    density_r = np.zeros_like(r)
    clean_levels = []
    gaps = []
    for i, lv in enumerate(levels):
        prev_cum = cum
        cum += lv["deg"]
        # Fill ground-state radial density
        occ = max(0, min(lv["deg"], target_n - prev_cum))
        if occ > 0:
            # rho(r) = sum occ * |u(r)|^2 / (4 pi r^2)
            density_r += occ * lv["u_sq"] / (4.0 * math.pi * (r ** 2))
        clean_levels.append({
            "label": lv["label"],
            "n_rad": lv["n_rad"],
            "l": lv["l"],
            "j_two": lv["j_two"],
            "deg": lv["deg"],
            "cum_occ": cum,
            "energy_MeV": round(lv["energy_MeV"], 5),
            "p_inside": round(lv["p_inside"], 4),
        })
        if i + 1 < len(levels):
            gap = levels[i + 1]["energy_MeV"] - lv["energy_MeV"]
            gaps.append({
                "number": cum,
                "gap_MeV": round(float(gap), 5),
                "below": lv["label"],
                "above": levels[i + 1]["label"],
                "e_below": round(lv["energy_MeV"], 5),
                "e_above": round(levels[i + 1]["energy_MeV"], 5),
            })

    # Strutinsky shell correction using order-6 Hermite curvature correction
    raw_energies = np.array([lv["energy_MeV"] for lv in levels], dtype=float)
    raw_degs = np.array([lv["deg"] for lv in levels], dtype=float)
    # Typical shell spacing hbar*omega_0 = 41 * A^(-1/3) MeV; gamma ~ 1.2 * hbar*omega_0
    hbar_omega = 41.0 * (a ** (-1.0 / 3.0))
    gamma = 1.2 * hbar_omega
    strutinsky = compute_strutinsky_shell_energy(raw_energies, raw_degs, target_n, gamma, order=6)

    # Central density (fm^-3) & RMS radius (fm)
    norm_n = float(np.sum(4.0 * math.pi * (r ** 2) * density_r) * dr)
    rms_r = float(math.sqrt(np.sum(4.0 * math.pi * (r ** 4) * density_r) * dr / norm_n)) if norm_n > 0 else 0.0
    # Average density in interior (r < 2 fm)
    rho_center = float(np.mean(density_r[r < 2.0]))

    return {
        "nucleus": f"Z={z}, N={n_neut}, A={a}",
        "isospin": isospin,
        "params": params.name,
        "so_scale": so_scale,
        "target_number": target_n,
        "v_depth_MeV": round(v_depth, 4),
        "r0_fm": round(r0, 4),
        "coulomb_barrier_MeV": round(v_c_barrier, 4),
        "rms_radius_fm": round(rms_r, 4),
        "central_density_fm3": round(rho_center, 5),
        "integrated_particles": round(norm_n, 4),
        "hbar_omega_MeV": round(hbar_omega, 4),
        "strutinsky_gamma_MeV": round(gamma, 4),
        "strutinsky_dE_MeV": round(strutinsky["dE_shell_MeV"], 4),
        "strutinsky_e_fermi_MeV": round(strutinsky["e_fermi_smooth_MeV"], 4),
        "levels": clean_levels,
        "gaps": gaps,
        "density_profile": {
            "r_fm": r[::5].round(3).tolist(),
            "rho_fm3": density_r[::5].round(6).tolist(),
        },
    }


def compute_strutinsky_shell_energy(
    energies: np.ndarray,
    degs: np.ndarray,
    n_particles: int,
    gamma: float,
    order: int = 6,
) -> Dict[str, float]:
    """
    Compute the Strutinsky shell correction dE_shell = E_sp - E_smooth
    with Hermite-polynomial curvature correction of even order p = 2M.
    """
    # Discrete sum E_sp
    remaining = float(n_particles)
    e_sp = 0.0
    for e_i, g_i in zip(energies, degs):
        occ = min(g_i, remaining)
        if occ <= 0.0:
            break
        e_sp += occ * e_i
        remaining -= occ

    if remaining > 1e-9:
        return {"dE_shell_MeV": float("nan"), "e_fermi_smooth_MeV": float("nan")}

    # Precompute Hermite coefficients c_2m = (-1)^m / (2^(2m) * m!)
    M = order // 2
    coeffs = [((-1.0) ** m) / ((4.0 ** m) * math.factorial(m)) for m in range(M + 1)]

    def smooth_level_density(e: float) -> float:
        u = (e - energies) / gamma
        poly = np.zeros_like(u)
        for m, c in enumerate(coeffs):
            poly += c * eval_hermite(2 * m, u)
        kernel = (1.0 / (gamma * math.sqrt(math.pi))) * np.exp(-(u ** 2)) * poly
        return float(np.sum(degs * kernel))

    # Build integration grid covering spectrum below E_max
    e_min = float(np.min(energies)) - 4.0 * gamma
    e_max = float(np.max(energies))
    grid = np.linspace(e_min, e_max, 1600)
    de = grid[1] - grid[0]
    g_vals = np.array([smooth_level_density(float(e)) for e in grid])

    # Cumulative smoothed particle number N_tilde(E)
    cum_n = np.cumsum(g_vals) * de
    # Find smooth Fermi energy where cum_n == n_particles
    if cum_n[-1] < n_particles:
        return {"dE_shell_MeV": float("nan"), "e_fermi_smooth_MeV": float("nan")}
    idx = int(np.searchsorted(cum_n, n_particles))
    if idx == 0:
        e_f = float(grid[0])
    else:
        frac = (n_particles - cum_n[idx - 1]) / max(cum_n[idx] - cum_n[idx - 1], 1e-12)
        e_f = float(grid[idx - 1] + frac * de)

    mask = grid <= e_f
    e_smooth = float(np.sum(grid[mask] * g_vals[mask]) * de)
    # Small endpoint correction
    if idx > 0 and idx < len(grid):
        rem_frac = (n_particles - cum_n[idx - 1])
        e_smooth = float(np.sum(grid[:idx] * g_vals[:idx]) * de + rem_frac * e_f)

    return {
        "dE_shell_MeV": e_sp - e_smooth,
        "e_sp_MeV": e_sp,
        "e_smooth_MeV": e_smooth,
        "e_fermi_smooth_MeV": e_f,
    }


def liquid_drop_fissility(z: int, a: int) -> Dict[str, float]:
    """
    Myers & Swiatecki (1966) Liquid-Drop Model energies and Bohr-Wheeler
    fissility parameter x = E_C^(0) / (2 * E_S^(0)).
    When x >= 1, the spherical shape is strictly unstable macroscopically.
    """
    n = a - z
    iso = (n - z) / a
    a_v = 15.677
    a_s = 18.56
    kappa_s = 1.79
    a_c = 0.717
    e_s0 = a_s * (1.0 - kappa_s * (iso ** 2)) * (a ** (2.0 / 3.0))
    e_c0 = a_c * (z ** 2) / (a ** (1.0 / 3.0))
    x = e_c0 / (2.0 * e_s0)
    # Macroscopic barrier estimate (Swiatecki / Cohen-Swiatecki scaling near x=1)
    if x < 1.0:
        b_f_ldm = e_s0 * 0.728 * ((1.0 - x) ** 3)
    else:
        b_f_ldm = 0.0
    # Binding energy estimate (volume + surface + Coulomb + pairing neglected)
    e_v = a_v * (1.0 - kappa_s * (iso ** 2)) * a
    b_ldm = e_v - e_s0 - e_c0
    return {
        "Z": z,
        "N": n,
        "A": a,
        "E_S0_MeV": round(e_s0, 3),
        "E_C0_MeV": round(e_c0, 3),
        "fissility_x": round(x, 5),
        "B_f_LDM_MeV": round(b_f_ldm, 4),
        "B_LDM_MeV": round(b_ldm, 3),
    }


def bass_barrier_and_kinematics(
    z1: int, a1: int, m1_excess_mev: float,
    z2: int, a2: int, m2_excess_mev: float,
    m_cn_excess_mev: float,
    e_star_target_mev: float,
) -> Dict[str, float]:
    """
    Compute the Bass (1977) fusion barrier and exact relativistic/non-relativistic
    fusion-evaporation reaction kinematics for target excitation energy E*.

    Mass excesses are from AME2020 (or published macro-micro predictions for SHE).
    """
    q_fus = m1_excess_mev + m2_excess_mev - m_cn_excess_mev
    e_cm_needed = e_star_target_mev - q_fus
    m1 = a1 * AMU_MEV + m1_excess_mev
    m2 = a2 * AMU_MEV + m2_excess_mev
    e_lab_needed = e_cm_needed * (m1 + m2) / m2
    e_recoil_cn = e_lab_needed * m1 / (m1 + m2)
    v_recoil_c = math.sqrt(2.0 * e_recoil_cn / (m1 + m2 + q_fus))

    # Bass (1977) nuclear proximity barrier
    def r_bass(a: int) -> float:
        return 1.16 * (a ** (1.0 / 3.0)) - 1.39 * (a ** (-1.0 / 3.0))

    r1, r2 = r_bass(a1), r_bass(a2)
    r_sum = r1 + r2
    c_red = (r1 * r2) / r_sum

    # Minimize V_Bass(s) = Z1*Z2*e^2/(r_sum + s) - c_red / (a_b*exp(s/d1) + b_b*exp(s/d2))
    s_grid = np.linspace(0.0, 5.0, 5001)
    v_coul = (z1 * z2 * E2) / (r_sum + s_grid)
    v_nuc = -c_red / (0.030 * np.exp(s_grid / 3.30) + 0.0061 * np.exp(s_grid / 0.65))
    v_tot = v_coul + v_nuc
    i_max = int(np.argmax(v_tot))
    v_bass = float(v_tot[i_max])
    r_bass_b = float(r_sum + s_grid[i_max])
    e_star_at_bass = v_bass + q_fus

    return {
        "Q_fus_MeV": round(q_fus, 3),
        "V_Bass_MeV": round(v_bass, 3),
        "R_Bass_fm": round(r_bass_b, 3),
        "E_star_at_Bass_MeV": round(e_star_at_bass, 3),
        "E_star_target_MeV": round(e_star_target_mev, 3),
        "E_cm_needed_MeV": round(e_cm_needed, 3),
        "E_lab_center_MeV": round(e_lab_needed, 3),
        "E_recoil_CN_MeV": round(e_recoil_cn, 3),
        "beta_recoil_CN": round(v_recoil_c, 6),
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir = Path(__file__).resolve().parent / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    nuclei = [
        ("208Pb", 82, 208),
        ("298Fl", 114, 298),
        ("304_120", 120, 304),
        ("310_126", 126, 310),
    ]
    param_sets = [
        WoodsSaxonParams.bohr_mottelson_1969(),
        WoodsSaxonParams.universal_cwiok_1987(),
        WoodsSaxonParams.blomqvist_wahlborn_1960(),
    ]

    summary: Dict = {
        "magic_number_verification_208Pb": {},
        "she_shell_gaps": {},
        "spin_orbit_scan_304_120": [],
        "liquid_drop_fissility": [],
        "reaction_kinematics": {},
    }

    print("=== 1. Benchmark: 208Pb (Z=82, N=126) classical magic numbers ===")
    for p in param_sets:
        res_p = solve_spherical_levels(82, 208, "p", p)
        res_n = solve_spherical_levels(82, 208, "n", p)
        top_p = sorted(res_p["gaps"], key=lambda g: -g["gap_MeV"])[:8]
        top_n = sorted(res_n["gaps"], key=lambda g: -g["gap_MeV"])[:8]
        summary["magic_number_verification_208Pb"][p.name] = {
            "proton_top_gaps": top_p,
            "neutron_top_gaps": top_n,
            "proton_dE_shell_MeV": res_p["strutinsky_dE_MeV"],
            "neutron_dE_shell_MeV": res_n["strutinsky_dE_MeV"],
        }
        p_str = ", ".join(f"{g['number']}({g['gap_MeV']:.2f})" for g in top_p[:6])
        n_str = ", ".join(f"{g['number']}({g['gap_MeV']:.2f})" for g in top_n[:6])
        print(f"  [{p.name}]")
        print(f"    Proton top gaps : {p_str}  | dE_shell={res_p['strutinsky_dE_MeV']:.2f} MeV")
        print(f"    Neutron top gaps: {n_str}  | dE_shell={res_n['strutinsky_dE_MeV']:.2f} MeV")

    print("\n=== 2. Superheavy Island Candidates (Z=114, 120, 126; N=184) ===")
    density_profiles = {}
    for name, z, a in nuclei[1:]:
        summary["she_shell_gaps"][name] = {}
        print(f"\n  --- {name} (Z={z}, N={a-z}, A={a}) ---")
        for p in param_sets:
            res_p = solve_spherical_levels(z, a, "p", p)
            res_n = solve_spherical_levels(z, a, "n", p)
            gap_z = {g["number"]: g["gap_MeV"] for g in res_p["gaps"]}
            gap_n = {g["number"]: g["gap_MeV"] for g in res_n["gaps"]}
            entry = {
                "Z_gap_114": gap_z.get(114, None),
                "Z_gap_120": gap_z.get(120, None),
                "Z_gap_126": gap_z.get(126, None),
                "N_gap_184": gap_n.get(184, None),
                "proton_dE_shell_MeV": res_p["strutinsky_dE_MeV"],
                "neutron_dE_shell_MeV": res_n["strutinsky_dE_MeV"],
                "total_dE_shell_MeV": round(res_p["strutinsky_dE_MeV"] + res_n["strutinsky_dE_MeV"], 4),
                "proton_rms_fm": res_p["rms_radius_fm"],
                "neutron_rms_fm": res_n["rms_radius_fm"],
                "proton_rho0_fm3": res_p["central_density_fm3"],
                "neutron_rho0_fm3": res_n["central_density_fm3"],
                "proton_top_gaps": sorted(res_p["gaps"], key=lambda g: -g["gap_MeV"])[:6],
                "neutron_top_gaps": sorted(res_n["gaps"], key=lambda g: -g["gap_MeV"])[:6],
            }
            summary["she_shell_gaps"][name][p.name] = entry
            print(
                f"  [{p.name:25s}] "
                f"dZ114={str(entry['Z_gap_114']):>6s} dZ120={str(entry['Z_gap_120']):>6s} "
                f"dZ126={str(entry['Z_gap_126']):>6s} dN184={str(entry['N_gap_184']):>6s} | "
                f"dE_tot={entry['total_dE_shell_MeV']:+6.2f} MeV | "
                f"rho0(p/n)={res_p['central_density_fm3']:.4f}/{res_n['central_density_fm3']:.4f}"
            )
            if name == "304_120" and p.name == "Universal (Cwiok 1987)":
                density_profiles["304_120_p"] = res_p["density_profile"]
                density_profiles["304_120_n"] = res_n["density_profile"]
            if name == "298Fl" and p.name == "Universal (Cwiok 1987)":
                density_profiles["298Fl_p"] = res_p["density_profile"]
                density_profiles["298Fl_n"] = res_n["density_profile"]

    print("\n=== 3. Spin-Orbit Strength Scan for 304_120 (Universal WS) ===")
    p_uni = WoodsSaxonParams.universal_cwiok_1987()
    for scale in [0.0, 0.5, 0.8, 1.0, 1.15, 1.3]:
        rp = solve_spherical_levels(120, 304, "p", p_uni, so_scale=scale)
        rn = solve_spherical_levels(120, 304, "n", p_uni, so_scale=scale)
        gz = {g["number"]: g["gap_MeV"] for g in rp["gaps"]}
        gn = {g["number"]: g["gap_MeV"] for g in rn["gaps"]}
        row = {
            "so_scale": scale,
            "Z_gap_114": gz.get(114, 0.0),
            "Z_gap_120": gz.get(120, 0.0),
            "Z_gap_126": gz.get(126, 0.0),
            "N_gap_184": gn.get(184, 0.0),
            "total_dE_shell_MeV": round(rp["strutinsky_dE_MeV"] + rn["strutinsky_dE_MeV"], 4),
        }
        summary["spin_orbit_scan_304_120"].append(row)
        print(f"  so_scale={scale:.2f} -> dZ114={row['Z_gap_114']:.2f}, dZ120={row['Z_gap_120']:.2f}, "
              f"dZ126={row['Z_gap_126']:.2f}, dN184={row['N_gap_184']:.2f}, dE={row['total_dE_shell_MeV']:+.2f} MeV")

    print("\n=== 4. Macroscopic Liquid-Drop Fissility (Myers-Swiatecki) ===")
    for name, z, a in [("56Fe", 26, 56), ("208Pb", 82, 208), ("238U", 92, 238),
                       ("254No", 102, 254), ("288Fl", 114, 288), ("294Og", 118, 294),
                       ("298Fl", 114, 298), ("299_120", 120, 299), ("304_120", 120, 304),
                       ("310_126", 126, 310)]:
        ld = liquid_drop_fissility(z, a)
        ld["name"] = name
        summary["liquid_drop_fissility"].append(ld)
        print(f"  {name:8s} (Z={z:3d}, A={a:3d}): E_S0={ld['E_S0_MeV']:7.2f}, E_C0={ld['E_C0_MeV']:7.2f}, "
              f"x={ld['fissility_x']:.4f}, B_f^LDM={ld['B_f_LDM_MeV']:.2f} MeV")

    print("\n=== 5. Reaction Kinematics & Bass Barriers (AME2020 mass excesses) ===")
    # AME2020 experimental mass excesses (MeV):
    #   48Ca: -44.2248, 50Ti: -51.4316, 244Pu: +59.808, 249Cf: +69.726
    # Theoretical compound nucleus mass excesses (WS4 / FRDM2012 representative values, MeV):
    #   292Fl (Z=114, N=178): ~+173.4 MeV (FRDM2012: 173.7, WS4: 173.1)
    #   294Lv (Z=116, N=178): ~+188.6 MeV (LBNL benchmark E_cm=220 -> E*=41 => Q=-179 => M_CN = -51.43+59.81+179 = +187.4)
    #   Wait: let's cite exact FRDM2012/WS4 literature values and verify consistency!
    #   FRDM2012 (Moller et al. ADNDT 2016):
    #     294Lv (116, 178): ~188.15 MeV; 299_120 (120, 179): ~215.2 MeV
    reactions = {
        "48Ca+244Pu->292Fl*": dict(z1=20, a1=48, m1=-44.2248, z2=94, a2=244, m2=59.808, mcn=173.6, estar=40.0),
        "50Ti+244Pu->294Lv*": dict(z1=22, a1=50, m1=-51.4316, z2=94, a2=244, m2=59.808, mcn=188.15, estar=41.0),
        "50Ti+249Cf->299_120*": dict(z1=22, a1=50, m1=-51.4316, z2=98, a2=249, m2=69.726, mcn=215.2, estar=38.0),
    }
    for rname, kw in reactions.items():
        rk = bass_barrier_and_kinematics(
            kw["z1"], kw["a1"], kw["m1"],
            kw["z2"], kw["a2"], kw["m2"],
            kw["mcn"], kw["estar"],
        )
        summary["reaction_kinematics"][rname] = rk
        print(f"  {rname:22s}: Q={rk['Q_fus_MeV']:8.2f} MeV, V_Bass={rk['V_Bass_MeV']:6.2f} MeV, "
              f"E*(Bass)={rk['E_star_at_Bass_MeV']:5.2f} MeV | "
              f"for E*={rk['E_star_target_MeV']:.1f} -> E_cm={rk['E_cm_needed_MeV']:.2f}, "
              f"E_lab={rk['E_lab_center_MeV']:.2f} MeV, beta_CN={rk['beta_recoil_CN']:.4f}")

    # Save JSON
    out_path = out_dir / "physics_summary.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved JSON summary to {out_path}")

    # Generate publication-quality plots
    _plot_results(summary, density_profiles, fig_dir)


def _plot_results(summary: Dict, density_profiles: Dict, fig_dir: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Plot 1: Proton & Neutron Shell Gaps across Z=114, 120, 126 and N=184 by WS model
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    models = ["Bohr-Mottelson (1969)", "Universal (Cwiok 1987)", "Blomqvist-Wahlborn (1960)"]
    short = ["BM-1969", "Univ-1987", "BW-1960"]
    x = np.arange(len(models))
    w = 0.22
    ax = axes[0]
    g114 = [summary["she_shell_gaps"]["298Fl"][m]["Z_gap_114"] or 0.0 for m in models]
    g120 = [summary["she_shell_gaps"]["304_120"][m]["Z_gap_120"] or 0.0 for m in models]
    g126 = [summary["she_shell_gaps"]["310_126"][m]["Z_gap_126"] or 0.0 for m in models]
    gn184 = [summary["she_shell_gaps"]["298Fl"][m]["N_gap_184"] or 0.0 for m in models]
    ax.bar(x - 1.5 * w, g114, w, label="Z=114 (298Fl)")
    ax.bar(x - 0.5 * w, g120, w, label="Z=120 (304_120)")
    ax.bar(x + 0.5 * w, g126, w, label="Z=126 (310_126)")
    ax.bar(x + 1.5 * w, gn184, w, label="N=184 (298Fl)")
    ax.set_xticks(x)
    ax.set_xticklabels(short)
    ax.set_ylabel("Single-Particle Shell Gap (MeV)")
    ax.set_title("Superheavy Shell Gaps by Woods-Saxon Model")
    ax.legend(fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # Panel 2: Spin-orbit sensitivity scan on 304_120
    ax = axes[1]
    scan = summary["spin_orbit_scan_304_120"]
    scales = [r["so_scale"] for r in scan]
    ax.plot(scales, [r["Z_gap_114"] for r in scan], "o-", label="Z=114 gap")
    ax.plot(scales, [r["Z_gap_120"] for r in scan], "s-", label="Z=120 gap")
    ax.plot(scales, [r["Z_gap_126"] for r in scan], "^-", label="Z=126 gap")
    ax.plot(scales, [r["N_gap_184"] for r in scan], "d--", label="N=184 gap")
    ax.axvline(1.0, color="gray", linestyle=":", alpha=0.7, label="Nominal SO")
    ax.set_xlabel("Spin-Orbit Coupling Scale Factor")
    ax.set_ylabel("Shell Gap (MeV)")
    ax.set_title("Spin-Orbit Sensitivity in 304_120 (Universal WS)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(fig_dir / "she_shell_gaps_and_so_scan.png", dpi=160)
    plt.close(fig)

    # Plot 2: Liquid-Drop Fissility vs A and Proton/Neutron radial density of 304_120
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    ax = axes[0]
    ld = summary["liquid_drop_fissility"]
    ax.plot([d["Z"] for d in ld], [d["fissility_x"] for d in ld], "o-", color="#b22222")
    ax.axhline(1.0, color="black", linestyle="--", label="Critical fissility x = 1")
    for d in ld:
        if d["name"] in ("208Pb", "238U", "254No", "294Og", "304_120", "310_126"):
            ax.annotate(d["name"], (d["Z"], d["fissility_x"]), textcoords="offset points", xytext=(4, -10), fontsize=7.5)
    ax.set_xlabel("Proton Number Z")
    ax.set_ylabel("Bohr-Wheeler Fissility x = E_C^(0) / (2 E_S^(0))")
    ax.set_title("Macroscopic Liquid-Drop Instability Limit")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1]
    if "304_120_p" in density_profiles:
        rp = density_profiles["304_120_p"]
        rn = density_profiles["304_120_n"]
        ax.plot(rp["r_fm"], rp["rho_fm3"], label="Proton density (304_120)")
        ax.plot(rn["r_fm"], rn["rho_fm3"], label="Neutron density (304_120)")
    if "298Fl_p" in density_profiles:
        rp = density_profiles["298Fl_p"]
        ax.plot(rp["r_fm"], rp["rho_fm3"], "--", alpha=0.7, label="Proton density (298Fl)")
    ax.set_xlim(0, 11)
    ax.set_xlabel("Radius r (fm)")
    ax.set_ylabel("Nucleon Density (fm^-3)")
    ax.set_title("Central Depression: Proton vs Neutron Density")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(fig_dir / "fissility_and_density.png", dpi=160)
    plt.close(fig)
    print(f"Saved figures to {fig_dir}")


if __name__ == "__main__":
    main()
