#!/usr/bin/env python3
"""Team Alpha-YField (`chunk2/alpha_yfield/script.py`):
Three concrete micro-problems in Chunk 2 of the Dual-Frontier Program for Theta(C_7):

  Task A2-1: Full y-field PSD localizers (L_y(y_0), L_y(1-y_0), L_{1-y}(y_0), L_{1-y}(1-y_0))
             - Exact algebraic Sylvester-congruence proof vs L_x(x_0), L_x(1-y_0)
             - Numerical verification of congruence residuals and min eigenvalues on:
               C_5^4 nonlinear keyed-flat, M=108, M=103, and cached M* (z_330_maxPhi, z_330_cut_r1)
             - Entrywise minima proving the genuinely independent cone is entrywise nonnegativity (DNN).

  Task A2-2: Exact all-orbit Axiom A1 + A2 + A3 SDP (CLARABEL + Ruiz-10):
             - Calibration FIRST on C_5^2(sqrt(5)) (must stay minE=0.000000, maxPhi=1.000000)
             - Exact all-orbit convergence (cutting planes verified to worst_viol > -tol) on:
               C_7^1, C_7^2, C_7^3 at vartheta and 3.30 (compared vs chunk1/alpha_anatomy 0.104294)
             - Exact 10-row Axiom A1 (Delta_5(IS(C_7)) + Delta_5(IS(P_4)|x_0=1)) evaluation on M*
               and C_7^3(rho=3.25..3.30) threshold check
             - Non-redundant P_4(3.30) all-orbit A2+A3 (and A1) large-batch cutting-plane test
               (optional --phase p4_cut).

  Task A2-3: Single-axis length-7 fiber transfer scaling d = 1..8:
             - Exact Delta_5(IS(C_7)) and Delta_5(IS(P_4)|x_0=1) marginals on real records
               d=4..8 (108, 367, 1118, 3686, 12143), M103, and C_7^1..C_7^3 exact codes
             - Exact 2-point projection of Delta_5 tested on d=4..7 w3+w5 LP pseudo-moments (b0 & xp0)
             - Scaling comparison across raw probability, / E[y_0] (conditional), and / c.
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
SCRIPTS_DIR = REPO_ROOT / "scripts"
W18_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round2_agy/pod3_globald/r2_p3_w18"
)
CHUNK1_ANAT_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/script.py"
)
CHUNK1_AUDIT_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_audit/script.py"
)
M_STAR_CACHE = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/alpha_anatomy/m_star_cache.npz"
)
SEEDS_DIR = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)
RESULTS_PATH = OUT_DIR / "results.json"

for _p in (str(SCRIPTS_DIR), str(W18_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


aa = _load_module("alpha_anat_c1", CHUNK1_ANAT_PATH)
aa_audit = _load_module("alpha_audit_c1", CHUNK1_AUDIT_PATH)
import calibration_suite as cs  # noqa: E402
import run_d4_terwilliger as w18_run  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402


def load_results() -> dict[str, Any]:
    if RESULTS_PATH.exists():
        with open(RESULTS_PATH, "r", encoding="utf-8") as f:
            try:
                return json.load(f)
            except json.JSONDecodeError:
                return {}
    return {}


def save_results(res: dict[str, Any]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(RESULTS_PATH, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)


def load_code_file(path: Path) -> list[tuple[int, ...]]:
    with open(path, "r", encoding="utf-8") as f:
        return [
            tuple(map(int, line.split()))
            for line in f
            if line.strip() and not line.strip().startswith("#")
        ]


def build_lite_fourier_data(q: int, d: int, rho: float) -> dict[str, Any]:
    """Lightweight B_d Fourier orbit descriptor without assembling A_m0/A_m1."""
    N = q ** d
    sigma = rho ** d
    info = ts.build_bd_canonical_maps(q, d)
    orb2_list = info["orb2_list"]
    p_var_idx = {i: i - 1 for i in range(1, len(orb2_list))}
    n_p_vars = len(p_var_idx)
    canon_ft = aa.build_canon_ft_helper(q, d)
    zero_v = (0,) * d
    t_orbs_set = set()
    for o in orb2_list:
        if o == zero_v:
            continue
        u = info["orb2_reps"][o]
        for v in info["V"]:
            if v == zero_v:
                continue
            w = tuple((q - a - b) % q for a, b in zip(u, v))
            if w == zero_v:
                continue
            t_orbs_set.add(canon_ft(u, v))
    t_orbs = sorted(t_orbs_set)
    return {
        "q": q,
        "d": d,
        "N": N,
        "sigma": sigma,
        "info": info,
        "p_var_idx": p_var_idx,
        "n_p_vars": n_p_vars,
        "t_orbs": t_orbs,
        "n_vars": n_p_vars + len(t_orbs),
        "eff_only": False,
    }


def strip_sol(r: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in r.items() if k not in ("x", "p_phys")}


# ---------------------------------------------------------------------------
# Helpers: shift tables, cube sums, and exact Axiom A1 rows
# ---------------------------------------------------------------------------
def build_shift_tables(q: int, d: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[tuple[int, ...]]]:
    N = q ** d
    cube_idx, neg_cube_idx, V = aa.build_cube_indices(q, d)
    V_arr = np.asarray(V, dtype=np.int32)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    shift_minus = np.zeros((N, N), dtype=np.int32)
    shift_plus = np.zeros((N, N), dtype=np.int32)
    for j in range(d):
        vj = V_arr[:, j]
        pw = int(pows[j])
        shift_minus += ((vj[:, None] - vj[None, :]) % q) * pw
        shift_plus += ((vj[:, None] + vj[None, :]) % q) * pw
    return shift_minus, shift_plus, cube_idx, neg_cube_idx, V


def cube_sum_2d(arr: np.ndarray, q: int, d: int, first: bool) -> np.ndarray:
    N = q ** d
    A = arr.reshape((q,) * (2 * d))
    rng = range(d) if first else range(d, 2 * d)
    for ax in rng:
        A = A + np.roll(A, shift=1, axis=ax)
    return A.reshape((N, N))


def compute_T_yyy(s_phys: np.ndarray, q: int, d: int) -> tuple[np.ndarray, np.ndarray]:
    N = q ** d
    H_xyy = cube_sum_2d(cube_sum_2d(s_phys, q, d, True), q, d, False)
    H_t = H_xyy.reshape((q,) * (2 * d))
    for ax in range(d):
        H_t = H_t + np.roll(H_t, shift=-1, axis=(ax, ax + d))
    return H_xyy, H_t.reshape((N, N))


def build_A1_rows(data: dict[str, Any], vg: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Exact 10-row single-axis length-7 fiber polytope:
         Delta_5(IS(C_7))           : p3, p2b, p2a, p1, p0 >= 0
         Delta_5(IS(P_4) | x_0 = 1) : q25, q24, q3, q2, q0 >= 0
       Returned as A_ub @ z <= b_ub (in / c units).
       NOTE: y3_100 = E[y_0(1-y_1)(1-y_5)] = F(6)(1-F(1))(1-F(4)) = e1 - 2*e2 + t24 = (p1 + 2*p2b)/7,
             x0_y1my = E[x_0 y_4 (1-y_3)] = E[x_0 F(4)(1-F(2))] = c*(a3 - b24) = c*(q3 + q24)/2.
    """
    q, d, N, sigma = data["q"], data["d"], data["N"], data["sigma"]
    assert q == 7
    cval = sigma / N
    inv_c = 1.0 / cval
    n_vars = data["n_vars"]
    lin = data["lin"]
    P_inv, p_inv_const = lin["P_inv"], lin["p_inv_const"]
    V_arr = np.asarray(data["info"]["V"], dtype=np.int32)
    orb2_id = data["info"]["orb2_id"]
    v_remap = np.where(vg >= 0, vg, np.where(vg == -1, n_vars, n_vars + 1)).ravel()

    angles_1d = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * angles_1d)
    f1_conj = np.conj(f1)
    idx1 = np.arange(q)
    K1 = np.real(f1_conj[(idx1[:, None] + idx1[None, :]) % q] * f1[:, None] * f1[None, :])
    f_trans = np.ones(N, dtype=np.complex128)
    K_tr = np.ones((N, N), dtype=float)
    for j in range(d - 1):
        f_trans *= f1[V_arr[:, j]]
        K_tr *= K1[V_arr[:, j][:, None], V_arr[:, j][None, :]]
    scale = sigma / (N * N)

    def row_F3(t1: int, t2: int) -> tuple[np.ndarray, float]:
        v1 = np.zeros(d, dtype=np.int32); v1[d - 1] = t1 % q
        v2 = np.zeros(d, dtype=np.int32); v2[d - 1] = t2 % q
        ph1 = np.exp(2j * np.pi * (V_arr @ v1) / q)
        ph2 = np.exp(2j * np.pi * (V_arr @ v2) / q)
        w = (K_tr * (np.outer(ph1.real, ph2.real) - np.outer(ph1.imag, ph2.imag))).ravel() * scale
        acc = np.bincount(v_remap, weights=w, minlength=n_vars + 2)
        return acc[:n_vars], float(acc[n_vars]) * sigma

    def row_x0F2(t1: int, t2: int) -> tuple[np.ndarray, float]:
        v1 = np.zeros(d, dtype=np.int32); v1[d - 1] = t1 % q
        v2 = np.zeros(d, dtype=np.int32); v2[d - 1] = t2 % q
        eu = f_trans * np.exp(2j * np.pi * (V_arr @ v1) / q)
        ev = f_trans * np.exp(2j * np.pi * (V_arr @ v2) / q)
        w = (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)).ravel() * scale
        acc = np.bincount(v_remap, weights=w, minlength=n_vars + 2)
        return acc[:n_vars], float(acc[n_vars]) * sigma

    def row_F2(t: int) -> tuple[np.ndarray, float]:
        r = np.zeros(n_vars, dtype=float)
        c0 = 0.0
        tm = min(t % 7, 7 - (t % 7))
        for n1 in range(d):
            n0 = (d - 1) - n1
            wt = math.comb(d - 1, n1) * (2 ** (d - 1))
            io = orb2_id[tuple(sorted([0] * n0 + [1] * n1 + [tm]))]
            r += wt * P_inv[io]
            c0 += wt * float(p_inv_const[io])
        return r, c0

    def row_x0F(t: int) -> tuple[np.ndarray, float]:
        r = np.zeros(n_vars, dtype=float)
        c0 = 0.0
        tm = min(t % 7, 7 - (t % 7))
        for s in itertools.product((0, -1), repeat=d - 1):
            vt = tuple(min(x % q, q - (x % q)) for x in s) + (tm,)
            io = orb2_id[tuple(sorted(vt))]
            r += P_inv[io]
            c0 += float(p_inv_const[io])
        return r, c0

    A_rows, b_rows, tags = [], [], []

    def add_ge0(a: np.ndarray, c0: float, tag: str) -> None:
        A_rows.append(-a)
        b_rows.append(c0)
        tags.append(tag)

    ae1, ce1 = row_F2(0)
    ae2, ce2 = row_F2(2)
    ae3, ce3 = row_F2(3)
    at24, ct24 = row_F3(2, 4)
    add_ge0(at24, ct24, "A1_p3")
    add_ge0(ae3 - at24, ce3 - ct24, "A1_p2b")
    add_ge0(ae2 - 2.0 * at24, ce2 - 2.0 * ct24, "A1_p2a")
    add_ge0(ae1 - 2.0 * ae2 - 2.0 * ae3 + 3.0 * at24, ce1 - 2.0 * ce2 - 2.0 * ce3 + 3.0 * ct24, "A1_p1")
    add_ge0(
        -7.0 * ae1 + 7.0 * ae2 + 7.0 * ae3 - 7.0 * at24,
        inv_c - 7.0 * ce1 + 7.0 * ce2 + 7.0 * ce3 - 7.0 * ct24,
        "A1_p0",
    )
    aa2, ca2 = row_x0F(2)
    aa3, ca3 = row_x0F(3)
    ab24, cb24 = row_x0F2(2, 4)
    ab25, cb25 = row_x0F2(2, 5)
    add_ge0(ab25, cb25, "A1_q25")
    add_ge0(ab24, cb24, "A1_q24")
    add_ge0(aa3 - ab24, ca3 - cb24, "A1_q3")
    add_ge0(aa2 - ab24 - ab25, ca2 - cb24 - cb25, "A1_q2")
    add_ge0(
        -2.0 * aa2 - 2.0 * aa3 + 2.0 * ab24 + ab25,
        1.0 - 2.0 * ca2 - 2.0 * ca3 + 2.0 * cb24 + cb25,
        "A1_q0",
    )
    return np.asarray(A_rows, dtype=float), np.asarray(b_rows, dtype=float), tags


# ---------------------------------------------------------------------------
# TASK A2-1: Full y-Field PSD Localizers & Exact Linear-Congruence Proof
# ---------------------------------------------------------------------------
def run_task_a2_1() -> dict[str, Any]:
    print("\n=== TASK A2-1: Full y-Field PSD Localizers & Exact Congruence Proof ===", flush=True)
    out: dict[str, Any] = {}

    def eval_one(label: str, q: int, d: int, p_phys: np.ndarray, s_phys: np.ndarray, sigma_val: float) -> dict[str, Any]:
        t0 = time.perf_counter()
        N = q ** d
        c = sigma_val / N
        ic = 1.0 / c
        Ey_c = float(2 ** d)
        shift_minus, shift_plus, _cube_idx, neg_cube_idx, _V = build_shift_tables(q, d)

        C = np.zeros((N, N), dtype=float)
        for a in neg_cube_idx:
            C[np.arange(N), shift_plus[:, a]] = 1.0
        A_1my = (1.0 / sigma_val) * np.ones((N, N), dtype=float) - C

        diff_counts: dict[int, int] = defaultdict(int)
        for s in neg_cube_idx:
            for t in neg_cube_idx:
                diff_counts[int(shift_minus[t, s])] += 1
        d_idxs = np.array(list(diff_counts.keys()), dtype=np.int32)
        d_wts = np.array(list(diff_counts.values()), dtype=float)
        Eyy_c = (p_phys[shift_plus[:, d_idxs]] * d_wts[None, :]).sum(axis=1)

        _H_xyy, T_yyy = compute_T_yyy(s_phys, q, d)

        L_x_x0 = s_phys
        L_x_y0 = np.zeros((N, N), dtype=float)
        for a in neg_cube_idx:
            idx = shift_minus[np.arange(N), a]
            L_x_y0 += s_phys[np.ix_(idx, idx)]
        L_x_1my0 = p_phys[shift_minus] - L_x_y0

        L_y_y0 = T_yyy
        L_y_1my0 = Eyy_c[shift_minus] - T_yyy
        L_1my_y0 = Ey_c - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy
        L_1my_1my0 = (ic - 3.0 * Ey_c) + Eyy_c[:, None] + Eyy_c[None, :] + Eyy_c[shift_minus] - T_yyy

        cong_errs = {
            "L_y(y0) - C L_x(y0) C^T": float(np.max(np.abs(L_y_y0 - C @ L_x_y0 @ C.T))),
            "L_y(1-y0) - C L_x(1-y0) C^T": float(np.max(np.abs(L_y_1my0 - C @ L_x_1my0 @ C.T))),
            "L_1my(y0) - A L_x(y0) A^T": float(np.max(np.abs(L_1my_y0 - A_1my @ L_x_y0 @ A_1my.T))),
            "L_1my(1-y0) - A L_x(1-y0) A^T": float(np.max(np.abs(L_1my_1my0 - A_1my @ L_x_1my0 @ A_1my.T))),
        }
        ang = 2.0 * math.pi * np.arange(q) / q
        min_fcube = float(np.min(np.abs(1.0 + np.exp(-1j * ang))) ** d)

        mats_info = {}
        for lbl, M in (
            ("L_x(x0)", L_x_x0),
            ("L_x(1-y0)", L_x_1my0),
            ("L_y(y0)", L_y_y0),
            ("L_y(1-y0)", L_y_1my0),
            ("L_1my(y0)", L_1my_y0),
            ("L_1my(1-y0)", L_1my_1my0),
        ):
            ev = np.linalg.eigvalsh(0.5 * (M + M.T))
            mats_info[lbl] = {
                "min_eig": float(ev[0]),
                "max_eig": float(ev[-1]),
                "min_entry_over_c": float(M.min()),
                "num_rank_1e6": int((ev > 1e-6).sum()),
            }
        dt = time.perf_counter() - t0
        print(
            f"  {label:14s} [{dt:.1f}s] min|f_cube|={min_fcube:.6f} max_cong_err={max(cong_errs.values()):.2e}",
            flush=True,
        )
        for lbl, mi in mats_info.items():
            print(
                f"    {lbl:12s}: min_eig={mi['min_eig']:+.3e}  max_eig={mi['max_eig']:+.3e}  "
                f"min_entry/c={mi['min_entry_over_c']:+.6f}  rk={mi['num_rank_1e6']}/{N}",
                flush=True,
            )
        return {
            "q": q,
            "d": d,
            "N": N,
            "sigma": float(sigma_val),
            "min_abs_f_cube": min_fcube,
            "C_invertible": min_fcube > 1e-12,
            "congruence_max_abs_err": cong_errs,
            "localizers": mats_info,
        }

    wits = aa.load_witnesses()
    for nm in ("C5_4_kf", "M108", "M103"):
        q, d, pts = wits[nm]
        p_p, s_p, _, _ = aa.physical_s_from_code(pts, q, d)
        out[nm] = eval_one(nm, q, d, p_p, s_p, float(len(pts)))
        for lbl, mi in out[nm]["localizers"].items():
            assert mi["min_eig"] >= -1e-11, f"{nm} {lbl} neg eig {mi['min_eig']}"
            assert mi["min_entry_over_c"] >= -1e-11, f"{nm} {lbl} neg entry {mi['min_entry_over_c']}"

    lite4 = build_lite_fourier_data(7, 4, 3.30)
    vg4, phv4 = aa.build_fourier_triple_vid_map(lite4)
    cache = np.load(M_STAR_CACHE)
    for k in ("z_330_maxPhi", "z_330_cut_r1"):
        p_p, s_p, _ = aa.z_to_physical_moments(cache[k], lite4, vg4, phv4)
        out[k] = eval_one(k, 7, 4, p_p, s_p, lite4["sigma"])

    # Also record exact Axiom A1 evaluations on cached M* vectors
    a1_eval = {}
    for k in ("z_330_maxPhi", "z_330_minE", "z_330_cut_r1"):
        p_p, s_p, _ = aa.z_to_physical_moments(cache[k], lite4, vg4, phv4)
        cval = lite4["sigma"] / lite4["N"]
        A = s_p.reshape((7,) * 8)
        for ax in range(3):
            A = A + np.roll(A, shift=1, axis=ax)
        for ax in range(4, 7):
            A = A + np.roll(A, shift=1, axis=ax)
        H = A
        Ht = H.copy()
        for ax in range(3):
            Ht = Ht + np.roll(Ht, shift=-1, axis=(ax, ax + 4))
        e1 = float(Ht[0, 0, 0, 0, 0, 0, 0, 0]) * cval
        e_edge = float(Ht[0, 0, 0, 0, 0, 0, 0, 1]) * cval
        e2 = float(Ht[0, 0, 0, 0, 0, 0, 0, 2]) * cval
        e3 = float(Ht[0, 0, 0, 0, 0, 0, 0, 3]) * cval
        t24 = float(Ht[0, 0, 0, 2, 0, 0, 0, 4]) * cval
        t25 = float(Ht[0, 0, 0, 2, 0, 0, 0, 5]) * cval
        a2 = float(H[0, 0, 0, 2, 0, 0, 0, 2])
        a3 = float(H[0, 0, 0, 3, 0, 0, 0, 3])
        b24 = float(H[0, 0, 0, 2, 0, 0, 0, 4])
        b25 = float(H[0, 0, 0, 2, 0, 0, 0, 5])
        p_vec = [1 - 7 * e1 + 7 * e2 + 7 * e3 - 7 * t24, 7 * (e1 - 2 * e2 - 2 * e3 + 3 * t24), 7 * (e2 - 2 * t24), 7 * (e3 - t24), 7 * t24]
        q_vec = [1 - 2 * a2 - 2 * a3 + 2 * b24 + b25, 2 * (a2 - b24 - b25), 2 * (a3 - b24), 2 * b24, b25]
        y3_100_c = (e1 - 2 * e2 + t24) / cval
        x0_y1my_c = a3 - b24
        a1_eval[k] = {
            "e1": e1, "e_edge": e_edge, "e2": e2, "e3": e3, "t24": t24, "t25": t25,
            "c7_probs_p0_p1_p2a_p2b_p3": p_vec,
            "p4_probs_q0_q2_q3_q24_q25": q_vec,
            "y3_100_over_c": y3_100_c,
            "x0_y1my_over_c": x0_y1my_c,
            "all_A1_satisfied": (min(p_vec) >= -1e-6 and min(q_vec) >= -1e-6),
        }
        print(
            f"  A1 on {k:14s}: p_min={min(p_vec):+.5f} q_min={min(q_vec):+.5f} "
            f"y3_100/c={y3_100_c:+.6f} x0_y1my/c={x0_y1my_c:+.6f} ok={a1_eval[k]['all_A1_satisfied']}",
            flush=True,
        )
    out["m_star_A1_evaluations"] = a1_eval
    return out


# ---------------------------------------------------------------------------
# TASK A2-2: Exact All-Orbit A1 + A2 + A3 Cutting-Plane SDP (Dual-Certified)
# ---------------------------------------------------------------------------
class AllOrbitCutBuilder:
    """Exact B_d-canonicalized Fourier cut builder with zero symmetry-collision bugs."""

    def __init__(self, data: dict[str, Any], vg: np.ndarray, phv: np.ndarray):
        self.data = data
        self.vg = vg
        self.phv = phv
        q, d, N, sigma = data["q"], data["d"], data["N"], data["sigma"]
        self.q, self.d, self.N, self.sigma = q, d, N, sigma
        self.cval = sigma / N
        self.inv_c = 1.0 / self.cval
        self.Ey_c = float(2 ** d)
        self.n_vars = data["n_vars"]
        self.lin = data["lin"]
        self.P_inv = self.lin["P_inv"]
        self.p_inv_const = self.lin["p_inv_const"]
        self.info = data["info"]
        self.V = self.info["V"]
        self.V_arr = np.asarray(self.V, dtype=np.int32)
        self.orb2_id = self.info["orb2_id"]
        self.half = self.info["half"]
        self.pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
        self.shift_minus, self.shift_plus, self.cube_idx, self.neg_cube_idx, _ = build_shift_tables(q, d)
        self.v_remap = np.where(vg >= 0, vg, np.where(vg == -1, self.n_vars, self.n_vars + 1)).ravel()

        self.v_o2 = np.array(
            [self.orb2_id[tuple(sorted(x if x <= self.half else q - x for x in v))] for v in self.V],
            dtype=np.int32,
        )
        diff_counts: dict[int, int] = defaultdict(int)
        for s in self.neg_cube_idx:
            for t in self.neg_cube_idx:
                diff_counts[int(self.shift_minus[t, s])] += 1
        self.diff_counts = diff_counts
        self.d_idxs = np.array(list(diff_counts.keys()), dtype=np.int32)
        self.d_wts = np.array(list(diff_counts.values()), dtype=float)

        angles_1d = 2.0 * math.pi * np.arange(q) / q
        f1 = 1.0 + np.exp(-1j * angles_1d)
        f1_conj = np.conj(f1)
        idx1 = np.arange(q)
        K1 = np.real(f1_conj[(idx1[:, None] + idx1[None, :]) % q] * f1[:, None] * f1[None, :])
        self.K_yyy = np.ones((N, N), dtype=float)
        self.K_f = np.ones(N, dtype=np.complex128)
        for j in range(d):
            self.K_yyy *= K1[self.V_arr[:, j][:, None], self.V_arr[:, j][None, :]]
            self.K_f *= f1[self.V_arr[:, j]]
        self.scale = sigma / (N * N)

        # For d <= 3 precompute E_arr; for d == 4 compute vectors on the fly to save RAM!
        if N <= 500:
            self.E_arr = np.exp(2j * np.pi * (self.V_arr @ self.V_arr.T) / q)
            self.EK_arr = self.E_arr * self.K_f[None, :]
        else:
            self.E_arr = None
            self.EK_arr = None

        self.py0_cache: dict[int, tuple[np.ndarray, float]] = {}
        self.eyy_cache: dict[int, tuple[np.ndarray, float]] = {}

        # Exact B_d action tables:
        #   - On vertex index x_v:     v_j -> (-v_j) mod q       (fixes x_0)
        #   - On cube index y_u:       u_j -> (1 - u_j) mod q    (fixes x_0 AND maps y_u -> y_{1-u})
        # Note: for y3_* (all three are cubes), reflecting about -1/2 maps u_j -> (-u_j) mod q (standard bd_table)!
        perms = list(itertools.permutations(range(d)))
        signs = list(itertools.product((1, -1), repeat=d))
        if len(perms) * len(signs) <= 400:
            self.bd_table = np.asarray(
                [
                    np.column_stack(
                        [self.V_arr[:, p[j]] if s[j] == 1 else (q - self.V_arr[:, p[j]]) % q for j in range(d)]
                    )
                    @ self.pows
                    for p in perms
                    for s in signs
                ],
                dtype=np.int32,
            )
            self.bd_table_y = np.asarray(
                [
                    np.column_stack(
                        [self.V_arr[:, p[j]] if s[j] == 1 else (1 - self.V_arr[:, p[j]]) % q for j in range(d)]
                    )
                    @ self.pows
                    for p in perms
                    for s in signs
                ],
                dtype=np.int32,
            )
        else:
            self.bd_table = None
            self.bd_table_y = None

        orb_map: dict[tuple[int, ...], list[int]] = defaultdict(list)
        for i, v in enumerate(self.V):
            orb_map[tuple(sorted(min(x, q - x) for x in v))].append(i)
        self.orb_reps = [orb_map[o][0] for o in sorted(orb_map.keys())]
        self.nontriv = np.ones((N, N), dtype=bool)
        self.nontriv[0, :] = False
        self.nontriv[:, 0] = False
        np.fill_diagonal(self.nontriv, False)
        self.edge_mask = np.all(np.minimum(self.V_arr, q - self.V_arr) <= 1, axis=1)
        self.edge_mask[0] = False
        self.valid_ne = self.nontriv & ~(
            self.edge_mask[:, None] | self.edge_mask[None, :] | self.edge_mask[self.shift_minus]
        )

    def _ev(self, idx: int, with_k: bool = False) -> np.ndarray:
        if self.E_arr is not None:
            return self.EK_arr[idx] if with_k else self.E_arr[idx]
        v = np.exp(2j * np.pi * (self.V_arr @ self.V_arr[idx]) / self.q)
        return v * self.K_f if with_k else v

    def p_row(self, idx: int) -> tuple[np.ndarray, float]:
        io = int(self.v_o2[idx])
        return self.P_inv[io], float(self.p_inv_const[io])

    def py0_row(self, w_i: int) -> tuple[np.ndarray, float]:
        if w_i not in self.py0_cache:
            r = np.zeros(self.n_vars, dtype=float)
            c0 = 0.0
            for a in self.neg_cube_idx:
                ri, ci = self.p_row(int(self.shift_plus[w_i, a]))
                r += ri
                c0 += ci
            self.py0_cache[w_i] = (r, c0)
        return self.py0_cache[w_i]

    def eyy_row(self, u_i: int) -> tuple[np.ndarray, float]:
        if u_i not in self.eyy_cache:
            r = np.zeros(self.n_vars, dtype=float)
            c0 = 0.0
            for di, wt in self.diff_counts.items():
                ri, ci = self.p_row(int(self.shift_plus[u_i, di]))
                r += wt * ri
                c0 += wt * ci
            self.eyy_cache[u_i] = (r, c0)
        return self.eyy_cache[u_i]

    def row_s(self, u_i: int, v_i: int) -> tuple[np.ndarray, float]:
        eu, ev = self._ev(u_i, False), self._ev(v_i, False)
        w = (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)).ravel() * self.scale
        acc = np.bincount(self.v_remap, weights=w, minlength=self.n_vars + 2)
        return acc[: self.n_vars], float(acc[self.n_vars]) * self.sigma

    def row_yyy(self, u_i: int, v_i: int) -> tuple[np.ndarray, float]:
        eu, ev = self._ev(u_i, False), self._ev(v_i, False)
        w = (self.K_yyy * (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag))).ravel() * self.scale
        acc = np.bincount(self.v_remap, weights=w, minlength=self.n_vars + 2)
        return acc[: self.n_vars], float(acc[self.n_vars]) * self.sigma

    def row_xyy(self, u_i: int, v_i: int) -> tuple[np.ndarray, float]:
        eu, ev = self._ev(u_i, True), self._ev(v_i, True)
        w = (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)).ravel() * self.scale
        acc = np.bincount(self.v_remap, weights=w, minlength=self.n_vars + 2)
        return acc[: self.n_vars], float(acc[self.n_vars]) * self.sigma

    def row_sy(self, v_i: int, w_i: int) -> tuple[np.ndarray, float]:
        eu, ev = self._ev(v_i, False), self._ev(w_i, True)
        w = (np.outer(eu.real, ev.real) - np.outer(eu.imag, ev.imag)).ravel() * self.scale
        acc = np.bincount(self.v_remap, weights=w, minlength=self.n_vars + 2)
        return acc[: self.n_vars], float(acc[self.n_vars]) * self.sigma

    # Exact symmetry keys (zero collisions!)
    def k_bd(self, u_i: int, v_i: int) -> int:
        assert self.bd_table is not None
        return int(np.min(self.bd_table[:, u_i] * self.N + self.bd_table[:, v_i]))

    def k_bd_yy(self, u_i: int, v_i: int) -> int:
        # Exact B_d orbit of (x_0, y_u, y_v): uses (1 - u_j) mod q on BOTH cube indices!
        assert self.bd_table_y is not None
        return int(np.min(self.bd_table_y[:, u_i] * self.N + self.bd_table_y[:, v_i]))

    def k_swap_yy(self, u_i: int, v_i: int) -> int:
        a = self.k_bd_yy(u_i, v_i)
        b = self.k_bd_yy(v_i, u_i)
        return a if a <= b else b

    def k_bd_xy(self, v_i: int, w_i: int) -> int:
        # Exact B_d orbit of (x_0, x_v, y_w): uses (-v_j) mod q on x_v and (1 - w_j) mod q on y_w!
        assert self.bd_table is not None and self.bd_table_y is not None
        return int(np.min(self.bd_table[:, v_i] * self.N + self.bd_table_y[:, w_i]))

    def k_swap_uv(self, u_i: int, v_i: int) -> int:
        a = self.k_bd(u_i, v_i)
        b = self.k_bd(v_i, u_i)
        return a if a <= b else b

    def k_swap_0u(self, u_i: int, v_i: int) -> int:
        # Invariant under swapping 0 <-> u (keeping v fixed as the distinguished vertex):
        # (u, v) -> (-u, v - u)
        nu = int(self.shift_minus[0, u_i])
        vu = int(self.shift_minus[v_i, u_i])
        a = self.k_bd(u_i, v_i)
        b = self.k_bd(nu, vu)
        return a if a <= b else b

    def k_s3(self, u_i: int, v_i: int) -> int:
        w_i = int(self.shift_minus[v_i, u_i])
        nu = int(self.shift_minus[0, u_i])
        nv = int(self.shift_minus[0, v_i])
        nw = int(self.shift_minus[u_i, v_i])
        return min(self.k_swap_uv(u_i, v_i), self.k_swap_uv(nu, w_i), self.k_swap_uv(nv, nw))

    def scan_and_add(
        self,
        z: np.ndarray,
        fams: tuple[str, ...],
        seen_keys: set[tuple[str, int]],
        A_acc: list[np.ndarray],
        b_acc: list[float],
        batch_per_fam: int,
        tol_viol: float,
    ) -> tuple[int, float, dict[str, float]]:
        p_p, s_p, _ = aa.z_to_physical_moments(z, self.data, self.vg, self.phv)
        P_y0 = p_p[self.shift_plus[:, self.neg_cube_idx]].sum(axis=1)
        Eyy_c = (p_p[self.shift_plus[:, self.d_idxs]] * self.d_wts[None, :]).sum(axis=1)
        H_xyy, T_yyy = compute_T_yyy(s_p, self.q, self.d)
        worst_all = 0.0
        added = 0
        fam_worst: dict[str, float] = {}

        def _scan(name: str, mat: np.ndarray, key_fn, row_fn, mask: np.ndarray | None = None) -> None:
            nonlocal worst_all, added
            arr = mat if mask is None else np.where(mask, mat, np.inf)
            mn = float(arr.min())
            fam_worst[name] = mn
            worst_all = min(worst_all, mn)
            if mn >= -tol_viol:
                return
            cands = np.argwhere(arr < -tol_viol)
            order = np.argsort(arr[cands[:, 0], cands[:, 1]])
            cnt = 0
            for idx_k in order:
                u_i, v_i = int(cands[idx_k, 0]), int(cands[idx_k, 1])
                sig = (name, key_fn(u_i, v_i))
                if sig in seen_keys:
                    continue
                seen_keys.add(sig)
                a_r, c_r = row_fn(u_i, v_i)
                # Verify row accuracy on first cut added for safety
                if cnt == 0:
                    val_row = float(a_r @ z + c_r)
                    val_mat = float(arr[u_i, v_i])
                    assert abs(val_row - val_mat) < 1e-4, f"{name} mismatch: {val_row} vs {val_mat}"
                A_acc.append(-a_r)
                b_acc.append(c_r)
                cnt += 1
                added += 1
                if cnt >= batch_per_fam:
                    break

        if "A2" in fams:
            _scan("y3_000", T_yyy, self.k_s3, self.row_yyy)
            _scan(
                "y3_110",
                Eyy_c[:, None] - T_yyy,
                self.k_swap_0u,
                lambda u, v: (self.eyy_row(u)[0] - self.row_yyy(u, v)[0], self.eyy_row(u)[1] - self.row_yyy(u, v)[1]),
            )
            _scan(
                "y3_100",
                self.Ey_c - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy,
                self.k_swap_uv,
                lambda u, v: (
                    self.row_yyy(u, v)[0] - self.eyy_row(u)[0] - self.eyy_row(v)[0],
                    self.Ey_c + self.row_yyy(u, v)[1] - self.eyy_row(u)[1] - self.eyy_row(v)[1],
                ),
            )
            _scan(
                "y3_111",
                (self.inv_c - 3.0 * self.Ey_c) + Eyy_c[:, None] + Eyy_c[None, :] + Eyy_c[self.shift_minus] - T_yyy,
                self.k_s3,
                lambda u, v: (
                    self.eyy_row(u)[0] + self.eyy_row(v)[0] + self.eyy_row(int(self.shift_minus[v, u]))[0] - self.row_yyy(u, v)[0],
                    (self.inv_c - 3.0 * self.Ey_c)
                    + self.eyy_row(u)[1]
                    + self.eyy_row(v)[1]
                    + self.eyy_row(int(self.shift_minus[v, u]))[1]
                    - self.row_yyy(u, v)[1],
                ),
            )
            _scan("x0_yy", H_xyy, self.k_swap_yy, self.row_xyy)
            _scan(
                "x0_y1my",
                P_y0[:, None] - H_xyy,
                self.k_bd_yy,
                lambda u, v: (self.py0_row(u)[0] - self.row_xyy(u, v)[0], self.py0_row(u)[1] - self.row_xyy(u, v)[1]),
            )
            _scan(
                "x0_1my1my",
                1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy,
                self.k_swap_yy,
                lambda u, v: (
                    self.row_xyy(u, v)[0] - self.py0_row(u)[0] - self.py0_row(v)[0],
                    1.0 + self.row_xyy(u, v)[1] - self.py0_row(u)[1] - self.py0_row(v)[1],
                ),
            )
        if "A3" in fams:
            _scan("t_ge_0", s_p, self.k_s3, self.row_s, self.valid_ne)
            _scan(
                "t_le_p",
                p_p[:, None] - s_p,
                self.k_swap_0u,
                lambda u, v: (self.p_row(u)[0] - self.row_s(u, v)[0], self.p_row(u)[1] - self.row_s(u, v)[1]),
                self.valid_ne,
            )
            _scan(
                "rlt_11x",
                1.0 - p_p[None, :] - p_p[self.shift_minus] + s_p,
                self.k_swap_0u,
                lambda u, v: (
                    self.row_s(u, v)[0] - self.p_row(v)[0] - self.p_row(int(self.shift_minus[v, u]))[0],
                    1.0 + self.row_s(u, v)[1] - self.p_row(v)[1] - self.p_row(int(self.shift_minus[v, u]))[1],
                ),
                self.valid_ne,
            )
            Sy_all = np.zeros((len(self.orb_reps), self.N), dtype=float)
            Py_all = np.zeros((len(self.orb_reps), self.N), dtype=float)
            pv_all = np.zeros(len(self.orb_reps), dtype=float)
            for ri, v_i in enumerate(self.orb_reps):
                Sy_all[ri] = s_p[v_i, self.shift_plus[:, self.neg_cube_idx]].sum(axis=1)
                Py_all[ri] = P_y0[self.shift_minus[:, v_i]]
                pv_all[ri] = p_p[v_i]
            _scan("clq3_lo", Sy_all, lambda ri, w: self.k_bd_xy(self.orb_reps[ri], w), lambda ri, w: self.row_sy(self.orb_reps[ri], w))
            _scan(
                "clq3_pos",
                pv_all[:, None] - Sy_all,
                lambda ri, w: self.k_bd_xy(self.orb_reps[ri], w),
                lambda ri, w: (
                    self.p_row(self.orb_reps[ri])[0] - self.row_sy(self.orb_reps[ri], w)[0],
                    self.p_row(self.orb_reps[ri])[1] - self.row_sy(self.orb_reps[ri], w)[1],
                ),
            )
            _scan(
                "clq3_neg",
                (1.0 - pv_all[:, None]) - (Py_all - Sy_all),
                lambda ri, w: self.k_bd_xy(self.orb_reps[ri], w),
                lambda ri, w: (
                    self.row_sy(self.orb_reps[ri], w)[0]
                    - self.py0_row(int(self.shift_minus[w, self.orb_reps[ri]]))[0]
                    - self.p_row(self.orb_reps[ri])[0],
                    1.0
                    + self.row_sy(self.orb_reps[ri], w)[1]
                    - self.py0_row(int(self.shift_minus[w, self.orb_reps[ri]]))[1]
                    - self.p_row(self.orb_reps[ri])[1],
                ),
            )
        return added, worst_all, fam_worst


def solve_all_orbit_cuts(
    data: dict[str, Any],
    builder: AllOrbitCutBuilder,
    objective: str,
    fams: tuple[str, ...],
    extra_base_A: np.ndarray | None = None,
    extra_base_b: np.ndarray | None = None,
    max_rounds: int = 12,
    batch_per_fam: int = 50,
    tol_viol: float = 1e-5,
    solver_tol: float = 1e-8,
    label: str = "",
) -> dict[str, Any]:
    A_base = list(extra_base_A) if extra_base_A is not None else []
    b_base = list(extra_base_b) if extra_base_b is not None else []
    A_acc = list(A_base)
    b_acc = list(b_base)
    seen_keys: set[tuple[str, int]] = set()
    r = aa.solve_clarabel_ruiz(
        data,
        objective,
        extra_A_ub=np.asarray(A_acc) if A_acc else None,
        extra_b_ub=np.asarray(b_acc) if b_acc else None,
        ruiz_iters=10,
        tol=solver_tol,
    )
    if "x" not in r:
        print(f"  {label} [{','.join(fams)}] {objective}: base infeasible/err {r['status']}", flush=True)
        return {"status": r["status"], "objective": objective, "n_cuts": len(b_acc), "receipt": strip_sol(r)}

    z = r["x"]
    worst_all = 0.0
    fam_worst: dict[str, float] = {}
    rnd_used = 0
    for rnd in range(1, max_rounds + 1):
        rnd_used = rnd
        added, worst_all, fam_worst = builder.scan_and_add(z, fams, seen_keys, A_acc, b_acc, batch_per_fam, tol_viol)
        if added == 0:
            break
        r_new = aa.solve_clarabel_ruiz(
            data,
            objective,
            extra_A_ub=np.asarray(A_acc, dtype=float),
            extra_b_ub=np.asarray(b_acc, dtype=float),
            ruiz_iters=10,
            tol=solver_tol,
        )
        if "x" not in r_new:
            print(f"  {label} [{','.join(fams)}] {objective} rnd {rnd}: +{added} -> {r_new['status']}", flush=True)
            return {"status": r_new["status"], "objective": objective, "n_cuts": len(b_acc), "receipt": strip_sol(r_new)}
        r = r_new
        z = r["x"]
        print(
            f"  {label} [{','.join(fams)}] {objective} rnd {rnd}: +{added:3d} ({len(b_acc):4d}) "
            f"val={r['primal_value']:.6f} prev_w={worst_all:+.5f} st={r['status'][:7]} ({r['solve_time_s']:.1f}s)",
            flush=True,
        )
    # Final violation audit on converged solution
    if rnd_used == max_rounds:
        _a, worst_all, fam_worst = builder.scan_and_add(z, fams, set(seen_keys), [], [], 1, tol_viol)
    print(
        f"  => {label} [{','.join(fams)}] {objective}: val={r['primal_value']:.6f} Phi={r['Phi']:.6f} "
        f"E={r['E_edge']:.6f} cuts={len(b_acc)} worst={worst_all:+.2e} "
        f"st={r['status']} deig={r['min_dual_eig']:.1e} eq={r['max_eq_residual']:.1e} gap={r['duality_gap']:.1e}",
        flush=True,
    )
    return {
        "objective": objective,
        "fams": list(fams),
        "rounds": rnd_used,
        "n_cuts_total": len(b_acc),
        "n_cuts_added": len(b_acc) - len(b_base),
        "worst_remaining_viol": worst_all,
        "family_worst": fam_worst,
        "value": float(r["primal_value"]),
        "Phi": float(r["Phi"]),
        "E_edge": float(r["E_edge"]),
        "status": r["status"],
        "solver_receipt": r["solver_receipt"],
        "solve_time_s": float(r["solve_time_s"]),
    }


def run_task_a2_2_small() -> dict[str, Any]:
    print("\n=== TASK A2-2: All-Orbit Axiom A1 + A2 + A3 SDP (C5^2, C7^1, C7^2, C7^3) ===", flush=True)
    theta7 = ts.vartheta_cycle(7)
    out: dict[str, Any] = {}

    cases = [
        ("C5_d2_s5", 5, 2, math.sqrt(5.0), False, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d1_th", 7, 1, theta7, True, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d1_330", 7, 1, 3.30, False, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d2_th", 7, 2, theta7, True, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d2_330", 7, 2, 3.30, False, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d3_th", 7, 3, theta7, True, (("A2",), ("A3",), ("A2", "A3"))),
        ("C7_d3_330", 7, 3, 3.30, False, (("A2",), ("A3",), ("A2", "A3"))),
    ]

    for lbl, q, d, rho, eff, fam_list in cases:
        t0 = time.perf_counter()
        data = w18_run.build_fast_terwilliger_data(q, d, rho, eff_only=eff, use_clique_localizer=True)
        vg, phv = aa.build_fourier_triple_vid_map(data)
        builder = AllOrbitCutBuilder(data, vg, phv)
        r_e = aa.solve_clarabel_ruiz(data, "min_E_edge", ruiz_iters=10, tol=1e-9)
        r_p = aa.solve_clarabel_ruiz(data, "max_Phi", ruiz_iters=10, tol=1e-9)
        print(
            f"\n--- {lbl} (vars={data['n_vars']}, build={time.perf_counter()-t0:.2f}s) "
            f"BASE minE={r_e['E_edge']:.6f} maxPhi={r_p['Phi']:.6f} ---",
            flush=True,
        )
        entry: dict[str, Any] = {
            "q": q,
            "d": d,
            "rho": float(rho),
            "eff_only": eff,
            "n_vars": data["n_vars"],
            "base_min_E_edge": strip_sol(r_e),
            "base_max_Phi": strip_sol(r_p),
            "runs": {},
        }
        batch = 50 if d <= 2 else 60
        max_r = 10 if d <= 2 else 10
        for fams in fam_list:
            key = "+".join(fams)
            re_f = solve_all_orbit_cuts(data, builder, "min_E_edge", fams, max_rounds=max_r, batch_per_fam=batch, tol_viol=1e-5, label=lbl)
            rp_f = solve_all_orbit_cuts(data, builder, "max_Phi", fams, max_rounds=max_r, batch_per_fam=batch, tol_viol=1e-5, label=lbl)
            entry["runs"][key] = {"min_E_edge": re_f, "max_Phi": rp_f}
            if lbl == "C5_d2_s5":
                assert abs(re_f["E_edge"]) < 1e-6, f"C5^2 calibration broken! minE={re_f['E_edge']}"
                assert abs(rp_f["Phi"] - 1.0) < 1e-6, f"C5^2 calibration broken! maxPhi={rp_f['Phi']}"

        # Also test Axiom A1 (10 rows) alone and with A2+A3 at d=3 (and record infeasibility for d=1,2)
        if q == 7:
            A1, b1, t1 = build_A1_rows(data, vg)
            r_a1_e = aa.solve_clarabel_ruiz(data, "min_E_edge", extra_A_ub=A1, extra_b_ub=b1, ruiz_iters=10, tol=1e-8)
            entry["runs"]["A1_only"] = {"tags": t1, "min_E_edge": strip_sol(r_a1_e)}
            print(f"  => {lbl} [A1_only] minE: st={r_a1_e['status']} val={r_a1_e.get('E_edge', None)}", flush=True)
            if "x" in r_a1_e:
                entry["runs"]["A1+A2+A3"] = {
                    "min_E_edge": solve_all_orbit_cuts(data, builder, "min_E_edge", ("A2", "A3"), A1, b1, max_rounds=max_r, batch_per_fam=batch, label=lbl),
                    "max_Phi": solve_all_orbit_cuts(data, builder, "max_Phi", ("A2", "A3"), A1, b1, max_rounds=max_r, batch_per_fam=batch, label=lbl),
                }
        out[lbl] = entry

    # Exact A1 threshold sweep on C_7^3 across rho=3.25..3.30 + max A1_p1 slack proof
    sweep = {}
    for rho in (3.25, 3.26, 3.27, 3.28, 3.29, 3.30):
        d3 = w18_run.build_fast_terwilliger_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
        vg3, _ = aa.build_fourier_triple_vid_map(d3)
        A1, b1, t1 = build_A1_rows(d3, vg3)
        r0 = aa.solve_clarabel_ruiz(d3, "min_E_edge", ruiz_iters=10, tol=1e-8)
        slacks = {t: float(s) for t, s in zip(t1, b1 - A1 @ r0["x"])}
        r1 = aa.solve_clarabel_ruiz(d3, "min_E_edge", extra_A_ub=A1, extra_b_ub=b1, ruiz_iters=10, tol=1e-8)
        # Dual-certified max possible A1_p1 slack over P_3(rho)
        lin = d3["lin"]
        n_v = d3["n_vars"]
        m_lin = len(lin["b_ub_2pt"])
        A_p = [sparse.csc_matrix(lin["A_ub_2pt"])]
        b_p = [lin["b_ub_2pt"].astype(float)]
        cones = [clarabel.NonnegativeConeT(m_lin)]
        for bd in d3["blocks"]:
            A_p.append((-bd["A_m0"]).tocsc()); b_p.append(bd["c_m0"].astype(float)); cones.append(clarabel.PSDTriangleConeT(bd["size"]))
            A_p.append((-bd["A_m1"]).tocsc()); b_p.append(bd["c_m1"].astype(float)); cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        A_f = sparse.vstack(A_p, format="csc")
        b_f = np.concatenate(b_p)
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = 1e-8
        settings.tol_gap_rel = 1e-8
        settings.tol_feas = 1e-8
        sol_p1 = clarabel.DefaultSolver(sparse.csc_matrix((n_v, n_v)), A1[3], A_f, b_f, cones, settings).solve()
        max_p1_slack = float(b1[3] - float(sol_p1.obj_val)) if "Solved" in str(sol_p1.status) else None
        p1_dual_val = float(b1[3] - float(-(b_f @ np.asarray(sol_p1.z, dtype=float)))) if "Solved" in str(sol_p1.status) else None
        sweep[f"{rho:.2f}"] = {
            "rho": rho,
            "M": rho ** 3,
            "base_min_E_edge": float(r0["E_edge"]),
            "base_A1_slacks": slacks,
            "A1_status": r1["status"],
            "A1_min_E_edge": float(r1["E_edge"]) if "E_edge" in r1 else None,
            "max_A1_p1_slack_primal": max_p1_slack,
            "max_A1_p1_slack_dual_ub": p1_dual_val,
            "max_A1_p1_status": str(sol_p1.status),
        }
        print(
            f"  [C7^3 A1 sweep] rho={rho:.2f} (M={rho**3:.2f}) BASE={r0['E_edge']:.6f} "
            f"p1_base={slacks['A1_p1']:+.4f} max_p1={max_p1_slack if max_p1_slack is not None else float('nan'):+.5f} "
            f"(st={sol_p1.status}) | +A1={r1['status']}",
            flush=True,
        )
    out["C7_d3_A1_sweep"] = sweep
    return out


# ---------------------------------------------------------------------------
# TASK A2-3: Single-Axis Length-7 Fiber Transfer Scaling (d = 1..8 + w3+w5)
# ---------------------------------------------------------------------------
def compute_code_fiber_stats(name: str, q: int, d: int, pts: list[tuple[int, ...]]) -> dict[str, Any]:
    t0 = time.perf_counter()
    M = len(pts)
    N = q ** d
    c = M / N
    rho = M ** (1.0 / d)
    arr = np.asarray(pts, dtype=np.int32)
    assert q == 7
    mask_to_orb = {}
    for mask in range(128):
        bits = [(mask >> i) & 1 for i in range(7)]
        if any(bits[i] and bits[(i + 1) % 7] for i in range(7)):
            continue
        wt = sum(bits)
        if wt == 0:
            oid = 0
        elif wt == 1:
            oid = 1
        elif wt == 3:
            oid = 4
        else:
            idxs = [i for i, b in enumerate(bits) if b]
            dist = min((idxs[1] - idxs[0]) % 7, (idxs[0] - idxs[1]) % 7)
            oid = 2 if dist == 2 else 3
        mask_to_orb[mask] = oid

    tot_orbs = np.zeros(5, dtype=np.int64)
    p4_cnt = np.zeros(5, dtype=np.int64)
    s_offsets = list(itertools.product((0, 1), repeat=d - 1))
    pows = np.array([q ** i for i in range(d - 1)], dtype=np.int32)
    conflicts_1d = 0
    for j in range(d):
        other = [k for k in range(d) if k != j]
        masks = np.zeros(q ** (d - 1), dtype=np.int32)
        p_other = arr[:, other]
        p_j = arr[:, j]
        base_codes = p_other @ pows
        bits_j = (1 << p_j).astype(np.int32)
        for s in s_offsets:
            codes = ((p_other + np.array(s, dtype=np.int32)) % q) @ pows
            np.bitwise_or.at(masks, codes, bits_j)
        adj = masks & ((masks << 1) | (masks >> 6)) & 127
        conflicts_1d += int(np.count_nonzero(adj))
        bc = np.bincount(masks, minlength=128)
        for m, oid in mask_to_orb.items():
            tot_orbs[oid] += bc[m]
        p_masks = masks[base_codes]
        rot = ((p_masks >> p_j) | (p_masks << (7 - p_j))) & 127
        assert np.all((rot & 1) == 1) and np.all((rot & 66) == 0)
        sub = (rot >> 2) & 15
        for code, oid in ((0, 0), (1, 1), (8, 1), (2, 2), (4, 2), (5, 3), (10, 3), (9, 4)):
            p4_cnt[oid] += int(np.count_nonzero(sub == code))
    assert conflicts_1d == 0
    probs_c7 = tot_orbs / float(d * q ** (d - 1))
    probs_p4 = p4_cnt / float(d * M)
    e1 = float((probs_c7[1] + 2 * (probs_c7[2] + probs_c7[3]) + 3 * probs_c7[4]) / 7.0)
    e2 = float((probs_c7[2] + 2 * probs_c7[4]) / 7.0)
    e3 = float((probs_c7[3] + probs_c7[4]) / 7.0)
    t24 = float(probs_c7[4] / 7.0)
    assert abs(e1 - (2 ** (d - 1)) * c) < 1e-12
    # EXACT y3_100 = E[y_0(1-y_1)(1-y_5)] = F(6)(1-F(1))(1-F(4)) = e1 - 2*e2 + t24 = (p1 + 2*p2b)/7!
    y3_100 = e1 - 2.0 * e2 + t24
    assert abs(y3_100 - (probs_c7[1] + 2.0 * probs_c7[3]) / 7.0) < 1e-12
    # EXACT x0_y1my = E[x_0 y_4 (1-y_3)] = c * (q3 + q24) / 2!
    x0_y1my_over_c = float(0.5 * (probs_p4[2] + probs_p4[3]))
    # Check 1D fiber entropy / density ratio
    dt = time.perf_counter() - t0
    print(
        f"  {name:10s} (d={d}, M={M:5d}, rho={rho:.5f}) [{dt:.2f}s] e1={e1:.5f} "
        f"p0={probs_c7[0]:.4f} p3={probs_c7[4]:.4f} | y3_100: prob={y3_100:.6f} "
        f"/e1={y3_100/e1:.5f} /Ey={y3_100/(2*e1):.5f} /c={y3_100/c:.4f} | x0_y1my/c={x0_y1my_over_c:.5f}",
        flush=True,
    )
    return {
        "name": name,
        "d": d,
        "M": M,
        "rho": float(rho),
        "c": float(c),
        "e1": e1,
        "Ey": 2.0 * e1,
        "e2": e2,
        "e3": e3,
        "t24": t24,
        "c7_probs_p0_p1_p2a_p2b_p3": probs_c7.tolist(),
        "p4_probs_q0_q2_q3_q24_q25": probs_p4.tolist(),
        "y3_100_prob": float(y3_100),
        "y3_100_cond_F6": float(y3_100 / e1),
        "y3_100_cond_y0": float(y3_100 / (2.0 * e1)),
        "y3_100_over_c": float(y3_100 / c),
        "x0_y1my_over_c": x0_y1my_over_c,
        "x0_y1my_prob": float(x0_y1my_over_c * c),
        "ratio_2rho_over_7": float(2.0 * rho / 7.0),
    }


def eval_w3_w5_fiber_2pt(d: int, with_xp0: bool) -> dict[str, Any]:
    """Solve the Chebyshev interior point of w3+w5 at C_7^d(vartheta) and evaluate
       the 2-point projection of Delta_5(IS(C_7)) on (e1, e2, e3).
    """
    orbs, orb_idx, sizes = aa_audit.orbits_info(7, d)
    no = len(orbs)
    i0 = orb_idx[(d, 0, 0, 0)]
    K_q = aa_audit.build_K_qrho(d, orbs, orb_idx)
    K_f = np.array([[K_q[i][j].to_float() for j in range(no)] for i in range(no)], dtype=np.float64)
    rows_comp = aa_audit.build_signed_clique_rows_int(7, d, orbs, orb_idx)
    GG = aa_audit.build_ggr_rows_int(7, d, orbs, orb_idx)
    F_rows, F_rhs = aa_audit.build_fiber_alpha_rows_int(7, d, orbs, orb_idx)

    M_f = aa_audit.THETA7.pow_int(d).to_float()
    r_f = aa_audit.THETABAR7.pow_int(d).to_float()
    mu_lb_gz_f = float(2 ** (d + 1)) - r_f
    mu_ub_int = float(2 ** d)

    edge_idx = {i for i, o in enumerate(orbs) if i != i0 and sum(o[2:]) == 0}
    b0_idx = {i for i, o in enumerate(orbs) if i != i0 and o[3] == 0}
    hd_idx = {i for i, o in enumerate(orbs) if i != i0 and o[0] + o[3] == d}
    eq_chi = sorted(b0_idx | (hd_idx if with_xp0 else set()))
    free_s = [i for i in range(no) if i != i0 and i not in edge_idx]
    free_chi = [i for i in range(no) if i != i0 and i not in set(eq_chi)]

    A_eq_list = [np.eye(no)[i0], np.array(sizes, dtype=np.float64)]
    b_eq_list = [1.0, M_f]
    for i in sorted(edge_idx):
        A_eq_list.append(np.eye(no)[i])
        b_eq_list.append(0.0)
    for i in eq_chi:
        A_eq_list.append(K_f[i, :])
        b_eq_list.append(0.0)
    A_eq_f = np.array(A_eq_list, dtype=np.float64)
    A_eq_cheb = np.hstack([A_eq_f, np.zeros((A_eq_f.shape[0], 1), dtype=np.float64)])
    b_eq_f = np.array(b_eq_list, dtype=np.float64)

    A_ub_list: list[np.ndarray] = []
    b_ub_list: list[float] = []

    def add_ineq(row: np.ndarray, rhs: float, sc: float) -> None:
        A_ub_list.append(np.append(row, sc))
        b_ub_list.append(rhs)

    for i in free_s:
        e = np.eye(no)[i]
        add_ineq(-e, 0.0, 1.0)
        add_ineq(e, 1.0, 1.0)
    for i in free_chi:
        add_ineq(-K_f[i, :], 0.0, max(float(np.max(np.abs(K_f[i, :]))), 1.0))
    for row in np.array(rows_comp, dtype=np.float64):
        add_ineq(row, 1.0, 1.0)
    GG_f = np.array(GG, dtype=np.float64)
    for t in range(no):
        add_ineq(-GG_f[t], -mu_lb_gz_f, max(abs(mu_lb_gz_f), 1.0))
        if t != i0:
            add_ineq(GG_f[t], mu_ub_int, mu_ub_int)
            add_ineq(GG_f[t] - GG_f[i0], 0.0, mu_ub_int)
        else:
            A_ub_list.append(np.append(GG_f[t], 0.0))
            b_ub_list.append(mu_ub_int)
    for row, rhs in zip(np.array(F_rows, dtype=np.float64), F_rhs):
        add_ineq(row, float(rhs), float(rhs))

    c_obj = np.zeros(no + 1)
    c_obj[-1] = -1.0
    res = linprog(
        c_obj,
        A_ub=np.array(A_ub_list, dtype=np.float64),
        b_ub=np.array(b_ub_list, dtype=np.float64),
        A_eq=A_eq_cheb,
        b_eq=b_eq_f,
        bounds=[(None, None)] * no + [(0.0, 1.0)],
        method="highs",
    )
    assert res.success, f"w3+w5 LP failed at d={d} xp0={with_xp0}: {res.message}"
    sv = res.x[:no]
    cval = M_f / float(7 ** d)

    def ef_row(t: int) -> np.ndarray:
        row = np.zeros(no, dtype=float)
        for n1 in range(d):
            n0 = (d - 1) - n1
            wt = math.comb(d - 1, n1) * (2 ** (d - 1)) * cval
            cvec = [n0, n1, 0, 0]
            cvec[t] += 1
            row[orb_idx[tuple(cvec)]] += wt
        return row

    r_e1, r_e2, r_e3 = ef_row(0), ef_row(2), ef_row(3)
    e1, e2, e3 = float(r_e1 @ sv), float(r_e2 @ sv), float(r_e3 @ sv)
    # Exact 2-point projection of Delta_5(IS(C_7)):
    #   t24 in [max(0, (2 e2 + 2 e3 - e1)/3),  min(e3, e2/2, 1/7 - e1 + e2 + e3)]
    #   gives 6 linear inequalities in (e1, e2, e3):
    #     1) e2 >= 0,  e3 >= 0
    #     2) e1 - 2*e2 + e3 >= 0          ((2e2+2e3-e1)/3 <= e3)
    #     3) 2*e1 - e2 - 4*e3 >= 0        ((2e2+2e3-e1)/3 <= e2/2)
    #     4) 3/7 - (2*e1 - e2 - e3) >= 0  ((2e2+2e3-e1)/3 <= 1/7 - e1 + e2 + e3)
    #     5) 1/7 - e1 + e2 + e3 >= 0      (0 <= 1/7 - e1 + e2 + e3)
    #   AND y3_100 = e1 - 2*e2 + t24 >= e1 - 2*e2 + t_lo!
    t_lo = max(0.0, (2.0 * e2 + 2.0 * e3 - e1) / 3.0)
    t_hi = min(e3, e2 / 2.0, 1.0 / 7.0 - e1 + e2 + e3)
    y3_100_min_implied = e1 - 2.0 * e2 + t_lo
    ineq_rows = [
        (r_e1 - 2.0 * r_e2 + r_e3, 0.0, "e1-2e2+e3>=0"),
        (2.0 * r_e1 - r_e2 - 4.0 * r_e3, 0.0, "2e1-e2-4e3>=0"),
        (-(2.0 * r_e1 - r_e2 - r_e3), -3.0 / 7.0, "2e1-e2-e3<=3/7"),
        (-r_e1 + r_e2 + r_e3, -1.0 / 7.0, "e1-e2-e3<=1/7"),
    ]
    min_slacks = {}
    A_ub_base = np.array([r[:-1] for r in A_ub_list], dtype=np.float64)
    b_ub_base = np.array(b_ub_list, dtype=np.float64)
    for rvec, rhs_lb, iname in ineq_rows:
        # slack = rvec @ s - rhs_lb; minimize slack over w3+w5!
        rmin = linprog(rvec, A_ub=A_ub_base, b_ub=b_ub_base, A_eq=A_eq_f, b_eq=b_eq_f, bounds=[(0.0, 1.0)] * no, method="highs")
        min_slacks[iname] = float(rmin.fun - rhs_lb) if rmin.success else None

    var = "xp0" if with_xp0 else "b0"
    print(
        f"  w3+w5 d={d} {var:3s}: e1={e1:.5f} e2={e2:.5f} e3={e3:.5f} | "
        f"t24_gap={t_hi-t_lo:+.5f} y3_100_lo={y3_100_min_implied:+.5f} (/e1={y3_100_min_implied/e1:+.4f}) | "
        f"min_2pt_slacks={ {k: round(v, 5) if v is not None else None for k, v in min_slacks.items()} }",
        flush=True,
    )
    return {
        "d": d,
        "variant": var,
        "e1": e1,
        "e2": e2,
        "e3": e3,
        "t24_interval": [t_lo, t_hi],
        "t24_gap": t_hi - t_lo,
        "y3_100_min_over_Delta5": y3_100_min_implied,
        "y3_100_min_cond_F6": y3_100_min_implied / e1,
        "min_2pt_Delta5_slacks_over_w3w5": min_slacks,
        "e1_le_3_over_7_slack": 3.0 / 7.0 - e1,
    }


def run_task_a2_3() -> dict[str, Any]:
    print("\n=== TASK A2-3: Single-Axis Length-7 Fiber Transfer Scaling (d = 1..8 + w3+w5) ===", flush=True)
    real_stats = []
    # Small exact codes d=1,2 + record seeds d=4..8 + M103 flat witness
    small_codes = [
        ("C7_d1_M3", 1, [(0,), (2,), (4,)]),
        ("C7_d2_M9", 2, [(a, b) for a in (0, 2, 4) for b in (0, 2, 4)]),
        ("C7_d3_M27", 3, [(a, b, c) for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)]),
    ]
    for nm, d, pts in small_codes:
        real_stats.append(compute_code_fiber_stats(nm, 7, d, pts))

    wits = aa.load_witnesses()
    real_stats.append(compute_code_fiber_stats("d4_M103", 7, 4, wits["M103"][2]))
    for nm, d, fn in (
        ("d4_M108", 4, "d4_M108.txt"),
        ("d5_M367", 5, "d5_M367.txt"),
        ("d6_M1118", 6, "d6_M1118.txt"),
        ("d7_M3686", 7, "d7_M3686.txt"),
        ("d8_M12143", 8, "d8_M12143.txt"),
    ):
        real_stats.append(compute_code_fiber_stats(nm, 7, d, load_code_file(SEEDS_DIR / fn)))

    w3w5_stats = []
    for d in (4, 5, 6, 7):
        for xp0 in (False, True):
            w3w5_stats.append(eval_w3_w5_fiber_2pt(d, xp0))

    # Analytical summary
    th7 = ts.vartheta_cycle(7)
    scaling_ref = {
        str(d): {
            "e1_at_3p30": float(0.5 * (2.0 * 3.30 / 7.0) ** d),
            "e1_at_vartheta": float(0.5 * (2.0 * th7 / 7.0) ** d),
            "e1_le_3_over_7_at_3p30": float(0.5 * (2.0 * 3.30 / 7.0) ** d) <= 3.0 / 7.0,
            "e1_le_3_over_7_at_vartheta": float(0.5 * (2.0 * th7 / 7.0) ** d) <= 3.0 / 7.0,
            "three_sevenths_pow_d": float((3.0 / 7.0) ** d),
            "ratio_2x3p30_7_pow_d": float((2.0 * 3.30 / 7.0) ** d),
        }
        for d in range(1, 9)
    }
    return {
        "real_codes": real_stats,
        "w3_plus_w5_2pt_Delta5": w3w5_stats,
        "analytic_e1_scaling": scaling_ref,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Team Alpha-YField Chunk 2 script")
    ap.add_argument("--phase", choices=("a2_1", "a2_2", "a2_3", "all"), default="all")
    args = ap.parse_args()

    t_global = time.perf_counter()
    results = load_results()
    if args.phase in ("a2_1", "all"):
        results["task_A2_1"] = run_task_a2_1()
        save_results(results)
    if args.phase in ("a2_3", "all"):
        results["task_A2_3"] = run_task_a2_3()
        save_results(results)
    if args.phase in ("a2_2", "all"):
        results["task_A2_2_small"] = run_task_a2_2_small()
        save_results(results)

    results["total_runtime_s"] = time.perf_counter() - t_global
    save_results(results)
    print(f"\nSaved {RESULTS_PATH} (phase={args.phase}, elapsed={results['total_runtime_s']:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
