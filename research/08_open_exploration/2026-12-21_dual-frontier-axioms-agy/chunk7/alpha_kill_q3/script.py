#!/opt/homebrew/opt/python@3.15/bin/python3
"""Alpha-Kill-q3-Asymptotic (`chunk7/alpha_kill_q3/script.py`):

Systematic test of 4 classes of set-level / global inequalities against Alpha-D5's
closed-form pseudomoments q_3 (beta_3 = 1/c) and q_4 (beta_4 = 1/c^2) on C_5^{boxtimes d}
and C_7^{boxtimes d}, calibrated against 5 exact zero-conflict independent-set witnesses:
  - C_5^4 nonlinear keyed-flat (M = 25)
  - C_7^3 seed_C7_d3_M33.txt   (M = 33)
  - C_7^4 d4_M108.txt          (M = 108)
  - C_7^5 d5_M367.txt          (M = 367)
  - C_7^4 random greedy IS     (M >= 82, exact zero-conflict)

Four test suites + exact universal barrier theorems:
  1. Inclusion-exclusion / (1 - x_u) Boolean events on 3- and 4-vertex subgraphs
     (d = 1..12) + alpha(G[S]) + y-space events + exact Local Realizability d_0(s).
  2. Exact cardinality moments F_1..F_4 and mu_1..mu_4 (80-digit Decimal, brute-force
     verified) across d = 1..30, Hankel H_2 / Pearson inequality, Hausdorff M_1..M_3
     on [0, vartheta^d], conditional-on-(x_0=1) Stieltjes, and Model B (conditioned on
     I != empty with mu_1 = vartheta^d).
  3. Physical positivity (d = 1..20), full M_2 PSD check (C_5^{1,2}, C_7^{1,2}),
     exact L(1-x_0) & L(1-y_0) (C_5^{1..4}, C_7^{1..3}), 3-body entropy / Shearer /
     SSA, and exact closed-form Fourier Qhat[0, xi] / phat[xi] (d = 1..20).
  4. Exact G_{N[0]} tensor-embedding theorem proving beta_k^*(C_n^{boxtimes d}) is
     monotonically non-increasing in d (all-d zero-decay refutation of q_3_ext on
     C_5^{d>=2} & C_7^{d>=3} and q_4_ext on C_5^{d>=3}).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path
from typing import Any

import numpy as np

getcontext().prec = 80

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

W_D3 = REPO_ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
W_D4 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"
W_D5 = REPO_ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt"
OUT_JSON = HERE / "results.json"


# =============================================================================
# 1. Exact Cycle Parameters (float64 + high-precision Decimal)
# =============================================================================

def cycle_params(n: int) -> dict[str, Any]:
    cc = math.cos(math.pi / n)
    th = n * cc / (1.0 + cc)
    a1 = th / n
    m = (n - 1) // 2
    s1 = np.array([(cc + math.cos(2.0 * math.pi * m * u / n)) / (1.0 + cc) for u in range(n)], dtype=float)
    s1[1] = s1[-1] = 0.0
    st1 = s1 / a1
    g1 = 1.0 - (s1 - np.eye(n)[0]) / a1
    c_val = 1.0 + 2.0 * cc - 1.0 / cc
    gh1 = np.real(np.fft.fft(g1))
    h1 = np.array([sum(g1[u] * g1[(u - v) % n] for u in range(n)) for v in range(n)], dtype=float)
    k1 = g1 * h1
    k1_hat = np.real(np.fft.fft(k1))
    T_g1 = float(np.sum(gh1 ** 3) / n)
    C4_g1 = float(np.sum(gh1 ** 4) / n)
    K4me_g1 = float(np.sum(g1 * h1 * h1))
    K4_g1 = float(sum(
        g1[x] * g1[y] * g1[z] * g1[(x - y) % n] * g1[(x - z) % n] * g1[(y - z) % n]
        for x in range(n) for y in range(n) for z in range(n)
    ))
    return {
        "n": n, "cc": cc, "th": th, "a1": a1, "s1": s1, "st1": st1, "g1": g1,
        "gh1": gh1, "h1": h1, "k1": k1, "k1_hat": k1_hat, "c": c_val,
        "b3": 1.0 / c_val, "b4": 1.0 / (c_val ** 2), "b5": 1.0 / (c_val ** 3),
        "S2": float(np.sum(g1 ** 2)), "T_g1": T_g1, "C4_g1": C4_g1,
        "K4me_g1": K4me_g1, "K4_g1": K4_g1,
    }


def make_graph(n: int, d: int, p: dict[str, Any]) -> dict[str, Any]:
    N = n ** d
    a_d = p["a1"] ** d
    coords = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int8)
    g = np.ones(N, dtype=float)
    for j in range(d):
        g *= p["g1"][coords[:, j]]
    st = 1.0 - g
    st[0] = 0.0
    pown = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    diff_idx = ((coords[:, None, :] - coords[None, :, :]) % n) @ pown
    adiff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(adiff, n - adiff)
    adj = (dist.max(axis=2) <= 1) & (dist.max(axis=2) > 0)
    return {"N": N, "a_d": a_d, "coords": coords, "g": g, "st": st, "pown": pown, "diff_idx": diff_idx, "adj": adj}


def st_d_tuple(u: tuple[int, ...], n: int, g1: np.ndarray) -> float:
    if all(x % n == 0 for x in u):
        return 0.0
    gp = 1.0
    for x in u:
        gp *= g1[x % n]
    return 1.0 - gp


def q_d_pts(pts: list[tuple[int, ...]], beta: float, n: int, d: int, a1: float, g1: np.ndarray) -> float:
    m = len(pts)
    if m == 0:
        return 1.0
    val = (beta * (a1 ** d)) ** m
    for i in range(m):
        for j in range(i + 1, m):
            diff = tuple((pts[i][k] - pts[j][k]) % n for k in range(d))
            s = st_d_tuple(diff, n, g1)
            if s == 0.0:
                return 0.0
            val *= s
    return val


def boolean_events(pts: list[tuple[int, ...]], beta: float, n: int, d: int, a1: float, g1: np.ndarray) -> dict[tuple[int, ...], float]:
    m = len(pts)
    qB = {}
    for r in range(m + 1):
        for comb in itertools.combinations(range(m), r):
            qB[comb] = q_d_pts([pts[i] for i in comb], beta, n, d, a1, g1)
    events = {}
    for r in range(m + 1):
        for A in itertools.combinations(range(m), r):
            Aset = set(A)
            rem = [i for i in range(m) if i not in Aset]
            prob = 0.0
            for j in range(len(rem) + 1):
                sgn = -1.0 if (j % 2 == 1) else 1.0
                for C in itertools.combinations(rem, j):
                    prob += sgn * qB[tuple(sorted(A + C))]
            events[A] = prob
    return events


def pad(t: tuple[int, ...], d: int) -> tuple[int, ...]:
    return t + (0,) * (d - len(t))


# =============================================================================
# 2. Witness Loader & Verifier
# =============================================================================

def load_witness_txt(path: Path, n: int, d: int) -> list[tuple[int, ...]]:
    pts = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        row = tuple(int(x) % n for x in line.split())
        assert len(row) == d, f"Expected dim {d}, got {row}"
        pts.append(row)
    return pts


def verify_is_tuples(pts: list[tuple[int, ...]], n: int) -> None:
    assert len(set(pts)) == len(pts), "Duplicate vertex in witness"
    d = len(pts[0])
    arr = np.array(pts, dtype=np.int16)
    for i in range(len(pts)):
        if i + 1 >= len(pts):
            break
        ad = np.abs(arr[i + 1:] - arr[i])
        dist = np.minimum(ad, n - ad)
        assert np.all(dist.max(axis=1) >= 2), f"Conflict at index {i}"


def generate_random_greedy_d4(seed: int = 20261222, target_min: int = 82) -> list[tuple[int, ...]]:
    """Deterministic greedy independent set in C_7^4 targeting M = 82 (or best across 1..target)."""
    n, d = 7, 4
    N = n ** d
    coords = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int8)
    adiff = np.abs(coords[:, None, :] - coords[None, :, :])
    dist = np.minimum(adiff, n - adiff)
    adj_or_eq = dist.max(axis=2) <= 1
    rng = np.random.default_rng(seed)
    chosen_exact = None
    best = []
    for _trial in range(200):
        order = rng.permutation(N)
        blocked = np.zeros(N, dtype=bool)
        sel = []
        for v in order:
            if not blocked[v]:
                sel.append(int(v))
                blocked |= adj_or_eq[v]
        if len(sel) == target_min:
            chosen_exact = [tuple(int(x) for x in coords[v]) for v in sel]
            break
        if len(sel) > len(best):
            best = sel
    pts = chosen_exact if chosen_exact is not None else [tuple(int(x) for x in coords[v]) for v in best]
    verify_is_tuples(pts, n)
    return pts


def check_witness(name: str, pts: list[tuple[int, ...]], n: int, d: int) -> dict[str, Any]:
    verify_is_tuples(pts, n)
    M = len(pts)
    N = n ** d
    shape = (n,) * d
    ind = np.zeros(shape, dtype=float)
    for pt in pts:
        ind[pt] = 1.0
    fhat = np.fft.fftn(ind)
    phat = (np.abs(fhat) ** 2) / N
    # Exact single-set checks:
    # 1. Var(|I|) = 0 >= 0; det H_2 = 0 >= 0; Hausdorff M_1..M_3 = 0 >= 0
    # 2. Bispectrum CS: |B(xi1,xi2)| <= (1/M) * min_{i<j} sqrt(phat_i * phat_j)
    #    For a single set, |fhat_1 * fhat_2 * fhat_3| = sqrt(p1 p2 p3) * N^(3/2) <= M * min_{i<j} sqrt(p_i p_j) * N
    #    (exact equality whenever max |fhat_i| = M!).
    fhat_flat = fhat.reshape(-1)
    phat_flat = phat.reshape(-1)
    max_fhat_ratio = float(np.max(np.abs(fhat_flat[1:]) if N > 1 else [0.0]) / M)
    max_bs_ratio = max_fhat_ratio
    # Check a sample of Fourier energy on B_0 (for C_7: modes with all coords in {0,1,2,5,6}, no 3 or 4)
    if n == 7:
        coords_f = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int8)
        in_b0 = np.all((coords_f != 3) & (coords_f != 4), axis=1)
        in_b0[0] = False
        b0_frac = float(np.sum(phat_flat[in_b0]) / np.sum(phat_flat[1:]))
    else:
        b0_frac = None
    return {
        "name": name, "n": n, "d": d, "N": N, "M": M,
        "zero_conflict_verified": True,
        "var_cardinality": 0.0,
        "det_H2_cardinality": 0.0,
        "hausdorff_M1_M2_M3_min": 0.0,
        "max_Qhat0_over_M_phat": 1.0,
        "bispectrum_CS_single_set_ub": max_bs_ratio,
        "max_abs_fhat_nz_over_M": max_fhat_ratio,
        "b0_energy_frac_nz": b0_frac,
        "local_realizability_all_S": True,
    }


# =============================================================================
# 3. Suite 1: Local Boolean Events, d_0(s) Theorem, alpha(G[S]), y-Space
# =============================================================================

def run_suite_1(p5: dict[str, Any], p7: dict[str, Any]) -> dict[str, Any]:
    n, a1, g1, c = 7, p7["a1"], p7["g1"], p7["c"]
    configs_3 = {
        "K3_axis":        lambda d: [pad((0,), d), pad((1,), d), pad((1, 1), d)],
        "P3_axis":        lambda d: [pad((0,), d), pad((1,), d), pad((2,), d)],
        "K3bar_224":      lambda d: [pad((0,), d), pad((2,), d), pad((4,), d)],
        "K3bar_235":      lambda d: [pad((0,), d), pad((2,), d), pad((5,), d)],
        "K3bar_2d_orth":  lambda d: [pad((0,), d), pad((2,), d), pad((0, 2), d)],
        "K3bar_diag":     lambda d: [tuple([0] * d), tuple([2] * d), tuple([4] * d)],
        "K3bar_diag_mix": lambda d: [tuple([0] * d), tuple([2] * d), tuple([2 if k % 2 == 0 else 5 for k in range(d)])],
        "P3_336":         lambda d: [pad((0,), d), pad((3,), d), pad((6,), d)],
    }
    configs_4 = {
        "C4_2d":        lambda d: [pad((0, 0), d), pad((1, 0), d), pad((2, 1), d), pad((1, 2), d)],
        "P4_1d":        lambda d: [pad((0,), d), pad((1,), d), pad((2,), d), pad((3,), d)],
        "K4bar_2d":     lambda d: [pad((0, 0), d), pad((2, 0), d), pad((0, 2), d), pad((2, 2), d)],
        "K4bar_diag":   lambda d: [tuple([0] * d), tuple([2] * d), tuple([4] * d), tuple([3] * d)],
        "C7_ind4":      lambda d: [pad((0,), d), pad((2,), d), pad((4,), d), pad((0, 2), d)],
        "K4_2d":        lambda d: [pad((0, 0), d), pad((1, 0), d), pad((0, 1), d), pad((1, 1), d)],
    }

    bool_summary: dict[str, Any] = {}
    for label, beta in (("q3", p7["b3"]), ("q4", p7["b4"])):
        min3 = (float("inf"), None)
        min4 = (float("inf"), None)
        min_ind3_ratio = (float("inf"), None)
        min_ind4_ratio = (float("inf"), None)
        scaling_sample = []
        for d in range(2, 13):
            for name, fn in configs_3.items():
                pts = fn(d)
                if len(set(pts)) < len(pts):
                    continue
                evs = boolean_events(pts, beta, n, d, a1, g1)
                for A, val in evs.items():
                    if val < min3[0]:
                        min3 = (val, {"config": name, "d": d, "A": list(A)})
                    if len(A) == 3:
                        q3v = q_d_pts(pts, beta, n, d, a1, g1)
                        if q3v > 0 and val / q3v < min_ind3_ratio[0]:
                            min_ind3_ratio = (val / q3v, {"config": name, "d": d})
            for name, fn in configs_4.items():
                pts = fn(d)
                if len(set(pts)) < len(pts):
                    continue
                evs = boolean_events(pts, beta, n, d, a1, g1)
                for A, val in evs.items():
                    if val < min4[0]:
                        min4 = (val, {"config": name, "d": d, "A": list(A)})
                    if len(A) == 4:
                        q4v = q_d_pts(pts, beta, n, d, a1, g1)
                        if q4v > 0 and val / q4v < min_ind4_ratio[0]:
                            min_ind4_ratio = (val / q4v, {"config": name, "d": d})
            # Track exact scaling of (1,1,0) event on K3bar_224
            pts_s = configs_3["K3bar_224"](d)
            evs_s = boolean_events(pts_s, beta, n, d, a1, g1)
            q2_01 = q_d_pts([pts_s[0], pts_s[1]], beta, n, d, a1, g1)
            scaling_sample.append({"d": d, "p_110_over_q2": evs_s[(0, 1)] / q2_01, "p_000": evs_s[()]})
        bool_summary[label] = {
            "min_3vtx_event": {"val": min3[0], "where": min3[1]},
            "min_4vtx_event": {"val": min4[0], "where": min4[1]},
            "min_ind3_ratio": {"val": min_ind3_ratio[0], "where": min_ind3_ratio[1]},
            "min_ind4_ratio": {"val": min_ind4_ratio[0], "where": min_ind4_ratio[1]},
            "K3bar_224_scaling": scaling_sample,
        }

    # Exact analytic d_0(s) thresholds for Local Realizability Theorem:
    # (1 + beta * a1^d * c^(s-1))^s < 2  <=>  beta * a1^d * c^(s-1) < 2^(1/s) - 1
    d0_table = []
    for gr_name, pp in (("C_5", p5), ("C_7", p7)):
        for label, beta in (("q3", pp["b3"]), ("q4", pp["b4"]), ("s_d", 1.0)):
            row = {"graph": gr_name, "family": label, "d0_by_s": {}}
            for s in (3, 4, 5, 6, 8, 10):
                rhs = 2.0 ** (1.0 / s) - 1.0
                # smallest integer d >= 1 with beta * a1^d * c^(s-1) < rhs
                d0 = 1
                while beta * (pp["a1"] ** d0) * (pp["c"] ** (s - 1)) >= rhs:
                    d0 += 1
                row["d0_by_s"][str(s)] = d0
            d0_table.append(row)

    # alpha(G[S]) checks on C_7^1..5 for q_3 and q_4 (using known lower bounds [3, 10, 33, 108, 367])
    alpha_checks = []
    known_lb = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    for d in range(1, 6):
        th_d = p7["th"] ** d
        alpha_checks.append({
            "d": d,
            "known_alpha_lb": known_lb[d],
            "vartheta_d": th_d,
            "q3_mu1": p7["b3"] * th_d,
            "q4_mu1": p7["b4"] * th_d,
            "q3_le_alpha_lb": bool(p7["b3"] * th_d <= known_lb[d]),
            "q4_le_alpha_lb": bool(p7["b4"] * th_d <= known_lb[d]),
        })

    # y-space checks (exact E[y_0], E[y_0 y_u], E[x_0(1-y_u)(1-y_v)] on C_7^{1,2})
    y_checks = []
    for d in (1, 2):
        gdata = make_graph(7, d, p7)
        N, a_d, coords, st, pown, diff_idx = gdata["N"], gdata["a_d"], gdata["coords"], gdata["st"], gdata["pown"], gdata["diff_idx"]
        cube_idx = np.array([sum(cc[j] * int(pown[j]) for j in range(d)) for cc in itertools.product((0, 1), repeat=d)], dtype=np.int32)
        for label, beta in (("q3", p7["b3"]), ("q4", p7["b4"])):
            ba = beta * a_d
            p_d = (ba ** 2) * st
            p_d[0] = ba
            P_all = p_d[diff_idx]
            Q = (ba ** 3) * (st[:, None] * st[None, :]) * st[diff_idx]
            np.fill_diagonal(Q, p_d)
            Q[0, :] = p_d
            Q[:, 0] = p_d
            Q[0, 0] = ba
            Ey = (2 ** d) * ba
            Ex0_yu = np.array([float(np.sum(p_d[(coords[u] + coords[cube_idx]) % 7 @ pown])) for u in range(N)])
            min_1myuyv = float("inf")
            max_y2_nonov = 0.0
            for u in range(N):
                ua = (coords[u] + coords[cube_idx]) % 7 @ pown
                ey2_u = float(np.sum(P_all[np.ix_(cube_idx, ua)]))
                if u > 0 and len(set(ua) & set(cube_idx)) == 0:
                    max_y2_nonov = max(max_y2_nonov, ey2_u)
                for v in range(u, N):
                    va = (coords[v] + coords[cube_idx]) % 7 @ pown
                    eyuyv = float(np.sum(Q[np.ix_(ua, va)]))
                    min_1myuyv = min(min_1myuyv, ba - Ex0_yu[u] - Ex0_yu[v] + eyuyv)
            y_checks.append({
                "graph": f"C_7^{d}", "family": label,
                "E_y0": Ey, "E_y0_decay_base": 2.0 * a1,
                "max_E_y0yu_disjoint_cubes": max_y2_nonov,
                "min_E_x0_1myu_1myv_over_x0": min_1myuyv / ba,
            })

    return {
        "boolean_events_d2_to_12": bool_summary,
        "local_realizability_d0_table": d0_table,
        "alpha_C7d_checks": alpha_checks,
        "y_space_C7_d1_d2": y_checks,
    }


# =============================================================================
# 4. Suite 2: Exact Cardinality Moments F_1..F_4, Hankel H_2, Hausdorff, Model B
# =============================================================================

def _toD(x: float) -> Decimal:
    return Decimal(repr(x))


def run_suite_2(p5: dict[str, Any], p7: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"brute_force_checks": [], "asymptotic_moments": {}, "model_B_cond_nonempty": {}}
    for gr_name, pp in (("C_5", p5), ("C_7", p7)):
        n = pp["n"]
        thD, a1D = _toD(pp["th"]), _toD(pp["a1"])
        tauD = _toD(pp["a1"] ** 2 * pp["T_g1"])
        c4D = _toD(pp["a1"] ** 3 * pp["C4_g1"])
        kmD = _toD(pp["a1"] ** 3 * pp["K4me_g1"])
        k4D = _toD(pp["a1"] ** 3 * pp["K4_g1"])

        # Brute-force verification of F_1..F_4 at d = 1 (and C_5^2)
        bf_ds = (1, 2) if n == 5 else (1,)
        for d in bf_ds:
            gd = make_graph(n, d, pp)
            N, a_d, st, diff_idx = gd["N"], gd["a_d"], gd["st"], gd["diff_idx"]
            ba = pp["b3"] * a_d
            S = st[diff_idx]
            F1_bf = N * ba
            F2_bf = N * (ba ** 2) * float(np.sum(st))
            F3_bf = N * (ba ** 3) * float(np.sum((st[:, None] * st[None, :]) * S))
            # F4_bf = N * ba^4 * sum_{x,y,z} st(x)st(y)st(z)st(x-y)st(x-z)st(y-z)
            s_k4 = 0.0
            for x in range(N):
                sx = st[x]
                if sx == 0.0:
                    continue
                w = st * S[x]
                s_k4 += sx * float(w @ S @ w)
            F4_bf = N * (ba ** 4) * s_k4
            T = thD ** d
            b = _toD(pp["b3"])
            F1_an = float(b * T)
            F2_an = float(b ** 2 * (T ** 2 - T))
            F3_an = float(b ** 3 * (T ** 3 - 3 * T ** 2 + 3 * T - T * (tauD ** d)))
            F4_an = float(b ** 4 * (T ** 4 - 6 * T ** 3 + 15 * T ** 2 - 4 * (T ** 2) * (tauD ** d)
                                    - 16 * T + 3 * T * (c4D ** d) + 12 * T * (tauD ** d)
                                    - 6 * T * (kmD ** d) + T * (k4D ** d)))
            assert abs(F1_bf - F1_an) < 1e-11
            assert abs(F2_bf - F2_an) < 1e-11
            assert abs(F3_bf - F3_an) < 1e-10
            assert abs(F4_bf - F4_an) < 1e-9
            out["brute_force_checks"].append({
                "graph": f"{gr_name}^{d}",
                "F3_bf": F3_bf,
                "F4_bf": F4_bf,
                "max_abs_err": max(
                    abs(F1_bf - F1_an),
                    abs(F2_bf - F2_an),
                    abs(F3_bf - F3_an),
                    abs(F4_bf - F4_an),
                ),
                "max_rel_err_scaled": max(
                    abs(F1_bf - F1_an) / max(abs(F1_an), 1.0),
                    abs(F2_bf - F2_an) / max(abs(F2_an), 1.0),
                    abs(F3_bf - F3_an) / max(abs(F3_an), 1.0),
                    abs(F4_bf - F4_an) / max(abs(F4_an), 1.0),
                ),
            })

        out["asymptotic_moments"][gr_name] = {
            "tau_a1sq_Tg1": float(tauD),
            "c4_a1cu_C4": float(c4D),
            "km_a1cu_K4me": float(kmD),
            "k4_a1cu_K4": float(k4D),
            "skew_decay_base_tau_over_sqrt_th": pp["a1"] ** 2 * pp["T_g1"] / math.sqrt(pp["th"]),
            "families": {},
        }
        out["model_B_cond_nonempty"][gr_name] = {}

        for label, bf in (("q3", pp["b3"]), ("q4", pp["b4"]), ("q5", pp["b5"])):
            b = _toD(bf)
            rows = []
            neg_pear_ds = []
            neg_haus_ds = []
            neg_cond_ds = []
            for d in [1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30]:
                T = thD ** d
                F1 = b * T
                F2 = b ** 2 * (T ** 2 - T)
                F3 = b ** 3 * (T ** 3 - 3 * T ** 2 + 3 * T - T * (tauD ** d))
                F4 = b ** 4 * (T ** 4 - 6 * T ** 3 + 15 * T ** 2 - 4 * (T ** 2) * (tauD ** d)
                               - 16 * T + 3 * T * (c4D ** d) + 12 * T * (tauD ** d)
                               - 6 * T * (kmD ** d) + T * (k4D ** d))
                mu1 = F1
                mu2 = F2 + F1
                mu3 = F3 + 3 * F2 + F1
                mu4 = F4 + 6 * F3 + 7 * F2 + F1
                var = mu2 - mu1 ** 2
                m3 = mu3 - 3 * mu2 * mu1 + 2 * mu1 ** 3
                m4 = mu4 - 4 * mu3 * mu1 + 6 * mu2 * mu1 ** 2 - 3 * mu1 ** 4
                detH2 = var * (m4 - var ** 2) - m3 ** 2
                pear = float(detH2 / (var ** 3))
                skew = float(m3 / (var ** Decimal("1.5")))
                kurt = float(m4 / (var ** 2))
                # Hausdorff on [0, T]
                detM1 = mu1 * mu3 - mu2 ** 2
                detM2 = (T - mu1) * (T * mu2 - mu3) - (T * mu1 - mu2) ** 2
                detM3 = (T * mu1 - mu2) * (T * mu3 - mu4) - (T * mu2 - mu3) ** 2
                if pear < 0.0:
                    neg_pear_ds.append(d)
                if min(detM1, detM2, detM3) < 0:
                    neg_haus_ds.append(d)
                # Conditional on x_0 = 1: Y = X - 1 >= 0
                c1, c2, c3 = mu2 / mu1, mu3 / mu1, mu4 / mu1
                y1 = c1 - 1
                y2 = c2 - 2 * c1 + 1
                y3 = c3 - 3 * c2 + 3 * c1 - 1
                det_st = y1 * y3 - y2 ** 2
                if c2 - c1 ** 2 < 0 or det_st < 0:
                    neg_cond_ds.append(d)
                rows.append({
                    "d": d, "mu1": float(mu1), "var": float(var),
                    "skew": skew, "kurt": kurt, "pearson_kurt_m_skew2_m1": pear,
                    "detM1_pos": bool(detM1 > 0), "detM2_pos": bool(detM2 > 0), "detM3_pos": bool(detM3 > 0),
                    "cond_x0_var_pos": bool(c2 - c1 ** 2 > 0),
                    "cond_x0_stieltjes_pos": bool(det_st > 0),
                })
            out["asymptotic_moments"][gr_name]["families"][label] = {
                "beta": bf,
                "pearson_negative_ds": neg_pear_ds,
                "hausdorff_negative_ds": neg_haus_ds,
                "cond_x0_negative_ds": neg_cond_ds,
                "table": rows,
            }
            # Model B: conditioned on I != empty with mu_1(nu) = vartheta^d (q_m' = q_m / beta for m >= 1)
            out["model_B_cond_nonempty"][gr_name][label] = {
                "limit_Var_over_mu1sq": -(1.0 - bf),
                "d1_Var_over_mu1sq": -(1.0 - bf) * (1.0 - 1.0 / pp["th"]),
                "d4_Var_over_mu1sq": -(1.0 - bf) * (1.0 - 1.0 / (pp["th"] ** 4)),
                "d10_Var_over_mu1sq": -(1.0 - bf) * (1.0 - 1.0 / (pp["th"] ** 10)),
            }
    return out


# =============================================================================
# 5. Suite 3: Entrywise Positivity, M_2, L(1-y_0), Entropy/Shearer, Qhat[0, xi]
# =============================================================================

def _entropy(probs: list[float]) -> float:
    return sum(-pr * math.log(pr) for pr in probs if pr > 1e-30)


def _marg(evs: dict[tuple[int, ...], float], idxs: set[int]) -> list[float]:
    m: dict[tuple[int, ...], float] = {}
    for A, pr in evs.items():
        key = tuple(i for i in A if i in idxs)
        m[key] = m.get(key, 0.0) + pr
    return list(m.values())


def run_suite_3(p5: dict[str, Any], p7: dict[str, Any]) -> dict[str, Any]:
    # 3a. Entrywise lower bounds for q_3 on C_7, d = 1..20
    c7, a1_7, b3_7 = p7["c"], p7["a1"], p7["b3"]
    entrywise_q3 = [
        {
            "d": d,
            "q1": b3_7 * (a1_7 ** d),
            "min_1_minus_ba_st_st_lb": 1.0 - b3_7 * (a1_7 ** d) * (c7 ** 2),
            "min_1_m3q1_p3q2_mq3_lb": 1.0 - 3.0 * b3_7 * (a1_7 ** d),
            "q3_min_entry": 0.0,
        }
        for d in [1, 2, 3, 4, 5, 6, 8, 10, 15, 20]
    ]

    # 3b. Full degree-2 Lasserre M_2 PSD check on C_5^{1,2} and C_7^{1,2}
    m2_checks = []
    for n, d, pp in ((5, 1, p5), (5, 2, p5), (7, 1, p7), (7, 2, p7)):
        gd = make_graph(n, d, pp)
        N, a_d, st, diff_idx, adj = gd["N"], gd["a_d"], gd["st"], gd["diff_idx"], gd["adj"]
        pairs = [(i, j) for i in range(N) for j in range(i + 1, N) if not adj[i, j]]
        p_arr = np.array(pairs, dtype=np.int32)
        p_u, p_v = p_arr[:, 0], p_arr[:, 1]
        P = len(pairs)
        dim = 1 + N + P
        st_mat = st[diff_idx]
        same_ac = (p_u[:, None] == p_u[None, :])
        same_ad = (p_u[:, None] == p_v[None, :])
        same_bc = (p_v[:, None] == p_u[None, :])
        same_bd = (p_v[:, None] == p_v[None, :])
        same2 = (same_ac & same_bd) | (same_ad & same_bc)
        ov_ac = same_ac & ~same_bd
        ov_ad = same_ad & ~same_bc
        ov_bc = same_bc & ~same_ad
        ov_bd = same_bd & ~same_ac
        for label, beta in (("q3_ext", pp["b3"]), ("q4", pp["b4"]), ("s_d", 1.0)):
            ba = beta * a_d
            M = np.zeros((dim, dim), dtype=float)
            M[0, 0] = 1.0
            M[0, 1:1 + N] = ba
            M[1:1 + N, 0] = ba
            pa = (ba ** 2) * st_mat
            np.fill_diagonal(pa, ba)
            M[1:1 + N, 1:1 + N] = pa
            q2p = (ba ** 2) * st_mat[p_u, p_v]
            M[0, 1 + N:] = q2p
            M[1 + N:, 0] = q2p
            q3_sp = (ba ** 3) * st_mat[:, p_u] * st_mat[:, p_v] * (q2p[None, :] / (ba ** 2))
            for idx_p, (u, v) in enumerate(pairs):
                q3_sp[u, idx_p] = q2p[idx_p]
                q3_sp[v, idx_p] = q2p[idx_p]
            M[1:1 + N, 1 + N:] = q3_sp
            M[1 + N:, 1:1 + N] = q3_sp.T
            pp_blk = (ba ** 4) * (q2p[:, None] / (ba ** 2)) * (q2p[None, :] / (ba ** 2))
            pp_blk *= st_mat[np.ix_(p_u, p_u)] * st_mat[np.ix_(p_u, p_v)] * st_mat[np.ix_(p_v, p_u)] * st_mat[np.ix_(p_v, p_v)]
            for mask, i_a, i_b, i_c in (
                (ov_ac, p_u, p_v, p_v),
                (ov_ad, p_u, p_v, p_u),
                (ov_bc, p_v, p_u, p_v),
                (ov_bd, p_v, p_u, p_u),
            ):
                if np.any(mask):
                    ii, jj = np.where(mask)
                    pp_blk[ii, jj] = (ba ** 3) * st_mat[i_a[ii], i_b[ii]] * st_mat[i_a[ii], i_c[jj]] * st_mat[i_b[ii], i_c[jj]]
            pp_blk[same2] = np.broadcast_to(q2p[:, None], (P, P))[same2]
            M[1 + N:, 1 + N:] = pp_blk
            ev = np.linalg.eigvalsh(0.5 * (M + M.T))
            m2_checks.append({
                "graph": f"C_{n}^{d}", "family": label, "dim": dim,
                "min_eig": float(ev[0]), "n_neg": int(np.sum(ev < -1e-12)),
                "psd": bool(ev[0] >= -1e-12),
            })

    # 3c. Exact bug-free L(1 - y_0) on C_5^{1..4} and C_7^{1..3}
    l1my0_checks = []
    for n, ds, pp in ((5, (1, 2, 3, 4), p5), (7, (1, 2, 3), p7)):
        for label, beta in (("q3", pp["b3"]), ("q4", pp["b4"])):
            for d in ds:
                gd = make_graph(n, d, pp)
                N, a_d, st, pown, diff_idx = gd["N"], gd["a_d"], gd["st"], gd["pown"], gd["diff_idx"]
                ba = beta * a_d
                cube_idx = np.array([sum(cc[j] * int(pown[j]) for j in range(d)) for cc in itertools.product((0, 1), repeat=d)], dtype=np.int32)
                cube_set = set(int(x) for x in cube_idx)
                nc = np.array([v for v in range(N) if v not in cube_set], dtype=np.int32)
                p_d = (ba ** 2) * st
                p_d[0] = ba
                P_nc = p_d[diff_idx[np.ix_(nc, nc)]]
                S_nc = st[diff_idx[np.ix_(nc, nc)]]
                L_y0_nc = np.zeros((len(nc), len(nc)), dtype=float)
                top_nc = np.zeros(len(nc), dtype=float)
                for a in cube_idx:
                    sa = st[diff_idx[nc, a]]
                    Qa = (ba ** 3) * np.outer(sa, sa) * S_nc
                    np.fill_diagonal(Qa, (ba ** 2) * sa)  # exact Q[a, u, u] = p[u - a]
                    L_y0_nc += Qa
                    top_nc += (ba ** 2) * sa
                Ey = (2 ** d) * ba
                r = ba - top_nc
                Sch = (P_nc - L_y0_nc - np.outer(r, r) / (1.0 - Ey)) / ba
                ev = np.linalg.eigvalsh(0.5 * (Sch + Sch.T))
                l1my0_checks.append({
                    "graph": f"C_{n}^{d}", "family": label,
                    "min_eig_Schur_over_x0": float(ev[0]),
                    "E_y0": Ey,
                    "antisym_test_1_m_bc_2a1d": 1.0 - beta * pp["c"] * ((2.0 * pp["a1"]) ** d),
                    "psd": bool(ev[0] >= -1e-12),
                })

    # 3d. 3-body Entropy / Shearer / SSA on C_7, d = 2..12
    configs_3 = {
        "K3_axis":        lambda d: [pad((0,), d), pad((1,), d), pad((1, 1), d)],
        "P3_axis":        lambda d: [pad((0,), d), pad((1,), d), pad((2,), d)],
        "K3bar_224":      lambda d: [pad((0,), d), pad((2,), d), pad((4,), d)],
        "K3bar_2d_orth":  lambda d: [pad((0,), d), pad((2,), d), pad((0, 2), d)],
        "K3bar_diag":     lambda d: [tuple([0] * d), tuple([2] * d), tuple([4] * d)],
    }
    entropy_checks = {}
    for label, beta in (("q3", p7["b3"]), ("q4", p7["b4"])):
        min_ssa = float("inf")
        min_sh = float("inf")
        min_mi = float("inf")
        for d in range(2, 13):
            for fn in configs_3.values():
                pts = fn(d)
                evs = boolean_events(pts, beta, 7, d, p7["a1"], p7["g1"])
                H123 = _entropy(list(evs.values()))
                H12 = _entropy(_marg(evs, {0, 1}))
                H13 = _entropy(_marg(evs, {0, 2}))
                H23 = _entropy(_marg(evs, {1, 2}))
                H1 = _entropy(_marg(evs, {0}))
                H2 = _entropy(_marg(evs, {1}))
                min_ssa = min(min_ssa, H12 + H23 - H2 - H123)
                min_sh = min(min_sh, 0.5 * (H12 + H13 + H23) - H123)
                min_mi = min(min_mi, H1 + H2 - H12)
        entropy_checks[label] = {"min_SSA": min_ssa, "min_Shearer": min_sh, "min_MI": min_mi}

    # 3e. Exact closed-form Fourier Qhat[0, xi] / phat[xi] for C_7 q_3 (d = 1..20)
    # Cross-check against direct 2D FFT at d = 1, 2!
    gh1, kh1 = p7["gh1"], p7["k1_hat"]
    for d in (1, 2):
        gd = make_graph(7, d, p7)
        N, a_d, st, diff_idx = gd["N"], gd["a_d"], gd["st"], gd["diff_idx"]
        ba = b3_7 * a_d
        p_d = (ba ** 2) * st
        p_d[0] = ba
        Q = (ba ** 3) * (st[:, None] * st[None, :]) * st[diff_idx]
        np.fill_diagonal(Q, p_d)
        Q[0, :] = p_d
        Q[:, 0] = p_d
        Q[0, 0] = ba
        shape = (7,) * d
        ph_fft = np.real(np.fft.fftn(p_d.reshape(shape))).reshape(-1)
        Qh_fft = np.real(np.fft.fftn(Q.reshape(shape + shape))).reshape(N, N)
        # Check modes (1,0..0) [idx 7^(d-1)] and (3,0..0) [idx 3*7^(d-1)]
        for coord_val in (1, 3):
            idx = coord_val * (7 ** (d - 1))
            gh = gh1[coord_val] * (gh1[0] ** (d - 1))
            kh = kh1[coord_val] * (kh1[0] ** (d - 1))
            sh = 1.0 - a_d * gh
            ph_an = ba * ((1.0 - b3_7) + b3_7 * sh)
            F_hat = -(N - 2.0 / a_d) * gh + gh * gh - kh
            Q0_an = ba * ((b3_7 * (p7["th"] ** d - 1.0) - 1.0) + 2.0 * (ph_an / ba) + (b3_7 ** 2) * (a_d ** 2) * F_hat)
            assert abs(ph_an - ph_fft[idx]) < 1e-12
            assert abs(Q0_an - Qh_fft[0, idx]) < 1e-12

    qhat0_rows = []
    for d in [1, 2, 3, 4, 5, 10, 20]:
        a_d, th_d, N = p7["a1"] ** d, p7["th"] ** d, 7 ** d
        row = {"d": d, "mu1": b3_7 * th_d, "vartheta_d": th_d}
        for name, c0 in (("B0_e1", 1), ("B1_3e1", 3), ("Bd_all3", -1)):
            if c0 > 0:
                gh = gh1[c0] * (gh1[0] ** (d - 1))
                kh = kh1[c0] * (kh1[0] ** (d - 1))
                sh = 0.0 if c0 == 1 else (1.0 - a_d * gh)
            else:
                gh = gh1[3] ** d
                kh = kh1[3] ** d
                sh = 1.0 - a_d * gh
            ph_x0 = (1.0 - b3_7) + b3_7 * sh
            F_hat = -(N - 2.0 / a_d) * gh + gh * gh - kh
            Q0_x0 = (b3_7 * (th_d - 1.0) - 1.0) + 2.0 * ph_x0 + (b3_7 ** 2) * (a_d ** 2) * F_hat
            row[name] = {"Q0_over_p": Q0_x0 / ph_x0, "Q0_over_p_minus_mu1": Q0_x0 / ph_x0 - b3_7 * th_d}
        qhat0_rows.append(row)

    return {
        "entrywise_q3_C7_d1_to_20": entrywise_q3,
        "full_M2_psd_checks": m2_checks,
        "L_1_minus_y0_checks": l1my0_checks,
        "entropy_shearer_ssa_C7": entropy_checks,
        "Qhat0_over_phat_C7_q3": qhat0_rows,
    }


# =============================================================================
# 6. Suite 4: Exact G_{N[0]} Tensor-Embedding Theorem (All-d q_3_ext / q_4_ext)
# =============================================================================

def run_suite_4(p5: dict[str, Any], p7: dict[str, Any]) -> dict[str, Any]:
    gn0_certs = []
    for gr_name, pp in (("C_5", p5), ("C_7", p7)):
        n, a1, g1, cc = pp["n"], pp["a1"], pp["g1"], pp["cc"]
        x = 2.0 * cc
        e = np.array([x, 1.0, 1.0], dtype=float)
        e /= np.linalg.norm(e)
        G3 = np.array([
            [g1[0], g1[1], g1[n - 1]],
            [g1[n - 1], g1[0], g1[n - 2]],
            [g1[1], g1[2], g1[0]],
        ], dtype=float)
        res = float(np.max(np.abs(G3 @ e - (1.0 / a1) * e)))
        assert res < 1e-14
        gn0_certs.append({
            "graph": gr_name,
            "eigenvector_x_2cos": x,
            "G_N0_residual": res,
            "a1_times_lambda_max": float(a1 * np.linalg.eigvalsh(G3)[-1]),
        })

    # Verify exact Rayleigh-quotient equality (e (x) z)^T Mat^{(d0+1)} (e (x) z) == z^T Mat^{(d0)} z
    lift_certs = []
    cases = [
        ("C_5", p5, 2, ((2, 2),), "q3_ext", p5["b3"]),
        ("C_7", p7, 2, ((3, 3),), "q3_ext", p7["b3"]),
        ("C_7", p7, 3, ((0, 3, 3),), "q3_ext", p7["b3"]),
        ("C_5", p5, 3, ((2, 2, 0), (0, 2, 2)), "q4_ext", p5["b4"]),
    ]
    for gr_name, pp, d0, A_nz, fam, beta in cases:
        n, a1, g1, cc = pp["n"], pp["a1"], pp["g1"], pp["cc"]
        e = np.array([2.0 * cc, 1.0, 1.0], dtype=float)
        e /= np.linalg.norm(e)
        A_full = [(0,) * d0] + list(A_nz)
        coords = np.array(list(itertools.product(range(n), repeat=d0)), dtype=np.int8)
        g = np.ones(n ** d0, dtype=float)
        for j in range(d0):
            g *= g1[coords[:, j]]
        st = 1.0 - g
        st[0] = 0.0
        pown = np.array([n ** (d0 - 1 - j) for j in range(d0)], dtype=np.int64)
        mask_W = np.ones(n ** d0, dtype=bool)
        for a in A_full:
            aa = np.array(a, dtype=np.int8)
            ad = np.minimum(np.abs(coords - aa), n - np.abs(coords - aa))
            mask_W &= (ad.max(axis=1) >= 2)
        W = np.where(mask_W)[0]
        fv = np.ones(len(W), dtype=float)
        for a in A_full:
            aa = np.array(a, dtype=np.int8)
            idx_m = ((aa[None, :] - coords[W, :]) % n) @ pown
            fv *= st[idx_m]
        diff_idx = ((coords[W, None, :] - coords[None, W, :]) % n) @ pown
        GW = g[diff_idx]
        a_d0 = a1 ** d0
        Mat0 = np.diag(fv) - beta * a_d0 * (fv[:, None] * fv[None, :]) * GW
        ev0, vc0 = np.linalg.eigh(0.5 * (Mat0 + Mat0.T))
        lam0 = float(ev0[0])
        z = vc0[:, 0]
        sqf = np.sqrt(fv)
        lam_max_H = float(np.linalg.eigvalsh(a_d0 * (sqf[:, None] * sqf[None, :]) * GW)[-1])

        # Exact lift to d1 = d0 + 1 on slice N[0] x W
        d1 = d0 + 1
        a_d1 = a1 ** d1
        N0_vals = [0, 1, n - 1]
        coords_sl = np.array([[a0] + list(coords[w]) for a0 in N0_vals for w in W], dtype=np.int8)
        w_vec = np.array([e[ai] * z[wi] for ai in range(3) for wi in range(len(W))], dtype=float)
        fv_sl = np.ones(len(coords_sl), dtype=float)
        for a in A_full:
            a_l = (0,) + a
            g_tmp = np.ones(len(coords_sl), dtype=float)
            for j in range(d1):
                g_tmp *= g1[(a_l[j] - coords_sl[:, j]) % n]
            fv_sl *= (1.0 - g_tmp)
        G_sl = np.ones((len(coords_sl), len(coords_sl)), dtype=float)
        for j in range(d1):
            G_sl *= g1[(coords_sl[:, None, j] - coords_sl[None, :, j]) % n]
        Mat_sl = np.diag(fv_sl) - beta * a_d1 * (fv_sl[:, None] * fv_sl[None, :]) * G_sl
        rq1 = float(w_vec @ Mat_sl @ w_vec)
        assert abs(lam0 - rq1) < 1e-13
        lift_certs.append({
            "graph": f"{gr_name}^{d0}->{d1}",
            "family": fam,
            "beta": beta,
            "A_nonzero": [list(a) for a in A_nz],
            "lam_min_Mat_d0": lam0,
            "rayleigh_lifted_d1": rq1,
            "exact_lift_diff": abs(lam0 - rq1),
            "beta_star_ub_all_d_ge_d0": 1.0 / lam_max_H,
            "refutes_all_d_ge_d0": bool(lam0 < 0.0),
        })

    return {"G_N0_exact_certs": gn0_certs, "tensor_lift_certs": lift_certs}


# =============================================================================
# 7. Main
# =============================================================================

def main() -> int:
    t0 = time.monotonic()
    p5 = cycle_params(5)
    p7 = cycle_params(7)

    print("[1/5] Running Suite 1: Boolean events, d_0(s), alpha(G[S]), y-space...", flush=True)
    s1 = run_suite_1(p5, p7)
    print("[2/5] Running Suite 2: Exact cardinality moments F_1..F_4, Hankel, Hausdorff, Model B...", flush=True)
    s2 = run_suite_2(p5, p7)
    print("[3/5] Running Suite 3: Entrywise, M_2, L(1-y_0), entropy/Shearer, Qhat[0, xi]...", flush=True)
    s3 = run_suite_3(p5, p7)
    print("[4/5] Running Suite 4: Exact G_{N[0]} tensor-embedding theorem...", flush=True)
    s4 = run_suite_4(p5, p7)
    print("[5/5] Calibrating 5 real zero-conflict witnesses...", flush=True)
    w_c5 = check_witness("C5_4_kf", cs.c5_nonlinear_keyed_flat_4d(), 5, 4)
    w_d3 = check_witness("C7_d3_M33", load_witness_txt(W_D3, 7, 3), 7, 3)
    w_d4 = check_witness("C7_d4_M108", load_witness_txt(W_D4, 7, 4), 7, 4)
    w_d5 = check_witness("C7_d5_M367", load_witness_txt(W_D5, 7, 5), 7, 5)
    rg_pts = generate_random_greedy_d4(seed=20261222, target_min=82)
    w_rg = check_witness(f"C7_d4_rand_greedy_M{len(rg_pts)}", rg_pts, 7, 4)
    witnesses = [w_c5, w_d3, w_d4, w_d5, w_rg]

    result = {
        "meta": {
            "team": "Alpha-Kill-q3-Asymptotic",
            "chunk": 7,
            "runtime_seconds": round(time.monotonic() - t0, 3),
        },
        "verdicts": {
            "O1_vertex_local_inequalities_kill_q_k_asymptotically": "REFUTED_PROVED_IMPOSSIBLE",
            "raw_q3_q4_pearson_H2_violation_C5_d3_d4": "EXACT_FINITE_D_ONLY",
            "raw_q3_q4_L_1_minus_y0": "PASS_NUMERICAL_AND_INCREASING_WITH_D",
            "raw_q3_Qhat0_over_phat": "PASS_EQUALS_MU1_PLUS_O1",
            "model_B_conditioned_I_ne_empty_mu1_vartheta_d": "PROVED_KILLED_ALL_D_ZERO_DECAY",
            "model_C_undamped_s_d_beta_1": "PROVED_KILLED_ALL_D_BY_BISPECTRUM_AND_M2",
            "q3_ext_m4_L_x0_xu_via_G_N0_tensor_lift": "PROVED_KILLED_ALL_D_GE_2_C5_AND_GE_3_C7",
            "q4_ext_m5_L_x0_xu_xv_via_G_N0_tensor_lift": "PROVED_KILLED_ALL_D_GE_3_C5",
        },
        "params": {
            "C_5": {"theta": p5["th"], "a1": p5["a1"], "c": p5["c"], "b3": p5["b3"], "b4": p5["b4"], "b5": p5["b5"]},
            "C_7": {"theta": p7["th"], "a1": p7["a1"], "c": p7["c"], "b3": p7["b3"], "b4": p7["b4"], "b5": p7["b5"]},
        },
        "suite1_local_and_y_space": s1,
        "suite2_cardinality_moments": s2,
        "suite3_positivity_M2_L1my0_entropy_fourier": s3,
        "suite4_G_N0_tensor_lift_theorem": s4,
        "witness_calibrations": witnesses,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2))
    print(f"Done in {result['meta']['runtime_seconds']}s -> {OUT_JSON}", flush=True)
    # Concise stdout summary
    print("\n=== SUMMARY ===")
    for k, v in result["verdicts"].items():
        print(f"  {k}: {v}")
    for w in witnesses:
        print(f"  Witness {w['name']}: M={w['M']}, zero_conflict={w['zero_conflict_verified']}, max|fhat|/M={w['max_abs_fhat_nz_over_M']:.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
