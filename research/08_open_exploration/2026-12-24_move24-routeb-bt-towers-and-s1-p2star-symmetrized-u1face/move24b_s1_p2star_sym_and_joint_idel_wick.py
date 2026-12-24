#!/usr/bin/env python3
"""Move 24B (Unrestricted S1 + Theorem 24-1):
  Part 1 — Theorem 24-1 (IDel_k^joint / global Sherali-Adams level-k collapse for k=1..7):
           Overflow-safe log-space verification that global p(x) > 0 everywhere via
           sum_{j=1}^k C(n, j) (q-1)^j * sqrt(delta_k) < 1.0 using Move 23A kernels.
  Part 2 — Exact closed-form algebraic dissection of p_2* (C_7^2, supp=21, C_4-invariant,
           5 exact algebraic values in Q(beta_0)).
  Part 3 — Exact orbit-reduced HiGHS_FW on u_1-face P_n for:
           - G_n^neg (negacyclic signed-rotation, order 2n): C_7^2..4 and C_5^2..4 (G1)
           - S_n (coordinate permutations): C_7^2..4
           - B_n (full signed permutations, exact F_orb DP matrix): C_7^2..8 and C_5^2..8 (G1)
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations_with_replacement, product
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def cycle_consts(q: int) -> dict:
    m = q // 2
    beta0 = 1.0 / (2.0 * math.cos(math.pi / q))
    vbar = 1.0 + 2.0 * beta0
    vt = q / vbar
    w_adj = np.zeros(q, dtype=np.float64)
    w_adj[0] = 1.0
    w_adj[1] = beta0
    w_adj[q - 1] = beta0
    w_tilde = np.fft.fft(w_adj).real / vbar
    w_tilde[m] = 0.0
    w_tilde[q - m] = 0.0
    return {"q": q, "m": m, "beta0": beta0, "vbar": vbar, "vt": vt, "w_adj": w_adj, "w_tilde": w_tilde}


# ---------------- Part 1: Theorem 24-1 (IDel_k^joint) ----------------
def compute_m_rig_joint(q: int, n0: int, k: int, M0: float, supp: int, max_mp: int = 120) -> dict:
    ln_M0 = math.log(M0)
    ln_supp = math.log(supp)
    ln_q = math.log(q)
    ln_095 = math.log(0.95)
    m_rig_sub = None
    m_rig_joint = None
    joint_l1 = None
    for mp in range(1, max_mp + 1):
        n = n0 * mp
        ln_Mm = ln_095 + mp * ln_M0
        if ln_Mm <= math.log(3.0):
            continue
        ln_err3 = math.log(3.0) + 0.5 * (mp * ln_supp + math.log(math.log(2.0) + n * mp * ln_q))
        rhs = 0.05 - (math.exp(-ln_Mm) if ln_Mm < 50.0 else 0.0)
        if rhs <= 0.0 or (ln_err3 - ln_Mm) >= math.log(rhs):
            continue
        ln_delta = math.log(0.05 + math.exp(ln_err3 - ln_Mm)) - ln_Mm
        if m_rig_sub is None and (math.log(q ** k - 1) + 0.5 * ln_delta < -k * ln_q):
            m_rig_sub = mp
        # Global union bound: S_nk = sum_{j=1}^k C(n, j) (q - 1)^j
        if n >= k:
            s_nk = sum(math.comb(n, j) * ((q - 1) ** j) for j in range(1, k + 1))
            ln_l1 = math.log(s_nk) + 0.5 * ln_delta
            if ln_l1 < 0.0:
                m_rig_joint = mp
                joint_l1 = math.exp(ln_l1)
                break
    return {
        "q": q, "n0": n0, "k": k, "M0": M0, "supp": supp,
        "m_rig_3x": m_rig_sub, "n_rig_3x": (n0 * m_rig_sub) if m_rig_sub else None,
        "m_rig_joint": m_rig_joint, "n_rig_joint": (n0 * m_rig_joint) if m_rig_joint else None,
        "l1_excess_at_m_rig_joint": joint_l1,
    }


def run_part1_thm24_1(move23a_path: Path) -> dict:
    d23a = json.loads(move23a_path.read_text())
    c7_targets = {(2, 1), (4, 2), (5, 3), (7, 4), (9, 5), (10, 6), (12, 7)}
    c5_targets = {(2, 1), (4, 2), (8, 4), (12, 5)}
    c7_out = []
    for row in d23a["C7"]:
        if (row["n"], row["k"]) in c7_targets and row["feasible"] and row["is_tight_vt"]:
            c7_out.append(compute_m_rig_joint(7, row["n"], row["k"], row["M0"], row["supp"]))
    c5_out = []
    for row in d23a["C5_G1"]:
        if (row["n"], row["k"]) in c5_targets and row["feasible"] and row["is_tight_vt"]:
            c5_out.append(compute_m_rig_joint(5, row["n"], row["k"], row["M0"], row["supp"]))
    return {"C7": c7_out, "C5_G1": c5_out}


# ---------------- Part 2: Exact closed-form p_2* ----------------
def build_closed_form_p2star() -> np.ndarray:
    c = cycle_consts(7)
    b, vt = c["beta0"], c["vt"]
    s = vt / 49.0
    p = np.zeros((7, 7), dtype=np.float64)
    orbits = [
        (s * (2.0 * b - 1.0), [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)]),
        (s * b, [(1, 5), (2, 1), (5, 6), (6, 2)]),
        (s * (1.0 - b + b * b), [(0, 3), (0, 4), (3, 0), (4, 0)]),
        (s * 1.0, [(1, 1), (1, 6), (6, 1), (6, 6)]),
        (s * (1.0 + b - b * b), [(2, 3), (3, 5), (4, 2), (5, 4)]),
    ]
    for val, pts in orbits:
        for x, y in pts:
            p[x, y] = val
    return p


def run_part2_p2star(move23b_path: Path) -> dict:
    c = cycle_consts(7)
    b, vbar, vt = c["beta0"], c["vbar"], c["vt"]
    p = build_closed_form_p2star()
    d23b = json.loads(move23b_path.read_text())
    p_ref = np.roll(np.array(d23b["C7"][1]["best_min_Lambda"]["p"]).reshape(7, 7), -1, axis=1)
    max_diff = float(np.max(np.abs(p - p_ref)))
    c4_err = max(abs(float(p[x, y] - p[(-y) % 7, x])) for x in range(7) for y in range(7))
    ph = np.fft.fftn(p)
    b0_err = max(abs(complex(ph[i, j])) for i in range(5) for j in range(5) if not (i == 0 and j == 0) and min(i, 7 - i) < 3 and min(j, 7 - j) < 3)
    # Full B_0 mask
    b0_full = max(abs(complex(ph[i, j])) for i in range(7) for j in range(7) if (i, j) != (0, 0) and min(i, 7 - i) < 3 and min(j, 7 - j) < 3)
    # E_1 and Lambda_2
    E1 = 0.0
    for i in range(7):
        for j in range(7):
            li, lj = min(i, 7 - i), min(j, 7 - j)
            if (li == 3) + (lj == 3) == 1:
                wt = float(c["w_tilde"][j if li == 3 else i])
                E1 += wt * (ph[i, j].real ** 2 + ph[i, j].imag ** 2)
    Lam2 = (2.0 * b - E1 / 2.0) / vbar
    pos = p > 1e-15
    H_gap = float(-np.sum(p[pos] * np.log(p[pos]))) - 2.0 * math.log(vt)
    # Binomial moments L_k
    Lk = np.zeros(3, dtype=np.float64)
    for i in range(7):
        for j in range(7):
            p2v = ph[i, j].real ** 2 + ph[i, j].imag ** 2
            if p2v < 1e-24:
                continue
            a0 = float(c["w_tilde"][i]); b0 = 2.0 * b * math.cos(2.0 * math.pi * i / 7.0)
            a1 = float(c["w_tilde"][j]); b1 = 2.0 * b * math.cos(2.0 * math.pi * j / 7.0)
            Lk += p2v * np.array([a0 * a1, a0 * b1 + a1 * b0, b0 * b1])
    Lk /= np.array([1.0, vbar, vbar ** 2])
    # Spectrum table (nonzero frequencies grouped by magnitude)
    spec = []
    for i in range(7):
        for j in range(7):
            mag2 = float(ph[i, j].real ** 2 + ph[i, j].imag ** 2)
            if mag2 > 1e-12:
                spec.append({"xi": [i, j], "re": float(ph[i, j].real), "im": float(ph[i, j].imag), "abs2": mag2})
    return {
        "max_diff_vs_move23b_shifted": max_diff,
        "sum_err": abs(float(np.sum(p)) - 1.0),
        "c4_invariance_err": c4_err,
        "b0_err": b0_full,
        "supp": int(np.sum(p > 1e-12)),
        "E1": E1,
        "E1_ratio": E1 / (4.0 * b),
        "Lambda_2": Lam2,
        "H_gap": H_gap,
        "H_gap_per_dim": H_gap / 2.0,
        "L_k": [float(x) for x in Lk],
        "p_values_algebraic": [
            {"formula": "vt*(2*b-1)/49", "val": float(vt * (2 * b - 1) / 49), "count": 5},
            {"formula": "vt*b/49", "val": float(vt * b / 49), "count": 4},
            {"formula": "vt*(1-b+b^2)/49", "val": float(vt * (1 - b + b * b) / 49), "count": 4},
            {"formula": "vt/49", "val": float(vt / 49), "count": 4},
            {"formula": "vt*(1+b-b^2)/49", "val": float(vt * (1 + b - b * b) / 49), "count": 4},
        ],
        "nonzero_spectrum_count": len(spec),
        "nonzero_spectrum": spec,
    }


# ---------------- Part 3: Orbit-reduced exact HiGHS_FW ----------------
def build_orbits_explicit(q: int, n: int, group: str) -> tuple[list[np.ndarray], np.ndarray, np.ndarray]:
    """Build exact G-orbits of Z_q^n for G = 'G_neg' (order 2n) or 'S_n' (order n!)."""
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    N = q ** n
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    parent = list(range(N))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    if group == "G_neg":
        # Generator: (x_0,...,x_{n-1}) -> (-x_{n-1}, x_0,...,x_{n-2}) mod q
        gen = np.empty_like(pts)
        gen[:, 0] = (-pts[:, n - 1]) % q
        gen[:, 1:] = pts[:, :n - 1]
        g_idx = gen @ pows
        for i in range(N):
            union(i, int(g_idx[i]))
    elif group == "S_n":
        # Adjacent transpositions generate S_n
        for k in range(n - 1):
            sw = pts.copy()
            sw[:, k], sw[:, k + 1] = pts[:, k + 1], pts[:, k]
            s_idx = sw @ pows
            for i in range(N):
                union(i, int(s_idx[i]))
    else:
        raise ValueError(group)

    groups: dict[int, list[int]] = {}
    for i in range(N):
        groups.setdefault(find(i), []).append(i)
    reps = sorted(groups.keys())
    orbits = [np.array(groups[r], dtype=np.int64) for r in reps]
    sizes = np.array([len(o) for o in orbits], dtype=np.float64)
    # Build inverse map
    orb_of = np.empty(N, dtype=np.int64)
    for oi, o in enumerate(orbits):
        orb_of[o] = oi
    return orbits, sizes, orb_of


def build_explicit_case(q: int, n: int, group: str) -> dict:
    c = cycle_consts(q)
    m = c["m"]
    N = q ** n
    sh = (q,) * n
    orbits, sizes, orb_of = build_orbits_explicit(q, n, group)
    no = len(orbits)
    pts = np.array(list(product(range(q), repeat=n)), dtype=np.int64)
    is_b0 = np.all(np.minimum(pts, q - pts) < m, axis=1)
    is_b0[0] = False
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int64)

    # Orbit-reduced A_eq: for each distinct dual orbit representative in B_0 \ {0}
    rows = [np.ones(no, dtype=np.float64)]
    seen_orb = set()
    for xi in np.where(is_b0)[0]:
        oi_xi = int(orb_of[xi])
        neg_xi = int(((-pts[xi]) % q) @ pows)
        oi_neg = int(orb_of[neg_xi])
        if oi_xi in seen_orb or oi_neg in seen_orb:
            continue
        seen_orb.add(oi_xi)
        seen_orb.add(oi_neg)
        xv = pts[xi]
        ang = (2.0 * math.pi / q) * ((pts @ xv) % q)
        ca, sa = np.cos(ang), np.sin(ang)
        rc = np.array([float(np.mean(ca[o])) for o in orbits], dtype=np.float64)
        rs = np.array([float(np.mean(sa[o])) for o in orbits], dtype=np.float64)
        if float(np.max(np.abs(rc))) > 1e-12:
            rows.append(rc)
        if float(np.max(np.abs(rs))) > 1e-12:
            rows.append(rs)
    A_eq = np.vstack(rows)
    # Remove linearly dependent rows via SVD/QR for clean HiGHS conditioning
    _, s_sv, _ = np.linalg.svd(A_eq, full_matrices=False)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0

    # Multiplier M_w1
    lee = np.minimum(pts, q - pts)
    wm = np.sum(lee == m, axis=1)
    M_w1 = np.zeros(N, dtype=np.float64)
    for xi in np.where(wm == 1)[0]:
        pv = 1.0
        for j in range(n):
            if lee[xi, j] != m:
                pv *= float(c["w_tilde"][pts[xi, j]])
        M_w1[xi] = pv
    return {
        "kind": "explicit", "q": q, "n": n, "group": group, "N": N,
        "orbits": orbits, "sizes": sizes, "orb_of": orb_of,
        "A_eq": A_eq, "b_eq": b_eq, "rank": int(np.sum(s_sv > 1e-10)),
        "M_w1": M_w1, "is_b0": is_b0,
    }


def orb_sum_cos_row(args: tuple[int, tuple[int, ...], list[tuple[int, ...]]]) -> list[float]:
    q, rep, orb_cnts = args
    n, m = len(rep), q // 2
    wv_all = [[2.0 * math.cos(2.0 * math.pi * rep[j] * v / q) for v in range(1, m + 1)] for j in range(n)]
    row = []
    for cnt in orb_cnts:
        dp = {cnt: 1.0}
        for j in range(n):
            wv = wv_all[j]
            ndp: dict[tuple[int, ...], float] = {}
            rem = n - j
            for st, val in dp.items():
                if rem - sum(st) > 0:
                    ndp[st] = ndp.get(st, 0.0) + val
                for idx in range(m):
                    si = st[idx]
                    if si > 0:
                        nst = st[:idx] + (si - 1,) + st[idx + 1:]
                        ndp[nst] = ndp.get(nst, 0.0) + val * wv[idx]
            dp = ndp
        row.append(dp.get((0,) * m, 0.0))
    return row


def build_bn_case(q: int, n: int) -> dict:
    c = cycle_consts(q)
    m = c["m"]
    orbs = list(combinations_with_replacement(range(m + 1), n))
    no = len(orbs)
    orb_cnts = [tuple(o.count(v) for v in range(1, m + 1)) for o in orbs]
    nnz = np.array([sum(1 for x in o if x != 0) for o in orbs], dtype=np.int64)
    sizes = np.array(
        [(math.factorial(n) // math.prod(math.factorial(o.count(v)) for v in range(m + 1))) * (2 ** int(nnz[i])) for i, o in enumerate(orbs)],
        dtype=np.float64,
    )
    F_orb = np.array([orb_sum_cos_row((q, r, orb_cnts)) for r in orbs], dtype=np.float64)
    # Transform matrix from y (sum over orbit = s_i * p_i) to hat_p(rep_fi): P_mat = F_orb / sizes[None, :]
    P_mat = F_orb / sizes[None, :]
    is_b0 = np.array([max(o) < m and o != (0,) * n for o in orbs], dtype=bool)
    # Row-scaled A_eq
    A_rows = [np.ones(no, dtype=np.float64)]
    for fi in np.where(is_b0)[0]:
        r = P_mat[fi]
        sc = max(float(np.max(np.abs(r))), 1.0)
        A_rows.append(r / sc)
    A_eq = np.vstack(A_rows)
    b_eq = np.zeros(A_eq.shape[0], dtype=np.float64)
    b_eq[0] = 1.0

    # Multiplier w_vec[fi] = sizes[fi] * M_w1(rep_fi) if w_m(rep_fi) == 1 else 0
    w_vec = np.zeros(no, dtype=np.float64)
    for fi, o in enumerate(orbs):
        if sum(1 for x in o if x == m) == 1:
            pv = 1.0
            for x in o:
                if x != m:
                    pv *= float(c["w_tilde"][x])
            w_vec[fi] = sizes[fi] * pv
    return {
        "kind": "bn", "q": q, "n": n, "group": "B_n", "N": q ** n,
        "orbs": [list(o) for o in orbs], "sizes": sizes,
        "P_mat": P_mat, "A_eq": A_eq, "b_eq": b_eq, "w_vec": w_vec, "is_b0": is_b0,
    }


def eval_E1_grad_case(y: np.ndarray, case: dict) -> tuple[float, np.ndarray]:
    if case["kind"] == "explicit":
        q, n = case["q"], case["n"]
        sh = (q,) * n
        p = np.zeros(case["N"], dtype=np.float64)
        for oi, o in enumerate(case["orbits"]):
            p[o] = y[oi] / case["sizes"][oi]
        ph = np.fft.fftn(p.reshape(sh)).ravel()
        E1 = float(np.sum(case["M_w1"] * (ph.real ** 2 + ph.imag ** 2)))
        gp = 2.0 * float(case["N"]) * np.fft.ifftn((case["M_w1"] * ph).reshape(sh)).real.ravel()
        gy = np.array([float(np.mean(gp[o])) for o in case["orbits"]], dtype=np.float64)
        return E1, gy
    else:
        ph = case["P_mat"] @ y
        wv = case["w_vec"]
        E1 = float(np.sum(wv * (ph * ph)))
        gy = 2.0 * (case["P_mat"].T @ (wv * ph))
        return E1, gy


def eval_H_case(y: np.ndarray, sizes: np.ndarray) -> float:
    mk = y > 1e-15
    return float(-np.sum(y[mk] * np.log(y[mk] / sizes[mk])))


def _fw_orb_worker(args: tuple) -> tuple[float, np.ndarray]:
    mode, seed, case, y_init, max_iters = args
    no = len(case["sizes"])
    A_eq = case["A_eq"]
    b_eq = case["b_eq"]
    sizes = case["sizes"]
    rng = np.random.default_rng(seed)
    if y_init is None:
        g0 = rng.standard_normal(no)
        res = linprog(g0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        y = np.maximum(res.x, 0.0) if res.success else sizes / float(np.sum(sizes))
        y /= float(np.sum(y))
    else:
        y = y_init.copy()

    if mode == "max_E1":
        best_val, grad = eval_E1_grad_case(y, case)
        best_y = y.copy()
        for _ in range(max_iters):
            res = linprog(-grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not res.success:
                break
            v = np.maximum(res.x, 0.0)
            v /= float(np.sum(v))
            if float(np.dot(grad, v - y)) <= 1e-11:
                break
            vv, gv = eval_E1_grad_case(v, case)
            if vv <= best_val + 1e-13:
                mid = 0.5 * (y + v)
                vm, gm = eval_E1_grad_case(mid, case)
                if vm <= best_val + 1e-13:
                    break
                y, best_val, grad = mid, vm, gm
            else:
                y, best_val, grad = v, vv, gv
            best_y = y.copy()
        return best_val, best_y
    else:
        best_val = eval_H_case(y, sizes)
        best_y = y.copy()
        for _ in range(max_iters):
            g = -(np.log(np.maximum(y / sizes, 1e-14)) + 1.0)
            res = linprog(g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not res.success:
                break
            v = np.maximum(res.x, 0.0)
            v /= float(np.sum(v))
            dv = v - y
            if float(np.dot(g, dv)) >= -1e-10:
                break
            alpha_best = 0.0
            val_best = best_val
            for alpha in (1.0, 0.8, 0.5, 0.25, 0.1, 0.05, 0.02, 0.005):
                vc = eval_H_case(y + alpha * dv, sizes)
                if vc < val_best:
                    val_best = vc
                    alpha_best = alpha
            if alpha_best == 0.0:
                break
            y = y + alpha_best * dv
            best_val = val_best
            best_y = y.copy()
        return best_val, best_y


def solve_orb_case(case: dict, n_starts: int, max_iters: int, pool: ProcessPoolExecutor) -> dict:
    t0 = time.perf_counter()
    q, n = case["q"], case["n"]
    c = cycle_consts(q)
    # Build p_1^{\otimes n} warm start (always G-invariant for all G <= B_n!)
    p1 = np.array([(1.0 + 2.0 * c["beta0"] * math.cos(2.0 * math.pi * c["m"] * x / q)) / q for x in range(q)], dtype=np.float64)
    if case["kind"] == "explicit":
        pn = p1
        for _ in range(n - 1):
            pn = np.kron(pn, p1)
        y_warm = np.array([float(np.sum(pn[o])) for o in case["orbits"]], dtype=np.float64)
    else:
        y_warm = np.array([
            float(case["sizes"][i]) * math.prod(float(p1[v]) for v in o)
            for i, o in enumerate(case["orbs"])
        ], dtype=np.float64)
    y_warm /= float(np.sum(y_warm))

    tasks_e = [("max_E1", 24000 + 1000 * q + 100 * n + s, case, None, max_iters) for s in range(n_starts)]
    tasks_e.append(("max_E1", 99001, case, y_warm, max_iters))
    res_e = list(pool.map(_fw_orb_worker, tasks_e))
    res_e.sort(key=lambda t: -t[0])
    best_E1, best_y_lam = res_e[0]
    lam_val = (2.0 * c["beta0"] - best_E1 / float(n)) / c["vbar"]

    tasks_h = [("min_H", 44000 + 1000 * q + 100 * n + s, case, None, max_iters) for s in range(n_starts)]
    tasks_h.append(("min_H", 99501, case, y_warm, max_iters))
    tasks_h.append(("min_H", 99502, case, best_y_lam, max_iters))
    res_h = list(pool.map(_fw_orb_worker, tasks_h))
    res_h.sort(key=lambda t: t[0])
    best_H, best_y_h = res_h[0]

    def metrics(yv: np.ndarray) -> dict:
        E1, _ = eval_E1_grad_case(yv, case)
        Hv = eval_H_case(yv, case["sizes"])
        if case["kind"] == "explicit":
            p = np.zeros(case["N"], dtype=np.float64)
            for oi, o in enumerate(case["orbits"]):
                p[o] = yv[oi] / case["sizes"][oi]
            ph = np.fft.fftn(p.reshape((q,) * n)).ravel()
            merr = float(np.max(np.abs(ph[case["is_b0"]]))) if np.any(case["is_b0"]) else 0.0
        else:
            ph = case["P_mat"] @ yv
            merr = float(np.max(np.abs(ph[case["is_b0"]]))) if np.any(case["is_b0"]) else 0.0
        supp = int(np.sum(case["sizes"][yv > 1e-9]))
        return {
            "Lambda_n": float((2.0 * c["beta0"] - E1 / float(n)) / c["vbar"]),
            "E1_ratio": float(E1 / (2.0 * c["beta0"] * n)),
            "H_minus_nlnvt": float(Hv - n * math.log(c["vt"])),
            "H_gap_per_dim": float((Hv - n * math.log(c["vt"])) / n),
            "supp_size": supp,
            "n_active_orbs": int(np.sum(yv > 1e-9)),
            "marg_err": merr,
            "sum_err": abs(float(np.sum(yv)) - 1.0),
            "y": [float(x) for x in yv],
        }

    ml = metrics(best_y_lam)
    mh = metrics(best_y_h)
    dt = round(time.perf_counter() - t0, 2)
    print(f"  [{case['group']:5s} C_{q}^{n} no={len(case['sizes']):3d}] min_Lam={ml['Lambda_n']:.6f} (supp={ml['supp_size']:7d}) | min_H/n={mh['H_gap_per_dim']:.6f} (Lam={mh['Lambda_n']:.6f}, supp={mh['supp_size']:7d}) merr={max(ml['marg_err'],mh['marg_err']):.1e} [{dt}s]", flush=True)
    out = {
        "group": case["group"], "q": q, "n": n, "N": case["N"],
        "n_orbs": len(case["sizes"]), "n_eq": int(case["A_eq"].shape[0]),
        "elapsed_s": dt,
        "best_min_Lambda": ml,
        "best_min_H_gap": mh,
    }
    if case["kind"] == "bn":
        out["orbs"] = case["orbs"]
        out["sizes"] = [int(x) for x in case["sizes"]]
    return out


def self_check_bn() -> None:
    for n in (2, 3, 4):
        bn = build_bn_case(7, n)
        c = cycle_consts(7)
        p1 = np.array([(1.0 + 2.0 * c["beta0"] * math.cos(6.0 * math.pi * x / 7.0)) / 7.0 for x in range(7)], dtype=np.float64)
        # Random convex comb of B_n-invariant feasible points (start from p1^n)
        pn = p1
        for _ in range(n - 1):
            pn = np.kron(pn, p1)
        y = np.array([float(bn["sizes"][i]) * math.prod(float(p1[v]) for v in o) for i, o in enumerate(bn["orbs"])], dtype=np.float64)
        E1_bn, g_bn = eval_E1_grad_case(y, bn)
        H_bn = eval_H_case(y, bn["sizes"])
        ph = np.fft.fftn(pn.reshape((7,) * n)).ravel()
        pts = np.array(list(product(range(7), repeat=n)), dtype=np.int64)
        lee = np.minimum(pts, 7 - pts)
        wm = np.sum(lee == 3, axis=1)
        E1_ft = 0.0
        for xi in np.where(wm == 1)[0]:
            pv = 1.0
            for j in range(n):
                if lee[xi, j] != 3:
                    pv *= float(c["w_tilde"][pts[xi, j]])
            E1_ft += pv * float(ph[xi].real ** 2 + ph[xi].imag ** 2)
        H_ft = float(-np.sum(pn[pn > 1e-15] * np.log(pn[pn > 1e-15])))
        # FD check on g_bn
        rng = np.random.default_rng(n)
        d = rng.standard_normal(len(y)); d /= np.linalg.norm(d)
        eps = 1e-6
        ep, _ = eval_E1_grad_case(y + eps * d, bn)
        em, _ = eval_E1_grad_case(y - eps * d, bn)
        fd_err = abs((ep - em) / (2 * eps) - float(np.dot(g_bn, d)))
        assert abs(E1_bn - E1_ft) < 1e-12, f"B_{n} E1 err {abs(E1_bn-E1_ft)}"
        assert abs(H_bn - H_ft) < 1e-12, f"B_{n} H err {abs(H_bn-H_ft)}"
        assert fd_err < 1e-8, f"B_{n} FD err {fd_err}"
    print("SELF-CHECK OK: B_n orbit matrix matches full-grid FFT at n=2,3,4 (<1e-12, FD<1e-8)", flush=True)


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("move24b_s1_p2star_sym_and_joint_idel_wick_out.json")
    move23a_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("move23a_allk_dunif_wick_out.json")
    move23b_path = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("move23b_fw_u1face_wick_out.json")
    t0 = time.perf_counter()

    print("=== Part 1: Theorem 24-1 (IDel_k^joint global Sherali-Adams collapse, k=1..7) ===", flush=True)
    p1_res = run_part1_thm24_1(move23a_path)
    for row in p1_res["C7"]:
        print(f"  C_7 ({row['n0']:2d},{row['k']}): m_sub={row['m_rig_3x']} (n={row['n_rig_3x']}) | m_joint={row['m_rig_joint']} (n={row['n_rig_joint']}) L1={row['l1_excess_at_m_rig_joint']:.4f}", flush=True)
    for row in p1_res["C5_G1"]:
        print(f"  C_5 ({row['n0']:2d},{row['k']}): m_sub={row['m_rig_3x']} (n={row['n_rig_3x']}) | m_joint={row['m_rig_joint']} (n={row['n_rig_joint']}) L1={row['l1_excess_at_m_rig_joint']:.4f}", flush=True)

    print("\n=== Part 2: Exact Closed-Form p_2* (C_7^2, supp=21, C_4-invariant) ===", flush=True)
    p2_res = run_part2_p2star(move23b_path)
    print(f"  max_diff={p2_res['max_diff_vs_move23b_shifted']:.2e} c4_err={p2_res['c4_invariance_err']:.2e} b0_err={p2_res['b0_err']:.2e} Lam={p2_res['Lambda_2']:.8f} H/2={p2_res['H_gap_per_dim']:.8f} spec_nz={p2_res['nonzero_spectrum_count']}", flush=True)
    assert p2_res["max_diff_vs_move23b_shifted"] < 1e-11 and p2_res["b0_err"] < 1e-14

    print("\n=== Part 3: Orbit-Reduced Exact HiGHS_FW on u_1-Face P_n ===", flush=True)
    self_check_bn()
    sym_results = {"G_neg_C7": [], "G_neg_C5_G1": [], "S_n_C7": [], "B_n_C7": [], "B_n_C5_G1": []}
    with ProcessPoolExecutor(max_workers=14) as pool:
        for n, ns in [(2, 80), (3, 100), (4, 60)]:
            sym_results["G_neg_C7"].append(solve_orb_case(build_explicit_case(7, n, "G_neg"), ns, 60, pool))
        for n, ns in [(2, 40), (3, 40), (4, 40)]:
            sym_results["G_neg_C5_G1"].append(solve_orb_case(build_explicit_case(5, n, "G_neg"), ns, 60, pool))
        for n, ns in [(2, 60), (3, 60), (4, 60)]:
            sym_results["S_n_C7"].append(solve_orb_case(build_explicit_case(7, n, "S_n"), ns, 60, pool))
        for n in range(2, 9):
            sym_results["B_n_C7"].append(solve_orb_case(build_bn_case(7, n), 60, 60, pool))
        for n in range(2, 9):
            sym_results["B_n_C5_G1"].append(solve_orb_case(build_bn_case(5, n), 40, 60, pool))

    out = {
        "total_elapsed_s": round(time.perf_counter() - t0, 2),
        "part1_thm24_1_joint_idel": p1_res,
        "part2_closed_form_p2star": p2_res,
        "part3_sym_u1face": sym_results,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} ({out_path.stat().st_size / 1024:.1f} KB) in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
