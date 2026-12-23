#!/usr/bin/env python3
"""Move 3b Part 1: PHASE61/95 n12 D153 & n24 audit + deep adversarial SA on R_lin & rho.

1. Exact verification of PHASE61 n12 D153, PHASE95 shifted coset t12=(0,0,0,2),
   and F2-mixed n24 = [[U, K_D153], [K_D153, 0]] with U[:, j] = -t12.
2. Deep 2-opt R_2 minimization on n12_B (D149) checking R_lin and R_conv_J at R_2 ~ -0.098.
3. Dedicated simulated annealing directly minimizing R_lin^{(2 ln 2)} and rho(p)
   on general rank-3 n=9 and rank-4 n=12 hitting crystals (fast vectorized hitting check).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

OUT_DIR = Path(__file__).resolve().parent

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VARTHETA = 7.0 / (1.0 + 2.0 * U1)
LN_INV_U1 = math.log(1.0 / U1)
LN2 = math.log(2.0)
LN3 = math.log(3.0)
SLOPE_RIGHT = 2.0 * LN2
SLOPE_LEFT = 6.0 * math.log(1.5)
RHO_CRIT = LN_INV_U1 / SLOPE_RIGHT

# Precomputed nonzero coefficient matrices over F_7 for fast vectorized hitting checks
COEFFS_R3 = np.array([c for c in itertools.product(range(7), repeat=3) if any(c)], dtype=np.int64)  # (342, 3)
COEFFS_R4 = np.array([c for c in itertools.product(range(7), repeat=4) if any(c)], dtype=np.int64)  # (2400, 4)


def is_hitting_fast(K: np.ndarray) -> bool:
    r = K.shape[0]
    C = COEFFS_R3 if r == 3 else (COEFFS_R4 if r == 4 else None)
    if C is None:
        C = np.array([c for c in itertools.product(range(7), repeat=r) if any(c)], dtype=np.int64)
    cw = (C @ (K % 7)) % 7
    return bool(np.all(np.any((cw == 3) | (cw == 4), axis=1)))


def phi3_conv_scalar(c: float) -> float:
    c = min(1.0, max(1.0 / 3.0, c))
    r = SLOPE_RIGHT * (1.0 - c)
    l = LN3 - SLOPE_LEFT * (c - 1.0 / 3.0)
    return r if r >= l else l


def build_mitm(K: np.ndarray):
    K = (K % 7).astype(np.int64)
    r, n = K.shape
    n1 = n // 2
    n2 = n - n1
    K1, K2 = K[:, :n1], K[:, n1:]
    left: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        dv = np.array(d1, dtype=np.int64)
        left[tuple(int(v) % 7 for v in (K1 @ dv))].append(d1)
    right: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        dv = np.array(d2, dtype=np.int64)
        right[tuple(int(v) % 7 for v in (K2 @ dv))].append(d2)
    return left, right, r, n


def enum_coset_mitm(K: np.ndarray, target: tuple[int, ...] | None = None, check_z: bool = True) -> tuple[np.ndarray, np.ndarray, float]:
    left, right, r, n = build_mitm(K)
    if target is None:
        target = (0,) * r
    left_a = {s: np.array(v, dtype=np.int8) for s, v in left.items()}
    chunks = []
    for s2, d2_list in right.items():
        need = tuple((target[j] - s2[j]) % 7 for j in range(r))
        d1_arr = left_a.get(need)
        if d1_arr is not None:
            d2_arr = np.array(d2_list, dtype=np.int8)
            m1, m2 = d1_arr.shape[0], d2_arr.shape[0]
            chunks.append(np.hstack([np.repeat(d1_arr, m2, axis=0), np.tile(d2_arr, (m1, 1))]))
    pts = np.vstack(chunks) if chunks else np.zeros((0, n), dtype=np.int8)
    wt = np.count_nonzero(pts, axis=1)
    w = np.power(U1, wt.astype(np.float64))
    Z = float(w.sum())
    if check_z:
        exp_Z = (7.0 ** (n - r)) / (VARTHETA ** n)
        assert abs(Z - exp_Z) < 1e-9 * max(1.0, exp_Z), f"Z mismatch: {Z} vs {exp_Z}"
    return pts, w / Z, Z


def eval_pts(pts: np.ndarray, probs: np.ndarray, order: list[int], need_all: bool = True) -> dict:
    n_pts, n = pts.shape
    wt = np.count_nonzero(pts, axis=1)
    mean_a = float(np.dot(probs, wt))
    t_tot = mean_a * LN_INV_U1

    shifted = pts[:, order].astype(np.int64) + 1
    group_ids = np.zeros(n_pts, dtype=np.int64)

    sum_om = 0.0
    sum_cj = 0.0
    sum_cv = 0.0
    sum_phi = 0.0
    sum_r2 = 0.0
    sum_rj = 0.0
    sum_h = 0.0

    for t in range(n):
        keys = group_ids * 3 + shifted[:, t]
        uk, inv = np.unique(keys, return_inverse=True)
        km = np.bincount(inv, weights=probs)
        pg = uk // 3
        up, pinv = np.unique(pg, return_inverse=True)
        gm = np.bincount(pinv, weights=km)
        ps = km / gm[pinv]
        c_i = np.bincount(pinv, weights=ps * ps)
        e_ci = float(np.dot(gm, c_i))

        sum_om += 1.0 - e_ci
        sum_cj += phi3_conv_scalar(e_ci)

        if need_all:
            nz = ps > 0.0
            sum_h += float(np.dot(gm[pinv][nz], -ps[nz] * np.log(ps[nz])))
            sum_cv += float(np.dot(gm, np.maximum(SLOPE_RIGHT * (1.0 - c_i), LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0))))
            sum_r2 += float(np.dot(gm, -np.log(c_i)))
            sum_rj += -math.log(e_ci)
            phi_v = np.empty_like(c_i)
            hi = c_i >= 0.5
            if np.any(hi):
                p_hi = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * c_i[hi] - 1.0)))
                hp = np.zeros_like(p_hi)
                m1 = (p_hi > 0.0) & (p_hi < 1.0)
                pm = p_hi[m1]
                hp[m1] = -(pm * np.log(pm) + (1.0 - pm) * np.log(1.0 - pm))
                phi_v[hi] = hp
            lo = ~hi
            if np.any(lo):
                a_lo = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * c_i[lo] - 2.0))) / 6.0
                b_lo = np.maximum(0.0, 1.0 - 2.0 * a_lo)
                hl = np.zeros_like(a_lo)
                ma = a_lo > 0.0
                hl[ma] -= 2.0 * a_lo[ma] * np.log(a_lo[ma])
                mb = b_lo > 0.0
                hl[mb] -= b_lo[mb] * np.log(b_lo[mb])
                phi_v[lo] = hl
            sum_phi += float(np.dot(gm, phi_v))
        if t < n - 1:
            group_ids = inv

    r_lin = SLOPE_RIGHT * sum_om - t_tot
    r_cj = sum_cj - t_tot
    rho = sum_om / mean_a if mean_a > 0 else float("inf")
    out = {"E_a": mean_a, "R_lin": r_lin, "R_conv_J": r_cj, "rho": rho}
    if need_all:
        c_full = float(np.sum(probs * probs))
        out.update({
            "C_full": c_full,
            "R_full": -math.log(c_full) - t_tot,
            "H_minus_L": sum_h - t_tot,
            "R_phi": sum_phi - t_tot,
            "R_conv": sum_cv - t_tot,
            "R_2": sum_r2 - t_tot,
            "R_J": sum_rj - t_tot,
        })
    return out


def two_opt_min(pts: np.ndarray, probs: np.ndarray, metric: str, rng: np.random.Generator, n_rand: int = 25) -> tuple[float, list[int]]:
    n = pts.shape[1]
    need_all = metric in ("R_phi", "R_2", "R_conv", "R_J")
    starts = [list(range(n)), list(reversed(range(n)))]
    for _ in range(n_rand):
        starts.append(rng.permutation(n).tolist())
    best_v = float("inf")
    best_o = starts[0]
    for st in starts:
        v = eval_pts(pts, probs, st, need_all=need_all)[metric]
        if v < best_v:
            best_v = v
            best_o = st
    cur_o = list(best_o)
    cur_v = best_v
    improved = True
    while improved:
        improved = False
        for i in range(n):
            for j in range(i + 1, n):
                cand = list(cur_o)
                cand[i], cand[j] = cand[j], cand[i]
                v = eval_pts(pts, probs, cand, need_all=need_all)[metric]
                if v < cur_v - 1e-11:
                    cur_v = v
                    cur_o = cand
                    improved = True
    return cur_v, cur_o


def sa_search(
    seeds: list[np.ndarray],
    target: str,
    n_steps: int,
    rng: np.random.Generator,
) -> dict:
    """Simulated annealing directly minimizing target in {'R_lin', 'rho'} over hitting subspaces."""
    r, n = seeds[0].shape
    global_best_v = float("inf")
    global_best_K = None
    global_best_o = None
    accepted = 0
    valid_evals = 0

    for si, K0 in enumerate(seeds):
        cur_K = K0.copy() % 7
        assert is_hitting_fast(cur_K)
        pts, probs, _ = enum_coset_mitm(cur_K)
        cur_ord = list(range(n))
        cur_v = eval_pts(pts, probs, cur_ord, need_all=False)[target]
        if cur_v < global_best_v:
            global_best_v = cur_v
            global_best_K = cur_K.copy()
            global_best_o = list(cur_ord)

        t_start = 0.04 if target == "R_lin" else 0.015
        t_end = 0.0004 if target == "R_lin" else 0.00015

        for step in range(n_steps):
            frac = step / max(1, n_steps - 1)
            temp = t_start * ((t_end / t_start) ** frac)
            move = int(rng.integers(0, 4))
            K_try = cur_K.copy()
            ord_try = list(cur_ord)
            if move == 0:
                # Single entry edit
                rr = int(rng.integers(0, r))
                cc = int(rng.integers(0, n))
                K_try[rr, cc] = (int(K_try[rr, cc]) + int(rng.integers(1, 7))) % 7
            elif move == 1:
                # Two-entry edit in same row
                rr = int(rng.integers(0, r))
                c1, c2 = rng.choice(n, size=2, replace=False)
                K_try[rr, int(c1)] = int(rng.integers(0, 7))
                K_try[rr, int(c2)] = int(rng.integers(0, 7))
            elif move == 2:
                # Row addition r1 += alpha * r2 (preserves row space, changes pivots/order)
                r1, r2 = rng.choice(r, size=2, replace=False)
                alpha = int(rng.integers(1, 7))
                K_try[int(r1)] = (K_try[int(r1)] + alpha * K_try[int(r2)]) % 7
            else:
                # Coordinate swap in ordering
                i, j = rng.choice(n, size=2, replace=False)
                ord_try[int(i)], ord_try[int(j)] = ord_try[int(j)], ord_try[int(i)]

            if move in (0, 1):
                if not is_hitting_fast(K_try):
                    continue
                pts_try, probs_try, _ = enum_coset_mitm(K_try)
            else:
                pts_try, probs_try = pts, probs

            valid_evals += 1
            v_try = eval_pts(pts_try, probs_try, ord_try, need_all=False)[target]
            dv = v_try - cur_v
            if dv <= 0.0 or float(rng.random()) < math.exp(-dv / temp):
                cur_K = K_try
                cur_ord = ord_try
                pts, probs = pts_try, probs_try
                cur_v = v_try
                accepted += 1
                if cur_v < global_best_v:
                    global_best_v = cur_v
                    global_best_K = cur_K.copy()
                    global_best_o = list(cur_ord)

    # Final 2-opt polish on best K
    pts_b, probs_b, Z_b = enum_coset_mitm(global_best_K)
    min_v, min_o = two_opt_min(pts_b, probs_b, target, rng, n_rand=35)
    full = eval_pts(pts_b, probs_b, min_o, need_all=True)
    return {
        "target": target,
        "n": n,
        "rank": r,
        "S_size": int(len(pts_b)),
        "Z": Z_b,
        "K": global_best_K.tolist(),
        "order": min_o,
        "valid_evals": valid_evals,
        "accepted": accepted,
        **full,
    }


def make_random_hitting(r: int, n: int, rng: np.random.Generator) -> np.ndarray:
    """Build a valid random rank-r length-n hitting crystal by starting from direct sum of lines + random edits."""
    K = np.zeros((r, n), dtype=np.int64)
    line = np.array([1, 2, 3], dtype=np.int64)
    for i in range(r):
        K[i, 3 * i:3 * i + 3] = line
    # Scramble with random row operations & valid single edits
    for _ in range(40):
        K_try = K.copy()
        rr = int(rng.integers(0, r))
        cc = int(rng.integers(0, n))
        K_try[rr, cc] = int(rng.integers(0, 7))
        if is_hitting_fast(K_try):
            K = K_try
    return K


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122303)

    # Exact published crystals
    K_D153 = np.array([
        [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
    ], dtype=np.int64)
    K_12A = np.array([
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ], dtype=np.int64)
    K_12B = K_12A.copy()
    K_12B[3, 7] = 5

    # 1. Exact PHASE61 / PHASE95 audit of K_D153 + t12 + F2-mixed n24
    print("=== 1. PHASE61 / PHASE95 n12 D153 & F2-Mixed n24 Audit ===", flush=True)
    assert is_hitting_fast(K_D153)
    pts_153, pr_153, Z_153 = enum_coset_mitm(K_D153)
    d153_def = eval_pts(pts_153, pr_153, list(range(12)), need_all=True)
    assert len(pts_153) == 153
    assert abs(Z_153 - 3.241831803464918) < 1e-8
    assert abs(d153_def["R_phi"] - 0.559088280290) < 1e-8
    assert abs(d153_def["R_2"] - 0.334066366979) < 1e-8
    assert abs(d153_def["R_J"] - 0.251794567453) < 1e-8
    assert abs(d153_def["R_full"] - (-0.144404680290)) < 1e-8

    _, o_153_lin = two_opt_min(pts_153, pr_153, "R_lin", rng, n_rand=30)
    d153_min_lin = eval_pts(pts_153, pr_153, o_153_lin, need_all=True)
    _, o_153_r2 = two_opt_min(pts_153, pr_153, "R_2", rng, n_rand=30)
    d153_min_r2 = eval_pts(pts_153, pr_153, o_153_r2, need_all=True)

    # Shifted coset t12 = (0, 0, 0, 2)
    t12 = (0, 0, 0, 2)
    pts_t12, pr_t12, Z_t12 = enum_coset_mitm(K_D153, target=t12, check_z=True)
    t12_def = eval_pts(pts_t12, pr_t12, list(range(12)), need_all=True)
    assert abs(t12_def["R_phi"] - 0.5555363850341766) < 1e-8, f"t12 R_phi mismatch: {t12_def['R_phi']}"
    _, o_t12_lin = two_opt_min(pts_t12, pr_t12, "R_lin", rng, n_rand=25)
    t12_min_lin = eval_pts(pts_t12, pr_t12, o_t12_lin, need_all=True)

    print(
        f"  [n12 D153 def ] |S|=153 R_phi={d153_def['R_phi']:+.6f} R_conv={d153_def['R_conv']:+.6f} "
        f"R_conv_J={d153_def['R_conv_J']:+.6f} R_lin={d153_def['R_lin']:+.6f} R_2={d153_def['R_2']:+.6f} rho={d153_def['rho']:.6f}",
        flush=True,
    )
    print(
        f"  [n12 D153 min ] R_lin={d153_min_lin['R_lin']:+.6f} (R_2 there={d153_min_lin['R_2']:+.6f}, rho={d153_min_lin['rho']:.6f}) | "
        f"min_R_2={d153_min_r2['R_2']:+.6f} (R_lin there={d153_min_r2['R_lin']:+.6f})",
        flush=True,
    )
    print(
        f"  [D153 t12 cos ] |S|={len(pts_t12)} R_phi={t12_def['R_phi']:+.6f} R_conv_J={t12_def['R_conv_J']:+.6f} "
        f"R_lin={t12_def['R_lin']:+.6f} R_2={t12_def['R_2']:+.6f} rho={t12_def['rho']:.6f} | "
        f"min_R_lin={t12_min_lin['R_lin']:+.6f}",
        flush=True,
    )

    # F2-mixed n24: K = [[U, K_D153], [K_D153, 0]] with U[:, j] = -t12 (pick j giving exact Z & smallest |S| <= 35k)
    left153, right153, _, _ = build_mitm(K_D153)
    left153_a = {s: np.array(v, dtype=np.int8) for s, v in left153.items()}
    right153_a = [(s, np.array(v, dtype=np.int8)) for s, v in right153.items()]
    coset_cache: dict[tuple[int, ...], np.ndarray] = {}

    def get_cos153(tgt: tuple[int, ...]) -> np.ndarray:
        hit = coset_cache.get(tgt)
        if hit is not None:
            return hit
        ch = []
        for s2, d2a in right153_a:
            need = tuple((tgt[k] - s2[k]) % 7 for k in range(4))
            d1a = left153_a.get(need)
            if d1a is not None:
                m1, m2 = d1a.shape[0], d2a.shape[0]
                ch.append(np.hstack([np.repeat(d1a, m2, axis=0), np.tile(d2a, (m1, 1))]))
        out = np.vstack(ch) if ch else np.zeros((0, 12), dtype=np.int8)
        coset_cache[tgt] = out
        return out

    neg_t12 = tuple((-x) % 7 for x in t12)
    n24_f2_results = []
    # Find single-column j where d_B[j] in {-1,0,+1} yields the lowest R_phi / R_lin
    for j in range(12):
        chunks = []
        tot = 0
        for db in pts_153:
            c = int(db[j])
            tgt = tuple((c * neg_t12[k]) % 7 for k in range(4))
            da = get_cos153(tgt)
            tot += len(da)
            if tot > 35000:
                chunks = []
                break
            blk = np.empty((len(da), 24), dtype=np.int8)
            blk[:, :12] = db
            blk[:, 12:] = da
            chunks.append(blk)
        if not chunks:
            continue
        pts24 = np.vstack(chunks)
        w24 = np.power(U1, np.count_nonzero(pts24, axis=1).astype(np.float64))
        Z24 = float(w24.sum())
        exp_Z24 = (7.0 ** 16) / (VARTHETA ** 24)
        assert abs(Z24 - exp_Z24) < 1e-8 * exp_Z24
        pr24 = w24 / Z24
        r24 = eval_pts(pts24, pr24, list(range(24)), need_all=True)
        n24_f2_results.append({"col_j": j, "S_size": int(len(pts24)), "Z": Z24, **r24})
    n24_best_phi = min(n24_f2_results, key=lambda x: x["R_phi"])
    n24_best_lin = min(n24_f2_results, key=lambda x: x["R_lin"])
    print(
        f"  [n24 F2 t12 best R_phi] j={n24_best_phi['col_j']:2d} |S|={n24_best_phi['S_size']} "
        f"R_phi={n24_best_phi['R_phi']:+.6f} ({n24_best_phi['R_phi']/24:.5f}/c) "
        f"R_lin={n24_best_phi['R_lin']:+.6f} R_2={n24_best_phi['R_2']:+.6f} rho={n24_best_phi['rho']:.6f}",
        flush=True,
    )
    print(
        f"  [n24 F2 t12 best R_lin] j={n24_best_lin['col_j']:2d} |S|={n24_best_lin['S_size']} "
        f"R_lin={n24_best_lin['R_lin']:+.6f} ({n24_best_lin['R_lin']/24:.5f}/c) "
        f"R_conv_J={n24_best_lin['R_conv_J']:+.6f} R_phi={n24_best_lin['R_phi']:+.6f} rho={n24_best_lin['rho']:.6f}",
        flush=True,
    )

    # 2. Deep 2-opt R_2 minimization on n12_B (D149)
    pts_B, pr_B, _ = enum_coset_mitm(K_12B)
    _, o_B_r2 = two_opt_min(pts_B, pr_B, "R_2", rng, n_rand=50)
    b_min_r2 = eval_pts(pts_B, pr_B, o_B_r2, need_all=True)
    print(
        f"  [n12_B min R_2] R_2={b_min_r2['R_2']:+.6f} R_lin={b_min_r2['R_lin']:+.6f} "
        f"R_conv_J={b_min_r2['R_conv_J']:+.6f} R_phi={b_min_r2['R_phi']:+.6f} rho={b_min_r2['rho']:.6f}",
        flush=True,
    )

    # 3. Dedicated SA directly minimizing R_lin and rho at n=9 (rank 3) and n=12 (rank 4)
    print("\n=== 2. Simulated Annealing Minimizing R_lin & rho (n=9, n=12) ===", flush=True)
    K_9_base = np.zeros((3, 9), dtype=np.int64)
    for i in range(3):
        K_9_base[i, 3 * i:3 * i + 3] = [1, 2, 3]
    seeds_n9 = [K_9_base] + [make_random_hitting(3, 9, rng) for _ in range(3)]
    sa_n9_lin = sa_search(seeds_n9, "R_lin", 500, rng)
    sa_n9_rho = sa_search(seeds_n9, "rho", 500, rng)
    print(
        f"  [SA n=9 min R_lin] |S|={sa_n9_lin['S_size']:3d} R_lin={sa_n9_lin['R_lin']:+.6f} "
        f"R_conv_J={sa_n9_lin['R_conv_J']:+.6f} R_phi={sa_n9_lin['R_phi']:+.6f} R_2={sa_n9_lin['R_2']:+.6f} rho={sa_n9_lin['rho']:.6f}",
        flush=True,
    )
    print(
        f"  [SA n=9 min rho  ] |S|={sa_n9_rho['S_size']:3d} rho={sa_n9_rho['rho']:.6f} "
        f"R_lin={sa_n9_rho['R_lin']:+.6f} R_conv_J={sa_n9_rho['R_conv_J']:+.6f} R_phi={sa_n9_rho['R_phi']:+.6f} R_2={sa_n9_rho['R_2']:+.6f}",
        flush=True,
    )

    seeds_n12 = [K_12A, K_12B, K_D153, make_random_hitting(4, 12, rng)]
    sa_n12_lin = sa_search(seeds_n12, "R_lin", 600, rng)
    sa_n12_rho = sa_search(seeds_n12, "rho", 600, rng)
    print(
        f"  [SA n=12 min R_lin] |S|={sa_n12_lin['S_size']:3d} R_lin={sa_n12_lin['R_lin']:+.6f} "
        f"R_conv_J={sa_n12_lin['R_conv_J']:+.6f} R_phi={sa_n12_lin['R_phi']:+.6f} R_2={sa_n12_lin['R_2']:+.6f} rho={sa_n12_lin['rho']:.6f}",
        flush=True,
    )
    print(
        f"  [SA n=12 min rho  ] |S|={sa_n12_rho['S_size']:3d} rho={sa_n12_rho['rho']:.6f} "
        f"R_lin={sa_n12_rho['R_lin']:+.6f} R_conv_J={sa_n12_rho['R_conv_J']:+.6f} R_phi={sa_n12_rho['R_phi']:+.6f} R_2={sa_n12_rho['R_2']:+.6f}",
        flush=True,
    )

    all_r_lin = [
        d153_def["R_lin"], d153_min_lin["R_lin"], t12_def["R_lin"], t12_min_lin["R_lin"],
        n24_best_lin["R_lin"], b_min_r2["R_lin"], sa_n9_lin["R_lin"], sa_n12_lin["R_lin"],
    ]
    all_rho = [
        d153_def["rho"], d153_min_lin["rho"], t12_def["rho"], t12_min_lin["rho"],
        n24_best_lin["rho"], b_min_r2["rho"], sa_n9_rho["rho"], sa_n12_rho["rho"],
    ]
    min_lin = min(all_r_lin)
    min_rho = min(all_rho)

    payload = {
        "schema": "move3b_part1_rlin_deep_anneal/1",
        "constants": {"U1": U1, "VARTHETA": VARTHETA, "LN_INV_U1": LN_INV_U1, "SLOPE_RIGHT": SLOPE_RIGHT, "RHO_CRIT": RHO_CRIT},
        "d153_audit": {
            "K_D153": K_D153.tolist(),
            "Z": Z_153,
            "default": d153_def,
            "min_R_lin": {"order": o_153_lin, **d153_min_lin},
            "min_R_2": {"order": o_153_r2, **d153_min_r2},
            "t12_coset_target": list(t12),
            "t12_coset_default": t12_def,
            "t12_coset_min_R_lin": {"order": o_t12_lin, **t12_min_lin},
            "n24_f2_best_R_phi": n24_best_phi,
            "n24_f2_best_R_lin": n24_best_lin,
        },
        "n12_B_min_R_2": {"order": o_B_r2, **b_min_r2},
        "sa_n9_min_R_lin": sa_n9_lin,
        "sa_n9_min_rho": sa_n9_rho,
        "sa_n12_min_R_lin": sa_n12_lin,
        "sa_n12_min_rho": sa_n12_rho,
        "summary": {
            "min_R_lin": min_lin,
            "min_rho": min_rho,
            "rho_crit": RHO_CRIT,
            "R_lin_survives": bool(min_lin > 0.0),
            "elapsed_sec": time.perf_counter() - t0,
        },
    }
    out_path = OUT_DIR / "results_part1.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 1] min_R_lin={min_lin:+.6f} min_rho={min_rho:.6f} (crit={RHO_CRIT:.6f}) survives={min_lin>0} elapsed={payload['summary']['elapsed_sec']:.2f}s", flush=True)
    print(f"[Part 1] wrote {out_path}")


if __name__ == "__main__":
    main()
