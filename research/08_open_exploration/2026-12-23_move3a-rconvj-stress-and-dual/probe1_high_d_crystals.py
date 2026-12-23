#!/usr/bin/env python3
"""Move 3a Probe 1: Adversarial d=12..24 hitting-plane crystal stress test for R_conv_J & R_lin.

Tests the exact hierarchy:
  H - L >= R_phi >= R_conv >= R_conv_J >= R_lin^{(2 ln 2)}
and critical single-slope ratio:
  rho(p) = sum_i (1 - E_q[C_i]) / E_q[a]  vs.  rho_crit = ln(1/u_1) / (2 ln 2) = 0.424774595.

Covers:
  1. Direct n=12 adversarial mutation (starting from n12_A, n12_B, and block-triangular n6+n6).
  2. Block-triangular F2-mixing tower K = [[U, K_A], [K_B, 0]] at n = 15, 18, 21, 24
     (100% hitting by the Triangular Factor Theorem), directly minimizing R_lin and R_conv_J
     across default, reverse, random, and greedy-swap-minimized coordinate orderings.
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
RHO_CRIT = LN_INV_U1 / SLOPE_RIGHT  # 0.4247745950039933

MAX_SK = 40000


def phi3_conv(c: float) -> float:
    c_cl = min(1.0, max(1.0 / 3.0, c))
    r = SLOPE_RIGHT * (1.0 - c_cl)
    l = LN3 - SLOPE_LEFT * (c_cl - 1.0 / 3.0)
    return r if r >= l else l


def verify_hitting_full(K: np.ndarray) -> bool:
    """Exact verification that K has full row rank and every nonzero codeword hits {3, 4}."""
    r, n = K.shape
    mat = (K % 7).copy()
    row = 0
    for col in range(n):
        piv = -1
        for i in range(row, r):
            if mat[i, col] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != row:
            mat[[row, piv]] = mat[[piv, row]]
        inv = pow(int(mat[row, col]), -1, 7)
        mat[row] = (mat[row] * inv) % 7
        for i in range(r):
            if i != row and mat[i, col] != 0:
                mat[i] = (mat[i] - mat[i, col] * mat[row]) % 7
        row += 1
    if row != r:
        return False
    # Check all nonzero linear combos of rows
    for coeffs in itertools.product(range(7), repeat=r):
        if not any(coeffs):
            continue
        cw = (np.array(coeffs, dtype=np.int64) @ mat) % 7
        if not np.any((cw == 3) | (cw == 4)):
            return False
    return True


def build_mitm_tables(K: np.ndarray) -> tuple[dict[tuple[int, ...], list[tuple[int, ...]]], dict[tuple[int, ...], list[tuple[int, ...]]], int]:
    """Split n = n1 + n2 and build syndrome buckets for d1, d2 in {-1, 0, 1}^{ni}."""
    r, n = K.shape
    n1 = n // 2
    n2 = n - n1
    K1 = (K[:, :n1] % 7).astype(np.int64)
    K2 = (K[:, n1:] % 7).astype(np.int64)

    left: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d1 in itertools.product((-1, 0, 1), repeat=n1):
        dv = np.array(d1, dtype=np.int64)
        syn = tuple(int(v) % 7 for v in (K1 @ dv))
        left[syn].append(d1)

    right: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for d2 in itertools.product((-1, 0, 1), repeat=n2):
        dv = np.array(d2, dtype=np.int64)
        syn = tuple(int(v) % 7 for v in (K2 @ dv))
        right[syn].append(d2)
    return left, right, r


def enumerate_SK_mitm(K: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact S(K) enumeration for single block K (n <= 12)."""
    K = (K % 7).astype(np.int64)
    r, n = K.shape
    left, right, _ = build_mitm_tables(K)
    pts: list[tuple[int, ...]] = []
    for s2, d2_list in right.items():
        need = tuple((-x) % 7 for x in s2)
        d1_list = left.get(need)
        if d1_list:
            for d1 in d1_list:
                for d2 in d2_list:
                    pts.append(d1 + d2)
    pts_arr = np.array(pts, dtype=np.int8)
    wt = np.count_nonzero(pts_arr, axis=1)
    w = np.power(U1, wt.astype(np.float64))
    Z = float(w.sum())
    exp_Z = (7.0 ** (n - r)) / (VARTHETA ** n)
    assert abs(Z - exp_Z) < 1e-9 * max(1.0, exp_Z), f"Z mismatch: {Z} vs {exp_Z}"
    return pts_arr, w / Z


class BlockTriangularEnumerator:
    """Fast exact enumerator for K = [[U, K_A], [K_B, 0]] (100% hitting)."""

    def __init__(self, K_A: np.ndarray, K_B: np.ndarray) -> None:
        self.K_A = (K_A % 7).astype(np.int64)
        self.K_B = (K_B % 7).astype(np.int64)
        self.r_A, self.n_A = self.K_A.shape
        self.r_B, self.n_B = self.K_B.shape
        self.n = self.n_A + self.n_B
        self.r = self.r_A + self.r_B

        self.pts_B, _ = enumerate_SK_mitm(self.K_B)
        self.left_A, self.right_A, _ = build_mitm_tables(self.K_A)
        # Compact arrays per syndrome for fast counting & lookup
        self.left_A_len = {s: len(v) for s, v in self.left_A.items()}
        self.right_A_items = list(self.right_A.items())
        self.syn_A_cache: dict[tuple[int, ...], np.ndarray] = {}
        self.syn_A_cnt_cache: dict[tuple[int, ...], int] = {}

        # Precompute right_A as tuple of (neg_s2, d2_arr) for counting and fast matching
        self.right_A_arrs = [(s2, np.array(d2s, dtype=np.int8)) for s2, d2s in self.right_A_items]
        self.left_A_arrs = {s1: np.array(d1s, dtype=np.int8) for s1, d1s in self.left_A.items()}
        self.pts_B_i64 = self.pts_B.astype(np.int64)
        self.expected_Z = (7.0 ** (self.n - self.r)) / (VARTHETA ** self.n)

    def _count_for_target(self, target: tuple[int, ...]) -> int:
        c = self.syn_A_cnt_cache.get(target)
        if c is not None:
            return c
        tot = 0
        for s2, d2_arr in self.right_A_arrs:
            need = tuple((target[j] - s2[j]) % 7 for j in range(self.r_A))
            tot += self.left_A_len.get(need, 0) * d2_arr.shape[0]
        self.syn_A_cnt_cache[target] = tot
        return tot

    def _pts_for_target(self, target: tuple[int, ...]) -> np.ndarray:
        arr = self.syn_A_cache.get(target)
        if arr is not None:
            return arr
        chunks = []
        for s2, d2_arr in self.right_A_arrs:
            need = tuple((target[j] - s2[j]) % 7 for j in range(self.r_A))
            d1_arr = self.left_A_arrs.get(need)
            if d1_arr is not None:
                m1 = d1_arr.shape[0]
                m2 = d2_arr.shape[0]
                a1 = np.repeat(d1_arr, m2, axis=0)
                a2 = np.tile(d2_arr, (m1, 1))
                chunks.append(np.hstack([a1, a2]))
        if chunks:
            out = np.vstack(chunks)
        else:
            out = np.zeros((0, self.n_A), dtype=np.int8)
        self.syn_A_cache[target] = out
        return out

    def enumerate(self, U: np.ndarray, max_sk: int = MAX_SK) -> tuple[np.ndarray, np.ndarray] | None:
        U_mod = (U % 7).astype(np.int64)
        targets_mat = (-self.pts_B_i64 @ U_mod.T) % 7
        # First pass: exact |S(K)| count without allocation
        total = 0
        targets = []
        for row in targets_mat:
            t = tuple(int(v) for v in row)
            targets.append(t)
            total += self._count_for_target(t)
            if total > max_sk:
                return None
        # Allocate and fill
        out_pts = np.empty((total, self.n), dtype=np.int8)
        off = 0
        for bi, t in enumerate(targets):
            a_pts = self._pts_for_target(t)
            m = a_pts.shape[0]
            if m == 0:
                continue
            out_pts[off:off + m, :self.n_B] = self.pts_B[bi]
            out_pts[off:off + m, self.n_B:] = a_pts
            off += m
        assert off == total
        wt = np.count_nonzero(out_pts, axis=1)
        w = np.power(U1, wt.astype(np.float64))
        Z = float(w.sum())
        assert abs(Z - self.expected_Z) < 1e-8 * max(1.0, self.expected_Z), (
            f"Block-triangular Z mismatch: {Z} vs {self.expected_Z}"
        )
        return out_pts, w / Z

    def full_K(self, U: np.ndarray) -> np.ndarray:
        top = np.hstack([U % 7, self.K_A])
        bot = np.hstack([self.K_B, np.zeros((self.r_B, self.n_A), dtype=np.int64)])
        return np.vstack([top, bot])


def eval_order(pts: np.ndarray, probs: np.ndarray, order: list[int], need_all: bool = True) -> dict:
    """Fast exact sequential evaluation of R_lin, R_conv_J, R_conv, R_phi, R_2, R_J, rho."""
    n_pts, n = pts.shape
    wt = np.count_nonzero(pts, axis=1)
    mean_a = float(np.dot(probs, wt))
    t_tot = mean_a * LN_INV_U1

    shifted = pts[:, order].astype(np.int64) + 1
    group_ids = np.zeros(n_pts, dtype=np.int64)
    n_groups = 1

    sum_one_minus_ec = 0.0
    sum_conv_j = 0.0
    sum_conv = 0.0
    sum_phi = 0.0
    sum_r2 = 0.0
    sum_rj = 0.0
    sum_h = 0.0

    for t in range(n):
        col = shifted[:, t]
        keys = group_ids * 3 + col
        # Use compact unique keys to avoid giant bincount arrays when n_pts is large
        ukeys, inv = np.unique(keys, return_inverse=True)
        key_mass = np.bincount(inv, weights=probs)
        # Re-group by parent group id (ukeys // 3)
        pgids = ukeys // 3
        up, pinv = np.unique(pgids, return_inverse=True)
        gm = np.bincount(pinv, weights=key_mass)
        p_sym = key_mass / gm[pinv]
        # Sum p^2 per parent group
        c_i = np.bincount(pinv, weights=p_sym * p_sym)
        e_ci = float(np.dot(gm, c_i))

        sum_one_minus_ec += 1.0 - e_ci
        sum_conv_j += phi3_conv(e_ci)

        if need_all:
            nz = p_sym > 0.0
            sum_h += float(np.dot(gm[pinv][nz], -p_sym[nz] * np.log(p_sym[nz])))
            cv_row = np.maximum(SLOPE_RIGHT * (1.0 - c_i), LN3 - SLOPE_LEFT * (c_i - 1.0 / 3.0))
            sum_conv += float(np.dot(gm, cv_row))
            sum_r2 += float(np.dot(gm, -np.log(c_i)))
            sum_rj += -math.log(e_ci)
            phi_row = np.empty_like(c_i)
            hi = c_i >= 0.5
            if np.any(hi):
                p_hi = 0.5 * (1.0 + np.sqrt(np.maximum(0.0, 2.0 * c_i[hi] - 1.0)))
                hp = np.zeros_like(p_hi)
                m1 = (p_hi > 0.0) & (p_hi < 1.0)
                pm = p_hi[m1]
                hp[m1] = -(pm * np.log(pm) + (1.0 - pm) * np.log(1.0 - pm))
                phi_row[hi] = hp
            lo = ~hi
            if np.any(lo):
                a_lo = (2.0 + np.sqrt(np.maximum(0.0, 6.0 * c_i[lo] - 2.0))) / 6.0
                b_lo = np.maximum(0.0, 1.0 - 2.0 * a_lo)
                hl = np.zeros_like(a_lo)
                ma = a_lo > 0.0
                hl[ma] -= 2.0 * a_lo[ma] * np.log(a_lo[ma])
                mb = b_lo > 0.0
                hl[mb] -= b_lo[mb] * np.log(b_lo[mb])
                phi_row[lo] = hl
            sum_phi += float(np.dot(gm, phi_row))

        if t < n - 1:
            group_ids = inv
            n_groups = int(len(ukeys))

    r_lin = SLOPE_RIGHT * sum_one_minus_ec - t_tot
    r_conv_j = sum_conv_j - t_tot
    rho = sum_one_minus_ec / mean_a if mean_a > 0 else float("inf")
    out = {"E_a": mean_a, "R_lin": r_lin, "R_conv_J": r_conv_j, "rho": rho}
    if need_all:
        out.update({
            "H_minus_L": sum_h - t_tot,
            "R_phi": sum_phi - t_tot,
            "R_conv": sum_conv - t_tot,
            "R_2": sum_r2 - t_tot,
            "R_J": sum_rj - t_tot,
        })
    return out


def minimize_order(pts: np.ndarray, probs: np.ndarray, metric: str, rng: np.random.Generator, n_rand: int = 25, do_2opt: bool = False) -> tuple[float, list[int]]:
    """Find worst ordering for metric via default, reverse, random, greedy adj-swap, optional 2-opt."""
    n = pts.shape[1]
    starts = [list(range(n)), list(reversed(range(n)))]
    for _ in range(n_rand):
        starts.append(rng.permutation(n).tolist())
    best_val = float("inf")
    best_ord = starts[0]
    for st in starts:
        v = eval_order(pts, probs, st, need_all=False)[metric]
        if v < best_val:
            best_val = v
            best_ord = st
    # Greedy adjacent swap descent
    cur_ord = list(best_ord)
    cur_val = best_val
    improved = True
    while improved:
        improved = False
        for i in range(n - 1):
            cand = list(cur_ord)
            cand[i], cand[i + 1] = cand[i + 1], cand[i]
            v = eval_order(pts, probs, cand, need_all=False)[metric]
            if v < cur_val - 1e-11:
                cur_val = v
                cur_ord = cand
                improved = True
    if do_2opt and n <= 15:
        improved = True
        while improved:
            improved = False
            for i in range(n):
                for j in range(i + 2, n):
                    cand = list(cur_ord)
                    cand[i], cand[j] = cand[j], cand[i]
                    v = eval_order(pts, probs, cand, need_all=False)[metric]
                    if v < cur_val - 1e-11:
                        cur_val = v
                        cur_ord = cand
                        improved = True
    return cur_val, cur_ord


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122301)

    K_3 = np.array([[1, 2, 3]], dtype=np.int64)
    K_6K = np.array([[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]], dtype=np.int64)
    K_6Ks = np.array([[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]], dtype=np.int64)
    K_9 = np.zeros((3, 9), dtype=np.int64)
    K_9[0, 0:3] = K_3[0]
    K_9[1, 3:6] = K_3[0]
    K_9[2, 6:9] = K_3[0]
    K_12A = np.array([
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ], dtype=np.int64)
    K_12B = K_12A.copy()
    K_12B[3, 7] = 5

    summary_by_n: dict[str, dict] = {}
    print(f"=== Move 3a Probe 1: High-d Hitting Crystals (rho_crit={RHO_CRIT:.9f}) ===", flush=True)

    # 1. Direct n=12 adversarial mutation from n12_A, n12_B, and block-triangular (n6, n6)
    ts = time.perf_counter()
    best_n12 = {}
    for target in ("R_lin", "R_conv_J"):
        best_val = float("inf")
        best_rec = None
        # Evaluate n12_A, n12_B
        for label, K0 in [("n12_A", K_12A), ("n12_B", K_12B)]:
            pts, probs = enumerate_SK_mitm(K0)
            ord_min_v, ord_min = minimize_order(pts, probs, target, rng, n_rand=30, do_2opt=True)
            full = eval_order(pts, probs, ord_min, need_all=True)
            if ord_min_v < best_val:
                best_val = ord_min_v
                best_rec = {"origin": label, "K": K0.tolist(), "S_size": int(len(pts)), "order": ord_min, **full}

        # Direct single-entry mutations of n12_A and n12_B minimizing target
        for label, K0 in [("n12_A_mut", K_12A), ("n12_B_mut", K_12B)]:
            cur_K = K0.copy()
            pts, probs = enumerate_SK_mitm(cur_K)
            cur_v = eval_order(pts, probs, list(range(12)), need_all=False)[target]
            for step in range(8):
                cand_best_v = cur_v
                cand_best_K = None
                for _ in range(30):
                    K_try = cur_K.copy()
                    rr = int(rng.integers(0, 4))
                    cc = int(rng.integers(0, 12))
                    K_try[rr, cc] = int(rng.integers(0, 7))
                    if not verify_hitting_full(K_try):
                        continue
                    pts_t, pr_t = enumerate_SK_mitm(K_try)
                    v_d = eval_order(pts_t, pr_t, list(range(12)), need_all=False)[target]
                    v_r = eval_order(pts_t, pr_t, list(reversed(range(12))), need_all=False)[target]
                    vm = min(v_d, v_r)
                    if vm < cand_best_v - 1e-10:
                        cand_best_v = vm
                        cand_best_K = K_try
                if cand_best_K is None:
                    break
                cur_K = cand_best_K
                cur_v = cand_best_v
            pts, probs = enumerate_SK_mitm(cur_K)
            ord_min_v, ord_min = minimize_order(pts, probs, target, rng, n_rand=30, do_2opt=True)
            full = eval_order(pts, probs, ord_min, need_all=True)
            if ord_min_v < best_val:
                best_val = ord_min_v
                best_rec = {"origin": label, "K": cur_K.tolist(), "S_size": int(len(pts)), "order": ord_min, **full}

        # Block-triangular (n6, n6) random couplings + greedy mutation
        for nameA, KA in [("K", K_6K), ("Ks", K_6Ks)]:
            for nameB, KB in [("K", K_6K), ("Ks", K_6Ks)]:
                bte = BlockTriangularEnumerator(KA, KB)
                for trial in range(15):
                    if trial < 4:
                        U = np.zeros((2, 6), dtype=np.int64)
                        U[trial % 2, int(rng.integers(0, 6))] = int(rng.integers(1, 7))
                    elif trial < 8:
                        a = rng.integers(0, 7, size=(2, 1))
                        b = rng.integers(0, 7, size=(1, 6))
                        U = (a @ b) % 7
                    else:
                        U = rng.integers(0, 7, size=(2, 6))
                    en = bte.enumerate(U, max_sk=MAX_SK)
                    if en is None:
                        continue
                    pts, probs = en
                    vd = eval_order(pts, probs, list(range(12)), need_all=False)[target]
                    vr = eval_order(pts, probs, list(reversed(range(12))), need_all=False)[target]
                    if min(vd, vr) < best_val + 0.05:
                        ord_min_v, ord_min = minimize_order(pts, probs, target, rng, n_rand=12, do_2opt=False)
                        if ord_min_v < best_val:
                            best_val = ord_min_v
                            full = eval_order(pts, probs, ord_min, need_all=True)
                            best_rec = {"origin": f"bt_{nameA}_{nameB}_t{trial}", "K": bte.full_K(U).tolist(), "S_size": int(len(pts)), "order": ord_min, **full}

        best_n12[target] = best_rec
        print(
            f"  [n=12 min {target:8s}] origin={best_rec['origin']:16s} |S|={best_rec['S_size']:4d} "
            f"R_lin={best_rec['R_lin']:+.6f} R_conv_J={best_rec['R_conv_J']:+.6f} "
            f"R_conv={best_rec['R_conv']:+.6f} R_phi={best_rec['R_phi']:+.6f} "
            f"R_2={best_rec['R_2']:+.6f} rho={best_rec['rho']:.6f}",
            flush=True,
        )
    summary_by_n["12"] = {"best_by_metric": best_n12, "elapsed_sec": time.perf_counter() - ts}

    # 2. Block-triangular tower n = 15, 18, 21, 24
    bt_configs = [
        (15, [("n3_n12A", K_3, K_12A), ("n3_n12B", K_3, K_12B), ("n6K_n9", K_6K, K_9), ("n6Ks_n9", K_6Ks, K_9)], 40, 12),
        (18, [("n6K_n12A", K_6K, K_12A), ("n6Ks_n12A", K_6Ks, K_12A), ("n6Ks_n12B", K_6Ks, K_12B)], 40, 10),
        (21, [("n9_n12A", K_9, K_12A), ("n9_n12B", K_9, K_12B)], 30, 8),
        (24, [("n12A_n12A", K_12A, K_12A), ("n12A_n12B", K_12A, K_12B), ("n12B_n12B", K_12B, K_12B)], 18, 5),
    ]

    for n_len, pairs, n_trials, n_mut in bt_configs:
        ts = time.perf_counter()
        best_by_m = {}
        tested_ok = 0
        skipped_sk = 0
        for target in ("R_lin", "R_conv_J"):
            best_val = float("inf")
            best_rec = None
            for plabel, KA, KB in pairs:
                bte = BlockTriangularEnumerator(KA, KB)
                best_U = None
                best_u_val = float("inf")
                for trial in range(n_trials):
                    if trial == 0:
                        U = np.zeros((bte.r_A, bte.n_B), dtype=np.int64)
                    elif trial < 6:
                        U = np.zeros((bte.r_A, bte.n_B), dtype=np.int64)
                        rr = int(rng.integers(0, bte.r_A))
                        for _ in range(1 + (trial % 3)):
                            U[rr, int(rng.integers(0, bte.n_B))] = int(rng.integers(1, 7))
                    elif trial < 14:
                        a = rng.integers(0, 7, size=(bte.r_A, 1))
                        b = rng.integers(0, 7, size=(1, bte.n_B))
                        U = (a @ b) % 7
                    else:
                        U = rng.integers(0, 7, size=(bte.r_A, bte.n_B))
                    en = bte.enumerate(U, max_sk=MAX_SK)
                    if en is None:
                        skipped_sk += 1
                        continue
                    tested_ok += 1
                    pts, probs = en
                    vd = eval_order(pts, probs, list(range(n_len)), need_all=False)[target]
                    vr = eval_order(pts, probs, list(reversed(range(n_len))), need_all=False)[target]
                    vm = min(vd, vr)
                    if vm < best_u_val:
                        best_u_val = vm
                        best_U = U.copy()
                # Greedy mutation on best_U for this pair
                if best_U is not None:
                    cur_U = best_U.copy()
                    cur_v = best_u_val
                    for _ in range(n_mut):
                        U_try = cur_U.copy()
                        rr = int(rng.integers(0, bte.r_A))
                        cc = int(rng.integers(0, bte.n_B))
                        U_try[rr, cc] = int(rng.integers(0, 7))
                        en = bte.enumerate(U_try, max_sk=MAX_SK)
                        if en is None:
                            skipped_sk += 1
                            continue
                        tested_ok += 1
                        pts, probs = en
                        vd = eval_order(pts, probs, list(range(n_len)), need_all=False)[target]
                        vr = eval_order(pts, probs, list(reversed(range(n_len))), need_all=False)[target]
                        vm = min(vd, vr)
                        if vm < cur_v - 1e-10:
                            cur_v = vm
                            cur_U = U_try
                    en = bte.enumerate(cur_U, max_sk=MAX_SK)
                    if en is not None:
                        pts, probs = en
                        n_r = 10 if n_len <= 18 else 4
                        ord_min_v, ord_min = minimize_order(pts, probs, target, rng, n_rand=n_r, do_2opt=False)
                        if ord_min_v < best_val:
                            best_val = ord_min_v
                            full = eval_order(pts, probs, ord_min, need_all=True)
                            best_rec = {
                                "origin": plabel,
                                "K_A": KA.tolist(),
                                "K_B": KB.tolist(),
                                "U": cur_U.tolist(),
                                "r_A": bte.r_A, "n_A": bte.n_A,
                                "r_B": bte.r_B, "n_B": bte.n_B,
                                "S_size": int(len(pts)),
                                "order": ord_min,
                                "per_coord_R_conv_J": full["R_conv_J"] / n_len,
                                "per_coord_R_phi": full["R_phi"] / n_len,
                                "per_coord_R_lin": full["R_lin"] / n_len,
                                **full,
                            }
            best_by_m[target] = best_rec
            if best_rec is not None:
                print(
                    f"  [n={n_len:2d} min {target:8s}] origin={best_rec['origin']:10s} |S|={best_rec['S_size']:5d} "
                    f"R_lin={best_rec['R_lin']:+.6f} ({best_rec['per_coord_R_lin']:+.5f}/c) "
                    f"R_conv_J={best_rec['R_conv_J']:+.6f} ({best_rec['per_coord_R_conv_J']:+.5f}/c) "
                    f"R_conv={best_rec['R_conv']:+.6f} R_phi={best_rec['R_phi']:+.6f} ({best_rec['per_coord_R_phi']:+.5f}/c) "
                    f"rho={best_rec['rho']:.6f}",
                    flush=True,
                )
        summary_by_n[str(n_len)] = {
            "best_by_metric": best_by_m,
            "tested_ok": tested_ok,
            "skipped_over_cap": skipped_sk,
            "elapsed_sec": time.perf_counter() - ts,
        }

    # Global summary
    min_r_lin = min(v["best_by_metric"]["R_lin"]["R_lin"] for v in summary_by_n.values() if v["best_by_metric"]["R_lin"])
    min_r_conv_j = min(v["best_by_metric"]["R_conv_J"]["R_conv_J"] for v in summary_by_n.values() if v["best_by_metric"]["R_conv_J"])
    min_r_conv = min(
        min(v["best_by_metric"]["R_lin"]["R_conv"], v["best_by_metric"]["R_conv_J"]["R_conv"])
        for v in summary_by_n.values()
        if v["best_by_metric"]["R_lin"] and v["best_by_metric"]["R_conv_J"]
    )
    min_r_phi = min(
        min(v["best_by_metric"]["R_lin"]["R_phi"], v["best_by_metric"]["R_conv_J"]["R_phi"])
        for v in summary_by_n.values()
        if v["best_by_metric"]["R_lin"] and v["best_by_metric"]["R_conv_J"]
    )
    min_rho = min(v["best_by_metric"]["R_lin"]["rho"] for v in summary_by_n.values() if v["best_by_metric"]["R_lin"])

    payload = {
        "schema": "move3a_probe1_high_d_crystals/1",
        "constants": {"U1": U1, "VARTHETA": VARTHETA, "LN_INV_U1": LN_INV_U1, "SLOPE_RIGHT": SLOPE_RIGHT, "SLOPE_LEFT": SLOPE_LEFT, "RHO_CRIT": RHO_CRIT, "MAX_SK": MAX_SK},
        "by_n": summary_by_n,
        "summary": {
            "min_R_lin": min_r_lin,
            "min_R_conv_J": min_r_conv_j,
            "min_R_conv": min_r_conv,
            "min_R_phi": min_r_phi,
            "min_rho": min_rho,
            "rho_crit": RHO_CRIT,
            "R_lin_survives_crystals": bool(min_r_lin > 0.0),
            "R_conv_J_survives_crystals": bool(min_r_conv_j > 0.0),
            "R_conv_survives_crystals": bool(min_r_conv > 0.0),
            "R_phi_survives_crystals": bool(min_r_phi > 0.0),
            "elapsed_sec": time.perf_counter() - t0,
        },
    }
    out_path = OUT_DIR / "results_probe1.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(
        f"\n[Probe 1] min_R_lin={min_r_lin:+.6f} min_R_conv_J={min_r_conv_j:+.6f} "
        f"min_R_conv={min_r_conv:+.6f} min_R_phi={min_r_phi:+.6f} min_rho={min_rho:.6f} "
        f"elapsed={payload['summary']['elapsed_sec']:.2f}s",
        flush=True,
    )
    print(f"[Probe 1] wrote {out_path}")


if __name__ == "__main__":
    main()
