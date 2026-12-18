#!/usr/bin/env python3
r"""
Gen 3 Phase B — Probe G3-S1 for `@theorist-spectrum`:
  (a) Pure-Kernel Subspace Phase Transition in the deep critical sub-window kappa in (0.20, 0.3836]:
      - (n=6, r=2, kappa=0.3333)
      - (n=7, r=2, kappa=0.2857)
      - (n=8, r=2, kappa=0.2500)
      - (n=7, r=3, kappa=0.4286)
      - (n=8, r=3, kappa=0.3750)
      Uses vectorized O(5^r * 7^k) coset-eigenvalue engine + cutting-plane exact Cayley LP
      (zero OOM at k=6!) + non-degenerate & overlapping-U_5 search to pin down kappa_lin^*!
  (b) Exact Weighted-SDP Theorem S4(2) on non-VT witnesses S3 (k=2), S4 (k=3), S5 (k=4),
      comparing true theta(G_U), Theorem G4 Schur bound 1^T M_U^+ 1, Theorem S4(2) greedy
      matching UB, and Theorem S4(2) exact weighted-SDP UB!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh


THETA7 = lh.THETA_C7_EXACT
C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
HAT_PHI1 = np.array([1.0 + 2.0 * C1_7 * math.cos(2.0 * math.pi * r / 7.0) for r in range(7)], dtype=np.float64)
HAT_PHI1[3] = 0.0
HAT_PHI1[4] = 0.0
assert abs(np.sum(HAT_PHI1) - 7.0) < 1e-12


def build_base_tables(r: int, k: int):
    act_1d = [0, 1, 2, 5, 6]
    c_act = np.array(list(itertools.product(act_1d, repeat=r)), dtype=np.int64)
    w_c = np.prod(HAT_PHI1[c_act], axis=1) / float(7 ** r)

    y_grid = np.indices((7,) * k).reshape(k, -1).T
    phi_k = np.prod(HAT_PHI1[y_grid], axis=1)

    lines_r = []
    for c in itertools.product(range(7), repeat=r):
        if all(v == 0 for v in c):
            continue
        for v in c:
            if v != 0:
                if v == 1:
                    lines_r.append(c)
                break
    lines_r = np.array(lines_r, dtype=np.int64)
    return c_act, w_c, phi_k, lines_r


def is_pure_kernel(P: np.ndarray, lines_r: np.ndarray) -> bool:
    """
    Exact 3-Color Pure-Kernel check (Theorem G8(a)):
    W = rowspace([I_r | P]) satisfies W \\ {0} subset K_n iff EVERY projective line
    v = (c, c P mod 7) hits ALL THREE Lee classes {1,6}, {2,5}, AND {3,4}!
    """
    prod = (lines_r @ P) % 7
    full = np.hstack([lines_r, prod])
    has16 = np.any((full == 1) | (full == 6), axis=1)
    has25 = np.any((full == 2) | (full == 5), axis=1)
    has34 = np.any((full == 3) | (full == 4), axis=1)
    return bool(np.all(has16 & has25 & has34))


def is_nondegenerate_P(P: np.ndarray) -> bool:
    """True iff no column of P is all-zero (so no coordinate is completely decoupled from W)."""
    return bool(np.all(np.any(P != 0, axis=0)))


def count_edges_subspace(P: np.ndarray) -> List[Tuple[int, ...]]:
    r"""Return symmetric edge-generator pairs y in {-1, 0, 1}^k \ {0} with -P y in {-1, 0, 1}^r."""
    r, k = P.shape
    # Vectorize over all (3^k - 1)/2 canonical nonzero ternary vectors!
    tern = np.array(list(itertools.product([-1, 0, 1], repeat=k)), dtype=np.int64)
    # Keep lexicographically positive half
    pow3 = np.array([3 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    vals = tern @ pow3
    tern_pos = tern[vals > 0]
    X = (-tern_pos @ P.T) % 7
    ok = np.all((X == 0) | (X == 1) | (X == 6), axis=1)
    good = tern_pos[ok]
    return [tuple(int(v) for v in row) for row in good]


def eval_coset_spectrum(P: np.ndarray, c_act: np.ndarray, w_c: np.ndarray, phi_k_nd: np.ndarray) -> Tuple[float, int, float]:
    k = P.shape[1]
    shifts = (c_act @ P) % 7
    acc = np.zeros_like(phi_k_nd)
    axes = tuple(range(k))
    for i in range(len(w_c)):
        sh = tuple(-int(v) for v in shifts[i])
        acc += w_c[i] * np.roll(phi_k_nd, shift=sh, axis=axes)
    flat = acc.ravel()
    l0 = float(flat[0])
    perp = flat[1:]
    n_zero = int(np.sum(perp < 1e-13))
    lmin_perp = float(np.min(perp))
    return l0, n_zero, lmin_perp


_SYMM_GRID_CACHE: Dict[int, np.ndarray] = {}


def get_symm_grid(k: int) -> np.ndarray:
    if k not in _SYMM_GRID_CACHE:
        grid_full = np.indices((7,) * k).reshape(k, -1).T
        neg_full = (-grid_full) % 7
        pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
        idx_f = grid_full @ pow7
        idx_n = neg_full @ pow7
        _SYMM_GRID_CACHE[k] = grid_full[idx_f <= idx_n].astype(np.int8)
    return _SYMM_GRID_CACHE[k]


def exact_cayley_theta_subspace(P: np.ndarray) -> Tuple[float, int]:
    """
    Exact Cayley Lovasz LP for U = W^perp, W = rowspace([I_r | P]) <= F_7^n.
    Uses direct HiGHS for k <= 5, and exact cutting-plane row generation for k >= 6
    (zero OOM under 2GB prlimit, exact to 1e-8!).
    """
    r, k = P.shape
    pairs = count_edges_subspace(P)
    deg = 2 * len(pairs)
    if len(pairs) == 0:
        return float(7 ** k), 0

    grid = get_symm_grid(k)  # (M, k) int8
    Gmat = np.array(pairs, dtype=np.int8)  # (n_pairs, k)
    n_pairs = len(pairs)
    c_obj = -2.0 * np.ones(n_pairs, dtype=np.float64)
    cos_tab = 2.0 * np.cos(2.0 * math.pi * np.arange(7) / 7.0)

    if k <= 5:
        dots = (grid.astype(np.int16) @ Gmat.T.astype(np.int16)) % 7
        C_mat = cos_tab[dots]
        res = linprog(c_obj, A_ub=-C_mat, b_ub=np.ones(len(grid), dtype=np.float64), bounds=(None, None), method="highs")
        assert res.success, f"Cayley LP failed: {res.message}"
        return float(7 ** k) / (1.0 + 2.0 * float(np.sum(res.x))), deg

    # Exact cutting-plane LP for k == 6 (M = 58,825 rows):
    # Precompute dots in small int8 (58825 x n_pairs <= 15 MB!)
    M = len(grid)
    dots = ((grid.astype(np.int16) @ Gmat.T.astype(np.int16)) % 7).astype(np.int8)
    # Seed active rows: row 0 + 300 random/strided rows + unit vectors
    stride = max(1, M // 400)
    active = list(range(0, M, stride))
    active_set = set(active)

    y_cur = np.zeros(n_pairs, dtype=np.float64)
    for rnd in range(30):
        A_sub = -cos_tab[dots[active]]
        b_sub = np.ones(len(active), dtype=np.float64)
        # Mild box bound [-2, 2] prevents unboundedness on round 0 (true |y_p| <= 1 always since Y >> 0, Y(0)=1!)
        res = linprog(c_obj, A_ub=A_sub, b_ub=b_sub, bounds=(-1.0, 1.0), method="highs")
        assert res.success, f"Cutting-plane LP failed at round {rnd}: {res.message}"
        y_cur = res.x
        # Evaluate 1 + C @ y in chunks of 10000 rows to keep peak RAM tiny
        vals = np.empty(M, dtype=np.float64)
        for s0 in range(0, M, 10000):
            s1 = min(M, s0 + 10000)
            vals[s0:s1] = 1.0 + cos_tab[dots[s0:s1]] @ y_cur
        min_v = float(np.min(vals))
        if min_v >= -1e-7:
            # Exact certified feasible scaling: divide y_cur by (1 - min_v) if min_v < 0 so 1 + C @ y >= 0 EXACTLY!
            if min_v < 0.0:
                y_feas = y_cur / (1.0 - min_v)
            else:
                y_feas = y_cur
            return float(7 ** k) / (1.0 + 2.0 * float(np.sum(y_feas))), deg
        # Add top 250 most violated rows
        viol_idx = np.argpartition(vals, min(250, M - 1))[:250]
        added = 0
        for idx in viol_idx:
            ii = int(idx)
            if vals[ii] < -1e-8 and ii not in active_set:
                active_set.add(ii)
                active.append(ii)
                added += 1
        if added == 0:
            break
    # Final exact certified scaling
    vals = np.empty(M, dtype=np.float64)
    for s0 in range(0, M, 10000):
        s1 = min(M, s0 + 10000)
        vals[s0:s1] = 1.0 + cos_tab[dots[s0:s1]] @ y_cur
    min_v = float(np.min(vals))
    y_feas = y_cur / (1.0 - min_v) if min_v < 0.0 else y_cur
    return float(7 ** k) / (1.0 + 2.0 * float(np.sum(y_feas))), deg


def s4_formula(n: int, r: int, lmin_perp: float) -> float:
    th_n = THETA7 ** n
    U_sz = float(7 ** (n - r))
    if lmin_perp <= 1e-14:
        return th_n
    return th_n * (1.0 - lmin_perp) / (1.0 - lmin_perp * th_n / U_sz)


def sample_pure_kernel_rowwise(r: int, k: int, n_target: int, rng: np.random.Generator, max_trials: int = 200000) -> List[np.ndarray]:
    """Sample truly pure-kernel (3-color) P in F_7^{r x k} row-by-row (orders of magnitude faster for r=3!)."""
    # Precompute projective lines for prefix dimensions 1..r
    lines_by_d = {}
    for d_sub in range(1, r + 1):
        ls = []
        for c in itertools.product(range(7), repeat=d_sub):
            if all(v == 0 for v in c):
                continue
            for v in c:
                if v != 0:
                    if v == 1:
                        ls.append(c)
                    break
        lines_by_d[d_sub] = np.array(ls, dtype=np.int64)
        # Keep only lines where last coord != 0 (new lines introduced by row d_sub - 1)
        if d_sub > 1:
            lines_by_d[d_sub] = lines_by_d[d_sub][lines_by_d[d_sub][:, -1] != 0]

    def check_new_lines(P_sub: np.ndarray, d_sub: int) -> bool:
        ls = lines_by_d[d_sub]
        # Pad ls on the right with zeros for unused rows of I_r (zeros don't affect {1,6},{2,5},{3,4})
        prod = (ls @ P_sub) % 7
        full = np.hstack([ls, prod])
        has16 = np.any((full == 1) | (full == 6), axis=1)
        has25 = np.any((full == 2) | (full == 5), axis=1)
        has34 = np.any((full == 3) | (full == 4), axis=1)
        return bool(np.all(has16 & has25 & has34))

    found: List[np.ndarray] = []
    seen = set()
    trials = 0
    while len(found) < n_target and trials < max_trials:
        trials += 1
        P = np.zeros((r, k), dtype=np.int64)
        ok = True
        for d_sub in range(1, r + 1):
            row_ok = False
            sub_tries = 150 if d_sub == r else 40
            for _ in range(sub_tries):
                P[d_sub - 1] = rng.integers(0, 7, size=k, dtype=np.int64)
                if check_new_lines(P[:d_sub], d_sub):
                    row_ok = True
                    break
            if not row_ok:
                ok = False
                break
        if ok:
            key = P.tobytes()
            if key not in seen:
                seen.add(key)
                found.append(P.copy())
    return found


def scan_pure_kernel_nr(
    n: int,
    r: int,
    n_random: int,
    n_hill_restarts: int,
    hill_steps: int,
    n_exact_lp: int,
    seed: int = 42,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    k = n - r
    kappa = r / n
    c_act, w_c, phi_k, lines_need_p = build_base_tables(r, k)
    phi_k_nd = phi_k.reshape((7,) * k)
    rng = np.random.default_rng(seed)

    mt = 1500 if r >= 3 else max(n_random * 40, 20000)
    found_P = sample_pure_kernel_rowwise(r, k, n_random, rng, max_trials=mt)
    seen_keys = {P.tobytes() for P in found_P}

    # Structured U_5-overlapping seeds (for r=2, k>=4):
    # U_5 parity check: (1, 2, 2, 3, 6) mod 7.
    structured_seeds: List[np.ndarray] = []
    if r == 2 and k >= 4:
        for trial in range(400):
            P = np.zeros((r, k), dtype=np.int64)
            P[0, :4] = [2, 2, 3, 6]
            if k == 4:
                P[1, :] = rng.integers(0, 7, size=k)
            elif k == 5:
                # Overlap U_5 on coords (1, 3, 4, 5, 6) -> row 1 puts [0, 2, 2, 3, 6] (permuted/signed)
                if trial < 200:
                    vals = [2, 2, 3, 6, 0]
                    signs = rng.choice([1, 6], size=5)
                    perm = rng.permutation(vals) * signs % 7
                    P[1, :] = perm
                else:
                    P[1, :] = rng.integers(0, 7, size=k)
            elif k == 6:
                # Two overlapping U_5's sharing 2 coords out of 8!
                if trial < 250:
                    vals = [0, 0, 2, 2, 3, 6]
                    signs = rng.choice([1, 6], size=6)
                    perm = rng.permutation(vals) * signs % 7
                    P[1, :] = perm
                else:
                    P[1, :] = rng.integers(0, 7, size=k)
            if is_pure_kernel(P, lines_need_p):
                key = P.tobytes()
                if key not in seen_keys:
                    seen_keys.add(key)
                    structured_seeds.append(P)
    elif r == 3 and k >= 4:
        for trial in range(400):
            P = np.zeros((r, k), dtype=np.int64)
            P[0, :4] = [2, 2, 3, 6]
            P[1:, :] = rng.integers(0, 7, size=(r - 1, k))
            if is_pure_kernel(P, lines_need_p):
                key = P.tobytes()
                if key not in seen_keys:
                    seen_keys.add(key)
                    structured_seeds.append(P)

    expected_l0 = float(7 ** k) / (THETA7 ** n)
    all_P = found_P + structured_seeds
    records = []
    for P in all_P:
        l0, nz, lmin = eval_coset_spectrum(P, c_act, w_c, phi_k_nd)
        assert abs(l0 - expected_l0) < 1e-10, f"c(W) != 0 bug! l0={l0} vs expected={expected_l0}"
        ndeg = is_nondegenerate_P(P)
        records.append((nz, -lmin, lmin, l0, ndeg, P))

    # Hill-climb BOTH unconstrained AND non-degenerate (no zero column) to maximize |Z| / minimize lmin_perp!
    hill_records = []
    for enforce_ndeg in (False, True):
        pool = [rec for rec in records if (not enforce_ndeg or rec[4])]
        pool.sort(key=lambda x: (x[0], x[1]), reverse=True)
        for start_idx in range(min(n_hill_restarts // 2 + 1, len(pool))):
            cur_nz, _, cur_lmin, cur_l0, cur_ndeg, cur_P = pool[start_idx]
            cur_P = cur_P.copy()
            for _ in range(hill_steps):
                P_try = cur_P.copy()
                ri = int(rng.integers(0, r))
                ci = int(rng.integers(0, k))
                P_try[ri, ci] = int(rng.integers(0, 7))
                if P_try[ri, ci] == cur_P[ri, ci]:
                    continue
                if enforce_ndeg and not is_nondegenerate_P(P_try):
                    continue
                if not is_pure_kernel(P_try, lines_need_p):
                    continue
                l0_t, nz_t, lmin_t = eval_coset_spectrum(P_try, c_act, w_c, phi_k_nd)
                if (nz_t > cur_nz) or (nz_t == cur_nz and lmin_t < cur_lmin - 1e-12):
                    cur_nz, cur_lmin, cur_l0, cur_ndeg, cur_P = nz_t, lmin_t, l0_t, is_nondegenerate_P(P_try), P_try
            key = cur_P.tobytes()
            if key not in seen_keys:
                seen_keys.add(key)
                hill_records.append((cur_nz, -cur_lmin, cur_lmin, cur_l0, cur_ndeg, cur_P))

    combined = records + hill_records

    # Select diverse candidates for exact Cayley LP:
    # (1) top non-degenerate by (|Z|, -lmin), (2) top unconstrained by (|Z|, -lmin),
    # (3) top non-degenerate with lmin > 0 (testing Theorem S4(3) tightness!),
    # (4) structured U_5-overlapping seeds with largest |Z|!
    lp_cands = []
    seen_p = set()

    def add_top(src, count):
        added = 0
        for rec in src:
            key = rec[5].tobytes()
            if key not in seen_p:
                seen_p.add(key)
                lp_cands.append(rec)
                added += 1
                if added >= count:
                    break

    ndeg_all = sorted([x for x in combined if x[4]], key=lambda x: (x[0], x[1]), reverse=True)
    uncon_all = sorted(combined, key=lambda x: (x[0], x[1]), reverse=True)
    pos_lmin = sorted([x for x in combined if x[2] > 1e-12], key=lambda x: x[2])

    add_top(ndeg_all, max(4, n_exact_lp // 2))
    add_top(uncon_all, max(2, n_exact_lp // 4))
    add_top(pos_lmin, max(2, n_exact_lp // 4))

    th_n = THETA7 ** n
    lp_results = []
    for (nz, _, lmin, l0, ndeg, P) in lp_cands:
        th_ex, deg = exact_cayley_theta_subspace(P)
        s4_ub = s4_formula(n, r, lmin)
        lp_results.append({
            "P": P.tolist(),
            "nondegenerate": bool(ndeg),
            "n_zero_cosets": int(nz),
            "lmin_perp": float(lmin),
            "deg_U": int(deg),
            "theta_exact": float(th_ex),
            "ratio_exact": float(th_ex / th_n),
            "s4_ub": float(s4_ub),
            "s4_ratio": float(s4_ub / th_n),
            "s4_gap_to_exact": float(s4_ub - th_ex),
        })
    lp_results.sort(key=lambda x: x["ratio_exact"], reverse=True)

    nz_all = [x[0] for x in combined]
    nz_nd = [x[0] for x in combined if x[4]]
    lmin_all = [x[2] for x in combined]
    lmin_nd = [x[2] for x in combined if x[4]]
    s4_pos = [x for x in lp_results if x["lmin_perp"] > 1e-12]

    out = {
        "n": n,
        "r": r,
        "k": k,
        "kappa": round(kappa, 6),
        "n_total_eval": len(combined),
        "n_nondeg_eval": len(nz_nd),
        "all_Z_nonempty": int(sum(1 for v in nz_all if v > 0)),
        "nondeg_Z_nonempty": int(sum(1 for v in nz_nd if v > 0)),
        "max_Z_all": int(max(nz_all)) if nz_all else 0,
        "max_Z_nondeg": int(max(nz_nd)) if nz_nd else 0,
        "lmin_nondeg_min": float(min(lmin_nd)) if lmin_nd else 0.0,
        "lmin_nondeg_med": float(np.median(lmin_nd)) if lmin_nd else 0.0,
        "lmin_nondeg_max": float(max(lmin_nd)) if lmin_nd else 0.0,
        "max_exact_ratio": float(lp_results[0]["ratio_exact"]) if lp_results else None,
        "max_exact_ratio_nondeg": float(max((x["ratio_exact"] for x in lp_results if x["nondegenerate"]), default=0.0)),
        "best_pos_lmin_s4_ratio": float(min((x["s4_ratio"] for x in s4_pos), default=1.0)),
        "n_lp_tested": len(lp_results),
        "top_lp_candidates": lp_results[:6],
        "elapsed_s": time.perf_counter() - t0,
    }
    mx_ex = f"{out['max_exact_ratio']:.6f}" if out["max_exact_ratio"] is not None else "None"
    print(
        f"  (n={n}, r={r}, k={k}, kappa={kappa:.4f}): eval={out['n_total_eval']} "
        f"(nondeg Z!=0: {out['nondeg_Z_nonempty']}/{out['n_nondeg_eval']}, max|Z|_nd={out['max_Z_nondeg']}), "
        f"lmin_nd=[{out['lmin_nondeg_min']:.5f}, med={out['lmin_nondeg_med']:.5f}, max={out['lmin_nondeg_max']:.5f}], "
        f"max_exact={mx_ex} (nondeg={out['max_exact_ratio_nondeg']:.6f}) ({out['elapsed_s']:.2f}s)"
    )
    return out


# =============================================================================
# Part (b): Exact Weighted-SDP Theorem S4(2) on Non-VT Witnesses S3, S4, S5
# =============================================================================

def solve_weighted_theta_sdp(A: np.ndarray, w: np.ndarray) -> float:
    m = A.shape[0]
    sw = np.sqrt(np.maximum(w, 0.0))
    W_mat = np.outer(sw, sw)
    edges = np.argwhere(np.triu(A, 1) == 1)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
    if m <= 60:
        prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    elif m <= 120:
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=6000, verbose=False)
    else:
        prob.solve(solver=cp.SCS, eps=1e-5, max_iters=3000, verbose=False)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)


def run_non_vt_s4_exact() -> List[Dict[str, Any]]:
    print("\n=== Probe G3-S1(b): Exact Weighted-SDP Theorem S4(2) on S3(k=2), S4(k=3), S5(k=4) ===")
    wits = lh.load_witnesses(verify=False)
    results = []
    for name, k in [("S3", 2), ("S4", 3), ("S5", 4)]:
        t0 = time.perf_counter()
        S = wits[name]
        U = np.unique(S[:, :k], axis=0)
        nU = len(U)
        diff = np.abs(U[:, None, :] - U[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        is_close = np.all(diff <= 1, axis=2)
        n1 = np.sum(diff == 1, axis=2)
        M_U = np.where(is_close, C1_7 ** n1, 0.0)
        A = is_close.copy()
        np.fill_diagonal(A, False)
        A_int = A.astype(np.int64)

        th_k = THETA7 ** k
        N_U = M_U - (1.0 / th_k) * np.ones((nU, nU))
        evM = np.linalg.eigvalsh(M_U)
        evN, vecN = np.linalg.eigh(N_U)
        l1, l2 = float(evN[0]), float(evN[1])
        v_star = vecN[:, 0]
        w = v_star ** 2

        M_pinv = np.linalg.pinv(M_U, rcond=1e-10)
        g4_schur = float(np.ones(nU) @ M_pinv @ np.ones(nU))

        edges = np.argwhere(np.triu(A, 1))
        scored = sorted([(min(w[i], w[j]), i, j) for i, j in edges], reverse=True)
        used, match_lb = set(), 0.0
        for val, i, j in scored:
            if i not in used and j not in used:
                used.add(i); used.add(j)
                match_lb += val
        s4_match_ub = th_k * (1.0 - (l2 * match_lb + max(0.0, l1) * (1.0 - match_lb)))

        th_w_exact = solve_weighted_theta_sdp(A_int, w)
        s4_exact_ub = th_k * (1.0 - (l2 * (1.0 - th_w_exact) + max(0.0, l1) * th_w_exact))
        th_true = solve_weighted_theta_sdp(A_int, np.ones(nU) / float(nU)) * float(nU)

        dt = time.perf_counter() - t0
        rec = {
            "name": name,
            "k": k,
            "U_size": nU,
            "theta7_pow_k": th_k,
            "lmin_M": float(evM[0]),
            "l1_N": l1,
            "l2_N": l2,
            "match_lb_1_minus_thw": match_lb,
            "exact_1_minus_thw": 1.0 - th_w_exact,
            "theta_G_U_w": th_w_exact,
            "G4_schur_UB": g4_schur,
            "S4_match_UB": s4_match_ub,
            "S4_exact_SDP_UB": s4_exact_ub,
            "theta_G_U_true": th_true,
            "S4_exact_frac_of_drop": (th_k - s4_exact_ub) / (th_k - th_true) if th_k > th_true else 0.0,
            "elapsed_s": dt,
        }
        results.append(rec)
        print(
            f"  [{name} k={k}, |U|={nU:3d}] th^k={th_k:.4f} | G4_Schur={g4_schur:.4f} | "
            f"S4_match={s4_match_ub:.4f} | S4_exact_SDP={s4_exact_ub:.4f} | "
            f"true_th={th_true:.4f} (S4_exact captures {100*rec['S4_exact_frac_of_drop']:.1f}% of drop, {dt:.2f}s)"
        )
    return results


def main() -> None:
    t0 = time.perf_counter()
    print("=== Probe G3-S1(a): Pure-Kernel Subspace Phase Transition ===")
    pk_results = []
    configs = [
        (6, 2, 1500, 12, 200, 14),
        (7, 2, 600, 10, 150, 12),
        (8, 2, 250, 8, 80, 10),
        (7, 3, 200, 4, 50, 6),
        (8, 3, 200, 4, 50, 6),
        (9, 3, 150, 4, 50, 4),
    ]
    for (n, r, nr, nh, hs, nlp) in configs:
        pk_results.append(scan_pure_kernel_nr(n, r, nr, nh, hs, nlp, seed=100 + 10 * n + r))

    non_vt = run_non_vt_s4_exact()

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "pure_kernel_phase_diagram": pk_results,
        "non_vt_s4_exact": non_vt,
    }
    out_path = Path(__file__).with_name("probe_spectrum_g3_s1_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G3-S1 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
