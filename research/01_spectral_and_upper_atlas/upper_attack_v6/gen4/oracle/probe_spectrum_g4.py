#!/usr/bin/env python3
"""
Gen 4 Phase B — Probes G4-S1, G4-S2, G4-S3 for `@theorist-spectrum`:
  - G4-S1: 3-color-verified pure-kernel (10,3) (300 samples) & (11,3) (50 samples)
           via fast FFT: distribution of |Z(W)|, lmin(c1), t*(U), SuperLov(U)/th^n.
  - G4-S2: Scaling of t*(U) and SuperLov(U)^{1/n}/th7 across fixed kappa=1/3:
           (6,2), (9,3), (12,4) AND kappa=4/11: (11,4) vs t_var(kappa);
           PLUS anisotropic t_vec coordinate ascent on non-VT S4(k=3), S5(k=4),
           and heterogeneous U_{8,2} x U_{(6,4)}.
  - G4-S3: Theorem S8(c) negative-tail sublevel bound on borderline truly pure-kernel
           (10,3) subspaces with 1 <= |Z(W)| <= 20 (where t*(U) = c_1!), solved via
           exact certified cutting-plane LP for nu(G_U; lambda_-(t)) at t in [0.56..0.70]!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1


THETA7 = lh.THETA_C7_EXACT
C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
COS_TAB = 2.0 * np.cos(2.0 * math.pi * np.arange(7) / 7.0)


def build_lines_prefix(r: int) -> Dict[int, np.ndarray]:
    lines_by_d = {}
    for d_sub in range(1, r + 1):
        ls = np.array(
            [c for c in itertools.product(range(7), repeat=d_sub)
             if any(v != 0 for v in c) and next(v for v in c if v != 0) == 1],
            dtype=np.int64,
        )
        if d_sub > 1:
            ls = ls[ls[:, -1] != 0]
        lines_by_d[d_sub] = ls
    return lines_by_d


def sample_3color_pk(r: int, k: int, n_want: int, rng: np.random.Generator, max_trials: int = 8000, enforce_d5: bool = False) -> List[np.ndarray]:
    lines_by_d = build_lines_prefix(r)

    def check_sub(P_sub: np.ndarray, d_sub: int) -> bool:
        ls = lines_by_d[d_sub]
        prod = (ls @ P_sub) % 7
        full = np.hstack([ls, prod])
        if enforce_d5 and np.any(np.sum(full != 0, axis=1) < 5):
            return False
        has16 = np.any((full == 1) | (full == 6), axis=1)
        has25 = np.any((full == 2) | (full == 5), axis=1)
        has34 = np.any((full == 3) | (full == 4), axis=1)
        return bool(np.all(has16 & has25 & has34))

    found = []
    seen = set()
    trials = 0
    while len(found) < n_want and trials < max_trials:
        trials += 1
        P = np.zeros((r, k), dtype=np.int64)
        ok = True
        for d_sub in range(1, r + 1):
            rok = False
            lim = 120 if d_sub == r else 40
            for _ in range(lim):
                P[d_sub - 1] = rng.integers(0, 7, size=k, dtype=np.int64)
                if check_sub(P[:d_sub], d_sub):
                    rok = True
                    break
            if not rok:
                ok = False
                break
        if ok and s1.is_nondegenerate_P(P):
            key = P.tobytes()
            if key not in seen:
                seen.add(key)
                found.append(P.copy())
    return found


_TERN_CACHE: Dict[int, np.ndarray] = {}


def get_tern_nz(k: int) -> np.ndarray:
    if k not in _TERN_CACHE:
        G = np.array(list(itertools.product([-1, 0, 1], repeat=k)), dtype=np.int8)
        _TERN_CACHE[k] = G[np.any(G != 0, axis=1)]
    return _TERN_CACHE[k]


def super_lovasz_fft_P(P: np.ndarray, bisect_iters: int = 18, assert_pure_kernel: bool = True) -> Dict[str, Any]:
    """
    Exact FFT evaluation of M_U(t) for W = rowspace([I_r | P]) <= F_7^n (U = W^perp, |U| = 7^k).
    Uses precomputed ternary vectors & fast np.fft.fftn.
    """
    r, k = P.shape
    n = r + k
    G = get_tern_nz(k)  # (3^k - 1, k) int8
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok = G[mask]
    Y_ok = Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.int64)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    shape = (7,) * k
    z0 = (0,) * k
    deg = len(wts)

    def eval_t(t: float) -> Tuple[float, float, int]:
        arr = np.zeros(shape, dtype=np.float64)
        arr[z0] = 1.0
        if deg > 0:
            arr[coords] = t ** wts
        ev = np.fft.fftn(arr).real
        return float(ev.min()), float(ev[z0]), int(np.sum(ev < 1e-9))

    lmin_c1, l0_c1, nz = eval_t(C1_7)
    exp_l0 = float(7 ** k) / (THETA7 ** n)
    if assert_pure_kernel:
        assert abs(l0_c1 - exp_l0) < 1e-9, f"Not pure kernel! l0(c1)={l0_c1} vs {exp_l0}"
    c_W = l0_c1 / exp_l0 - 1.0

    t_star = C1_7
    if lmin_c1 > 1e-9:
        lo = C1_7
        hi = 1.5
        while eval_t(hi)[0] >= 0.0 and hi < 6.0:
            hi *= 1.8
        for _ in range(bisect_iters):
            mid = 0.5 * (lo + hi)
            if eval_t(mid)[0] >= 0.0:
                lo = mid
            else:
                hi = mid
        t_star = lo
        _, l0_s, _ = eval_t(t_star)
    else:
        l0_s = l0_c1

    ub = float(7 ** k) / l0_s
    rat = ub / (THETA7 ** n)
    per_coord = rat ** (1.0 / n)
    return {
        "deg": deg,
        "c_W": float(c_W),
        "lmin_c1": float(lmin_c1),
        "n_zero": int(nz),
        "t_star": float(t_star),
        "l0_star": float(l0_s),
        "superlov_ub": float(ub),
        "ratio": float(rat),
        "per_coord_ratio": float(per_coord),
    }


# =============================================================================
# Probe G4-S1: Pure-Kernel (10,3) & (11,3) FFT Distribution
# =============================================================================

def run_g4_s1(rng: np.random.Generator) -> Tuple[Dict[str, Any], List[np.ndarray]]:
    print("=== Probe G4-S1: 3-Color Pure-Kernel (10,3) & (11,3) Super-Lovasz FFT ===")
    t0 = time.perf_counter()
    out_cfgs = []
    borderline_10_3: List[np.ndarray] = []

    for n, r, n_want, enf_d5 in [(10, 3, 200, False), (10, 3, 60, True), (11, 3, 35, False)]:
        tc = time.perf_counter()
        k = n - r
        kappa = r / n
        Ps = sample_3color_pk(r, k, n_want, rng, max_trials=12000, enforce_d5=enf_d5)
        recs = []
        for P in Ps:
            r_fft = super_lovasz_fft_P(P, bisect_iters=16, assert_pure_kernel=True)
            recs.append(r_fft)
            if n == 10 and 1 <= r_fft["n_zero"] <= 20 and len(borderline_10_3) < 6:
                borderline_10_3.append(P)
        nzs = [x["n_zero"] for x in recs]
        lmins = [x["lmin_c1"] for x in recs]
        tstars = [x["t_star"] for x in recs]
        rats = [x["ratio"] for x in recs]
        pcs = [x["per_coord_ratio"] for x in recs]
        n_pos_t = sum(1 for ts in tstars if ts > C1_7 + 1e-6)
        n_z0 = sum(1 for z in nzs if z == 0)

        tag = f"({n},{r})" + (" d(W)>=5" if enf_d5 else " general")
        entry = {
            "tag": tag, "n": n, "r": r, "k": k, "kappa": round(kappa, 6),
            "n_eval": len(recs), "n_Z_empty": n_z0, "n_t_gt_c1": n_pos_t,
            "Z_min_med_max": [int(min(nzs)), float(np.median(nzs)), int(max(nzs))],
            "lmin_min_med_max": [float(min(lmins)), float(np.median(lmins)), float(max(lmins))],
            "tstar_min_med_max": [float(min(tstars)), float(np.median(tstars)), float(max(tstars))],
            "ratio_min_med_max": [float(min(rats)), float(np.median(rats)), float(max(rats))],
            "per_coord_min_med_max": [float(min(pcs)), float(np.median(pcs)), float(max(pcs))],
            "t_var": math.sqrt((7.0 ** kappa - 1.0) / 2.0),
            "elapsed_s": time.perf_counter() - tc,
        }
        out_cfgs.append(entry)
        print(
            f"  {tag:16s} (n={len(recs):3d}): Z=0: {n_z0:3d}/{len(recs):3d}, t*>c1: {n_pos_t:3d}/{len(recs):3d} | "
            f"|Z|=[{entry['Z_min_med_max'][0]}, med={entry['Z_min_med_max'][1]:.0f}, max={entry['Z_min_med_max'][2]}] | "
            f"t*=[{entry['tstar_min_med_max'][0]:.5f}, med={entry['tstar_min_med_max'][1]:.5f}, max={entry['tstar_min_med_max'][2]:.5f}] (t_var={entry['t_var']:.5f}) | "
            f"ratio_med={entry['ratio_min_med_max'][1]:.5f} (pc_min={entry['per_coord_min_med_max'][0]:.5f}) ({entry['elapsed_s']:.2f}s)"
        )
    return {"configs": out_cfgs, "elapsed_s": time.perf_counter() - t0}, borderline_10_3


# =============================================================================
# Probe G4-S2: Scaling of t*(U) at Fixed kappa=1/3, 4/11 + Anisotropic t_vec
# =============================================================================

def run_g4_s2(rng: np.random.Generator) -> Dict[str, Any]:
    print("\n=== Probe G4-S2(a): Scaling of t*(U) vs t_var(kappa) at Fixed kappa=1/3 and 4/11 ===")
    t0 = time.perf_counter()
    scaling = []

    # (n, r, n_want, pure_kernel_mode)
    # Note: for (12, 4) (k=8), 3-color on 400 lines is rare, so we test BOTH pure-kernel attempt & general random full-rank!
    specs = [
        (6, 2, 60, True),
        (9, 3, 50, True),
        (11, 4, 50, False),  # kappa = 0.3636 (k=7, fast!)
        (12, 4, 25, False),  # kappa = 1/3 (k=8, ~0.35s/FFT!)
    ]
    for n, r, n_want, pk_only in specs:
        tc = time.perf_counter()
        k = n - r
        kappa = r / n
        if pk_only:
            Ps = sample_3color_pk(r, k, n_want, rng, max_trials=12000)
        else:
            Ps = []
            seen = set()
            while len(Ps) < n_want:
                P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
                if s1.is_nondegenerate_P(P):
                    key = P.tobytes()
                    if key not in seen:
                        seen.add(key); Ps.append(P)
        recs = [super_lovasz_fft_P(P, bisect_iters=14, assert_pure_kernel=pk_only) for P in Ps]
        tstars = [x["t_star"] for x in recs]
        pcs = [x["per_coord_ratio"] for x in recs]
        rats = [x["ratio"] for x in recs]
        cws = [x["c_W"] for x in recs]
        n_pos = sum(1 for ts in tstars if ts > C1_7 + 1e-6)
        tv = math.sqrt((7.0 ** kappa - 1.0) / 2.0)
        pc_var = (7.0 / (1.0 + 2.0 * tv)) / THETA7
        entry = {
            "n": n, "r": r, "k": k, "kappa": round(kappa, 6), "pk_only": pk_only,
            "n_eval": len(recs), "n_t_gt_c1": n_pos,
            "t_var": tv, "pc_at_t_var": pc_var,
            "c_W_med": float(np.median(cws)),
            "tstar_min_med_max": [float(min(tstars)), float(np.median(tstars)), float(max(tstars))],
            "per_coord_min_med_max": [float(min(pcs)), float(np.median(pcs)), float(max(pcs))],
            "ratio_min_med_max": [float(min(rats)), float(np.median(rats)), float(max(rats))],
            "elapsed_s": time.perf_counter() - tc,
        }
        scaling.append(entry)
        print(
            f"  ({n:2d},{r}, k={k}, kappa={kappa:.4f}, pk={str(pk_only):5s}): t*>c1={n_pos:2d}/{len(recs):2d} | "
            f"t*=[{entry['tstar_min_med_max'][0]:.5f}, med={entry['tstar_min_med_max'][1]:.5f}, max={entry['tstar_min_med_max'][2]:.5f}] "
            f"(t_var={tv:.5f}) | pc=[{entry['per_coord_min_med_max'][0]:.5f}, med={entry['per_coord_min_med_max'][1]:.5f}, max={entry['per_coord_min_med_max'][2]:.5f}] "
            f"(c_W_med={entry['c_W_med']:.4f}, {entry['elapsed_s']:.2f}s)"
        )

    # Part (b): Anisotropic t_vec coordinate ascent on non-VT S4 (k=3) and S5 (k=4)!
    print("\n=== Probe G4-S2(b): Anisotropic t_vec Super-Lovasz Coordinate Ascent on S4(k=3) & S5(k=4) ===")
    wits = lh.load_witnesses(verify=False)
    aniso_res = []
    for name, k in [("S4", 3), ("S5", 4)]:
        ta = time.perf_counter()
        U = np.unique(wits[name][:, :k], axis=0)
        nU = len(U)
        diff = np.abs(U[:, None, :] - U[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        is_close = np.all(diff <= 1, axis=2)
        eq1 = (diff == 1)  # (nU, nU, k)

        def eval_tvec(tvec: np.ndarray) -> Tuple[float, float]:
            M = np.ones((nU, nU), dtype=np.float64)
            for j in range(k):
                M *= np.where(eq1[:, :, j], tvec[j], 1.0)
            M = np.where(is_close, M, 0.0)
            ev, vec = np.linalg.eigh(M)
            if ev[0] <= 1e-9:
                return float(ev[0]), float("inf")
            proj2 = (vec.T @ np.ones(nU)) ** 2
            return float(ev[0]), float(np.sum(proj2 / ev))

        _, ub_c1 = eval_tvec(np.full(k, C1_7))
        # 1. Isotropic best t
        lo, hi = C1_7, 0.65
        for _ in range(25):
            mid = 0.5 * (lo + hi)
            if eval_tvec(np.full(k, mid))[0] > 1e-8:
                lo = mid
            else:
                hi = mid
        best_iso_ub, best_iso_t = ub_c1, C1_7
        for t in np.linspace(C1_7, lo, 25):
            ev0, ub = eval_tvec(np.full(k, t))
            if ev0 > 1e-8 and ub < best_iso_ub:
                best_iso_ub, best_iso_t = ub, t

        # 2. Anisotropic coordinate ascent starting from best isotropic t_vec!
        tvec = np.full(k, best_iso_t)
        cur_ub = best_iso_ub
        for step_sz in [0.01, 0.003, 0.001, 0.0003]:
            for _ in range(3):
                improved = False
                for j in range(k):
                    for sgn in (+1.0, -1.0):
                        tv_try = tvec.copy()
                        tv_try[j] += sgn * step_sz
                        if tv_try[j] < 0.40:
                            continue
                        ev0, ub_t = eval_tvec(tv_try)
                        if ev0 > 1e-8 and ub_t < cur_ub - 1e-6:
                            tvec, cur_ub = tv_try, ub_t
                            improved = True
                if not improved:
                    break

        rec = {
            "name": name, "k": k, "U_size": nU, "th7_pow_k": THETA7 ** k,
            "schur_c1_ub": ub_c1,
            "iso_best_t": best_iso_t, "iso_best_ub": best_iso_ub,
            "aniso_best_tvec": [round(float(x), 6) for x in tvec],
            "aniso_best_ub": cur_ub,
            "gain_over_iso": best_iso_ub - cur_ub,
            "elapsed_s": time.perf_counter() - ta,
        }
        aniso_res.append(rec)
        print(
            f"  [{name} k={k}, |U|={nU:3d}] Schur(c1)={ub_c1:.4f} | Iso(t={best_iso_t:.5f})={best_iso_ub:.4f} | "
            f"Aniso(t={rec['aniso_best_tvec']})={cur_ub:.4f} (gain={rec['gain_over_iso']:.4f}, {rec['elapsed_s']:.2f}s)"
        )

    return {"scaling": scaling, "anisotropic_nonvt": aniso_res, "elapsed_s": time.perf_counter() - t0}


# =============================================================================
# Probe G4-S3: Theorem S8(c) Negative-Tail Bound on Borderline (10,3) (1 <= |Z| <= 20)
# =============================================================================

def solve_s8c_cutting_plane(P: np.ndarray, t_val: float) -> Dict[str, Any]:
    """
    Certified exact cutting-plane LP for Theorem S8(c) on (10, 3) (k=7, 411,772 symm cosets):
      min s  s.t.  s + C y >= lambda_-(t)  for all symm cosets xi.
    """
    t0 = time.perf_counter()
    r, k = P.shape
    n = r + k
    G = get_tern_nz(k)
    Y = (-G.astype(np.int16) @ P.T.astype(np.int16)) % 7
    Y = np.where(Y > 3, Y - 7, Y)
    mask = np.all(np.abs(Y) <= 1, axis=1)
    G_ok = G[mask]
    Y_ok = Y[mask]
    wts = (np.sum(G_ok != 0, axis=1) + np.sum(Y_ok != 0, axis=1)).astype(np.int64)
    coords = tuple((G_ok[:, j] % 7) for j in range(k))
    arr = np.zeros((7,) * k, dtype=np.float64)
    arr[(0,) * k] = 1.0
    arr[coords] = t_val ** wts
    ev = np.fft.fftn(arr).real
    l0 = float(ev[(0,) * k])

    # Extract canonical half pairs of edges
    pow3 = np.array([3 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    G_pairs = G_ok[(G_ok.astype(np.int64) @ pow3) > 0]
    n_pairs = len(G_pairs)

    # Extract symmetric coset grid (411,772 rows for k=7) — cache it!
    grid = s1.get_symm_grid(k)  # (M, k) int8
    M = len(grid)
    ev_flat = ev.ravel()
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    grid_idx = grid.astype(np.int64) @ pow7
    ev_sym = ev_flat[grid_idx]
    neg_part = np.maximum(0.0, -ev_sym)
    neg_part[0] = 0.0
    n_neg_sym = int(np.sum(neg_part > 1e-12))
    max_neg = float(np.max(neg_part))

    if n_neg_sym == 0:
        ub = float(7 ** k) / l0
        return {"t": t_val, "l0": l0, "n_neg_sym": 0, "max_neg": 0.0, "nu": 0.0, "ub": ub, "ratio": ub / (THETA7 ** n), "elapsed_s": time.perf_counter() - t0}

    # Cutting-plane LP: variables = [s, y_0, ..., y_{n_pairs-1}], minimize s
    # Constraint on row i: -s - C_i y <= -neg_part[i]
    neg_rows = np.where(neg_part > 1e-12)[0].tolist()
    # Keep up to 1500 largest negative rows initially + 300 strided background rows
    if len(neg_rows) > 1500:
        top_n = np.argpartition(-neg_part, 1500)[:1500].tolist()
        active = list(set(top_n + list(range(0, M, max(1, M // 300)))))
    else:
        active = list(set(neg_rows + list(range(0, M, max(1, M // 400)))))
    active_set = set(active)

    c_obj = np.zeros(1 + n_pairs, dtype=np.float64)
    c_obj[0] = 1.0
    bounds = [(0.0, None)] + [(-1.0, 1.0)] * n_pairs

    s_val, y_cur = max_neg, np.zeros(n_pairs)
    for rnd in range(18):
        pts_act = grid[active]
        dots_act = (pts_act.astype(np.int16) @ G_pairs.T.astype(np.int16)) % 7
        C_act = COS_TAB[dots_act]
        A_ub = np.hstack([-np.ones((len(active), 1)), -C_act])
        b_ub = -neg_part[active]
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"S8c LP failed round {rnd}: {res.message}"
        s_val = float(res.x[0])
        y_cur = res.x[1:]

        # Full chunked audit of slack = s_val + C y_cur - neg_part >= 0 across ALL 411,772 rows!
        min_slack = 1e9
        worst_idx = []
        chunk = 40000
        for s0 in range(0, M, chunk):
            s1_i = min(M, s0 + chunk)
            d_ch = (grid[s0:s1_i].astype(np.int16) @ G_pairs.T.astype(np.int16)) % 7
            sl = s_val + COS_TAB[d_ch] @ y_cur - neg_part[s0:s1_i]
            ms = float(np.min(sl))
            if ms < min_slack:
                min_slack = ms
            if ms < -1e-6:
                bad = np.where(sl < -1e-6)[0]
                if len(bad) > 40:
                    bad = bad[np.argpartition(sl[bad], 40)[:40]]
                for b in bad:
                    worst_idx.append((float(sl[b]), s0 + int(b)))

        if min_slack >= -1e-6:
            break
        worst_idx.sort(key=lambda x: x[0])
        added = 0
        for _, idx in worst_idx[:250]:
            if idx not in active_set:
                active_set.add(idx)
                active.append(idx)
                added += 1
        if added == 0:
            break

    # Certified exact upper bound: shift s_cert = s_val + max(0, -min_slack)
    s_cert = s_val + max(0.0, -min_slack)
    ub = (float(7 ** k) / l0) * (1.0 + s_cert)
    return {
        "t": t_val,
        "l0": l0,
        "n_neg_sym": n_neg_sym,
        "max_neg": max_neg,
        "nu_cert": s_cert,
        "min_slack_before_cert": float(min_slack),
        "ub": ub,
        "ratio": ub / (THETA7 ** n),
        "elapsed_s": time.perf_counter() - t0,
    }


def run_g4_s3(borderline_Ps: List[np.ndarray]) -> Dict[str, Any]:
    print("\n=== Probe G4-S3: Theorem S8(c) Negative-Tail Bound on Borderline (10,3) (1 <= |Z| <= 20) ===")
    t0 = time.perf_counter()
    results = []
    for idx, P in enumerate(borderline_Ps[:3]):
        base = super_lovasz_fft_P(P, bisect_iters=1, assert_pure_kernel=True)
        print(f"  [Borderline (10,3) #{idx}: deg={base['deg']}, |Z|={base['n_zero']}, t*={base['t_star']:.6f}]")
        t_rows = []
        for tv in [0.56, 0.58, 0.60, 0.65, 0.70]:
            r_s8c = solve_s8c_cutting_plane(P, tv)
            t_rows.append(r_s8c)
            print(
                f"    t={tv:.2f}: l0={r_s8c['l0']:.4f}, |B_-|_half={r_s8c['n_neg_sym']:5d}, "
                f"max_neg={r_s8c['max_neg']:.4f}, nu_cert={r_s8c['nu_cert']:.5f} => "
                f"S8c_ratio={r_s8c['ratio']:.6f} ({r_s8c['elapsed_s']:.2f}s)"
            )
        best_row = min(t_rows, key=lambda x: x["ratio"])
        results.append({"P": P.tolist(), "deg": base["deg"], "n_zero": base["n_zero"], "best_ratio": best_row["ratio"], "best_t": best_row["t"], "sweep": t_rows})
    return {"cases": results, "elapsed_s": time.perf_counter() - t0}


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20264)
    r_s1, borderline_10_3 = run_g4_s1(rng)
    r_s2 = run_g4_s2(rng)
    r_s3 = run_g4_s3(borderline_10_3)

    out = {
        "elapsed_s": time.perf_counter() - t0,
        "G4_S1": r_s1,
        "G4_S2": r_s2,
        "G4_S3": r_s3,
    }
    out_path = Path(__file__).with_name("probe_spectrum_g4_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved all G4-S1/S2/S3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
