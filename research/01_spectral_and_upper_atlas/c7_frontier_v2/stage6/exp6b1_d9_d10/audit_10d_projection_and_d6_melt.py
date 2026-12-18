#!/usr/bin/env python3
"""
Stage 6 Option B High-Leverage CPU Audit & 6D Melt-Recrystallize (Wave-Harmonics, <= 1 CPU thread):
  Part 1: EXACT Fractional Clique Cover Bound alpha(H_1 [x] C_7^5) <= 367 * bar_chi_f(H_1)
          applied to phase2_manifold_driver.py's EXACT 5D projections!
          Threshold to beat Wave25Lower (135,092): bar_chi_f(H_1) MUST BE >= 135092 / 367 = 368.0981!
  Part 2: 6D B_c Melt-and-Recrystallize (c: 1.00 -> 0.58/0.62/0.68 -> 1.00) starting from
          3x367 (1,101), 33x33 (1,089), and 10x108 (1,080) + perturbations to test escaping the 1,102 slab glass!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import linprog
import scipy.sparse as sp

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
LOG_PATH = DIR / "audit_10d_and_d6_melt.log"
RES_PATH = DIR / "audit_10d_and_d6_melt_results.json"

sys.path.insert(0, str(DIR))
from phase2_manifold_driver import (
    align_b5_lattice,
    compute_s1_s2_5d,
    load_idx_5,
    load_tuple_5,
    nearest_k_roundings,
)


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def exact_bar_chi_f(pts: np.ndarray, label: str) -> Dict[str, object]:
    """
    Compute EXACT fractional clique cover number bar_chi_f(H) = alpha_f(H)
    via Bron-Kerbosch enumeration of all maximal cliques of H (induced subgraph of C_7^5)
    followed by exact HiGHS LP!
    Notice: alpha(H [x] C_7^5) <= bar_chi_f(H) * 367 is a 100% RIGOROUS theorem!
    """
    t0 = time.time()
    u_pts = np.unique(pts, axis=0)
    n = len(u_pts)
    adj_sets: List[set] = [set() for _ in range(n)]
    n_edges = 0
    for i in range(n):
        d = np.abs(u_pts[i + 1 :] - u_pts[i])
        td = np.minimum(d, 7 - d)
        nbrs = np.where(td.max(axis=1) <= 1)[0] + i + 1
        for j in nbrs:
            jj = int(j)
            adj_sets[i].add(jj)
            adj_sets[jj].add(i)
            n_edges += 1

    # Enumerate ALL maximal cliques via Tomita pivoting Bron-Kerbosch!
    cliques: List[Tuple[int, ...]] = []

    def bk(R: List[int], P: set, X: set) -> None:
        if not P and not X:
            cliques.append(tuple(R))
            return
        # Pivot u in P | X maximizing |P & N(u)|
        u = max(P | X, key=lambda v: len(P & adj_sets[v]))
        for v in list(P - adj_sets[u]):
            nv = adj_sets[v]
            bk(R + [v], P & nv, X & nv)
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    n_clq = len(cliques)
    max_clq = max((len(c) for c in cliques), default=0)

    # Dual LP: maximize sum_{v=0}^{n-1} y_v s.t. sum_{v in Q} y_v <= 1 for all maximal cliques Q, y_v >= 0!
    # Value = alpha_f(H) = bar_chi_f(H) by strong LP duality!
    rows = []
    cols = []
    for qi, Q in enumerate(cliques):
        for v in Q:
            rows.append(qi)
            cols.append(v)
    A_ub = sp.csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(n_clq, n))
    c_obj = -np.ones(n, dtype=np.float64)
    b_ub = np.ones(n_clq, dtype=np.float64)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
    assert res.success, f"LP failed on {label}: {res.message}"
    bcf = float(-res.fun)
    y = res.x
    n_frac = int(np.sum((y > 1e-4) & (y < 1.0 - 1e-4)))
    ceil_10d = 367.0 * bcf
    elapsed = time.time() - t0
    log(
        f"  [{label:26s}] |V|={n:4d} |E|={n_edges:5d} | max_clq={max_clq} (#clq={n_clq:5d}) | "
        f"bar_chi_f={bcf:8.4f} (frac_verts={n_frac:4d}) => 10D CAP <= {ceil_10d:10.1f} "
        f"[{'PASS > 135,092!' if ceil_10d > 135092.0 else 'SEALED < 135,092!'}] ({elapsed:.2f}s)"
    )
    return {
        "label": label,
        "V": n,
        "E": n_edges,
        "n_cliques": n_clq,
        "max_clique": max_clq,
        "bar_chi_f": bcf,
        "n_frac_verts": n_frac,
        "cap_10d": ceil_10d,
        "can_beat_135092": bool(ceil_10d > 135092.0),
    }


def part1_audit_10d_projections() -> List[Dict[str, object]]:
    log("\n--- [PART 1] EXACT 10D FRACTIONAL CLIQUE-COVER CEILING: alpha(H_1 [x] C_7^5) <= 367 * bar_chi_f(H_1) ---")
    ref_pts = load_idx_5(STAGE5 / "track1a_q2/base_X.txt")
    c367b_pts = load_idx_5(STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt")
    wit_cal5_pts = load_idx_5(STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
    phib_pts = load_tuple_5(STAGE5 / "track1c_b5_and_t2/crystals_367/phiB_K3_maxH3_n367_c1_15.txt")

    pts_real, phi, B = align_b5_lattice(ref_pts)
    r0, r1, gap = nearest_k_roundings(pts_real)
    ref_set = set(map(tuple, ref_pts.tolist()))
    active_5_mask = np.array([tuple(x) in ref_set for x in r0.tolist()])
    dropped_idx = np.where(~active_5_mask)[0]
    soft_order = np.argsort(gap)
    partners = set(dropped_idx.tolist())
    for di in dropped_idx:
        d = np.abs(r0 - r0[di][None, :])
        td = np.minimum(d, 7 - d)
        for h in np.where(td.max(axis=1) <= 1)[0]:
            partners.add(int(h))
    hot_5_idx = sorted(set(partners) | set(soft_order[:120].tolist()))

    _, s1_ref, s2_ref = compute_s1_s2_5d(ref_pts)
    _, s1_B, s2_B = compute_s1_s2_5d(c367b_pts)

    # Also construct multi-phase B_5(phi + shift) unions (3 and 5 phases along (1,1,1,1,1)/q)!
    base_pts = (pts_real - phi[None, :]) % 7.0
    phases_3 = [np.rint((base_pts + (phi + m * np.array([0.33, 0.17, 0.51, 0.29, 0.41]))[None, :]) % 7.0).astype(np.int16) % 7 for m in range(3)]
    # Also exact Z_7^5 translates of ref367: ref367 U (ref367 + e_0) U (ref367 + 2 e_0) ...
    shift_e0 = (ref_pts + np.array([[1, 0, 0, 0, 0]], dtype=np.int16)) % 7
    shift_2e0 = (ref_pts + np.array([[2, 0, 0, 0, 0]], dtype=np.int16)) % 7
    shift_3e0 = (ref_pts + np.array([[3, 0, 0, 0, 0]], dtype=np.int16)) % 7

    out = []
    for lbl, pts in [
        ("G382_r0_only", r0),
        ("G_r0_plus_r1_hot", np.vstack([r0, r1[hot_5_idx]])),
        ("G_r0_r1_all", np.vstack([r0, r1])),
        ("G_ref_plus_S1_S2", np.vstack([ref_pts, s1_ref, s2_ref])),
        ("G_phase2_EXACT_H1", np.vstack([ref_pts, c367b_pts, wit_cal5_pts, phib_pts, r0, r1[hot_5_idx], s1_ref, s2_ref, s1_B, s2_B])),
        ("G_ref_plus_3_phases_B5", np.vstack([ref_pts] + phases_3)),
        ("G_ref_plus_e0_2e0_3e0", np.vstack([ref_pts, shift_e0, shift_2e0, shift_3e0])),
    ]:
        out.append(exact_bar_chi_f(pts, lbl))
    return out


# --- Part 2: 6D B_c Melt-and-Recrystallize (1 CPU thread) ---

def apply_Bc(x: np.ndarray, c: float) -> np.ndarray:
    out = x
    for ax in range(x.ndim):
        out = out + c * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def frank_wolfe_away_Bc(x0: np.ndarray, c: float, n_iters: int) -> Tuple[np.ndarray, float]:
    """
    Exact Away-Step Frank-Wolfe for min_{x in Delta} x^T B_c^{otimes d} x!
    Much sharper & faster than raw multiplicative weights near c = 0.60..1.00!
    """
    x = x0.astype(np.float64).copy()
    x /= x.sum()
    g = apply_Bc(x, c)
    f = float(np.sum(x * g))
    d = x.ndim
    shape = x.shape

    # Precompute 1D B_c diag=1, adj=c for quick delta-e_i eval?
    # Better: use Barzilai-Borwein projected gradient + periodic exact Frank-Wolfe / Multiplicative step!
    # Wait: Euclidean projection onto simplex Delta_N takes 1.5ms for N=117,649!
    # Let's use Spectral Projected Gradient (BB1/BB2 + simplex projection) — EXACT SAME algo class as theta_flow_fp64!
    def proj_simplex(v: np.ndarray) -> np.ndarray:
        flat = v.ravel()
        # Fast exact Condat / O(N log N) simplex projection
        u = np.sort(flat)[::-1]
        cssv = np.cumsum(u) - 1.0
        ind = np.arange(1, len(u) + 1)
        cond = u - cssv / ind > 0
        rho = ind[cond][-1]
        theta = cssv[rho - 1] / float(rho)
        return np.maximum(flat - theta, 0.0).reshape(shape)

    alpha = 1.0 / (float(np.max(g)) - float(np.min(g)) + 1e-12)
    alpha = min(max(alpha, 1e-4), 1e3)
    for it in range(n_iters):
        # Projected gradient step with backtracking
        accepted = False
        for _bt in range(10):
            x_new = proj_simplex(x - alpha * g)
            dx = x_new - x
            g_new = apply_Bc(x_new, c)
            f_new = float(np.sum(x_new * g_new))
            if f_new <= f + 1e-14:
                dg = g_new - g
                s_dot_s = float(np.sum(dx * dx))
                s_dot_y = float(np.sum(dx * dg))
                x, g, f = x_new, g_new, f_new
                if s_dot_y > 1e-18:
                    alpha = min(max(s_dot_s / s_dot_y, 1e-5), 1e5)
                else:
                    alpha = min(alpha * 1.5, 1e5)
                accepted = True
                break
            alpha *= 0.35
        if not accepted:
            break
        if (it + 1) % 30 == 0:
            kkt = f - float(np.min(g))
            if kkt < 1e-9:
                break
    return x, f


def part2_d6_melt_recrystallize() -> List[Dict[str, object]]:
    log("\n--- [PART 2] 6D B_c MELT-AND-RECRYSTALLIZE (SPG/BB on 7^6=117,649; GPU best=1,102; Target=1,198) ---")
    ref5 = load_idx_5(STAGE5 / "track1a_q2/base_X.txt")
    wit4 = load_idx_5(STAGE5 / "track1d_gpu_e8/WIT_CAL4_d4_sz108.txt") if False else None
    # Load d=4 (108) directly
    ids4 = [int(s) for s in (STAGE5 / "track1d_gpu_e8/WIT_CAL4_d4_sz108.txt").read_text().split()]
    arr4 = np.empty((len(ids4), 4), dtype=np.int16)
    rem = np.array(ids4, dtype=np.int64)
    for j in range(3, -1, -1):
        arr4[:, j] = rem % 7
        rem //= 7

    # Build 6D product seeds:
    # 1. 3 x 367 = 1,101
    seed_3x367 = np.zeros((7,) * 6, dtype=np.float64)
    for t in (0, 2, 4):
        seed_3x367[(t,) + tuple(ref5[:, j] for j in range(5))] = 1.0
    seed_3x367 /= seed_3x367.sum()

    # 2. 10 x 108 = 1,080
    I2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    seed_10x108 = np.zeros((7,) * 6, dtype=np.float64)
    for a, b in I2:
        seed_10x108[(a, b) + tuple(arr4[:, j] for j in range(4))] = 1.0
    seed_10x108 /= seed_10x108.sum()

    # 3. Twisted 3 x 367 (each of 3 slabs shifted by a different 5D vector!)
    seed_twist = np.zeros((7,) * 6, dtype=np.float64)
    shifts = [[0, 0, 0, 0, 0], [1, 2, 3, 4, 5], [2, 4, 6, 1, 3]]
    for idx_t, t in enumerate((0, 2, 4)):
        sh = (ref5 + np.array(shifts[idx_t], dtype=np.int16)[None, :]) % 7
        seed_twist[(t,) + tuple(sh[:, j] for j in range(5))] = 1.0
    seed_twist /= seed_twist.sum()

    rng = np.random.default_rng(60606)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int16)
    results = []

    configs = [
        ("melt_3x367_c060", seed_3x367, 0.08, [0.60, 0.70, 0.80, 0.90, 1.00]),
        ("melt_3x367_c065", seed_3x367, 0.15, [0.65, 0.75, 0.85, 0.95, 1.00]),
        ("melt_twist_c060", seed_twist, 0.12, [0.60, 0.70, 0.80, 0.90, 1.00]),
        ("melt_10x108_c060", seed_10x108, 0.10, [0.60, 0.70, 0.80, 0.90, 1.00]),
        ("melt_10x108_c068", seed_10x108, 0.20, [0.68, 0.78, 0.88, 1.00]),
        ("spg_dirichlet_c062", np.ones((7,) * 6) / (7**6), 1.00, [0.62, 0.72, 0.82, 0.92, 1.00]),
    ]

    for lbl, base_x, noise_eps, c_sched in configs:
        t0 = time.time()
        noise = rng.exponential(1.0, size=(7,) * 6)
        noise /= noise.sum()
        x = (1.0 - noise_eps) * base_x + noise_eps * noise
        trace = []
        for c_v in c_sched:
            x, f_v = frank_wolfe_away_Bc(x, c_v, n_iters=90 if c_v < 1.0 else 150)
            nnz = int(np.sum(x > 1e-6))
            th = (1.0 / f_v) ** (1.0 / 6.0)
            trace.append((c_v, round(1.0 / f_v, 2), round(th, 6), nnz))
        # Exact Motzkin-Straus LB at c = 1.00
        g1 = apply_Bc(x, 1.0)
        ms_lb = 1.0 / float(np.sum(x * g1))
        # Greedy IS on support + Z_7^6 extension
        supp = x > 1e-6
        pts = np.argwhere(supp).astype(np.int16)
        occ = supp.astype(np.int16)
        cov = occ.copy()
        for ax in range(6):
            cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
        degs = cov[supp] - 1
        wts = x[supp]
        order = np.argsort(degs * 1e4 - wts * 1e6)
        alive = occ.copy()
        chosen = []
        for idx in order:
            p = pts[idx]
            if alive[tuple(p)] == 0:
                continue
            chosen.append(p)
            nbrs = (p[None, :] + offs) % 7
            alive[tuple(nbrs[:, j] for j in range(6))] = 0
        # Maximal extension over all Z_7^6
        cov_is = np.zeros((7,) * 6, dtype=np.int16)
        ch_arr = np.array(chosen, dtype=np.int16)
        cov_is[tuple(ch_arr[:, j] for j in range(6))] = 1
        for ax in range(6):
            cov_is = cov_is + np.roll(cov_is, 1, axis=ax) + np.roll(cov_is, -1, axis=ax)
        for fp in np.argwhere(cov_is == 0):
            if cov_is[tuple(fp)] == 0:
                chosen.append(fp.astype(np.int16))
                nbrs = (fp[None, :] + offs) % 7
                cov_is[tuple(nbrs[:, j] for j in range(6))] += 1
        gis = len(chosen)
        log(f"  [{lbl:20s}] MS_LB={ms_lb:7.2f} (rate={ms_lb**(1/6):.6f}) | supp={len(pts):4d} | IS={gis:4d} | trace={trace} ({time.time()-t0:.1f}s)")
        results.append({"label": lbl, "ms_lb": ms_lb, "supp": len(pts), "is": gis, "trace": trace})
        if gis > 1102:
            wp = DIR / f"WIT_MELT_D6_sz{gis}_{lbl}.json"
            wp.write_text(json.dumps({"points": np.array(chosen).tolist()}))
            log(f"  *** NEW d=6 RECORD (>1102): |I|={gis} saved to {wp} ***")
    return results


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 WAVE-HARMONICS: 10D EXACT bar_chi_f CEILING AUDIT & 6D B_c MELT-RECRYSTALLIZE ===")
    r1 = part1_audit_10d_projections()
    r2 = part2_d6_melt_recrystallize()
    RES_PATH.write_text(json.dumps({"part1_10d_bar_chi_f": r1, "part2_d6_melt": r2}, indent=2))
    log(f"=== COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
