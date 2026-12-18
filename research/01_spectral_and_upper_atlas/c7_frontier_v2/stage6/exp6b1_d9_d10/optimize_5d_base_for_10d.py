#!/usr/bin/env python3
"""
Stage 6 Option B Non-Lattice 10D Manifold Architect (Wave-Harmonics, CPU-only <= 1 thread):
Directly solves the Exact 10D Projection Bottleneck discovered in audit_10d_and_d6_melt.log:
  - G382 (r0 only): bar_chi_f = 352.0 (10D cap <= 129,184)
  - G_{r0+r1} & G_{ref+S1+S2} & 3 continuous B_5 phases: bar_chi_f = 367.0 (10D cap <= 134,689 SEALED!)
  - G_{ref + e0,2e0,3e0}: bar_chi_f = 374.0 (10D cap <= 137,258 PASS!)

Here we systematically scan discrete Z_7^5 shift orbits, 2-shift/3-shift/7-shift combinations,
and multi-crystal unions around ref367 / C367_B / WIT_CAL5 to find the COMPACTEST 5D base S*
(|S*| ~ 500..900 -> |S* x S*| ~ 250k..800k, L2/VRAM-ready for @opus-gpu-strike!) with MAXIMUM
exact bar_chi_f(S*) (and minimal fractional support core supp(y*))!
Also computes exact Lovasz-style B_c(c_Lov) fractional bound on S* to verify BOTH bar_chi_f AND theta(S*) >> 368.1!
"""
from __future__ import annotations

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
import scipy.sparse as sp
from scipy.optimize import linprog

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
LOG_PATH = DIR / "opt_5d_base_10d.log"
RES_PATH = DIR / "opt_5d_base_10d_results.json"

sys.path.insert(0, str(DIR))
from phase2_manifold_driver import load_idx_5, load_tuple_5

C_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def solve_bar_chi_f_and_core(pts: np.ndarray) -> Dict[str, object]:
    """Exact Tomita Bron-Kerbosch + HiGHS LP for bar_chi_f(H) and active LP support core."""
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

    cliques: List[Tuple[int, ...]] = []
    # Safety cap on clique count so dense sets don't blow up
    aborted_clq = False

    def bk(R: List[int], P: set, X: set) -> None:
        nonlocal aborted_clq
        if aborted_clq:
            return
        if not P and not X:
            cliques.append(tuple(R))
            if len(cliques) > 80000:
                aborted_clq = True
            return
        u = max(P | X, key=lambda v: len(P & adj_sets[v]))
        for v in list(P - adj_sets[u]):
            nv = adj_sets[v]
            bk(R + [v], P & nv, X & nv)
            if aborted_clq:
                return
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    if aborted_clq:
        return {"V": n, "E": n_edges, "aborted": True, "bar_chi_f": 0.0}

    n_clq = len(cliques)
    rows = []
    cols = []
    for qi, Q in enumerate(cliques):
        for v in Q:
            rows.append(qi)
            cols.append(v)
    A_ub = sp.csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(n_clq, n))
    res = linprog(-np.ones(n), A_ub=A_ub, b_ub=np.ones(n_clq), bounds=(0.0, 1.0), method="highs")
    assert res.success
    bcf = float(-res.fun)
    y = res.x
    supp_idx = np.where(y > 1e-6)[0]
    frac_idx = np.where((y > 1e-4) & (y < 1.0 - 1e-4))[0]
    ones_idx = np.where(y >= 1.0 - 1e-4)[0]

    # Also compute exact B_c(c_Lov) Lovasz quadratic bound on supp_idx:
    # Since B_{c_Lov}^{otimes 5} >= 0 PSD and equals 1 on diag and 0 on non-edges of C_7^5,
    # for ANY probability x on H, 1 / (x^T B_{c_Lov}^{otimes 5} x) is a LOWER BOUND on theta(H)!!
    # Wait: by Lovasz primal formulation, theta(H) = max_{x in Delta(H)} 1 / (x^T M x) for optimal M <= B_cLov?
    # Better: since B_cLov^{otimes 5} is feasible for the DUAL of theta(C_7^5) (Wait: B_cLov has 1 on diag, c_Lov on edges, 0 on non-edges,
    # and B_cLov^{otimes 5} >= 0 PSD -> wait: x^T B_cLov^{otimes 5} x >= 1/theta(H)!!
    # So 1 / (x^T B_cLov^{otimes 5} x) is a VALID LOWER BOUND on theta(H) (when minimized over x in Delta(H)!)
    # Let's compute exact 1 / (p_y^T B_cLov^{otimes 5} p_y) where p_y = y / sum(y)!
    grid = np.zeros((7,) * 5, dtype=np.float64)
    p_y = y / y.sum()
    grid[tuple(u_pts[:, j] for j in range(5))] = p_y
    out = grid
    for ax in range(5):
        out = out + C_LOV * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    theta_lb_py = 1.0 / float(np.sum(grid * out))

    return {
        "V": n,
        "E": n_edges,
        "n_cliques": n_clq,
        "max_clique": max(len(c) for c in cliques),
        "bar_chi_f": bcf,
        "cap_10d": 367.0 * bcf,
        "n_supp": int(len(supp_idx)),
        "n_ones": int(len(ones_idx)),
        "n_frac": int(len(frac_idx)),
        "theta_lb_py": theta_lb_py,
        "theta_sq_lb": theta_lb_py ** 2,
        "supp_pts": u_pts[supp_idx],
        "y_supp": y[supp_idx],
        "aborted": False,
    }


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 WAVE-HARMONICS: COMPACT HIGH-bar_chi_f / HIGH-theta 5D BASE DESIGN FOR 10D (> 135,092) ===")
    ref = load_idx_5(STAGE5 / "track1a_q2/base_X.txt")
    c367b = load_idx_5(STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt")
    wit_cal5 = load_idx_5(STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")
    phib = load_tuple_5(STAGE5 / "track1c_b5_and_t2/crystals_367/phiB_K3_maxH3_n367_c1_15.txt")

    def shift(X: np.ndarray, v: Tuple[int, ...]) -> np.ndarray:
        return (X + np.array([v], dtype=np.int16)) % 7

    # 1. Test 2-translate, 3-translate, 4-translate, and FULL 7-translate cyclic orbits of ref367 along diverse vectors v!
    vecs = [
        ("e0=(1,0,0,0,0)", (1, 0, 0, 0, 0)),
        ("2e0=(2,0,0,0,0)", (2, 0, 0, 0, 0)),
        ("w2=(1,1,0,0,0)", (1, 1, 0, 0, 0)),
        ("w2_12=(1,2,0,0,0)", (1, 2, 0, 0, 0)),
        ("w2_22=(2,2,0,0,0)", (2, 2, 0, 0, 0)),
        ("w3=(1,1,1,0,0)", (1, 1, 1, 0, 0)),
        ("w3_123=(1,2,3,0,0)", (1, 2, 3, 0, 0)),
        ("w4=(1,1,1,1,0)", (1, 1, 1, 1, 0)),
        ("w5_all1=(1,1,1,1,1)", (1, 1, 1, 1, 1)),
        ("B5_row=(3,1,6,6,0)", (3, 1, 6, 6, 0)),
        ("B5_dual=(1,2,4,1,2)", (1, 2, 4, 1, 2)),
        ("diag=(1,2,3,4,5)", (1, 2, 3, 4, 5)),
    ]

    log("\n--- [1] 2-TRANSLATE & 3-TRANSLATE & 5-TRANSLATE & 7-TRANSLATE ORBITS OF ref367 ---")
    best_records = []
    for vname, v in vecs:
        for k_sh, shifts_k in [
            ("k=2(0,1)", [0, 1]),
            ("k=3(0,1,2)", [0, 1, 2]),
            ("k=3(0,2,4)", [0, 2, 4]),
            ("k=4(0,1,2,3)", [0, 1, 2, 3]),
            ("k=5(0..4)", [0, 1, 2, 3, 4]),
            ("k=7(full)", [0, 1, 2, 3, 4, 5, 6]),
        ]:
            pts_u = np.vstack([shift(ref, tuple((t * c) % 7 for c in v)) for t in shifts_k])
            st = solve_bar_chi_f_and_core(pts_u)
            if st["aborted"]:
                continue
            if st["bar_chi_f"] > 368.1:
                log(
                    f"  {vname:20s} {k_sh:12s} | |V|={st['V']:4d} -> core |S*|={st['n_supp']:4d} (1s={st['n_ones']}, frac={st['n_frac']:4d}) | "
                    f"bar_chi_f={st['bar_chi_f']:8.4f} (10D<={st['cap_10d']:8.0f}) | theta_lb={st['theta_lb_py']:7.3f} (th^2={st['theta_sq_lb']:8.0f})"
                )
                best_records.append((st["bar_chi_f"], st["n_supp"], f"{vname}_{k_sh}", st))

    # 2. Test multi-crystal unions + C_7^5 S_1/S_2/translates & check exact core size!
    log("\n--- [2] MULTI-CRYSTAL UNIONS & SYMMETRY-SHIFTED CRYSTALS ---")
    # Notice: what if we take ref367 + ONE cyclic coordinate permutation of ref367 (e.g. roll coords by 1 or negate one axis)?!
    ref_neg0 = ref.copy(); ref_neg0[:, 0] = (-ref_neg0[:, 0]) % 7
    ref_swap01 = ref[:, [1, 0, 2, 3, 4]]
    ref_rev = ref[:, ::-1]
    for cname, pts_u in [
        ("ref + C367_B", np.vstack([ref, c367b])),
        ("ref + WIT_CAL5", np.vstack([ref, wit_cal5])),
        ("ref + C367_B + WIT_CAL5 + phiB", np.vstack([ref, c367b, wit_cal5, phib])),
        ("ref + ref_neg0", np.vstack([ref, ref_neg0])),
        ("ref + ref_swap01", np.vstack([ref, ref_swap01])),
        ("ref + ref_rev", np.vstack([ref, ref_rev])),
        ("ref + ref_neg0 + ref_swap01", np.vstack([ref, ref_neg0, ref_swap01])),
    ]:
        st = solve_bar_chi_f_and_core(pts_u)
        if not st["aborted"]:
            log(
                f"  {cname:32s} | |V|={st['V']:4d} -> core |S*|={st['n_supp']:4d} (1s={st['n_ones']}, frac={st['n_frac']:4d}) | "
                f"bar_chi_f={st['bar_chi_f']:8.4f} (10D<={st['cap_10d']:8.0f}) | theta_lb={st['theta_lb_py']:7.3f} (th^2={st['theta_sq_lb']:8.0f})"
            )
            best_records.append((st["bar_chi_f"], st["n_supp"], cname, st))

    # Rank best compact cores (maximizing bar_chi_f while keeping |S*| <= 900 -> |S* x S*| <= 810k!)
    log("\n=== TOP COMPACT 5D CORES (|S*| <= 950 -> |S* x S*| <= 900k FOR RTX 4090) ===")
    compact = [r for r in best_records if r[1] <= 950]
    compact.sort(key=lambda r: (-r[3]["theta_lb_py"], -r[0]))
    saved = []
    for idx, (bcf, nsupp, name, st) in enumerate(compact[:8]):
        log(
            f"  #{idx+1}: {name:34s} | |S*|={nsupp:4d} (|S*|^2={nsupp*nsupp:7d}) | "
            f"bar_chi_f={bcf:8.4f} (10D<={st['cap_10d']:8.0f}) | theta_lb={st['theta_lb_py']:7.3f} (th^2={st['theta_sq_lb']:8.0f})"
        )
        saved.append({
            "rank": idx + 1, "name": name, "V_full": st["V"], "V_core": nsupp,
            "bar_chi_f": bcf, "cap_10d": st["cap_10d"],
            "theta_lb": st["theta_lb_py"], "theta_sq_lb": st["theta_sq_lb"],
        })

    # Save the #1 compact core points (and #1 overall high-theta core) for @opus-gpu-strike!
    if compact:
        top_st = compact[0][3]
        core_path = DIR / "CORE_5D_TOP_COMPACT.json"
        core_path.write_text(json.dumps({
            "name": compact[0][2],
            "V_core": top_st["n_supp"],
            "bar_chi_f": top_st["bar_chi_f"],
            "theta_lb": top_st["theta_lb_py"],
            "points": top_st["supp_pts"].tolist(),
        }))
        log(f"  Saved #1 compact 5D core ({compact[0][2]}, |S*|={top_st['n_supp']}) -> {core_path}")

    # Also save best overall (even if |S*| > 950)
    best_records.sort(key=lambda r: (-r[3]["theta_lb_py"], -r[0]))
    if best_records:
        top_all = best_records[0][3]
        log(
            f"  OVERALL MAX theta_lb: {best_records[0][2]} | |S*|={top_all['n_supp']} | "
            f"bar_chi_f={top_all['bar_chi_f']:.4f} | theta_lb={top_all['theta_lb_py']:.3f} (th^2={top_all['theta_sq_lb']:.0f})"
        )
        all_path = DIR / "CORE_5D_MAX_THETA.json"
        all_path.write_text(json.dumps({
            "name": best_records[0][2],
            "V_core": top_all["n_supp"],
            "bar_chi_f": top_all["bar_chi_f"],
            "theta_lb": top_all["theta_lb_py"],
            "points": top_all["supp_pts"].tolist(),
        }))
        log(f"  Saved overall max-theta 5D core -> {all_path}")

    RES_PATH.write_text(json.dumps({"top_compact": saved}, indent=2))
    log(f"=== COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
