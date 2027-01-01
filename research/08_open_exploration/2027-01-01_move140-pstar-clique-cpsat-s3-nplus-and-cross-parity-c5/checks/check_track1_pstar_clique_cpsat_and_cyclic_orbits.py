#!/usr/bin/env python3
r"""Move 140 Track 1 — Maximal-Clique HiGHS MILP & Z_k-Cyclic Orbit Packing on
Weighted Pentagons P*, P_R, P_tiny, P_pair (k = 1..7).

Note on solver: local macOS environment has `highspy` (HiGHS) and `scipy.optimize.milp`
(no `ortools`). Runs strictly single-threaded (`threads = 1`, `random_seed = 14001`)
using maximal 2^k-clique constraints and exact warm starts via `highspy.setSolution`.
All returned independent sets are verified by exact pairwise circular-L_inf >= 2
conflict checking and exact arbitrary-precision Python `int` weight summation.

Pentagons:
  - P_star: [359, 19, 8, 8, 348], spacers=(1, 2, 3), vartheta_w = 367.58855774
  - P_R:    [327, 316, 8, 8, 19], spacers=(2, 3, 4), 32 + vartheta_w = 367.5903616
  - P_tiny: [2, 2, 2, 2, 3],      spacers=(0, 1, 2, 3)
  - P_pair: [10, 1, 1, 1, 10],    spacers=(1, 2, 3)
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from collections import Counter
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

OCEAN_5 = 3.258858884021 ** 5  # ~ 367.55966

PENTAGONS: dict[str, dict[str, object]] = {
    "P_star": {"w": [359, 19, 8, 8, 348], "spacers": (1, 2, 3), "offset": 0},
    "P_R": {"w": [327, 316, 8, 8, 19], "spacers": (2, 3, 4), "offset": 32},
    "P_tiny": {"w": [2, 2, 2, 2, 3], "spacers": (0, 1, 2, 3), "offset": 0},
    "P_pair": {"w": [10, 1, 1, 1, 10], "spacers": (1, 2, 3), "offset": 0},
}


def compute_theta_w(w: list[int]) -> tuple[float, list[float]]:
    n = 5
    wn = np.array(w, dtype=np.float64)
    s = np.sqrt(np.outer(wn, wn))
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if min(abs(i - j), 5 - abs(i - j)) == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status == cp.OPTIMAL
    val = float(prob.value)
    p_opt = [float(X.value[i, i]) for i in range(n)]
    assert abs(sum(p_opt) - 1.0) < 1e-8
    return val, p_opt


def exact_weight_int(pt: tuple[int, ...], w: list[int]) -> int:
    res = 1
    for c in pt:
        res *= w[c]
    return res


def verify_c5_pts(pts: list[tuple[int, ...]], k: int, w: list[int]) -> int:
    assert len(set(pts)) == len(pts), "duplicate points!"
    if not pts:
        return 0
    arr = np.array(pts, dtype=np.int16)
    assert arr.shape[1] == k
    for i in range(len(pts) - 1):
        d = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(d, 5 - d)
        assert bool(np.all(np.max(cd, axis=1) >= 2)), f"conflict at row {i}"
    return sum(exact_weight_int(p, w) for p in pts)


def emp_stats(pts: list[tuple[int, ...]], k: int, w: list[int], spacers: tuple[int, ...]) -> dict[str, object]:
    ws = [exact_weight_int(p, w) for p in pts]
    tot_w = sum(ws)
    dist = []
    for c in range(5):
        num = sum(wi * sum(1 for x in p if x == c) for wi, p in zip(ws, pts))
        dist.append(float(num) / float(k * tot_w))
    sp_set = set(spacers)
    sp_hist = Counter(sum(1 for x in p if x in sp_set) for p in pts)
    return {
        "p_emp": dist,
        "spacer_hist": {str(r): int(sp_hist[r]) for r in sorted(sp_hist)},
    }


def solve_highs_clique_milp(
    wt_ints: list[int],
    cliques: list[tuple[int, ...]],
    time_limit: float,
    hint: list[int] | None = None,
) -> tuple[list[int], str, float, float]:
    """Single-threaded HiGHS binary MILP with maximal clique constraints and optional warm start."""
    nv = len(wt_ints)
    max_w = float(max(wt_ints))
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("random_seed", 14001)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 1e-12)
    h.setOptionValue("mip_abs_gap", 1e-12)

    inf = highspy.kHighsInf
    costs = np.array([-float(wi) / max_w for wi in wt_ints], dtype=np.float64)
    lower = np.zeros(nv, dtype=np.float64)
    upper = np.ones(nv, dtype=np.float64)
    h.addCols(nv, costs, lower, upper, 0, np.zeros(1, dtype=np.int32), np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.float64))
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.full(nv, highspy.HighsVarType.kInteger, dtype=highspy.HighsVarType))

    if cliques:
        nc = len(cliques)
        starts = np.zeros(nc, dtype=np.int32)
        inds_list: list[int] = []
        pos = 0
        for ri, clq in enumerate(cliques):
            starts[ri] = pos
            inds_list.extend(clq)
            pos += len(clq)
        inds = np.array(inds_list, dtype=np.int32)
        vals = np.ones(pos, dtype=np.float64)
        h.addRows(nc, np.full(nc, -inf, dtype=np.float64), np.ones(nc, dtype=np.float64), pos, starts, inds, vals)

    if hint is not None:
        sol = highspy.HighsSolution()
        sol.col_value = [float(x) for x in hint]
        h.setSolution(sol)

    t0 = time.perf_counter()
    h.run()
    dt = time.perf_counter() - t0
    st = str(h.getModelStatus()).split(".")[-1]
    sol_out = h.getSolution()
    info = h.getInfo()
    bound_scaled = float(-info.mip_dual_bound * max_w)
    if sol_out.value_valid:
        chosen = [i for i, v in enumerate(sol_out.col_value) if v > 0.5]
        return chosen, st, bound_scaled, dt
    if hint is not None:
        return [i for i, v in enumerate(hint) if v == 1], st + "_HINT", bound_scaled, dt
    return [], st, bound_scaled, dt


def build_full_or_sparse_cliques(
    k: int,
    active_pts: list[tuple[int, ...]] | None,
) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Build active vertex list and deduplicated maximal 2^k-cliques intersecting >= 2 active vertices."""
    p5 = [5 ** (k - 1 - i) for i in range(k)]
    if active_pts is None:
        pts = list(itertools.product(range(5), repeat=k))
        vmap = list(range(5 ** k))
    else:
        pts = active_pts
        vmap = [-1] * (5 ** k)
        for idx, pt in enumerate(pts):
            code = sum(c * p for c, p in zip(pt, p5))
            vmap[code] = idx

    offs = list(itertools.product((0, 1), repeat=k))
    clq_set: set[tuple[int, ...]] = set()
    if active_pts is None or len(pts) * (2 ** k) > (5 ** k):
        for anc in itertools.product(range(5), repeat=k):
            vs = []
            for o in offs:
                code = sum(((a + b) % 5) * p for a, b, p in zip(anc, o, p5))
                vi = vmap[code]
                if vi >= 0:
                    vs.append(vi)
            if len(vs) >= 2:
                clq_set.add(tuple(sorted(vs)))
    else:
        seen_anc: set[tuple[int, ...]] = set()
        for pt in pts:
            for o in offs:
                anc = tuple((a - b) % 5 for a, b in zip(pt, o))
                if anc in seen_anc:
                    continue
                seen_anc.add(anc)
                vs = []
                for o2 in offs:
                    code = sum(((a + b) % 5) * p for a, b, p in zip(anc, o2, p5))
                    vi = vmap[code]
                    if vi >= 0:
                        vs.append(vi)
                if len(vs) >= 2:
                    clq_set.add(tuple(sorted(vs)))
    return pts, sorted(clq_set)


def enumerate_sparse_pts(k: int, spacers: tuple[int, ...], max_sp: int) -> list[tuple[int, ...]]:
    sp_set = set(spacers)
    bg = tuple(c for c in range(5) if c not in sp_set)
    pts: list[tuple[int, ...]] = []
    for r in range(min(max_sp, k) + 1):
        for pos in itertools.combinations(range(k), r):
            pos_set = set(pos)
            rem = [i for i in range(k) if i not in pos_set]
            for sp_vals in itertools.product(spacers, repeat=r):
                for bg_vals in itertools.product(bg, repeat=k - r):
                    arr = [0] * k
                    for p, v in zip(pos, sp_vals):
                        arr[p] = v
                    for p, v in zip(rem, bg_vals):
                        arr[p] = v
                    pts.append(tuple(arr))
    return pts


def run_full_milp(
    name: str,
    cfg: dict[str, object],
    k: int,
    max_sp: int | None,
    time_limit: float,
    theta_w: float,
    warm_pts: list[tuple[int, ...]] | None = None,
) -> tuple[dict[str, object], list[tuple[int, ...]]]:
    w = cfg["w"]
    spacers = cfg["spacers"]
    off = int(cfg["offset"])
    active = None if max_sp is None else enumerate_sparse_pts(k, spacers, max_sp)
    pts, clqs = build_full_or_sparse_cliques(k, active)
    wt_ints = [exact_weight_int(p, w) for p in pts]
    hint = None
    if warm_pts is not None:
        ws = set(warm_pts)
        hint = [1 if p in ws else 0 for p in pts]
        assert sum(hint) == len(warm_pts), "warm start not contained in active set"
    chosen, st, bnd, dt = solve_highs_clique_milp(wt_ints, clqs, time_limit=time_limit, hint=hint)
    picked = [pts[i] for i in chosen]
    aw = verify_c5_pts(picked, k, w)
    rate = aw ** (1.0 / k)
    eff_rate = off + rate
    rec = {
        "pentagon": name,
        "mode": "full" if max_sp is None else f"sp<={max_sp}",
        "k": k,
        "n_vars": len(pts),
        "n_cliques": len(clqs),
        "status": st,
        "solve_s": round(dt, 3),
        "alpha_w": aw,
        "mip_bound": bnd,
        "rate": rate,
        "eff_rate": eff_rate,
        "c7_root": eff_rate ** 0.2,
        "share_of_theta": rate / theta_w,
        "gap_closure": (rate - max(w[i] + w[(i + 2) % 5] for i in range(5))) / (theta_w - max(w[i] + w[(i + 2) % 5] for i in range(5))),
        "n_pts": len(picked),
        "warm_started": warm_pts is not None,
    }
    rec.update(emp_stats(picked, k, w, spacers))
    if k == 4 and name in ("P_star", "P_R"):
        top = sorted([(exact_weight_int(p, w), p) for p in picked], reverse=True)[:12]
        rec["top_words"] = [{"w": int(tw), "pt": list(tp)} for tw, tp in top]
    return rec, picked


def canon_cyclic(pt: tuple[int, ...]) -> tuple[int, ...]:
    k = len(pt)
    return min(pt[s:] + pt[:s] for s in range(k))


def run_cyclic_orbit_milp(
    name: str,
    cfg: dict[str, object],
    k: int,
    max_sp: int | None,
    time_limit: float,
    theta_w: float,
) -> dict[str, object]:
    w = cfg["w"]
    spacers = cfg["spacers"]
    off = int(cfg["offset"])
    t_build = time.perf_counter()
    pts = list(itertools.product(range(5), repeat=k)) if max_sp is None else enumerate_sparse_pts(k, spacers, max_sp)

    # Group into cyclic-shift orbits
    orb_dict: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for p in pts:
        cp_id = canon_cyclic(p)
        if cp_id not in orb_dict:
            orb_dict[cp_id] = []
        orb_dict[cp_id].append(p)

    # Filter out orbits with internal conflicts
    orbits: list[list[tuple[int, ...]]] = []
    pt_to_oid: dict[tuple[int, ...], int] = {}
    for cp_id in sorted(orb_dict):
        members = orb_dict[cp_id]
        ok = True
        if len(members) > 1:
            m0 = members[0]
            for m1 in members[1:]:
                if max(min(abs(a - b), 5 - abs(a - b)) for a, b in zip(m0, m1)) <= 1:
                    ok = False
                    break
        if ok:
            oid = len(orbits)
            orbits.append(members)
            for p in members:
                pt_to_oid[p] = oid

    wt_ints = [sum(exact_weight_int(p, w) for p in orb) for orb in orbits]

    # Build deduplicated maximal 2^k-cliques over orbit IDs
    offs = list(itertools.product((0, 1), repeat=k))
    clq_set: set[tuple[int, ...]] = set()
    if k <= 5 and max_sp is None:
        seen_anc: set[tuple[int, ...]] = set()
        for anc in itertools.product(range(5), repeat=k):
            ca = canon_cyclic(anc)
            if ca in seen_anc:
                continue
            seen_anc.add(ca)
            oids = set()
            for o in offs:
                q = tuple((a + b) % 5 for a, b in zip(ca, o))
                oid = pt_to_oid.get(q)
                if oid is not None:
                    oids.add(oid)
            if len(oids) >= 2:
                clq_set.add(tuple(sorted(oids)))
    else:
        seen_anc = set()
        for orb in orbits:
            rep = orb[0]
            for o in offs:
                anc = tuple((a - b) % 5 for a, b in zip(rep, o))
                ca = canon_cyclic(anc)
                if ca in seen_anc:
                    continue
                seen_anc.add(ca)
                oids = set()
                for o2 in offs:
                    q = tuple((a + b) % 5 for a, b in zip(ca, o2))
                    oid = pt_to_oid.get(q)
                    if oid is not None:
                        oids.add(oid)
                if len(oids) >= 2:
                    clq_set.add(tuple(sorted(oids)))

    clqs = sorted(clq_set)
    build_s = time.perf_counter() - t_build
    chosen, st, bnd, dt = solve_highs_clique_milp(wt_ints, clqs, time_limit=time_limit)
    picked = [p for oid in chosen for p in orbits[oid]]
    # Full expanded conflict verification (fast vectorized check even for |picked| ~ 500)
    aw = verify_c5_pts(picked, k, w)
    rate = aw ** (1.0 / k)
    eff_rate = off + rate
    a1 = max(w[i] + w[(i + 2) % 5] for i in range(5))
    rec = {
        "pentagon": name,
        "mode": "cyclic_full" if max_sp is None else f"cyclic_sp<={max_sp}",
        "k": k,
        "n_orbits": len(orbits),
        "n_cliques": len(clqs),
        "build_s": round(build_s, 3),
        "status": st,
        "solve_s": round(dt, 3),
        "alpha_w": aw,
        "mip_bound": bnd,
        "rate": rate,
        "eff_rate": eff_rate,
        "c7_root": eff_rate ** 0.2,
        "share_of_theta": rate / theta_w,
        "gap_closure": (rate - a1) / (theta_w - a1),
        "n_pts": len(picked),
        "n_orbits_picked": len(chosen),
    }
    rec.update(emp_stats(picked, k, w, spacers))
    return rec


def unweighted_c5_4_weighted_eval() -> dict[str, dict[str, object]]:
    """Evaluate linear S_2 x S_2 and keyed-flat nonlinear C_5^4 (25-IS) over all 5^4 shifts x 10 D_5 automorphisms."""
    i1 = [(x, (2 * x) % 5) for x in range(5)]
    lin_pts = [a + b for a in i1 for b in i1]
    kf_pts = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    # Verify both are valid 25-IS in C_5^4
    verify_c5_pts(lin_pts, 4, [1, 1, 1, 1, 1])
    verify_c5_pts(kf_pts, 4, [1, 1, 1, 1, 1])

    shifts = list(itertools.product(range(5), repeat=4))
    out: dict[str, dict[str, object]] = {}
    for pname, cfg in PENTAGONS.items():
        w = cfg["w"]
        best_map = {}
        for cname, base_pts in (("lin_S2xS2", lin_pts), ("keyed_flat_C5_4", kf_pts)):
            best_w = 0
            best_info = None
            for sign in (1, -1):
                for rot in range(5):
                    w_auto = [w[(sign * c + rot) % 5] for c in range(5)]
                    for sh in shifts:
                        tot = 0
                        for p in base_pts:
                            prod = 1
                            for c, s in zip(p, sh):
                                prod *= w_auto[(c + s) % 5]
                            tot += prod
                        if tot > best_w:
                            best_w = tot
                            best_info = {"sign": sign, "rot": rot, "shift": list(sh)}
            best_map[cname] = {
                "max_alpha_w": best_w,
                "rate": best_w ** 0.25,
                "best_transform": best_info,
            }
        out[pname] = best_map
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 140 Track 1: Maximal-Clique HiGHS MILP & Z_k-Cyclic Orbits ===")

    theta_info = {}
    for name, cfg in PENTAGONS.items():
        tw, p_opt = compute_theta_w(cfg["w"])
        theta_info[name] = {
            "w": cfg["w"],
            "offset": cfg["offset"],
            "spacers": list(cfg["spacers"]),
            "theta_w": tw,
            "eff_theta_w": cfg["offset"] + tw,
            "p_opt": p_opt,
        }
        print(f"  {name:6s}: w={cfg['w']} | theta_w={tw:.8f} (eff={cfg['offset']+tw:.8f}, c7={(cfg['offset']+tw)**0.2:.8f})")

    # Part 1A: Full-grid & rare-spacer maximal-clique HiGHS MILP
    print("\nPart 1A: Full-grid / Rare-spacer Maximal-Clique HiGHS MILP:")
    part_1a = []
    # P_star
    for k, tl in ((1, 5.0), (2, 5.0), (3, 5.0)):
        r, _ = run_full_milp("P_star", PENTAGONS["P_star"], k, None, tl, theta_info["P_star"]["theta_w"])
        part_1a.append(r)
        print(f"  P_star k={k} full    : st={r['status']:10s} aw={r['alpha_w']:14d} rate={r['rate']:.6f} c7={r['c7_root']:.8f} ({r['solve_s']:.2f}s)", flush=True)
    assert part_1a[0]["alpha_w"] == 367 and part_1a[0]["status"] == "kOptimal"
    assert part_1a[1]["alpha_w"] == 134753 and part_1a[1]["status"] == "kOptimal"
    assert part_1a[2]["alpha_w"] == 49475407 and part_1a[2]["status"] == "kOptimal"

    r_ps_sp2, pts_ps_sp2 = run_full_milp("P_star", PENTAGONS["P_star"], 4, 2, 12.0, theta_info["P_star"]["theta_w"])
    part_1a.append(r_ps_sp2)
    print(f"  P_star k=4 sp<=2   : st={r_ps_sp2['status']:10s} aw={r_ps_sp2['alpha_w']:14d} rate={r_ps_sp2['rate']:.6f} c7={r_ps_sp2['c7_root']:.8f} |IS|={r_ps_sp2['n_pts']} ({r_ps_sp2['solve_s']:.2f}s)", flush=True)
    assert r_ps_sp2["alpha_w"] == 18171374529

    r_ps_sp3, pts_ps_sp3 = run_full_milp("P_star", PENTAGONS["P_star"], 4, 3, 20.0, theta_info["P_star"]["theta_w"], warm_pts=pts_ps_sp2)
    part_1a.append(r_ps_sp3)
    print(f"  P_star k=4 sp<=3   : st={r_ps_sp3['status']:10s} aw={r_ps_sp3['alpha_w']:14d} rate={r_ps_sp3['rate']:.6f} c7={r_ps_sp3['c7_root']:.8f} |IS|={r_ps_sp3['n_pts']} ({r_ps_sp3['solve_s']:.2f}s)", flush=True)

    r_ps_full, _ = run_full_milp("P_star", PENTAGONS["P_star"], 4, None, 30.0, theta_info["P_star"]["theta_w"], warm_pts=pts_ps_sp3)
    part_1a.append(r_ps_full)
    print(f"  P_star k=4 full    : st={r_ps_full['status']:10s} aw={r_ps_full['alpha_w']:14d} rate={r_ps_full['rate']:.6f} c7={r_ps_full['c7_root']:.8f} |IS|={r_ps_full['n_pts']} ({r_ps_full['solve_s']:.2f}s)", flush=True)

    # P_R
    for k, tl in ((1, 5.0), (2, 5.0), (3, 5.0)):
        r, _ = run_full_milp("P_R", PENTAGONS["P_R"], k, None, tl, theta_info["P_R"]["theta_w"])
        part_1a.append(r)
        print(f"  P_R    k={k} full    : st={r['status']:10s} aw={r['alpha_w']:14d} eff={r['eff_rate']:.6f} c7={r['c7_root']:.8f} ({r['solve_s']:.2f}s)", flush=True)
    r_pr_sp2, pts_pr_sp2 = run_full_milp("P_R", PENTAGONS["P_R"], 4, 2, 12.0, theta_info["P_R"]["theta_w"])
    part_1a.append(r_pr_sp2)
    print(f"  P_R    k=4 sp<=2   : st={r_pr_sp2['status']:10s} aw={r_pr_sp2['alpha_w']:14d} eff={r_pr_sp2['eff_rate']:.6f} c7={r_pr_sp2['c7_root']:.8f} |IS|={r_pr_sp2['n_pts']} ({r_pr_sp2['solve_s']:.2f}s)", flush=True)
    r_pr_full, _ = run_full_milp("P_R", PENTAGONS["P_R"], 4, None, 25.0, theta_info["P_R"]["theta_w"], warm_pts=pts_pr_sp2)
    part_1a.append(r_pr_full)
    print(f"  P_R    k=4 full    : st={r_pr_full['status']:10s} aw={r_pr_full['alpha_w']:14d} eff={r_pr_full['eff_rate']:.6f} c7={r_pr_full['c7_root']:.8f} |IS|={r_pr_full['n_pts']} ({r_pr_full['solve_s']:.2f}s)", flush=True)

    # P_tiny
    for k, tl in ((1, 5.0), (2, 5.0), (3, 5.0), (4, 20.0)):
        r, _ = run_full_milp("P_tiny", PENTAGONS["P_tiny"], k, None, tl, theta_info["P_tiny"]["theta_w"])
        part_1a.append(r)
        print(f"  P_tiny k={k} full    : st={r['status']:10s} aw={r['alpha_w']:14d} rate={r['rate']:.6f} share={100*r['share_of_theta']:.3f}% ({r['solve_s']:.2f}s)", flush=True)

    # P_pair
    for k, tl in ((1, 5.0), (2, 5.0), (3, 5.0), (4, 20.0)):
        r, _ = run_full_milp("P_pair", PENTAGONS["P_pair"], k, None, tl, theta_info["P_pair"]["theta_w"])
        part_1a.append(r)
        print(f"  P_pair k={k} full    : st={r['status']:10s} aw={r['alpha_w']:14d} rate={r['rate']:.6f} share={100*r['share_of_theta']:.3f}% ({r['solve_s']:.2f}s)", flush=True)

    # Part 1B: Z_k-cyclic rotational orbit maximal-clique HiGHS MILP
    print("\nPart 1B: Z_k-Cyclic Orbit Maximal-Clique HiGHS MILP:")
    part_1b = []
    cyc_jobs = [
        ("P_star", 4, None, 12.0),
        ("P_star", 5, 2, 20.0),
        ("P_star", 5, 3, 25.0),
        ("P_star", 6, 2, 25.0),
        ("P_star", 7, 2, 25.0),
        ("P_R", 4, None, 12.0),
        ("P_R", 5, 2, 20.0),
        ("P_R", 6, 2, 20.0),
        ("P_tiny", 5, None, 25.0),
        ("P_pair", 5, 2, 15.0),
        ("P_pair", 6, 2, 15.0),
    ]
    for name, k, sp_lim, tl in cyc_jobs:
        r = run_cyclic_orbit_milp(name, PENTAGONS[name], k, sp_lim, tl, theta_info[name]["theta_w"])
        part_1b.append(r)
        tag = "full" if sp_lim is None else f"sp<={sp_lim}"
        print(f"  {name:6s} k={k} cyc {tag:5s}: orb={r['n_orbits']:4d} clq={r['n_cliques']:5d} st={r['status']:10s} "
              f"rate={r['rate']:.6f} eff={r['eff_rate']:.6f} share={100*r['share_of_theta']:.4f}% |IS|={r['n_pts']} ({r['solve_s']:.2f}s)", flush=True)

    # Part 1C: Unweighted C_5^4 25-IS comparison
    print("\nPart 1C: Unweighted-optimal 25-IS (S_2 x S_2 & keyed-flat C_5^4) over all 5^4 shifts x 10 D_5:")
    part_1c = unweighted_c5_4_weighted_eval()
    for name in ("P_star", "P_R", "P_tiny", "P_pair"):
        lin = part_1c[name]["lin_S2xS2"]
        kf = part_1c[name]["keyed_flat_C5_4"]
        print(f"  {name:6s}: lin_S2xS2={lin['max_alpha_w']} (rate={lin['rate']:.6f}) | keyed_flat={kf['max_alpha_w']} (rate={kf['rate']:.6f})")

    out = {
        "total_s": time.perf_counter() - t0,
        "solver": "highspy (single-threaded, threads=1; ortools not installed locally)",
        "ocean_5": OCEAN_5,
        "theta_info": theta_info,
        "part_1a_full_and_sparse": part_1a,
        "part_1b_cyclic_orbits": part_1b,
        "part_1c_c5_4_25is": part_1c,
    }
    with OUT_JSON.open("w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {out['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
