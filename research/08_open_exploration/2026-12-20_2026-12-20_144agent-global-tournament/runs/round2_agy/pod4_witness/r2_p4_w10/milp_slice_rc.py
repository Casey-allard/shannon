#!/usr/bin/env python3
"""Exact HiGHS MILP solver for residual subgraphs of C_7^6 codes (R_C backbone and small 2-slice releases)."""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

POW = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int32)
OFFS = np.array(np.meshgrid(*[[-1, 0, 1]] * 6, indexing="ij")).reshape(6, -1).T.astype(np.int32)
CUBE = np.array(np.meshgrid(*[[0, 1]] * 6, indexing="ij")).reshape(6, -1).T.astype(np.int32)


def load_code(path: str) -> set[tuple[int, ...]]:
    pts: set[tuple[int, ...]] = set()
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.add(tuple(int(x) for x in s.replace(",", " ").split()))
    return pts


def verify_independent_set(pts: list[tuple[int, ...]]) -> int:
    arr = np.array(pts, dtype=np.int8)
    conflicts = 0
    for i in range(len(arr)):
        d = np.abs(arr[i + 1 :] - arr[i])
        d = np.minimum(d, 7 - d)
        conflicts += int(np.sum(np.all(d <= 1, axis=1)))
    return conflicts


def solve_residual_milp(free_verts: np.ndarray, time_limit: float = 20.0) -> dict:
    """Solve exact max independent set on induced subgraph C_7^6[free_verts] using 2^6-cube clique cuts."""
    t0 = time.perf_counter()
    n = len(free_verts)
    if n == 0:
        return {"n": 0, "opt": 0, "bound": 0.0, "status": 0, "sec": 0.0, "solution_idx": []}

    # Map vertex linear index -> 0..n-1
    idx_map = np.full(7**6, -1, dtype=np.int32)
    idx_map[free_verts] = np.arange(n, dtype=np.int32)

    coords = np.empty((n, 6), dtype=np.int32)
    x = free_verts.copy()
    for d in range(6):
        coords[:, d] = x % 7
        x //= 7

    # Collect all 2^6-cube cliques intersecting free_verts in at least 2 vertices
    # For each free vertex v, all cube anchors a such that v in a + {0,1}^6 are a = (v - c) % 7 for c in {0,1}^6
    anchor_to_members: dict[int, list[int]] = {}
    for i in range(n):
        anchors = ((coords[i] - CUBE) % 7) @ POW
        for a in anchors.tolist():
            lst = anchor_to_members.get(a)
            if lst is None:
                anchor_to_members[a] = [i]
            else:
                lst.append(i)

    # Filter size >= 2 and drop cliques strictly contained in another (deduplicate by frozenset? or just exact tuple dedup)
    seen = set()
    rows, cols, data = [], [], []
    row_id = 0
    for mem in anchor_to_members.values():
        if len(mem) < 2:
            continue
        t = tuple(mem)  # already sorted because i iterates 0..n-1!
        if t in seen:
            continue
        seen.add(t)
        rows.extend([row_id] * len(t))
        cols.extend(t)
        data.extend([1.0] * len(t))
        row_id += 1

    # Also verify no edge in free_verts was missed (every edge u,v has max cyclic dist <=1, hence belongs to some 2^6 cube!)
    A = csc_matrix((data, (rows, cols)), shape=(row_id, n))
    res = milp(
        c=-np.ones(n, dtype=np.float64),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A, -np.inf, 1.0),
        options={"time_limit": time_limit, "presolve": True},
    )
    sec = time.perf_counter() - t0
    sol_idx = []
    val = None
    if res.x is not None:
        sol_idx = [int(i) for i in np.nonzero(res.x > 0.5)[0]]
        val = len(sol_idx)
    mip_bound = float("nan")
    if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None:
        mip_bound = float(-res.mip_dual_bound)
    elif res.status == 0 and val is not None:
        mip_bound = float(val)
    return {
        "n": n,
        "cliques": row_id,
        "status": int(res.status),
        "message": str(res.message),
        "opt": val,
        "dual_bound": mip_bound,
        "sec": round(sec, 3),
        "solution_verts": [tuple(int(c) for c in coords[i]) for i in sol_idx],
    }


def main() -> int:
    r1 = "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data"
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")

    A = load_code(f"{r1}/d6_stage25_1118.txt")
    B = load_code(f"{r1}/d6_stage25_1118_cycle2.txt")
    S1 = load_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
    S2 = load_code(f"{r1}/seed_d6_1109.txt")

    def compute_residual(fixed_pts: set[tuple[int, ...]], mask_fn=None) -> np.ndarray:
        blocked = np.zeros(7**6, dtype=bool)
        for p in fixed_pts:
            pa = np.array(p, dtype=np.int32)
            blocked[((pa + OFFS) % 7) @ POW] = True
        idx = np.nonzero(~blocked)[0]
        if mask_fn is not None:
            idx = np.array([int(i) for i in idx if mask_fn(i)], dtype=np.int32)
        return idx

    report: dict = {}

    # 1) Smallest 2-consecutive-slice releases where HiGHS can prove EXACT optimality!
    slice_tests = [
        ("r1_seed_1109", S2, 5, (0, 1)),
        ("stage22_1109", S1, 4, (0, 1)),
        ("stage22_1109", S1, 4, (2, 3)),
        ("s25_1118_c2", B, 0, (3, 4)),
        ("s25_1118", A, 0, (3, 4)),
    ]
    report["slice_milp"] = []
    for name, code, coord, sl in slice_tests:
        sl_set = set(sl)
        fixed = {p for p in code if p[coord] not in sl_set}
        in_sl = len(code) - len(fixed)
        p_div = int(POW[coord])
        free_v = compute_residual(fixed, lambda idx, pd=p_div, ss=sl_set: ((idx // pd) % 7) in ss)
        ans = solve_residual_milp(free_v, time_limit=25.0)
        sol_verts = ans.pop("solution_verts")
        ans["seed"] = name
        ans["coord"] = coord
        ans["slices"] = list(sl)
        ans["old_in_slices"] = in_sl
        ans["total_if_sol"] = len(fixed) + (ans["opt"] or 0)
        if ans["opt"] is not None and ans["opt"] > in_sl:
            full = sorted(fixed | set(sol_verts))
            conf = verify_independent_set(full)
            ans["win_verified_conflicts"] = conf
            if conf == 0 and len(full) >= 1119:
                p = out_dir / f"champion_d6_milp_M{len(full)}.txt"
                p.write_text("# MILP win\n" + "\n".join(" ".join(map(str, v)) for v in full) + "\n")
        report["slice_milp"].append(ans)
        print(f"SLICE MILP {name} c{coord} {list(sl)}: n={ans['n']} clq={ans['cliques']} old={in_sl} opt={ans['opt']} bound={ans['dual_bound']:.2f} status={ans['status']} sec={ans['sec']}", flush=True)

    # 2) R_C common backbone of A and B (718 fixed, target 401 -> M=1119)
    C = A & B
    free_rc = compute_residual(C)
    ans_rc = solve_residual_milp(free_rc, time_limit=60.0)
    sol_rc = ans_rc.pop("solution_verts")
    ans_rc["fixed_backbone"] = len(C)
    ans_rc["old_sub"] = len(A) - len(C)
    ans_rc["total_if_sol"] = len(C) + (ans_rc["opt"] or 0)
    if ans_rc["opt"] is not None and ans_rc["opt"] > len(A) - len(C):
        full = sorted(C | set(sol_rc))
        conf = verify_independent_set(full)
        ans_rc["win_verified_conflicts"] = conf
        if conf == 0 and len(full) >= 1119:
            p = out_dir / f"champion_d6_RC_milp_M{len(full)}.txt"
            p.write_text("# R_C MILP win\n" + "\n".join(" ".join(map(str, v)) for v in full) + "\n")
    report["RC_milp"] = ans_rc
    print(f"R_C MILP: n={ans_rc['n']} clq={ans_rc['cliques']} old={ans_rc['old_sub']} opt={ans_rc['opt']} bound={ans_rc['dual_bound']:.2f} status={ans_rc['status']} sec={ans_rc['sec']}", flush=True)

    (out_dir / "milp_results.json").write_text(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
