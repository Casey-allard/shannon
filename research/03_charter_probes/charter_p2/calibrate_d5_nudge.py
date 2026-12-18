#!/usr/bin/env python3
"""
Phase 2 Step 1: Calibration Gate on d=5 (Blind M_5 = neg(3,1,0,1,1) -> IS Recovery).

Constructs exact 382 torus points of M_5, optimizes rounding shift t in [0,1)^5 to
minimize C_7^5 conflicts, computes exact sparse Max-IS I_0, and tests blind Mode A
(conflict-zone L1=1 nudge) and Mode B (full L1=1 neighborhood nudge) via CP-SAT.
"""
import itertools
import json
import os
import time
import numpy as np
from ortools.sat.python import cp_model


def verify_c7_is(pts, d=5):
    """Exact verification: duplicate-free independent set in C_7^{\boxtimes d}."""
    assert len(pts) == len(set(pts)), "Duplicate points"
    grid = np.zeros((7,) * d, dtype=bool)
    for p in pts:
        assert all(0 <= c < 7 for c in p)
        grid[p] = True
    for dt in itertools.product((-1, 0, 1), repeat=d):
        if not any(dt):
            continue
        for v in dt:
            if v != 0:
                if v < 0:
                    dt = None
                break
        if dt is None:
            continue
        if np.any(grid & np.roll(grid, shift=dt, axis=tuple(range(d)))):
            raise AssertionError(f"Conflict along shift {dt}")
    return True


def count_c7_edges(pts_arr):
    """Exact C_7^d edges among N x d integer points mod 7 (for N ~ 400)."""
    diff = np.abs(pts_arr[:, None, :] - pts_arr[None, :, :])
    cdist = np.minimum(diff, 7 - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    iu, ju = np.where(np.triu(adj, 1))
    return [(int(u), int(v)) for u, v in zip(iu, ju)]


def build_c7_edges_grid(cand_list, d=5):
    """Exact O(N * 3^d) C_7^d edges on a candidate vertex list using index hash."""
    idx_map = {tuple(int(c) for c in p): i for i, p in enumerate(cand_list)}
    half_deltas = []
    for dt in itertools.product((-1, 0, 1), repeat=d):
        if not any(dt):
            continue
        for v in dt:
            if v != 0:
                if v > 0:
                    half_deltas.append(dt)
                break
    edges = []
    for i, p in enumerate(cand_list):
        for dt in half_deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = idx_map.get(q)
            if j is not None:
                edges.append((i, j) if i < j else (j, i))
    return edges


def solve_max_is_cpsat(n_verts, edges, time_limit, hints=None, num_workers=8):
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(n_verts)]
    for u, v in edges:
        model.Add(xs[u] + xs[v] <= 1)
    if hints is not None:
        hint_set = set(hints)
        for i in range(n_verts):
            model.AddHint(xs[i], 1 if i in hint_set else 0)
    model.Maximize(sum(xs))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(time_limit)
    solver.parameters.num_search_workers = int(num_workers)
    st = solver.Solve(model)
    chosen = [i for i in range(n_verts) if solver.Value(xs[i]) == 1]
    return chosen, solver.StatusName(st), int(round(solver.BestObjectiveBound()))


def main():
    t0 = time.time()
    d = 5
    M5 = np.array([
        [3, 1, 0, 1, 1],
        [-1, 3, 1, 0, 1],
        [-1, -1, 3, 1, 0],
        [0, -1, -1, 3, 1],
        [-1, 0, -1, -1, 3],
    ], dtype=np.int64)
    det = 382
    A5_int = np.rint(det * np.linalg.inv(M5.astype(float))).astype(np.int64)
    assert np.array_equal(M5 @ A5_int, det * np.eye(d, dtype=np.int64))

    seen = {(0, 0, 0, 0, 0)}
    q = [(0, 0, 0, 0, 0)]
    cols = [tuple(int(A5_int[r, c] % det) for r in range(d)) for c in range(d)]
    while q:
        cur = q.pop()
        for col in cols:
            nxt = tuple((cur[r] + col[r]) % det for r in range(d))
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    assert len(seen) == det
    pts_num = np.array(sorted(seen), dtype=np.int64)

    def discretize(t_vec):
        disc = np.floor((7.0 * pts_num + t_vec[None, :] * det) / det).astype(np.int64) % 7
        uniq = np.unique(disc, axis=0)
        assert len(uniq) == det, f"Duplicate after rounding: {len(uniq)} vs {det}"
        return disc

    # Step 2: 500 random shifts + 500 coordinate-descent polish steps
    rng = np.random.default_rng(42)
    best_t = None
    best_score = (10**9, 10**9)
    for trial in range(500):
        t = np.zeros(d) if trial == 0 else (np.full(d, 0.5) if trial == 1 else rng.random(d))
        disc = discretize(t)
        edges = count_c7_edges(disc)
        deg_verts = len({u for e in edges for u in e})
        sc = (len(edges), deg_verts)
        if sc < best_score:
            best_score = sc
            best_t = t.copy()

    print(f"After 500 random shifts: best E_min={best_score[0]}, involved_verts={best_score[1]}, t={np.round(best_t, 5).tolist()}", flush=True)

    # 500 coordinate-descent polish steps
    for step in range(500):
        ax = step % d
        scale = 0.25 * (0.015 ** (step / 500.0))
        cand_t = best_t.copy()
        cand_t[ax] = (cand_t[ax] + rng.uniform(-scale, scale)) % 1.0
        disc = discretize(cand_t)
        edges = count_c7_edges(disc)
        deg_verts = len({u for e in edges for u in e})
        sc = (len(edges), deg_verts)
        if sc < best_score:
            best_score = sc
            best_t = cand_t

    S_pts = [tuple(int(c) for c in row) for row in discretize(best_t)]
    edges_S = count_c7_edges(np.array(S_pts, dtype=np.int64))
    E_min = len(edges_S)
    print(f"After 500 polish steps:  best E_min={E_min}, involved_verts={best_score[1]}, t={np.round(best_t, 6).tolist()}", flush=True)

    # Step 3: Exact sparse Max-IS I_0 on S(M5, t)
    sol_idx0, st0, bnd0 = solve_max_is_cpsat(det, edges_S, time_limit=2.0)
    I_0 = [S_pts[i] for i in sol_idx0]
    I_0_set = set(I_0)
    verify_c7_is(I_0, d)
    print(f"I_0: size={len(I_0)} (status={st0}, ub={bnd0}) verified 0 conflicts", flush=True)

    # Step 4 Mode A: conflict-zone L_1=1 nudge
    edge_vert_idx = {u for e in edges_S for u in e}
    edge_verts = [S_pts[i] for i in edge_vert_idx]
    C_idx = set()
    for i, u in enumerate(S_pts):
        for ev in edge_verts:
            if max(min((u[k] - ev[k]) % 7, (ev[k] - u[k]) % 7) for k in range(d)) <= 2:
                C_idx.add(i)
                break
    C_pts = [S_pts[i] for i in sorted(C_idx)]
    fixed = [p for p in I_0 if p not in set(C_pts)]
    fixed_set = set(fixed)

    # Blocked cells in Z_7^5 adjacent to fixed
    blocked = set()
    all_deltas = list(itertools.product((-1, 0, 1), repeat=d))
    for p in fixed:
        for dt in all_deltas:
            blocked.add(tuple((p[k] + dt[k]) % 7 for k in range(d)))

    l1_offs = [(0,) * d] + [
        tuple(s if k == ax else 0 for k in range(d))
        for ax in range(d) for s in (-1, 1)
    ]
    cand_A_set = set()
    for u in C_pts:
        for off in l1_offs:
            y = tuple((u[k] + off[k]) % 7 for k in range(d))
            if y not in blocked:
                cand_A_set.add(y)
    # Include existing I_0 \ C? wait: fixed has no conflicts with I_0 \cap C! Ensure I_0 \cap C is subset of cand_A_set
    I0_in_C = [p for p in I_0 if p not in fixed_set]
    assert all(p in cand_A_set for p in I0_in_C)
    cand_A = sorted(cand_A_set)
    cand_A_map = {p: i for i, p in enumerate(cand_A)}
    edges_A = build_c7_edges_grid(cand_A, d)
    hints_A = [cand_A_map[p] for p in I0_in_C]
    sol_A_idx, stA, bndA = solve_max_is_cpsat(len(cand_A), edges_A, time_limit=10.0, hints=hints_A)
    pts_A = fixed + [cand_A[i] for i in sol_A_idx]
    verify_c7_is(pts_A, d)
    print(f"Mode A (conflict zone |C|={len(C_pts)}, |fixed|={len(fixed)}, |cand_A|={len(cand_A)}, |E_A|={len(edges_A)}): "
          f"|IS|={len(pts_A)} (+{len(pts_A)-len(I_0)} over I_0), status={stA}, ub={len(fixed)+bndA}", flush=True)

    # Step 4 Mode B: Full L_1=1 lattice neighborhood (|cand| <= 382*11)
    cand_B_set = set()
    for u in S_pts:
        for off in l1_offs:
            cand_B_set.add(tuple((u[k] + off[k]) % 7 for k in range(d)))
    cand_B = sorted(cand_B_set)
    cand_B_map = {p: i for i, p in enumerate(cand_B)}
    assert all(p in cand_B_map for p in pts_A)
    edges_B = build_c7_edges_grid(cand_B, d)
    hints_B = [cand_B_map[p] for p in pts_A]
    sol_B_idx, stB, bndB = solve_max_is_cpsat(len(cand_B), edges_B, time_limit=15.0, hints=hints_B)
    pts_B = [cand_B[i] for i in sol_B_idx]
    verify_c7_is(pts_B, d)
    print(f"Mode B (full L1<=1 |cand_B|={len(cand_B)}, |E_B|={len(edges_B)}): "
          f"|IS|={len(pts_B)} (+{len(pts_B)-len(I_0)} over I_0), status={stB}, ub={bndB}", flush=True)

    out = {
        "det": det,
        "E_min": E_min,
        "best_t": best_t.tolist(),
        "I0_size": len(I_0),
        "I0_status": st0,
        "mode_A": {
            "conflict_zone_C_size": len(C_pts),
            "fixed_size": len(fixed),
            "cand_size": len(cand_A),
            "edges": len(edges_A),
            "final_IS_size": len(pts_A),
            "gain_over_I0": len(pts_A) - len(I_0),
            "status": stA,
            "ub": len(fixed) + bndA,
        },
        "mode_B": {
            "cand_size": len(cand_B),
            "edges": len(edges_B),
            "final_IS_size": len(pts_B),
            "gain_over_I0": len(pts_B) - len(I_0),
            "status": stB,
            "ub": bndB,
        },
        "elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = "/home/callard/shannon/research/03_charter_probes/charter_p2/calibrate_d5_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved -> {out_path} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
