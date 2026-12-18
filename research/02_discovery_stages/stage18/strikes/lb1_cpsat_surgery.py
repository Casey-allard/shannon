#!/usr/bin/env python3
"""
Exact CP-SAT Large-Neighborhood Search (LNS) Pocket Surgery for LB-1 Hole-Punched MIS.
Given top GPU solutions (binary pack), repeatedly unfixes localized pockets:
  - 2D/3D coordinate slabs (e.g. fixing 2 coords, freeing ~400-1500 vertices)
  - Hole-boundary shells (|x_0|<=2, |x_1|<=2)
  - Radius-2 balls around random centers
and solves the exact residual MIS via OR-Tools CP-SAT (8 workers, tight 2^d-box cliques).
Exports improved witnesses to JSON with strict 0-edge + mask verification!
"""
import itertools
import json
import math
import struct
import sys
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

W26 = 3.258840066218353

def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<I", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<I", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out

def decode_ids(ids, d):
    arr = np.asarray(ids, dtype=np.int32).copy()
    pts = np.empty((len(arr), d), dtype=np.int32)
    for i in range(d - 1, -1, -1):
        pts[:, i] = arr % 7
        arr //= 7
    return pts

def kraft_root(k, d1, N, d2):
    coeffs = [0.0] * (d2 + 1)
    coeffs[0] = 1.0
    coeffs[d1] = -float(k)
    coeffs[d2] = -float(N)
    roots = np.roots(coeffs)
    return float(max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 1.0))

def verify_exact(ids, mask, d, pow7, offs):
    nv = 7 ** d
    assert len(ids) == len(set(ids)), "Duplicate!"
    assert all(mask[v] == 1 for v in ids), "Mask violation!"
    in_s = np.zeros(nv, dtype=bool)
    in_s[ids] = True
    pts = decode_ids(ids, d)
    nbs = ((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7
    assert int(in_s[nbs].sum()) == len(ids), "Edge conflict!"

def solve_residual_cpsat(free_ids, current_in_free, d, pow7, time_limit=3.0, workers=8):
    """Exact CP-SAT MIS on induced subgraph of C_7^d on free_ids using 2^d-box cliques."""
    n = len(free_ids)
    if n == 0:
        return []
    pos = {int(v): i for i, v in enumerate(free_ids)}
    pts = decode_ids(free_ids, d)
    # Build all 2^d-boxes intersecting >= 2 free_ids!
    # A point p belongs to box z iff z = p - a (mod 7) for a in {0,1}^d
    box_map = {}
    box_offs = list(itertools.product((0, -1), repeat=d))
    for i, p in enumerate(pts):
        for bo in box_offs:
            z = tuple((int(p[j]) + bo[j]) % 7 for j in range(d))
            box_map.setdefault(z, []).append(i)
    # Deduplicate non-trivial boxes
    seen = set()
    clqs = []
    for lst in box_map.values():
        if len(lst) >= 2:
            t = tuple(lst)
            if t not in seen:
                seen.add(t)
                clqs.append(t)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for c in clqs:
        model.Add(sum(x[i] for i in c) <= 1)
    cur_set = set(current_in_free)
    for i, v in enumerate(free_ids):
        model.AddHint(x[i], 1 if int(v) in cur_set else 0)
    model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    status = solver.Solve(model)
    sol = [int(free_ids[i]) for i in range(n) if solver.Value(x[i]) == 1]
    return sol, solver.StatusName(status)

def lns_surgery(init_ids, mask, d, d_hole, rounds=25, per_step_sec=2.0, seed=77):
    rng = np.random.default_rng(seed)
    nv = 7 ** d
    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    all_pts = decode_ids(np.arange(nv, dtype=np.int32), d)

    cur = list(init_ids)
    verify_exact(cur, mask, d, pow7, offs)
    t0 = time.time()

    for rd in range(rounds):
        mode = rd % 4
        cur_pts = decode_ids(cur, d)
        if mode == 0:
            # Unfix a 2-slice band on one coordinate (removes ~28% of points -> ~500-1200 free verts)
            ax = int(rng.integers(0, d))
            v0 = int(rng.integers(0, 7))
            band = {v0, (v0 + 1) % 7}
            keep = [cur[i] for i in range(len(cur)) if int(cur_pts[i, ax]) not in band]
            dropped = [cur[i] for i in range(len(cur)) if int(cur_pts[i, ax]) in band]
        elif mode == 1:
            # Unfix hole boundary wall (for d_hole==2: min(|x0|,|x1|)<=1 and max==2)
            ax = int(rng.integers(0, d_hole))
            side = int(rng.choice([2, 5]))
            keep = [cur[i] for i in range(len(cur)) if int(cur_pts[i, ax]) != side]
            dropped = [cur[i] for i in range(len(cur)) if int(cur_pts[i, ax]) == side]
        elif mode == 2:
            # Localized L_inf <= 2 ball around a random point of cur
            center = cur_pts[int(rng.integers(0, len(cur)))]
            diff = np.minimum((cur_pts - center) % 7, (center - cur_pts) % 7)
            in_ball = np.max(diff, axis=1) <= 2
            keep = [cur[i] for i in range(len(cur)) if not in_ball[i]]
            dropped = [cur[i] for i in range(len(cur)) if in_ball[i]]
        else:
            # Random 15% subset of cur (non-local multi-pocket swap!)
            k_drop = max(8, min(35, len(cur) // 8))
            drop_idx = set(rng.choice(len(cur), size=k_drop, replace=False).tolist())
            keep = [cur[i] for i in range(len(cur)) if i not in drop_idx]
            dropped = [cur[i] for i in range(len(cur)) if i in drop_idx]

        # Compute unblocked allowed vertices after fixing `keep`
        blocked = (mask == 0).copy()
        if keep:
            kpts = decode_ids(keep, d)
            nbs = ((kpts[:, None, :] + offs[None, :, :]) % 7) @ pow7
            blocked[nbs.ravel()] = True
        free_ids = np.flatnonzero(~blocked)
        if len(free_ids) == 0 or len(free_ids) > 2600:
            continue
        sol, st = solve_residual_cpsat(free_ids, dropped, d, pow7, time_limit=per_step_sec)
        if len(sol) > len(dropped):
            new_cur = sorted(keep + sol)
            verify_exact(new_cur, mask, d, pow7, offs)
            cur = new_cur
            rho = kraft_root(1, d_hole, len(cur), d)
            print(f"  [rd={rd:2d} mode={mode} free={len(free_ids):4d} {st}] IMPROVED! N = {len(cur)} (+{len(sol)-len(dropped)}) | rho = {rho:.10f} ({time.time()-t0:.1f}s)", flush=True)
        elif len(sol) == len(dropped) and set(sol) != set(dropped):
            # Accept lateral move to diversify pocket!
            cur = sorted(keep + sol)
    return cur

def main():
    tag = sys.argv[1]
    d = int(sys.argv[2])
    d_hole = int(sys.argv[3])
    rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 24
    per_sec = float(sys.argv[5]) if len(sys.argv) > 5 else 2.0

    base = Path("/home/callard/shannon/research/02_discovery_stages/stage18/strikes")
    mask = np.frombuffer((base / f"mask_{tag}.bin").read_bytes(), dtype=np.uint8)
    sols = read_bin_pack(base / f"out_{tag}.bin")
    print(f"=== CP-SAT LNS SURGERY on {tag} (d={d}, d_hole={d_hole}): loaded {len(sols)} GPU sols, top={len(sols[0])} ===", flush=True)

    best_ids = list(sols[0])
    # Run surgery on top-4 diverse GPU solutions
    for si in range(min(4, len(sols))):
        print(f"-- Polishing GPU solution #{si} (init N={len(sols[si])}) --", flush=True)
        cand = lns_surgery(sols[si], mask, d, d_hole, rounds=rounds, per_step_sec=per_sec, seed=1000 + si * 37)
        if len(cand) > len(best_ids):
            best_ids = cand

    pow7 = np.array([7 ** (d - 1 - i) for i in range(d)], dtype=np.int32)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    verify_exact(best_ids, mask, d, pow7, offs)
    rho = kraft_root(1, d_hole, len(best_ids), d)
    pts = decode_ids(best_ids, d).tolist()
    out = {
        "tag": tag,
        "d": d,
        "d_hole": d_hole,
        "n_allowed": int(mask.sum()),
        "N": len(best_ids),
        "rho": rho,
        "beats_w26": bool(rho > W26),
        "ids": best_ids,
        "points": pts,
    }
    out_file = base / f"witness_{tag}.json"
    out_file.write_text(json.dumps(out))
    print(f"==> FINAL {tag}: N = {len(best_ids)} | rho = {rho:.10f} | beats_W26={rho > W26} -> {out_file.name}", flush=True)

if __name__ == "__main__":
    main()
