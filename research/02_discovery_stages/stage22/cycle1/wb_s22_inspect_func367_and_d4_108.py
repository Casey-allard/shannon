#!/usr/bin/env python3
"""
1. Deep anatomy of our FIRST-EVER pure function-graph 367-IS in C_7^5 (witness_func_c7_pow5_367v.json):
   - Verify 0 conflicts + pure function graph on ax=4 (and check all 5 axes!)
   - Compute stab_X, |S_1|, stab_S1, 5/7 waveguide concentration, exact Delta_1/Delta_2,
     overlap with ref367/seed_d5_367, AND exact C_5-port capacity b!
2. Inspect sf_d4_107.txt, sf_d4_108.txt, sf_d5_368.txt exact conflict counts!
3. Run SEEDED Superfluid Tabu on d=4 M=108 from witness_func_c7_pow4_107v.json (which wasn't used in Test 2!)
   AND CP-SAT 2-conflict neighborhood repair on BOTH sf_d4_108.txt (target 108) AND sf_d5_368.txt (target 368)!
"""
import json
import math
import os
import subprocess
import sys
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c2_b21_lowsym_b5 import compute_crystal_anatomy, COORD_TO_IDX


def verify_and_find_conflicts(d, pts):
    conflicts = []
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(d)):
                conflicts.append((i, j, pi, pj))
    return conflicts


def spectral_deltas(d, pts):
    c = math.cos(math.pi / 7.0)
    theta = 7.0 * c / (1.0 + c)
    gamma = np.array([1.0, 2.0 * c - 1.0, 1.0 / (2.0 * c + 1.0), 0.0, 0.0, 1.0 / (2.0 * c + 1.0), 2.0 * c - 1.0])
    arr = np.zeros((7,) * d, dtype=float)
    for p in pts:
        arr[p] = 1.0
    M = len(pts)
    F = np.fft.fftn(arr)
    P = np.abs(F) ** 2 / M  # sum_k w_k P_k = theta^d for IS!
    # Compute weight-w contributions (w = number of nonzero coords in k)
    deltas = {}
    for idx in product(range(7), repeat=d):
        w_nz = sum(1 for x in idx if x != 0)
        if w_nz == 0:
            continue
        gw = 1.0
        for x in idx:
            gw *= gamma[x]
        if gw > 0:
            deltas[w_nz] = deltas.get(w_nz, 0.0) + gw * float(P[idx])
    return theta**d - M, {k: round(v, 6) for k, v in sorted(deltas.items())}


def cpsat_conflict_repair(d, pts, radius=1, max_free=160, time_lim=20.0, pure_func=True):
    """Unfreeze all base vertices within L_inf distance <= radius of any conflict vertex + random neighbors, solve CP-SAT."""
    conflicts = verify_and_find_conflicts(d, pts)
    print(f"  [Repair d={d} M={len(pts)} func={pure_func}] initial conflicts={len(conflicts)}: {[(c[2], c[3]) for c in conflicts]}", flush=True)
    if not conflicts:
        return pts
    d_base = d - 1
    bad_bases = set()
    for _, _, p1, p2 in conflicts:
        bad_bases.add(p1[:-1])
        bad_bases.add(p2[:-1])

    # Collect free base vertices: union of radius-balls around bad_bases
    free_bases = set(bad_bases)
    for r in range(radius):
        nw = set(free_bases)
        for b in free_bases:
            for dt in product((-1, 0, 1), repeat=d_base):
                nw.add(tuple((b[k] + dt[k]) % 7 for k in range(d_base)))
        free_bases = nw
    free_list = sorted(free_bases)
    if len(free_list) > max_free:
        # Sort by min distance to bad_bases
        def min_dist(b):
            return min(sum(min((b[k] - bb[k]) % 7, (bb[k] - b[k]) % 7) for k in range(d_base)) for bb in bad_bases)
        free_list.sort(key=min_dist)
        free_list = free_list[:max_free]
    free_set = set(free_list)

    # Fixed points outside free_set (must have 0 internal conflicts!)
    fixed_pts = [p for p in pts if p[:-1] not in free_set]
    assert len(verify_and_find_conflicts(d, fixed_pts)) == 0, "Conflict among fixed pts!"
    fixed_by_base = {}
    for p in fixed_pts:
        fixed_by_base.setdefault(p[:-1], []).append(p[-1])
    need = len(pts) - len(fixed_pts)
    print(f"    free_bases={len(free_list)}, fixed_pts={len(fixed_pts)}, need >= {need} in free region...", flush=True)

    # Build CP-SAT
    m = cp_model.CpModel()
    x = {}
    for bi, b in enumerate(free_list):
        # Find forbidden colors from fixed neighbors
        forb = set()
        for dt in product((-1, 0, 1), repeat=d_base):
            nb = tuple((b[k] + dt[k]) % 7 for k in range(d_base))
            if nb in fixed_by_base:
                for c in fixed_by_base[nb]:
                    forb.update(((c - 1) % 7, c, (c + 1) % 7))
        avail = [c for c in range(7) if c not in forb]
        for c in avail:
            x[(bi, c)] = m.NewBoolVar(f"x_{bi}_{c}")
        if pure_func and avail:
            m.AddAtMostOne([x[(bi, c)] for c in avail])
        elif not pure_func:
            for c in avail:
                c2 = (c + 1) % 7
                if (bi, c2) in x:
                    m.Add(x[(bi, c)] + x[(bi, c2)] <= 1)

    f_idx = {b: i for i, b in enumerate(free_list)}
    for bi, b in enumerate(free_list):
        for dt in product((-1, 0, 1), repeat=d_base):
            if not any(dt):
                continue
            nb = tuple((b[k] + dt[k]) % 7 for k in range(d_base))
            bj = f_idx.get(nb)
            if bj is not None and bj > bi:
                for c1 in range(7):
                    if (bi, c1) not in x:
                        continue
                    for dc in (-1, 0, 1):
                        c2 = (c1 + dc) % 7
                        if (bj, c2) in x:
                            m.Add(x[(bi, c1)] + x[(bj, c2)] <= 1)

    m.Maximize(sum(x.values()))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    tot = len(fixed_pts) + val if val >= 0 else -1
    print(f"    CP-SAT repair result: {s.StatusName(st)} free_val={val} -> total={tot} (target={len(pts)}, t={s.WallTime():.2f}s)", flush=True)
    if tot >= len(pts):
        sol = list(fixed_pts)
        for (bi, c), var in x.items():
            if s.Value(var):
                sol.append(free_list[bi] + (c,))
        assert len(verify_and_find_conflicts(d, sol)) == 0
        return sorted(sol)
    return None


def main():
    # 1. Anatomy of witness_func_c7_pow5_367v.json
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow5_367v.json") as f:
        w367 = json.load(f)
    pts367 = [tuple(p) for p in w367["vertices"]]
    assert len(pts367) == 367
    assert len(verify_and_find_conflicts(5, pts367)) == 0
    print("=== ANATOMY OF PURE FUNCTION GRAPH 367-IS (witness_func_c7_pow5_367v.json) ===", flush=True)
    for ax in range(5):
        fib = Counter(p[:ax] + p[ax+1:] for p in pts367)
        print(f"  ax={ax}: |U|={len(fib)}, hist={dict(sorted(Counter(fib.values()).items()))}", flush=True)
    idxs = [COORD_TO_IDX[p] for p in pts367]
    anat = compute_crystal_anatomy(idxs)
    gap, dels = spectral_deltas(5, pts367)
    print(f"  Anatomy: {anat}", flush=True)
    print(f"  Spectral gap={gap:.6f}, Delta_w={dels}", flush=True)

    # Compare with seed_d5_367.txt (how many vertices changed?)
    orig367 = set()
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") as f:
        for line in f:
            if line.strip():
                orig367.add(tuple(map(int, line.split())))
    print(f"  Overlap with seed_d5_367.txt: {len(set(pts367) & orig367)}/367", flush=True)

    # 2. Seeded d=4 M=108 Superfluid Tabu from witness_func_c7_pow4_107v.json!
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_func_c7_pow4_107v.json") as f:
        w107 = json.load(f)
    s107_p = os.path.join(tmp_dir, "real_seed_107.txt")
    with open(s107_p, "w") as f:
        for p in w107["vertices"]:
            f.write(f"{p[0]} {p[1]} {p[2]} {p[3]}\n")
    bin_p = os.path.join(tmp_dir, "sf_func_tabu")
    out108 = os.path.join(tmp_dir, "sf_d4_108_from107.txt")
    print("\n=== SEEDED d=4 M=108 Superfluid Tabu (from certified 107v pure function graph, 20s) ===", flush=True)
    r = subprocess.run([bin_p, "3", "108", "8", "20000", out108, s107_p], capture_output=True, text=True, check=True)
    print("  " + r.stdout.strip(), flush=True)

    # 3. Inspect exact conflict counts & run CP-SAT conflict repair on d=4 M=108 and d=5 M=368!
    for label, d, path, rad, mfree in [
        ("d4_108_from107", 4, out108, 2, 180),
        ("d4_108_cold", 4, os.path.join(tmp_dir, "sf_d4_108.txt"), 2, 180),
        ("d5_368_purefunc", 5, os.path.join(tmp_dir, "sf_d5_368.txt"), 1, 200),
    ]:
        if not os.path.isfile(path):
            continue
        with open(path) as f:
            hdr = f.readline().strip()
            pts = [tuple(map(int, line.split())) for line in f if line.strip()]
        print(f"\n=== Inspecting {label} (hdr={hdr}, len={len(pts)}) ===", flush=True)
        sol_func = cpsat_conflict_repair(d, pts, radius=rad, max_free=mfree, time_lim=20.0, pure_func=True)
        if sol_func is not None:
            out_w = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_{label}_{len(sol_func)}v.json"
            with open(out_w, "w") as wf:
                json.dump({"d": d, "pure_function_graph": True, "size": len(sol_func), "vertices": [list(p) for p in sol_func]}, wf)
            print(f"  *** JACKPOT!! REPAIRED PURE FUNC GRAPH -> {out_w} ***", flush=True)
        elif d == 5:
            # ALSO test unconstrained repair (allowing doubletons!) on d=5 M=368!!
            sol_un = cpsat_conflict_repair(5, pts, radius=1, max_free=120, time_lim=25.0, pure_func=False)
            if sol_un is not None:
                out_w = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d5_368_UNCONSTRAINED.json"
                with open(out_w, "w") as wf:
                    json.dump({"d": 5, "pure_function_graph": False, "size": len(sol_un), "vertices": [list(p) for p in sol_un]}, wf)
                print(f"  *** WORLD RECORD alpha(C_7^5) >= 368!! -> {out_w} ***", flush=True)


if __name__ == "__main__":
    main()
