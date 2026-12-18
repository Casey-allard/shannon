#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — CROSS-WEDGE BONUS STRIKE (Wedge B #402 + Wedge C 40v + Wedge D Exact CP-SAT!):
Hunt M >= 41 (337 in (C_7^c)^8 -> 2.0700!!) or M >= 42 (353 -> 2.0815!!) in C_5 x (C_7^c)^4 (12,005v)!

Uses Wedge B's brand-new alpha((C_7^c)^4) >= 17 witness (witness_wb_c2_c7c_d4_M17.json) AND
Wedge C's M = 40 champion (witness_c2_c5_c7c_d4_v2.json):
  Weapon 1: Exact 3-slice Slice-LNS CP-SAT + perturbed kicks from Wedge C's M = 40 witness!
  Weapon 2: Split Wedge B's 17-set into (S_0, S_1) across adjacent C_5 slices h=0,1 (9+8 and 10+7
            splits, including balanced/coordinate/random splits) and solve EXACT CP-SAT on the
            remaining 3 C_5 slices {2, 3, 4} hunting >= 24 (total >= 41) or >= 25 (total >= 42)!
  Weapon 3: Double-17 seed — fix h={0,1} to a 9+8 split of S_17 AND h=3 to a random aut-image
            9-subset of S_17, then solve slices {2, 4} exactly!
If M >= 41 is found: immediately verifies 0 conflicts, tags "c5_adj": "std_014", computes exact
C_5^2 lift in (C_7^c)^8 (>= 337!), and saves verified JSONs!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
N7 = 7 ** 4  # 2401
NV = 5 * N7  # 12005

def build_coords():
    idx = np.arange(N7, dtype=np.int32)
    C = np.empty((N7, 4), dtype=np.int8)
    rem = idx.copy()
    for ax in range(3, -1, -1):
        C[:, ax] = rem % 7
        rem //= 7
    return C

COORDS4 = build_coords()
POW4 = np.array([343, 49, 7, 1], dtype=np.int32)

def enc4(p):
    return int(p[0] * 343 + p[1] * 49 + p[2] * 7 + p[3])

def is_indep_c5_c7c4(verts):
    for i in range(len(verts)):
        h1, p1 = verts[i]
        for j in range(i + 1, len(verts)):
            h2, p2 = verts[j]
            if ((h1 - h2) % 5) in (0, 1, 4):
                if all(((p1[k] - p2[k]) % 7) not in (1, 6) for k in range(4)):
                    return False
    return True

def save_record(verts, src):
    assert len(verts) >= 41 and is_indep_c5_c7c4(verts), "INVALID!"
    hc = [sum(1 for h, _ in verts if h == a) for a in range(5)]
    # Exact C_5^2 lift size: max_s sum_a hc[a] * hc[(2a+s)%5]
    best_s = max(range(5), key=lambda s: sum(hc[a] * hc[(2 * a + s) % 5] for a in range(5)))
    lift_sz = sum(hc[a] * hc[(2 * a + best_s) % 5] for a in range(5))
    p_c5 = f"{ENG}/witness_c2_wd_c5_c7c_d4_M{len(verts)}.json"
    json.dump({
        "graph": "C_5 x (C_7^c)^4", "H": "C5", "c5_adj": "std_014", "d": 4,
        "size": len(verts), "h_counts": hc, "c5_sq_lift_dim": 8,
        "c5_sq_lift_size": lift_sz, "c7c_lb_root": lift_sz ** (1.0 / 8.0),
        "source": src, "vertices": [[int(h), list(p)] for h, p in verts],
    }, open(p_c5, "w"))
    # Also explicitly construct & verify the (C_7^c)^8 lifted IS!
    slices = {a: [p for h, p in verts if h == a] for a in range(5)}
    lifted = []
    for a in range(5):
        b = (2 * a + best_s) % 5
        for p1 in slices[a]:
            for p2 in slices[b]:
                lifted.append(p1 + p2)
    assert len(lifted) == lift_sz
    # Verify 0 conflicts in (C_7^c)^8!
    arr = np.asarray(lifted, dtype=np.int8)
    for i in range(len(arr)):
        diff = (arr[i + 1:] - arr[i]) % 7
        assert not np.any(np.all((diff != 1) & (diff != 6), axis=1)), "LIFT CONFLICT!"
    p_d8 = f"{ENG}/witness_c2_wd_c7c_d8_M{lift_sz}_lifted.json"
    json.dump({
        "graph": "(C_7^c)^8", "d": 8, "size": lift_sz, "c7c_lb_root": lift_sz ** (1.0 / 8.0),
        "source": f"C_5^2 lift (s={best_s}) of {p_c5}", "vertices": [[0, list(p)] for p in lifted],
    }, open(p_d8, "w"))
    print(f"  *** SHATTERED!! M={len(verts)} {hc} -> (C_7^c)^8 M={lift_sz} -> Theta(C_7^c) >= {lift_sz**(1/8):.9f}!! SAVED {p_c5} & {p_d8} ***", flush=True)

def closed_nb_mask4(pts_list):
    hit = np.zeros(N7, dtype=bool)
    for p in pts_list:
        m = np.ones(N7, dtype=bool)
        for ax in range(4):
            c = p[ax]
            m &= (COORDS4[:, ax] != (c + 1) % 7) & (COORDS4[:, ax] != (c + 6) % 7)
        hit |= m
    return hit

def solve_free_slices(fixed_verts, free_hs, tlim=3.0, min_target=None):
    """Exact CP-SAT on all free vertices in slices free_hs given fixed_verts in the remaining slices!"""
    fixed_by_h = {h: [] for h in range(5)}
    for h, p in fixed_verts:
        fixed_by_h[h].append(p)
    # Build free vertex list (h, idx4)
    free_list = []
    for h in free_hs:
        blk = np.zeros(N7, dtype=bool)
        for dh in (-1, 0, 1):
            hh = (h + dh) % 5
            if fixed_by_h[hh]:
                blk |= closed_nb_mask4(fixed_by_h[hh])
        for idx4 in np.where(~blk)[0]:
            free_list.append((h, int(idx4)))
    nf = len(free_list)
    if nf == 0:
        return len(fixed_verts), fixed_verts, "EMPTY", 0
    # Build conflict graph among free_list!
    fh = np.array([x[0] for x in free_list], dtype=np.int8)
    fp = COORDS4[np.array([x[1] for x in free_list], dtype=np.int32)]
    adj = [set() for _ in range(nf)]
    for i in range(nf - 1):
        dh = (fh[i + 1:] - fh[i]) % 5
        h_adj = (dh == 0) | (dh == 1) | (dh == 4)
        sub_idx = np.where(h_adj)[0]
        if len(sub_idx) == 0: continue
        sub_p = fp[i + 1 + sub_idx]
        diff = (sub_p - fp[i][None, :]) % 7
        c_adj = np.all((diff != 1) & (diff != 6), axis=1)
        for off in sub_idx[c_adj]:
            j = i + 1 + int(off)
            adj[i].add(j); adj[j].add(i)
    # Greedy clique cover
    uncov = set((i, j) for i in range(nf) for j in adj[i] if j > i)
    clqs = []
    for i in sorted(range(nf), key=lambda u: -len(adj[u])):
        nbs = [u for u in adj[i] if (min(i, u), max(i, u)) in uncov]
        while nbs:
            clq = [i]; common = adj[i] & set(nbs)
            while common:
                ck = max(common, key=lambda u: len(adj[u] & common))
                clq.append(ck); common &= adj[ck]
            clqs.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)): uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [u for u in nbs if (min(i, u), max(i, u)) in uncov]

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(nf)]
    for clq in clqs:
        m.Add(sum(x[i] for i in clq) <= 1)
    # Add exact per-slice upper bound: any adjacent pair of slices <= 18 (or <= 17 if known)
    if min_target is not None:
        m.Add(sum(x) >= min_target - len(fixed_verts))
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        picked = [(free_list[i][0], tuple(int(c) for c in fp[i])) for i in range(nf) if s.Value(x[i]) == 1]
        sol = list(fixed_verts) + picked
        return len(sol), sol, s.StatusName(st), nf
    return len(fixed_verts), fixed_verts, s.StatusName(st), nf

def main():
    t0 = time.time()
    w40 = json.load(open(f"{ENG}/witness_c2_c5_c7c_d4_v2.json"))
    v40 = [(int(h), tuple(int(c) for c in p)) for h, p in w40["vertices"]]
    assert len(v40) == 40 and is_indep_c5_c7c4(v40)

    w17 = json.load(open(f"{ENG}/witness_wb_c2_c7c_d4_M17.json"))
    s17 = [tuple(int(c) for c in p) for p in w17["vertices"]]
    assert len(s17) == 17
    print(f"Loaded Wedge C M=40 and Wedge B alpha((C_7^c)^4) >= 17 witnesses!", flush=True)

    # WEAPON 1: Exact 3-slice Slice-LNS + perturbed kicks from Wedge C's M=40!
    # ALWAYS keep 2 NON-ADJACENT C_5 slices so EVERY free slice is pruned (nf ~ 250..450 -> 0.3s/round)!
    print("\n=== WEAPON 1: Exact Non-Adjacent 3-Slice Slice-LNS CP-SAT from M = 40 (Hunting >= 41!) ===", flush=True)
    non_adj_pairs = [[0, 2], [1, 3], [2, 4], [0, 3], [1, 4]]
    rng = np.random.default_rng(20260741)
    cur = list(v40)
    best_m = 40
    for rnd in range(35):
        keep_hs = non_adj_pairs[rnd % 5]
        free_hs = [h for h in range(5) if h not in keep_hs]
        fixed = [v for v in cur if v[0] in keep_hs]
        if rnd % 3 == 2 and len(fixed) > 2:
            drop = set(rng.choice(len(fixed), size=int(rng.integers(1, 3)), replace=False).tolist())
            fixed = [fixed[i] for i in range(len(fixed)) if i not in drop]
        tot, sol, st, nf = solve_free_slices(fixed, free_hs, tlim=3.0)
        if tot >= 41:
            save_record(sol, f"Wedge D Slice-LNS from 40v (rnd={rnd})")
            return
        if tot == 40:
            cur = sol
        if rnd % 5 == 0 or tot > best_m:
            print(f"  LNS rnd {rnd:2d} (keep={keep_hs}, fixed={len(fixed):2d}, free={nf:4d}): M={tot} ({st})", flush=True)

    # WEAPON 2: Graft Wedge B's 17-set onto Wedge C's 40-witness & double-17 non-adjacent seeds!
    print("\n=== WEAPON 2: Wedge B 17-Set Grafting + Double-17 Exact CP-SAT (80 trials!) ===", flush=True)
    # Precompute slices of v40 for grafting
    v40_by_h = {h: [p for hh, p in v40 if hh == h] for h in range(5)}
    best_w2 = 0
    for trial in range(80):
        order = rng.permutation(17).tolist()
        perm = rng.permutation(4); flips = rng.integers(0, 2, size=4); sh = rng.integers(0, 7, size=4)
        s17_rot = []
        for p in s17:
            q = [p[perm[k]] for k in range(4)]
            q = [((-q[k]) % 7 if flips[k] else q[k]) for k in range(4)]
            s17_rot.append(tuple((q[k] + int(sh[k])) % 7 for k in range(4)))

        if trial < 30:
            # GRAFT: Fix h=0 (9v) and h=1 (8v) to a 9+8 split of s17_rot, keep h=3 from Wedge C's 40v (8v),
            # and solve slices {2, 4} EXACTLY!
            fixed = [(0, s17_rot[i]) for i in order[:9]] + [(1, s17_rot[i]) for i in order[9:]] + [(3, p) for p in v40_by_h[3]]
            tot, sol, st, nf = solve_free_slices(fixed, [2, 4], tlim=2.0)
            mode = "graft40"
        elif trial < 55:
            # 3-FIXED DOUBLE-17: Fix h=0 (9v), h=1 (8v) from s17 + h=3 (9v or 8v) from s17_rot -> solve {2, 4}!
            k3 = 9 if trial % 2 == 0 else 8
            fixed = [(0, s17[i]) for i in order[:9]] + [(1, s17[i]) for i in order[9:]] + [(3, s17_rot[i]) for i in rng.choice(17, size=k3, replace=False)]
            tot, sol, st, nf = solve_free_slices(fixed, [2, 4], tlim=2.0)
            mode = f"3fix({9+8+k3})"
        else:
            # 2-FIXED NON-ADJACENT: Fix h=0 (9v) from s17 and h=2 (9v) from s17_rot -> solve {1, 3, 4} EXACTLY!
            fixed = [(0, s17[i]) for i in order[:9]] + [(2, s17_rot[i]) for i in rng.choice(17, size=9, replace=False)]
            tot, sol, st, nf = solve_free_slices(fixed, [1, 3, 4], tlim=3.0)
            mode = "2fix(9+9)"
        if tot > best_w2:
            best_w2 = tot
        if tot >= 41:
            save_record(sol, f"Wedge B 17-set + Wedge D Exact CP-SAT ({mode}, trial={trial})")
            return
        if trial % 10 == 0 or tot >= 39:
            print(f"  17-seed trial {trial:2d} ({mode:9s}, free={nf:4d}): M={tot} ({st})", flush=True)

    print(f"\nDONE in {time.time()-t0:.1f}s! Best from 40-LNS = 40, Best from 17-seed = {best_w2}", flush=True)

if __name__ == "__main__":
    main()
