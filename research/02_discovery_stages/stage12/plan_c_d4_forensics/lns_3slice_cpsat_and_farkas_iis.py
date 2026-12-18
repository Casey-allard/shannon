#!/usr/bin/env python3
"""
1. Fast 3-slice CP-SAT LNS sweep (N >= 109) across diverse extreme 108-orbits
   (all 6 |Stab|=2 orbits + max_band=31 + cnt32=2 + (14,18) asymmetric orbits, melting 3 slices on ax=0 and ax=1).
2. Exact Farkas Minimal Dual Support (non-zero y_i) for N=112 Case III (F_2 + s16 -> LP=110.97 < 112)
   and N=109 (F_3 -> LP=107.40..108.65 < 109).
"""

import json
import os
import time
from itertools import product

import highspy
import numpy as np
from ortools.sat.python import cp_model

WORKDIR = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics"


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_nbr4():
    nbr = [set() for _ in range(2401)]
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        for da, db, dc, dd in product((-1, 0, 1), repeat=4):
            u = idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            if u != v:
                nbr[v].add(u)
    return nbr


NBR4 = build_nbr4()


def solve_3slice_cpsat(oid, stab, mb, c32, pts, ax, melt_slices, timeout_s=10.0):
    div = [343, 49, 7, 1][ax]
    melt_set = set(melt_slices)
    keep = [v for v in pts if ((v // div) % 7) not in melt_set]
    keep_set = set(keep)
    forb = set(keep)
    for v in keep:
        forb |= NBR4[v]
    free = sorted(set(range(2401)) - forb)
    need = 109 - len(keep)

    m = cp_model.CpModel()
    x = {v: m.NewBoolVar(f"x{v}") for v in free}
    for a, b, c, d in product(range(7), repeat=4):
        vs = [x[idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)]
              for da, db, dc, dd in product((0, 1), repeat=4)
              if idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7) in x]
        if len(vs) > 1:
            m.AddAtMostOne(vs)
    for ax2 in range(4):
        d2 = [343, 49, 7, 1][ax2]
        for t in range(7):
            k_cnt = sum(1 for v in keep if ((v // d2) % 7) in (t, (t + 1) % 7))
            vs = [x[v] for v in free if ((v // d2) % 7) in (t, (t + 1) % 7)]
            if len(vs) > 33 - k_cnt:
                m.Add(sum(vs) <= 33 - k_cnt)
    for free_ax in range(4):
        fixed = [a for a in range(4) if a != free_ax]
        for a, b, c in product(range(7), repeat=3):
            k_cnt = 0
            vs = []
            for da, db, dc, fv in product((0, 1), (0, 1), (0, 1), range(7)):
                pt = [0, 0, 0, 0]
                pt[fixed[0]] = (a + da) % 7
                pt[fixed[1]] = (b + db) % 7
                pt[fixed[2]] = (c + dc) % 7
                pt[free_ax] = fv
                u = idx4(*pt)
                if u in keep_set:
                    k_cnt += 1
                elif u in x:
                    vs.append(x[u])
            if len(vs) > 3 - k_cnt:
                m.Add(sum(vs) <= 3 - k_cnt)
    m.Add(sum(x.values()) >= need)

    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = timeout_s
    t0 = time.perf_counter()
    st = s.Solve(m)
    dt = time.perf_counter() - t0
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [v for v in free if s.Value(x[v]) == 1]
        full_pts = sorted(keep + chosen)
        for i in range(len(full_pts)):
            for j in range(i + 1, len(full_pts)):
                assert full_pts[j] not in NBR4[full_pts[i]]
        with open(os.path.join(WORKDIR, f"witness_3s_109_o{oid}_ax{ax}.txt"), "w") as fw:
            for v in full_pts:
                fw.write(f"{v}\n")
        print(f"  !!! FOUND 109 WITNESS o={oid} ax={ax} !!!", flush=True)
    return {
        "oid": oid, "stab": stab, "mb": mb, "ax": ax, "melt": list(melt_slices),
        "keep": len(keep), "free": len(free), "need": need,
        "status": s.StatusName(st), "sec": round(dt, 3), "conflicts": int(s.NumConflicts())
    }


def extract_farkas_dual_profile():
    # Take orb206_32band (32-set split 16+16 from Orbit #206 minus 1 vertex, or Orbit #9442's 32-band if any)
    # Use Orbit #9442 (|Stab|=2, max_band=32 on ax=3!) -> let's find which axis has band=32 in #9442!
    p9442 = None
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            vals = [int(x) for x in line.split()]
            if vals[0] == 9442:
                p9442 = vals[4:]
                break
    assert p9442 is not None
    # Check slice counts on all 4 axes of p9442
    ax32 = None
    for ax in range(4):
        div = [343, 49, 7, 1][ax]
        cnt = [sum(1 for v in p9442 if (v // div) % 7 == t) for t in range(7)]
        for t in range(7):
            if cnt[t] + cnt[(t + 1) % 7] == 32:
                ax32 = (ax, t, cnt[t], cnt[(t + 1) % 7])
                break
        if ax32:
            break
    print(f"Orbit #9442 32-band found at ax={ax32[0]} slices=({ax32[1]},{(ax32[1]+1)%7}) sizes=({ax32[2]},{ax32[3]})")

    # Also test exact Grid2401 dual support on p9442's F_2 and F_3!
    rows_verts = []
    rows_rhs = []
    rows_meta = []
    b_by_k = {1: 33, 2: 10, 3: 3, 4: 1}
    for k in range(1, 5):
        b = b_by_k[k]
        for mask in range(1, 16):
            if mask.bit_count() != k:
                continue
            axes = [a for a in range(4) if (mask >> a) & 1]
            for st_tup in product(range(7), repeat=k):
                st = [0, 0, 0, 0]
                for i, ax in enumerate(axes):
                    st[ax] = st_tup[i]
                ranges = [[(st[a] + d) % 7 for d in range(2)] if ((mask >> a) & 1) else list(range(7)) for a in range(4)]
                rows_verts.append([idx4(*pt) for pt in product(*ranges)])
                rows_rhs.append(float(b))
                rows_meta.append((k, mask, st_tup))

    ax, t0_b, _, _ = ax32
    div = [343, 49, 7, 1][ax]
    f2_slices = {t0_b, (t0_b + 1) % 7}
    f3_slices = {t0_b, (t0_b + 1) % 7, (t0_b + 2) % 7}

    out_lp = {}
    for label, sset, add_s16 in [("F2_bare", f2_slices, False), ("F2_slice16", f2_slices, True), ("F3_bare", f3_slices, False)]:
        fixed = [v for v in p9442 if ((v // div) % 7) in sset]
        forb = set(fixed)
        for v in fixed:
            forb |= NBR4[v]
        active = sorted(v for v in range(2401) if v not in forb and ((v // div) % 7) not in sset)
        amap = {v: i for i, v in enumerate(active)}
        nc = len(active)

        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.addCols(nc, np.ones(nc), np.zeros(nc), np.ones(nc), 0, np.array([], np.int32), np.array([], np.int32), np.array([], np.float64))
        h.maximize()
        rl, rh, starts, idxs, meta_used = [], [], [], [], []
        for vs, rhs, mt in zip(rows_verts, rows_rhs, rows_meta):
            used_fixed = sum(1 for v in vs if v in fixed)
            rem_rhs = rhs - used_fixed
            avs = [amap[v] for v in vs if v in amap]
            if avs or rem_rhs < 0:
                starts.append(len(idxs)); idxs.extend(avs)
                rl.append(-highspy.kHighsInf); rh.append(rem_rhs); meta_used.append(mt)
        if add_s16:
            for t in range(7):
                if t not in sset:
                    avs = [amap[v] for v in active if (v // div) % 7 == t]
                    starts.append(len(idxs)); idxs.extend(avs)
                    rl.append(-highspy.kHighsInf); rh.append(16.0); meta_used.append(("slice16", t))
        h.addRows(len(rl), np.array(rl), np.array(rh), len(idxs), np.array(starts, np.int32), np.array(idxs, np.int32), np.ones(len(idxs)))
        h.run()
        lp_val = len(fixed) + h.getInfo().objective_function_value
        sol = h.getSolution()
        duals = sol.row_dual
        # Check which duals < -1e-6 (for maximization <= rhs, Highs row_dual is <= 0? Check sign!)
        by_k_w = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0, "slice16": 0.0}
        by_k_n = {1: 0, 2: 0, 3: 0, 4: 0, "slice16": 0}
        # Note: verify dual sum = sum(-d * rhs)
        dsum = 0.0
        for d_val, rhs_val, mt in zip(duals, rh, meta_used):
            w = abs(d_val)
            if w > 1e-7:
                kkey = mt[0]
                by_k_w[kkey] += w * rhs_val
                by_k_n[kkey] += 1
                dsum += w * rhs_val
        # Also add column duals (upper bound x<=1)!
        col_u = sum(abs(c) for c in sol.col_dual if abs(c) > 1e-7)
        print(f"  {label:12s}: fixed={len(fixed)} active={nc} -> LP={lp_val:.4f} (dual_rows={dsum:.3f} col_ub={col_u:.3f}) | by_k_contrib={ {k: round(v,2) for k,v in by_k_w.items()} } | nnz={by_k_n}")
        out_lp[label] = {"fixed": len(fixed), "active": nc, "lp": round(lp_val, 4), "by_k_contrib": by_k_w, "nnz": by_k_n}
    return out_lp


def main():
    orbs_108 = []
    with open(os.path.join(WORKDIR, "atlas_108_orbits.txt")) as f:
        for line in f:
            parts = [int(x) for x in line.strip().split()]
            orbs_108.append((parts[0], parts[1], parts[2], parts[3], parts[4:]))

    picks = []
    picks.extend([x for x in orbs_108 if x[1] == 2][:4])
    picks.extend([x for x in orbs_108 if x[2] == 31][:4])
    picks.extend([x for x in orbs_108 if x[3] == 2][:4])

    print("=== 1. 3-Slice CP-SAT LNS Sweep Across 12 Extreme 108-Orbits (ax=0 & ax=1) ===", flush=True)
    res_3s = []
    for oid, stab, mb, c32, pts in picks:
        for ax, melt in [(0, (0, 1, 2)), (1, (2, 3, 4))]:
            r = solve_3slice_cpsat(oid, stab, mb, c32, pts, ax, melt, timeout_s=10.0)
            res_3s.append(r)
            print(f"  3s o={oid:5d} (st={stab},mb={mb}) ax={ax}: keep={r['keep']} free={r['free']:3d} need={r['need']:2d} -> {r['status']:10s} ({r['sec']:.2f}s) conf={r['conflicts']}", flush=True)

    print("\n=== 2. Farkas Dual Support on Orbit #9442 32-Band F_2 & F_3 ===", flush=True)
    lp_out = extract_farkas_dual_profile()

    with open(os.path.join(WORKDIR, "lns_3slice_and_farkas_iis.json"), "w") as f:
        json.dump({"lns_3slice": res_3s, "farkas_9442": lp_out}, f, indent=2)
    print("Saved lns_3slice_and_farkas_iis.json!", flush=True)


if __name__ == "__main__":
    main()
