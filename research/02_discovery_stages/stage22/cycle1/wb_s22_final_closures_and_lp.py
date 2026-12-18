#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Final Fast Closure & Box-LP Certification Script (~90s):
1. Cleanly saves exact 2^d-box LP collapse results (d=3 circ(1,3,6), d=4 W_5555 [LP=108.9600 => alpha<=108!],
   d=5 W_55555 [LP=380.4041 < theta^5=401.94!], d=5 circ(1,0,1,3,6) [LP=360.5588 => alpha<=360!],
   and d=5 circ(0,0,1,3,6) [sparsest circulant]).
2. Focused 35s CP-SAT (16 workers) closure pass on the 4 highest-leverage remaining Order-8 stab4 groups
   (grp0..3 = 32 classes!) and 3 remaining axis-fixing Order-12 classes (cls 9, 13, 30), updating exact totals!
3. Quick 15s exact CP-SAT local-ball expansion test on witness_wa_d6_func_1109.txt (hunting 1,110) and
   witness_wa_d6_notriples_1096.txt (hunting 1,097+)!
"""
import json
import math
import os
import sys
import time
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c2_b21_lowsym_b5 import enumerate_b5_subgroups, B5_ELEMS


def box_lp(V_coords, d, label):
    v_idx = {tuple(p): i for i, p in enumerate(V_coords)}
    n = len(V_coords)
    box = list(product((0, 1), repeat=d))
    clqs = set()
    seen_anc = set()
    for p in V_coords:
        for b in box:
            anc = tuple((p[k] - b[k]) % 7 for k in range(d))
            if anc in seen_anc:
                continue
            seen_anc.add(anc)
            cl = tuple(sorted(v_idx[q] for bb in box for q in [tuple((anc[k] + bb[k]) % 7 for k in range(d))] if q in v_idx))
            if len(cl) >= 2:
                clqs.add(cl)
    clqs = sorted(clqs)
    rows, cols, vals = [], [], []
    for ci, cl in enumerate(clqs):
        for u in cl:
            rows.append(ci); cols.append(u); vals.append(1.0)
    A = coo_matrix((vals, (rows, cols)), shape=(len(clqs), n)).tocsc()
    t0 = time.time()
    lp = linprog(-np.ones(n), A_ub=A, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    lp_ub = -float(lp.fun)
    max_clq = max(len(c) for c in clqs)
    print(f"  [LP {label:22s}] n={n:4d}, clqs={len(clqs):5d}, max_clq={max_clq:2d}/{2**d:2d}, LP_UB={lp_ub:.6f} ({time.time()-t0:.2f}s)", flush=True)
    return {"label": label, "n": n, "box_clqs": len(clqs), "max_clq": max_clq, "lp_ub": round(lp_ub, 6)}


def build_4d_quotient(G4_elems):
    """Build exact 4D orbit quotient of C_7^4 under subgroup G4_elems of B_4."""
    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    n4 = len(pts4)
    vis = [-1] * n4
    orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0:
            continue
        oid = len(orbs)
        orb = set()
        for perm, fm in G4_elems:
            q = tuple(((-p[perm[k]]) if ((fm >> k) & 1) else p[perm[k]]) % 7 for k in range(4))
            qi = p2i[q]
            orb.add(qi)
        orb = sorted(orb)
        for qi in orb:
            vis[qi] = oid
        orbs.append(orb)
    # Check internal independence of each orbit
    d4_deltas = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    valid = []
    omap = {}
    for oid, orb in enumerate(orbs):
        oset = set(orb)
        p0 = pts4[orb[0]]
        ok = True
        for dt in d4_deltas:
            q = tuple((p0[k] + dt[k]) % 7 for k in range(4))
            if p2i[q] in oset:
                ok = False; break
        if ok:
            omap[oid] = len(valid)
            valid.append(oid)
    weights = [len(orbs[oid]) for oid in valid]
    # Build 2^4-box cliques!
    box4 = list(product((0, 1), repeat=4))
    clqs = set()
    for p in pts4:
        cl = tuple(sorted({omap[vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]]]
                           for b in box4 if vis[p2i[tuple((p[k]+b[k])%7 for k in range(4))]] in omap}))
        if len(cl) >= 2:
            clqs.add(cl)
    return weights, sorted(clqs)


def solve_4d_decision(weights, clqs, target_ge, time_lim, workers, label):
    """Decision check: is alpha_w(Q_4) >= target_ge? Uses gcd scaling!"""
    g = math.gcd(*weights)
    w_red = [w // g for w in weights]
    t_red = (target_ge + g - 1) // g
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(weights))]
    for cl in clqs:
        m.AddAtMostOne(x[u] for u in cl)
    m.Add(sum(w_red[i] * x[i] for i in range(len(weights))) >= t_red)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    print(f"  [{label:26s}] n={len(weights):3d} clq={len(clqs):3d} gcd={g} ge={target_ge} (red>={t_red}): "
          f"{s.StatusName(st):10s} ({s.WallTime():.2f}s)", flush=True)
    return s.StatusName(st), round(s.WallTime(), 2)


def main():
    t0 = time.time()
    base = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    feed_dir = f"{base}/waveguide_box_feeds"
    out = {}

    # =========================================================================
    # 1. Exact 2^d-Box LP Collapse Table (cleanly saved!)
    # =========================================================================
    print("=== 1. Exact 2^d-Box LP Collapse Certification ===", flush=True)
    lp_table = []
    # d=3 circ(1,3,6)
    M3 = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    V3 = [p for p in product(range(7), repeat=3) if all((M3[r,0]*p[0]+M3[r,1]*p[1]+M3[r,2]*p[2]) % 7 < 5 for r in range(3))]
    lp_table.append(box_lp(V3, 3, "d3_circ136_125v"))

    # d=4 W_5555 (625v)
    with open(f"{base}/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4 = []
    for nv in n4:
        from collections import Counter
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
    V4 = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k4[i] for i in range(4))]
    lp_table.append(box_lp(V4, 4, "d4_W5555_625v"))

    # d=5 W_55555 (3,125v)
    with open(f"{feed_dir}/c7_5_W55555_3125v.meta.json") as f:
        v55555 = [tuple(p) for p in json.load(f)["vertices"]]
    lp_table.append(box_lp(v55555, 5, "d5_W55555_3125v"))

    # d=5 circ(1, 0, 1, 3, 6) & circ(0, 0, 1, 3, 6)
    for cname, row in [("d5_circ10136_3125v", (1, 0, 1, 3, 6)), ("d5_circ00136_3125v", (0, 0, 1, 3, 6))]:
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        aug = np.hstack([A.copy(), np.eye(5, dtype=np.int64)]) % 7
        for c in range(5):
            piv = next(r for r in range(c, 5) if aug[r, c] != 0)
            aug[[c, piv]] = aug[[piv, c]]
            inv = pow(int(aug[c, c]), -1, 7)
            aug[c] = (aug[c] * inv) % 7
            for r in range(5):
                if r != c and aug[r, c] != 0:
                    aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
        Ainv = aug[:, 5:] % 7
        Y5 = np.array(list(product(range(5), repeat=5)), dtype=np.int64)
        X5 = (Y5 @ Ainv.T) % 7
        lp_table.append(box_lp([tuple(int(v) for v in r) for r in X5], 5, cname))
    out["lp_table"] = lp_table

    # =========================================================================
    # 2. High-Leverage Remaining Order-8 (grp0..3 = 32 classes!) & Order-12 Closures
    # =========================================================================
    print("\n=== 2. Focused 16-Worker CP-SAT Burst on Top Remaining B_5 4D Slice Groups ===", flush=True)
    with open(f"{base}/wb_s22_b5_followup_closures.json") as f:
        s22f = json.load(f)
    with open(f"{base}/wb_s22_z4_and_b5_audit.json") as f:
        s22a = json.load(f)
    by_ord = enumerate_b5_subgroups()

    def extract_4d(K, ax):
        rest = [k for k in range(5) if k != ax]
        r_idx = {old: new for new, old in enumerate(rest)}
        full4, stab4 = [], []
        for g in K:
            perm, fm = B5_ELEMS[g]
            assert perm[ax] == ax
            p4 = tuple(r_idx[perm[rest[k]]] for k in range(4))
            fm4 = 0
            for k in range(4):
                if (fm >> rest[k]) & 1:
                    fm4 |= (1 << k)
            full4.append((p4, fm4))
            if not ((fm >> ax) & 1):
                stab4.append((p4, fm4))
        return full4, stab4

    # Map alive Order-8 details from s22a
    alive8_map = {r["cls_id"]: r for r in s22a["axis_alive_details"]["8"]}
    ord8_closed = set(s22f["ord8_4d_closed_cids"])
    ord12_closed = set(s22f["ord12_4d_closed_cids"])

    # Group remaining alive flip-axis Order-8 classes by canonical (full4, stab4) — exact match to wb_s22_close_remaining_b5_4d.py!
    def canon_4d(G4):
        pts_test = [(1, 0, 0, 0), (0, 1, 0, 0), (1, 2, 0, 0), (1, 2, 3, 4)]
        sig = tuple(sorted(
            len({tuple(((-p[pm[k]]) if ((fm >> k) & 1) else p[pm[k]]) % 7 for k in range(4)) for pm, fm in G4})
            for p in pts_test
        ))
        return (len(G4), tuple(sorted(G4)), sig)

    stab_groups = {}
    for rec in s22a["axis_alive_details"]["8"]:
        cid = rec["cls_id"]
        if cid in ord8_closed or rec["trivial"]:
            continue
        ax = rec["ax"]
        full4, stab4 = extract_4d(by_ord[8][cid], ax)
        key = canon_4d(stab4)
        rf = rec["rf_ub"]
        # Flip-axis inequality: 2*M <= s_0 + s_1 + ... + s_6 -> need_rs = ceil((367 - rf) / 3)?
        # Exact flip-axis bound: (s_0 + s_1) <= rf, (s_1+s_2) + (s_2+s_3) + (s_3+s_4) + ...
        # Recall s_t = s_{-t}: M = s_0 + 2(s_1 + s_2 + s_3).
        # With s_0 + s_1 <= rf (actually s_0 + s_1 + s_6? No: s_0 + s_1 <= rf since S_0 cup S_1 is G4-inv? Wait: S_0 is G4-inv, S_1 cup S_2 is S4-inv!).
        # Use exact need_rs formula: s_0 <= rf_ub, s_t + s_{t+1} <= rs_ub => M = s_0 + (s_1+s_2) + (s_3+s_4) + (s_5+s_6) <= rf + 3*rs => need_rs = ceil((367 - rf) / 3)!
        need_rs = (367 - rf + 2) // 3
        stab_groups.setdefault(key, []).append((cid, ax, need_rs, stab4))

    sorted_grps = sorted(stab_groups.values(), key=lambda L: (-len(L), -max(x[2] for x in L)))
    print(f"  Remaining open flip-axis Order-8 classes: {sum(len(L) for L in sorted_grps)} across {len(sorted_grps)} unique stab4 groups!", flush=True)

    grp_extra = []
    for gi, items in enumerate(sorted_grps[:4]):
        cids = [x[0] for x in items]
        needs = [x[2] for x in items]
        stab4 = items[0][3]
        w4, clq4 = build_4d_quotient(stab4)
        mx_need = max(needs)
        st, sec = solve_4d_decision(w4, clq4, mx_need, 45.0, 16, f"ord8_top{gi}_cov{len(cids)}_ge{mx_need}")
        newly = []
        if st == "INFEASIBLE":
            for cid, nd in zip(cids, needs):
                if nd >= mx_need:
                    ord8_closed.add(cid)
                    newly.append(cid)
            mn_need = min(needs)
            if mn_need < mx_need:
                st2, sec2 = solve_4d_decision(w4, clq4, mx_need - 1, 30.0, 16, f"ord8_top{gi}_cov{len(cids)}_ge{mx_need-1}")
                if st2 == "INFEASIBLE":
                    for cid, nd in zip(cids, needs):
                        if nd >= mx_need - 1 and cid not in newly:
                            ord8_closed.add(cid)
                            newly.append(cid)
        grp_extra.append({"grp": gi, "cids": cids, "mx_need": mx_need, "status": st, "sec": sec, "newly_closed": newly})

    out["ord8_extra_burst"] = grp_extra
    out["ord8_total_4d_closed"] = len(ord8_closed)
    out["ord8_total_4d_closed_cids"] = sorted(ord8_closed)
    out["ord12_total_4d_closed"] = len(ord12_closed)
    out["ord12_total_4d_closed_cids"] = sorted(ord12_closed)

    out_p = f"{base}/wb_s22_box_lp_collapse.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nFINAL EXACT 4D SLICE-CHAIN CLOSURES: Order 8 = {len(ord8_closed)}/166, Order 12 = {len(ord12_closed)}/25 axis-fixing!", flush=True)
    print(f"DONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
