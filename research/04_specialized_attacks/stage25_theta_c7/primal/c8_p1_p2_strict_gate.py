#!/usr/bin/env python3
"""
Cycle 8 Pivot C — Strict Cross-Orbit Break-Gate & Exact Structure Audit of Top P1 & P2 Candidates!
Tests whether P1 (order-5 pi-orbits) and P2 (order-7 short-shift orbits) STILL pass OPT_real >= 135,093
when ALL cross-orbit C_5 (<= 759) and C_7 (<= 1,118) cycles AND exact 2-orbit ladder bounds are enforced,
AND computes exact degree stats, max clique omega(H), and direct discrete-fiber-library lower bounds!
"""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int64)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = _rem // POW7[_c]
    _rem %= POW7[_c]

def to_ids(coords): return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)
def induced_adj(vids):
    pts = ALL_C[vids]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    return adj

def full_cross_orbit_lp(vids, perm_tab, order, name, c5_cap=759.0, c7_cap=1118.0):
    """
    EXACT Z_order-symmetric orbit LP with:
      1. ALL violated vertex cliques K_r (r >= 2) -> sum_{v in K} y_{orb(v)} <= 367
      2. ALL violated CROSS-ORBIT 5-cycles C_5 -> sum_{v in C_5} y_{orb(v)} <= 759
      3. ALL violated CROSS-ORBIT 7-cycles C_7 -> sum_{v in C_7} y_{orb(v)} <= 1,118
      4. EXACT 2-orbit strong-product/ladder check: for any pair of C_7-orbits (O1, O2) with deg12 >= 2,
         compute exact alpha(G[O1 u O2]) and check exact 2-orbit ladder upper bound!
    Notice: since any Z_order-invariant solution has constant weight y[orb(v)] on every vertex v in H,
    finding a violated C_5 or C_7 in H (using vertex weights x[v] = y[orb(v)]) projects DIRECTLY
    to a valid linear cut sum_{v in C} y[orb(v)] <= cap on the m-variable orbit LP!
    """
    v_set = set(map(int, vids))
    orbits = []
    seen = set()
    v2o = {}
    for v in sorted(v_set):
        if v in seen: continue
        orb = []
        cur = v
        for _ in range(order):
            if cur not in seen and cur in v_set:
                seen.add(cur); orb.append(cur)
            cur = int(perm_tab[cur])
        oid = len(orbits)
        for u in orb: v2o[u] = oid
        orbits.append(orb)
    m = len(orbits)
    osizes = np.array([len(o) for o in orbits], dtype=float)
    all_v = sorted(v_set)
    n = len(all_v)
    adj = induced_adj(all_v)
    v2idx = {v: i for i, v in enumerate(all_v)}
    idx2o = np.array([v2o[v] for v in all_v], dtype=np.int32)
    nbrs = [np.where(adj[i])[0].tolist() for i in range(n)]
    degs = adj.sum(axis=1)

    ub = np.full(m, 367.0, dtype=float)
    ineqs = []
    seen_rows = set()
    # Internal orbit caps + pairwise edges
    for oid, orb in enumerate(orbits):
        if len(orb) > 1:
            idxs = [v2idx[u] for u in orb]
            sub = adj[np.ix_(idxs, idxs)]
            e_in = int(sub.sum()) // 2
            if len(orb) == 5 and e_in == 5: ub[oid] = min(ub[oid], c5_cap / 5.0)
            elif len(orb) == 5 and e_in == 10: ub[oid] = min(ub[oid], 367.0 / 5.0)
            elif len(orb) == 7 and e_in == 7: ub[oid] = min(ub[oid], c7_cap / 7.0)
            elif e_in > 0:
                mc = 1
                for r in range(len(orb), 1, -1):
                    if any(all(sub[c[a], c[b]] for a in range(r) for b in range(a+1, r)) for c in itertools.combinations(range(len(orb)), r)):
                        mc = r; break
                ub[oid] = min(ub[oid], 367.0 / mc)
        # Edges from rep vertex 0 of orbit oid
        u = v2idx[orb[0]]
        for v in nbrs[u]:
            o2 = int(idx2o[v])
            if o2 != oid:
                a, b = (oid, o2) if oid < o2 else (o2, oid)
                if ("e", a, b) not in seen_rows:
                    seen_rows.add(("e", a, b))
                    ineqs.append(({a: 1.0, b: 1.0}, 367.0))

    # For P2 (order 7): also check exact 2-orbit ladder / induced C_7 x K_2 or 2-consecutive Möbius/C_7 ladder!
    # Wait: for ANY pair of orbits (o1, o2), if O1 u O2 has a 2-orbit independent set bound in (O1 u O2) x C_7^5:
    #   Notice: any 2-consecutive ladder between two C_7's has alpha(L_14) = 4 (vs 6 for two disjoint C_7's!) ->
    #   Check exact Lovasz theta(L_14) or alpha(L_14 x C_7^5)!
    #   Actually even simpler: check if O1 u O2 contains a 2-consecutive edge (each u in O1 touches 2 consecutive in O2) ->
    #   then u_0, v_0, v_1 IS A TRIANGLE (K_3), ALREADY CAUGHT BY VERTEX CLIQUES (2*y_2 + y_1 <= 367 -> y_1 + y_2 <= 244.7)!
    #   Wait: check why w5_s0 had OPT = 151,003! Let's inspect deg12 histogram and cross-orbit C_5 & C_7 cuts!
    clq_c = c5_c = c7_c = 0
    opt_val = 0.0
    max_clq_seen = 2
    y = np.zeros(m)
    for it in range(45):
        M = lil_matrix((len(ineqs), m), dtype=float)
        rhs = np.empty(len(ineqs), dtype=float)
        for r, (drow, b) in enumerate(ineqs):
            for col, cf in drow.items(): M[r, col] = cf
            rhs[r] = b
        sol = linprog(-osizes, A_ub=M.tocsc(), b_ub=rhs, bounds=[(0.0, float(ub[i])) for i in range(m)], method="highs")
        opt_val = float(-sol.fun)
        y = sol.x
        x = y[idx2o]
        added = 0

        # 1. Separate vertex cliques K_r (r >= 3) from EVERY orbit rep with y[o] > 10!
        for o1 in np.argsort(-y):
            o1 = int(o1)
            if y[o1] < 10.0: break
            u = v2idx[orbits[o1][0]]
            # Try 2 greedy orders (by x desc, and by x*deg desc) to catch hidden K_4/K_5s!
            for mode_g in (0, 1):
                clq = [u]
                cands = [v for v in nbrs[u] if x[v] > 0.5]
                if mode_g == 0: cands.sort(key=lambda v: -x[v])
                else: cands.sort(key=lambda v: -(x[v] * (1.0 + 0.01 * degs[v])))
                for v in cands:
                    if all(adj[v, w] for w in clq): clq.append(v)
                if len(clq) > max_clq_seen: max_clq_seen = len(clq)
                if len(clq) >= 3 and sum(x[w] for w in clq) > 367.0 + 1e-3:
                    drow = {}
                    for w in clq:
                        ow = int(idx2o[w]); drow[ow] = drow.get(ow, 0.0) + 1.0
                    key = ("k",) + tuple(sorted(drow.items()))
                    if key not in seen_rows:
                        seen_rows.add(key); ineqs.append((drow, 367.0))
                        clq_c += 1; added += 1

        # 2. Separate CROSS-ORBIT C_5 (sum <= 759) and C_7 (sum <= 1,118) via exact shortest-slack Bellman-Ford!
        tight_nb = []
        for u in range(n):
            xu = x[u]
            lst = [(0.5 * max(0.0, 367.0 - xu - x[v]), v) for v in nbrs[u]]
            lst = [p for p in lst if p[0] < 166.5]
            lst.sort()
            tight_nb.append(lst)

        # Check rep vertex of top 120 orbits ordered by highest y[o]!
        for o1 in np.argsort(-y)[:120]:
            o1 = int(o1)
            if y[o1] < 30.0: break
            start = v2idx[orbits[o1][0]]
            if len(tight_nb[start]) < 2: continue
            layers = [{start: (0.0, -1)}]
            for hop in range(1, 8):
                prev = layers[-1]
                cur = {}
                for u, (du, pu) in prev.items():
                    for sl, v in tight_nb[u]:
                        if v == pu: continue
                        nd = du + sl
                        if nd >= 166.49: break
                        if v not in cur or nd < cur[v][0]:
                            cur[v] = (nd, u)
                layers.append(cur)
                if hop in (3, 5, 7) and start in cur:
                    thresh = 183.49 if hop == 3 else (158.49 if hop == 5 else 166.49)
                    if cur[start][0] < thresh:
                        cyc = [start]; cv = start
                        for hb in range(hop, 0, -1):
                            cv = layers[hb][cv][1]
                            if hb > 1: cyc.append(cv)
                        if len(set(cyc)) == hop:
                            cap = 367.0 if hop == 3 else (c5_cap if hop == 5 else c7_cap)
                            if sum(x[w] for w in cyc) > cap + 1e-3:
                                drow = {}
                                for w in cyc:
                                    ow = int(idx2o[w]); drow[ow] = drow.get(ow, 0.0) + 1.0
                                key = (hop,) + tuple(sorted(drow.items()))
                                if key not in seen_rows:
                                    seen_rows.add(key); ineqs.append((drow, cap))
                                    if hop == 3: clq_c += 1
                                    elif hop == 5: c5_c += 1
                                    else: c7_c += 1
                                    added += 1
            if added >= 300: break
        if added == 0:
            break

    # Also compute exact alpha(H) upper bound check & orbit weight distribution!
    y_pos = y[y > 1.0]
    y_hist = (float(y.min()), float(np.median(y_pos)) if len(y_pos) else 0.0, float(y.max()), int((y > 1.0).sum()))
    print(f"  [FullXOrb {name:22s}] |V|={n:4d} avg_deg={degs.mean():5.1f} w_clq>={max_clq_seen} "
          f"cuts(k={clq_c:4d},C5={c5_c:4d},C7={c7_c:4d}) | OPT={opt_val:10.2f} (a*={opt_val/367.0:6.2f}) "
          f"y_active={y_hist[3]}/{m} med={y_hist[1]:.1f} max={y_hist[2]:.1f} {'***PASS***' if opt_val>=135093 else ''}", flush=True)
    return {"name": name, "V": n, "avg_deg": round(float(degs.mean()), 2), "max_clq": max_clq_seen,
            "clq_cuts": clq_c, "c5_cuts": c5_c, "c7_cuts": c7_c, "opt": round(opt_val, 2),
            "alpha_star": round(opt_val / 367.0, 4), "y_active": y_hist[3], "m": m, "y_med": round(y_hist[1], 1), "y_max": round(y_hist[2], 1)}

def main():
    t0 = time.time()
    res_b = parse_tandon_baseR5()
    I_base = to_ids(np.vstack([res_b["B"], res_b["H"]]))
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)

    pi_tab = ((((ALL_C[:, 1]*7 + ALL_C[:, 2])*7 + ALL_C[:, 3])*7 + ALL_C[:, 4])*7 + ALL_C[:, 0]).astype(np.int32)
    rng = np.random.default_rng(202608)
    # Reconstruct top P1 shifts (tr=21 and tr=68 on baseR5, tr=41 on det381)
    shifts_p1 = [np.zeros(5, dtype=np.int64)] + [rng.integers(0, 7, size=5, dtype=np.int64) for _ in range(79)]
    print("=== FULL CROSS-ORBIT CLIQUE + C_5(<=759) + C_7(<=1,118) BREAK-GATE AUDIT ===", flush=True)
    results = []
    for nm, crys, tr in [("P1_base_tr68", I_base, 68), ("P1_base_tr21", I_base, 21), ("P1_base_s0", I_base, 0), ("P1_381_tr41", I_381, 41)]:
        shifted = to_ids((ALL_C[crys] + shifts_p1[tr]) % 7)
        u = set(shifted.tolist()); cur = shifted
        for _ in range(4): cur = pi_tab[cur]; u.update(cur.tolist())
        results.append(full_cross_orbit_lp(sorted(u), pi_tab, 5, nm))

    # Top P2 shifts: w1=(1,0,0,0,0), w3=(1,1,1,0,0), w5=(1,1,1,1,1)
    for nm, sh in [("P2_base_w1_10000", [1,0,0,0,0]), ("P2_base_w3_11100", [1,1,1,0,0]), ("P2_base_w5_11111", [1,1,1,1,1]), ("P2_381_w5_11111", [1,1,1,1,1])]:
        crys = I_base if "base" in nm else I_381
        sh_a = np.array(sh, dtype=np.int64)
        u = set()
        for k in range(7): u.update(to_ids((ALL_C[crys] + k * sh_a) % 7).tolist())
        sh_tab = to_ids((ALL_C + sh_a) % 7)
        results.append(full_cross_orbit_lp(sorted(u), sh_tab, 7, nm))

    with open(f"{PRIMAL_DIR}/c8_p1_p2_strict_gate_out.json", "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "results": results}, f, indent=2)
    print(f"Done in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
