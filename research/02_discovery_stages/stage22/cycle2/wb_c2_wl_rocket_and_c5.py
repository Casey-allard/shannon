#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Rocket Strike):
1. Exploit our discovery that W_L = circ(1,3,6) (125v, alpha=33, theta=34.136) gives:
   - C_5 ⊠ W_L (625v, sqrt(5)*theta = 76.33 > 75!)
   - C_5 ⊠ W_55 (875v, 2-plane d=3 waveguide, alpha=33, theta=35.397 => sqrt(5)*theta = 79.15 >> 75!)
   - C_5 ⊠ C_7^3 (1,715v, sqrt(5)*theta = 81.66 >> 75!)
   Hunt |S| >= 75 (=> alpha(C_7^6) >= 1,125!) OR unbalanced |S|=74 with exact I_5 quadratic lift max_t |S_t| >= 1,110!
2. Push W_L ⊠ W_L (15,625v = 5^6, avg_deg = 78.57 — already hit 1,090 COLD in 2.3s & 1,095 min_E=1 in 10s!)
   climbing 1,090 -> 1,095 -> 1,100 -> 1,110, AND build & test its compact Z_3-diagonal (5,215v) and
   Z_3 x Z_3 (~1,745v) quotients + export feeds to research/02_discovery_stages/stage22/cycle2/feeds/ for @wave27-gpu-forge!
"""
import json
import math
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np


def c5_quadratic_lift_stats(sol_indices, n_base):
    """Exact I_5 quadratic lift of IS S subset C_5 ⊠ G (n_base vertices per C_5 slice):
       For each t in Z_5, S_t = {(x, y) : exists a in Z_5 with (a, x) in S and (2a + t, y) in S}?
       Wait: C_5 is self-complementary via phi(a) = 2*a mod 5 (edges 0~1 <-> non-edges 0~2)!
       For ANY shift t in Z_5, define L_t = {(x, y) in G x G : exists a in Z_5 with (a, x) in S and (2a + t, y) in S}!
       Wait: CHECK INDEPENDENCE OF L_t in G ⊠ G!
       Suppose (x, y), (x', y') in L_t are distinct:
         (a, x), (2a+t, y) in S  and  (b, x'), (2b+t, y') in S.
       - If a == b: then 2a+t == 2b+t. If x != x', (a, x) not~ (a, x') => x not~ x'! If x == x', y != y' => y not~ y'!
       - If d_{C_5}(a, b) == 1: then (a, x) not~ (b, x') in C_5 ⊠ G => x != x' AND x not~_G x'!
       - If d_{C_5}(a, b) == 2: then d_{C_5}(2a+t, 2b+t) == 1 => (2a+t, y) not~ (2b+t, y') => y != y' AND y not~_G y'!
       IN ALL CASES (x, y) not~_{G ⊠ G} (x', y')!
       And what is |L_t|? Since sets A_a = {x : (a, x) in S} are PAIRWISE DISJOINT across a? NO!
       A_a and A_{a+2} CAN OVERLAP! Wait: if x in A_a cap A_b (a != b), then d_{C_5}(a, b) == 2, so 2a+t and 2b+t have d == 1,
       so A_{2a+t} and A_{2b+t} ARE STRICTLY DISJOINT!!
       Therefore the 5 product blocks A_a x A_{2a+t} (a = 0..4) are **100% PAIRWISE DISJOINT**!!
       Wait: CHECK THAT!! Can (x, y) belong to BOTH A_a x A_{2a+t} AND A_b x A_{2b+t} for a != b?!
       - If d_{C_5}(a, b) == 1: A_a and A_b are disjoint (since (a,x)~(b,x)), impossible!
       - If d_{C_5}(a, b) == 2: d_{C_5}(2a+t, 2b+t) == 1, so A_{2a+t} and A_{2b+t} are disjoint, impossible!
       SO |L_t| = sum_{a=0}^4 |A_a| * |A_{(2a + t) % 5}| EXACTLY!!
       And sum_{t=0}^4 |L_t| = (sum_a |A_a|)^2 = |S|^2 => max_t |L_t| >= ceil(|S|^2 / 5)!!
    """
    cnts = [0] * 5
    for idx in sol_indices:
        cnts[idx // n_base] += 1
    lifts = [sum(cnts[a] * cnts[(2 * a + t) % 5] for a in range(5)) for t in range(5)]
    return cnts, lifts, max(lifts)


def build_c5_product_graph(V_base, d):
    n_b = len(V_base)
    arr = np.array(V_base, dtype=np.int32)
    diff = np.minimum((arr[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - arr[:, None, :]) % 7)
    adj_b = (diff.max(axis=2) <= 1)
    np.fill_diagonal(adj_b, False)
    edges = []
    for c in range(5):
        # Same slice
        us, vs = np.nonzero(np.triu(adj_b, k=1))
        for u, v in zip(us.tolist(), vs.tolist()):
            edges.append((c * n_b + u, c * n_b + v))
        # Adjacent C_5 slices (cp > c)
        for cp in ((c + 1) % 5, (c + 4) % 5):
            if cp > c:
                for i in range(n_b):
                    edges.append((c * n_b + i, cp * n_b + i))
                us2, vs2 = np.nonzero(adj_b)
                for u, v in zip(us2.tolist(), vs2.tolist()):
                    edges.append((c * n_b + u, cp * n_b + v))
    return 5 * n_b, edges


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    feed_dir = os.path.join(c2_dir, "feeds")
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb2"
    os.makedirs(feed_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)
    sf_bin = os.path.join(tmp_dir, "sf_graph_c2")
    assert os.path.isfile(sf_bin)
    out = {}

    # =========================================================================
    # 1. C_5 ⊠ W_L (625v), C_5 ⊠ W_55 (875v), C_5 ⊠ C_7^3 (1,715v) -> d=6 >= 1,110!
    # =========================================================================
    print("=== 1. C_5 ⊠ d=3 WAVEGUIDE BOXES & C_7^3 (targeting |S|>=75 or max_t |L_t| >= 1,110!) ===", flush=True)
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    W_55 = [p for p in V3 if ((p[0]+p[1]+3*p[2]) % 7 in (0,1,2,3,6)) and ((p[0]+4*p[1]+p[2]) % 7 in (0,1,4,5,6))]
    assert len(W_L) == 125 and len(W_55) == 175

    c5_d3_res = []
    for name, Vb, targets in [
        ("C5_x_WL_625v", W_L, [73, 74, 75]),
        ("C5_x_W55_875v", W_55, [73, 74, 75]),
        ("C5_x_C7_3_1715v", V3, [73, 74, 75]),
    ]:
        nv, edges = build_c5_product_graph(Vb, 3)
        gp = os.path.join(tmp_dir, f"{name}.g")
        with open(gp, "w") as f:
            f.write(f"{nv} {len(edges)}\n")
            for u, v in edges: f.write(f"{u} {v}\n")
        print(f"  [{name}] N={nv}, |E|={len(edges):,}, avg_deg={2*len(edges)/nv:.2f}", flush=True)
        rec = {"name": name, "n": nv, "edges": len(edges), "runs": []}
        for M in targets:
            op = os.path.join(tmp_dir, f"{name}_M{M}.out")
            r = subprocess.run([sf_bin, gp, op, str(M), "8", "8000"], capture_output=True, text=True, check=True)
            with open(op) as f:
                me = int(f.readline().strip())
                sol = [int(line.strip()) for line in f if line.strip()]
            lift_info = ""
            if me == 0:
                cnts, lifts, mx = c5_quadratic_lift_stats(sol, len(Vb))
                lift_info = f" slices={cnts} max_L_t={mx}"
                if mx >= 1110:
                    print(f"  *** PRIMAL WORLD RECORD alpha(C_7^6) >= {mx} VIA {name} (M={M})!! ***", flush=True)
                    # Reconstruct & save exact d=6 witness!
                    t_best = lifts.index(mx)
                    by_s = [[] for _ in range(5)]
                    for idx in sol: by_s[idx // len(Vb)].append(Vb[idx % len(Vb)])
                    pts6 = [x + y for a in range(5) for x in by_s[a] for y in by_s[(2*a + t_best) % 5]]
                    wp = os.path.join(c2_dir, f"WORLD_RECORD_d6_from_{name}_M{len(pts6)}.txt")
                    with open(wp, "w") as wf:
                        for p in sorted(pts6): wf.write(" ".join(map(str, p)) + "\n")
            print(f"    M={M}: {r.stdout.strip()}{lift_info}", flush=True)
            rec["runs"].append({"M": M, "out": r.stdout.strip(), "min_E": me, "lift": lift_info})
            if me > 0 and M == 74:
                break
        c5_d3_res.append(rec)
    out["c5_d3"] = c5_d3_res

    # =========================================================================
    # 2. W_L ⊠ W_L (15,625v) Deep Push + Z_3-Diagonal (5,215v) & Z_3xZ_3 (1,745v) Quotients!
    # =========================================================================
    print("\n=== 2. W_L ⊠ W_L (15,625v, avg_deg=78.57) DEEP PUSH & SYMMETRY QUOTIENTS ===", flush=True)
    wL_arr = np.array(W_L, dtype=np.int32)
    diff_x = np.minimum((wL_arr[:, None, :] - wL_arr[None, :, :]) % 7, (wL_arr[None, :, :] - wL_arr[:, None, :]) % 7)
    adj_x = (diff_x.max(axis=2) <= 1)  # closed nbrs
    # Export W_L ⊠ W_L full 15,625v .qgraph + .meta.json!
    eu_l, ev_l = [], []
    for xi in range(125):
        for xj in np.nonzero(adj_x[xi])[0]:
            if xj < xi: continue
            ad = adj_x if xi != xj else np.triu(adj_x, k=1)
            us, vs = np.nonzero(ad)
            eu_l.append(xi * 125 + us)
            ev_l.append(xj * 125 + vs)
    eu = np.concatenate(eu_l); ev = np.concatenate(ev_l)
    ne = len(eu)
    qp_full = os.path.join(feed_dir, "c7_6_WL_x_WL_15625v.qgraph")
    mp_full = os.path.join(feed_dir, "c7_6_WL_x_WL_15625v.meta.json")
    with open(qp_full, "w") as f:
        f.write(f"15625 {ne} 0 1\n")
        f.write(" ".join(["1"] * 15625) + "\n")
        for u, v in zip(eu.tolist(), ev.tolist()): f.write(f"{u} {v}\n")
    verts6 = [list(W_L[i]) + list(W_L[j]) for i in range(125) for j in range(125)]
    with open(mp_full, "w") as f:
        json.dump({"name": "c7_6_WL_x_WL_15625v", "d": 6, "n_vertices": 15625, "n_edges": ne,
                   "avg_deg": round(2*ne/15625, 3), "vertices": verts6}, f)
    print(f"  Exported c7_6_WL_x_WL_15625v: N=15,625, |E|={ne:,}, avg_deg={2*ne/15625:.3f}", flush=True)

    # Build Z_3-diagonal quotient (cyclic shift of x and y simultaneously: (x0,x1,x2,y0,y1,y2) -> (x1,x2,x0,y1,y2,y0))
    # AND Z_3 x Z_3 quotient!
    wL_idx = {p: i for i, p in enumerate(W_L)}
    rot = [wL_idx[(p[1], p[2], p[0])] for p in W_L]
    for qname, gens in [
        ("c7_6_WL_x_WL_Z3diag", lambda i, j: [(i, j), (rot[i], rot[j]), (rot[rot[i]], rot[rot[j]])]),
        ("c7_6_WL_x_WL_Z3xZ3", lambda i, j: [(a, b) for a in (i, rot[i], rot[rot[i]]) for b in (j, rot[j], rot[rot[j]])]),
    ]:
        vis = [-1] * 15625
        orbs = []
        for idx in range(15625):
            if vis[idx] >= 0: continue
            oid = len(orbs)
            i, j = divmod(idx, 125)
            orb = sorted({a * 125 + b for a, b in gens(i, j)})
            for z in orb: vis[z] = oid
            orbs.append(orb)
        # Check internal independence of each orbit!
        valid = []
        omap = {}
        for oid, orb in enumerate(orbs):
            i0, j0 = divmod(orb[0], 125)
            ok = True
            for z in orb[1:]:
                i1, j1 = divmod(z, 125)
                if adj_x[i0, i1] and adj_x[j0, j1]:
                    ok = False; break
            if ok:
                omap[oid] = len(valid); valid.append(oid)
        qn = len(valid)
        qw = [len(orbs[oid]) for oid in valid]
        qadj = [set() for _ in range(qn)]
        for qi, oid in enumerate(valid):
            i0, j0 = divmod(orbs[oid][0], 125)
            for i1 in np.nonzero(adj_x[i0])[0]:
                for j1 in np.nonzero(adj_x[j0])[0]:
                    if i1 == i0 and j1 == j0: continue
                    qj = omap.get(vis[int(i1) * 125 + int(j1)])
                    if qj is not None and qj != qi:
                        qadj[qi].add(qj); qadj[qj].add(qi)
        qe = [(u, v) for u in range(qn) for v in qadj[u] if u < v]
        qp = os.path.join(feed_dir, f"{qname}_{qn}v.qgraph")
        mp = os.path.join(feed_dir, f"{qname}_{qn}v.meta.json")
        order_g = max(qw)
        with open(qp, "w") as f:
            f.write(f"{qn} {len(qe)} 0 {order_g}\n")
            f.write(" ".join(map(str, qw)) + "\n")
            for u, v in qe: f.write(f"{u} {v}\n")
        with open(mp, "w") as f:
            json.dump({"name": f"{qname}_{qn}v", "d": 6, "order": order_g, "n_orbs": qn,
                       "n_edges": len(qe), "avg_deg": round(2*len(qe)/qn, 3),
                       "weights": qw, "orbits": [[list(W_L[z//125]) + list(W_L[z%125]) for z in orbs[oid]] for oid in valid]}, f)
        print(f"  Exported {qname}_{qn}v: N={qn}, w_hist={dict(sorted(Counter(qw).items()))}, |E|={len(qe):,}, avg_deg={2*len(qe)/qn:.2f}", flush=True)
        # Quick 8s cold CPU test on full-weight orbits!
        fw_ids = [qi for qi in range(qn) if qw[qi] == order_g]
        fmap = {qi: idx for idx, qi in enumerate(fw_ids)}
        fe = [(fmap[u], fmap[v]) for u, v in qe if u in fmap and v in fmap]
        gp_q = os.path.join(tmp_dir, f"{qname}.g")
        with open(gp_q, "w") as f:
            f.write(f"{len(fw_ids)} {len(fe)}\n")
            for u, v in fe: f.write(f"{u} {v}\n")
        tgt_q = (1110 + order_g - 1) // order_g
        for mq in [tgt_q - 4, tgt_q - 2, tgt_q]:
            op_q = os.path.join(tmp_dir, f"{qname}_M{mq}.out")
            rq = subprocess.run([sf_bin, gp_q, op_q, str(mq), "8", "8000"], capture_output=True, text=True, check=True)
            print(f"    [{qname} COLD M={mq} (-> {mq*order_g}v)] {rq.stdout.strip()}", flush=True)

    # Also push full asymmetric W_L ⊠ W_L (15,625v) with 8 threads for 20s at M=1,095, 1,100, 1,110!
    gp_wl2 = os.path.join(tmp_dir, "chiral_Periodic_LLLLLLL_no_shift.g")
    wl2_runs = []
    for M in [1095, 1100, 1105, 1110]:
        op_w = os.path.join(tmp_dir, f"wl2_M{M}.out")
        rw = subprocess.run([sf_bin, gp_wl2, op_w, str(M), "8", "15000"], capture_output=True, text=True, check=True)
        print(f"  [W_L ⊠ W_L (15,625v) COLD M={M}] {rw.stdout.strip()}", flush=True)
        wl2_runs.append({"M": M, "out": rw.stdout.strip()})
        if "min_E=0" in rw.stdout and M >= 1095:
            with open(op_w) as f:
                _ = f.readline()
                sol = [int(line.strip()) for line in f if line.strip()]
            pts = [W_L[z // 125] + W_L[z % 125] for z in sol]
            wp = os.path.join(c2_dir, f"witness_WL_x_WL_cold_M{M}.txt")
            with open(wp, "w") as wf:
                for p in sorted(pts): wf.write(" ".join(map(str, p)) + "\n")
            print(f"    SAVED VERIFIED COLD {M}-IS INSIDE W_L ⊠ W_L -> {wp}!", flush=True)
        if "min_E=0" not in rw.stdout and M >= 1100:
            break
    out["wl2_push"] = wl2_runs

    out_p = os.path.join(c2_dir, "wb_c2_wl_rocket_and_c5.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
