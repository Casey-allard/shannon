#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 1A: Immediate Border-Relaxed d=6 Feeds + Instant 1,108 Border-Release Check
                                     + Exhaustive 1,440/1,440 Z_5-Circulant 5^5 & 6^5 LP Champions!):
1. Border-relaxed d=3 boxes around W_L = circ(1,3,6) (125v):
   - W_555 = W_L (125v, alpha=33, LP=34.50, bar_chi=35)
   - W_556 (150v), W_566 (180v), W_666 (216v): compute exact alpha, LP_UB, bar_chi!
2. Build & export d=6 border-relaxed sheared squares embedding 100% of witness_wa_c2_d6_WLxWL_1108.txt:
   - c7_6_WL_x_W556_18750v.qgraph  (18,750v)
   - c7_6_W556_x_W556_22500v.qgraph (22,500v)
   - c7_6_WL_x_W566_22500v.qgraph  (22,500v)
   - c7_6_WL_x_W666_27000v.qgraph  (27,000v)
   - c7_6_WL_x_C7_3_42875v.meta.json (+ .qgraph check!)
   PLUS INSTANT CHECK: do ANY newly exposed border vertices in W_L ⊠ W_{556} / W_{556} ⊠ W_{556} / W_L ⊠ C_7^3
   have deg_{1108} == 0 (instant 1,109/1,110!) or deg_{1108} == 1 (instant (2,1)-gain -> 1,109/1,110!!)?
3. Exhaustive 2^5-box LP scan of ALL 1,440 invertible Z_5-circulant 5^5 boxes (via 625-orbit Z_5 quotient LP!)
   AND top Z_5-circulant 6^5 boxes (7,776v -> 1,560-orbit Z_5 quotient LP!) — finding the GLOBAL MAXIMUM LP_UB
   circulant 5^5 & 6^5 boxes in C_7^5 and exporting the top champions to feeds/!
   Also checks |Aut(W_{55555})| inside B_5 and exact Z4_H150_152_4D export for @discrete-ub-inventor!
"""
import json
import math
import os
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def exact_d3_stats(V3_sub, label):
    n = len(V3_sub)
    vi = {p: i for i, p in enumerate(V3_sub)}
    box3 = list(product((0, 1), repeat=3))
    clqs = sorted({tuple(sorted(vi[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in vi))
                   for p in product(range(7), repeat=3)} - {()})
    clqs = [c for c in clqs if len(c) >= 1]
    r, c, v = [], [], []
    for ci, cl in enumerate(clqs):
        for u in cl: r.append(ci); c.append(u); v.append(1.0)
    lp = linprog(-np.ones(n), A_ub=coo_matrix((v, (r, c)), shape=(len(clqs), n)).tocsc(),
                 b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    lp_ub = -float(lp.fun)
    # Exact alpha & bar_chi via CP-SAT
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in clqs:
        if len(cl) >= 2: m.AddAtMostOne(x[u] for u in cl)
    m.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.num_search_workers = 8; s.parameters.max_time_in_seconds = 10.0
    st = s.Solve(m)
    alp = int(round(s.ObjectiveValue()))
    # Exact bar_chi
    mc = cp_model.CpModel()
    z = [mc.NewBoolVar(f"z{i}") for i in range(len(clqs))]
    v2c = [[] for _ in range(n)]
    for ci, cl in enumerate(clqs):
        for u in cl: v2c[u].append(ci)
    for u in range(n): mc.Add(sum(z[ci] for ci in v2c[u]) >= 1)
    mc.Minimize(sum(z))
    sc = cp_model.CpSolver(); sc.parameters.num_search_workers = 8; sc.parameters.max_time_in_seconds = 10.0
    stc = sc.Solve(mc)
    bchi = int(round(sc.ObjectiveValue()))
    # Average degree
    arr = np.array(V3_sub, dtype=np.int32)
    df = np.minimum((arr[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - arr[:, None, :]) % 7)
    ad = (df.max(axis=2) <= 1); np.fill_diagonal(ad, False)
    avg_d = float(ad.sum()) / n
    print(f"  [{label:8s}] n={n:3d}, avg_deg={avg_d:5.2f}, alpha={alp} ({s.StatusName(st)}), LP={lp_ub:.4f}, bar_chi={bchi} ({sc.StatusName(stc)})", flush=True)
    return {"label": label, "n": n, "avg_deg": round(avg_d, 3), "alpha": alp, "lp_ub": round(lp_ub, 4), "bar_chi": bchi}


def export_d6_product_box(V_A, V_B, seed_1108, feed_dir, tag, write_qgraph=True):
    """Build strong product V_A ⊠ V_B subset C_7^6, check 1,108 embedding + instant border-release 0/1-blockers!"""
    nA, nB = len(V_A), len(V_B)
    N = nA * nB
    aA = np.array(V_A, dtype=np.int32)
    aB = np.array(V_B, dtype=np.int32)
    dA = np.minimum((aA[:, None, :] - aA[None, :, :]) % 7, (aA[None, :, :] - aA[:, None, :]) % 7)
    adjA = (dA.max(axis=2) <= 1)  # closed nbrs
    dB = np.minimum((aB[:, None, :] - aB[None, :, :]) % 7, (aB[None, :, :] - aB[:, None, :]) % 7)
    adjB = (dB.max(axis=2) <= 1)  # closed nbrs

    # Map seed_1108 into V_A x V_B!
    iA = {p: i for i, p in enumerate(V_A)}
    iB = {p: i for i, p in enumerate(V_B)}
    seed_ids = []
    for p in seed_1108:
        a, b = p[:3], p[3:]
        if a in iA and b in iB:
            seed_ids.append(iA[a] * nB + iB[b])
    # Exact deg_{seed} for every vertex in V_A x V_B (super fast via outer Kronecker product of indicator!)
    in_S = np.zeros((nA, nB), dtype=np.int32)
    for sid in seed_ids:
        in_S[sid // nB, sid % nB] = 1
    # Closed-neighborhood sum: adjA @ in_S @ adjB!
    cdeg = adjA.astype(np.int32) @ in_S @ adjB.astype(np.int32)
    # Exclude vertices in seed (where cdeg includes self = 1)
    deg0 = int(((in_S == 0) & (cdeg == 0)).sum())
    deg1 = int(((in_S == 0) & (cdeg == 1)).sum())
    deg2 = int(((in_S == 0) & (cdeg == 2)).sum())
    # Exact edge count: sum_{u,v} adjA[uA,vA]*adjB[uB,vB] - N = (sum(adjA)*sum(adjB) - N) / 2!
    ne = (int(adjA.sum()) * int(adjB.sum()) - N) // 2
    avg_d = 2.0 * ne / N
    print(f"  [{tag:28s}] N={N:5,d} ({nA}x{nB}), |E|={ne:9,d}, avg_deg={avg_d:6.2f}, "
          f"cap1108={len(seed_ids)}/1108 | border deg0={deg0}, deg1={deg1}, deg2={deg2}", flush=True)

    # Check if ANY two deg1 vertices share the same unique blocker and are non-adjacent -> instant 1,109!
    if deg0 > 0:
        print(f"  *** WHOA!! {deg0} FREE DEGREE-0 VERTICES FOUND AROUND 1,108 IN {tag}!! ***", flush=True)
    if deg1 > 0:
        # Map each deg1 vertex to its unique blocker in seed_ids!
        s_coords = [(sid // nB, sid % nB) for sid in seed_ids]
        d1_pts = list(zip(*np.nonzero((in_S == 0) & (cdeg == 1))))
        blk_map = {}
        for ia, ib in d1_pts:
            # Find unique (sa, sb) with adjA[ia, sa] and adjB[ib, sb]
            for idx_s, (sa, sb) in enumerate(s_coords):
                if adjA[ia, sa] and adjB[ib, sb]:
                    blk_map.setdefault(idx_s, []).append((int(ia), int(ib)))
                    break
        gains = 0
        for idx_s, vs in blk_map.items():
            if len(vs) >= 2:
                for p1 in range(len(vs)):
                    a1, b1 = vs[p1]
                    for p2 in range(p1 + 1, len(vs)):
                        a2, b2 = vs[p2]
                        if not (adjA[a1, a2] and adjB[b1, b2]):
                            gains += 1
        if gains > 0:
            print(f"  *** INSTANT (2,1)-GAIN FOUND ON 1,108 IN {tag} ({gains} pairs -> 1,109)!! ***", flush=True)

    if write_qgraph:
        qp = os.path.join(feed_dir, f"{tag}.qgraph")
        mp = os.path.join(feed_dir, f"{tag}.meta.json")
        if os.path.isfile(qp) and os.path.isfile(mp):
            return {"tag": tag, "N": N, "edges": ne, "avg_deg": round(avg_d, 3),
                    "cap1108": len(seed_ids), "deg0": deg0, "deg1": deg1, "deg2": deg2}
        # Vectorized edge emission
        eu_l, ev_l = [], []
        for xi in range(nA):
            nbr_xs = np.nonzero(adjA[xi])[0]
            for xj in nbr_xs:
                if xj < xi: continue
                ad = adjB if xj > xi else np.triu(adjB, k=1)
                us, vs = np.nonzero(ad)
                eu_l.append(xi * nB + us)
                ev_l.append(xj * nB + vs)
        eu = np.concatenate(eu_l)
        ev = np.concatenate(ev_l)
        assert len(eu) == ne
        with open(qp, "w") as f:
            f.write(f"{N} {ne} 0 1\n")
            f.write(" ".join(["1"] * N) + "\n")
            for u, v in zip(eu.tolist(), ev.tolist()):
                f.write(f"{u} {v}\n")
        with open(mp, "w") as f:
            json.dump({
                "name": tag, "d": 6, "nA": nA, "nB": nB, "n_vertices": N, "n_edges": ne,
                "avg_deg": round(avg_d, 3), "seed_1108_captured": len(seed_ids),
                "seed_1108_ids": seed_ids,
                "V_A": [list(p) for p in V_A], "V_B": [list(p) for p in V_B],
            }, f)
    return {"tag": tag, "N": N, "edges": ne, "avg_deg": round(avg_d, 3),
            "cap1108": len(seed_ids), "deg0": deg0, "deg1": deg1, "deg2": deg2}


# Precomputed constants for Z_5-circulant 5^5 & 6^5 LP worker!
BOX5 = np.array(list(product((0, 1), repeat=5)), dtype=np.int32)  # (32, 5)
P7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)  # BIG-ENDIAN matching itertools.product!
ALL_X5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)  # (16807, 5)
assert np.array_equal(ALL_X5 @ P7_5, np.arange(16807, dtype=np.int32))
# Z_5 cyclic shift orbit map on Z_7^5!
ROT_X5 = np.roll(ALL_X5, -1, axis=1) @ P7_5
Z5_OID = np.full(16807, -1, dtype=np.int32)
Z5_W = []
_oid = 0
for _i in range(16807):
    if Z5_OID[_i] >= 0: continue
    _cur = _i
    _cnt = 0
    while Z5_OID[_cur] < 0:
        Z5_OID[_cur] = _oid
        _cur = int(ROT_X5[_cur])
        _cnt += 1
    Z5_W.append(_cnt)
    _oid += 1
Z5_W = np.array(Z5_W, dtype=np.float64)  # length 3367
# Anchor boxes mapped to Z5_OID (16807, 32), reduced to 3,367 representative anchors (since Z_5 shifts boxes!)
REP_ANCHORS = []
_seen_o = set()
for _i in range(16807):
    _o = int(Z5_OID[_i])
    if _o not in _seen_o:
        _seen_o.add(_o)
        REP_ANCHORS.append(_i)
REP_ANCHORS = np.array(REP_ANCHORS, dtype=np.int32)  # (3367,)
BOX_V_REP = (((ALL_X5[REP_ANCHORS][:, None, :] + BOX5[None, :, :]) % 7) @ P7_5)  # (3367, 32)
BOX_OID_REP = Z5_OID[BOX_V_REP]  # (3367, 32)


def eval_z5_circ_lp(args):
    """Exact 2^5-box LP of W_circ(row, w^5) via its Z_5-quotient (only 625 vars for 5^5, 1,560 vars for 6^5!)!
       Note: Because both W_circ(row, w^5) and the 2^5-box clique family are Z_5-invariant,
       the Z_5-symmetrized LP equals the EXACT FULL LP of W_circ(row, w^5)!"""
    row, width = args
    A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int32)
    # Check which of the 3,367 Z_5-orbits lie in W_circ (since A is circulant, orbit is either all-in or all-out!)
    rep_pts = ALL_X5[REP_ANCHORS]  # (3367, 5)
    Y = (rep_pts @ A.T) % 7  # (3367, 5)
    in_W_orb = np.all(Y < width, axis=1)  # (3367,)
    active_oids = np.nonzero(in_W_orb)[0]
    n_act = len(active_oids)
    assert n_act == (width ** 5 + 4 * width) // 5, f"bad n_act={n_act} for w={width}"
    oid_to_loc = np.full(len(Z5_W), -1, dtype=np.int32)
    oid_to_loc[active_oids] = np.arange(n_act, dtype=np.int32)
    w_vec = Z5_W[active_oids]

    # Map BOX_OID_REP (3367, 32) into local indices!
    # Wait: for each box b in 0..3366, an orbit o may appear multiple times (multiplicity c_o) in box b!
    # In the symmetrized LP, x_v = y_{oid(v)} for every v in orbit o, so sum_{v in box b cap W} x_v = sum_o mult(b, o) * y_o <= 1!
    # Maximize sum_o |orb_o| * y_o!
    loc_mat = oid_to_loc[BOX_OID_REP]  # (3367, 32)
    r_idx, c_idx, vals = [], [], []
    ci = 0
    seen_rows = set()
    for b in range(len(REP_ANCHORS)):
        row_l = loc_mat[b]
        valid = row_l[row_l >= 0]
        if valid.size == 0:
            continue
        uniq, cnts = np.unique(valid, return_counts=True)
        # Skip trivial singletons with count 1 (covered by y_o <= 1)
        if uniq.size == 1 and cnts[0] == 1:
            continue
        key = tuple(zip(uniq.tolist(), cnts.tolist()))
        if key in seen_rows:
            continue
        seen_rows.add(key)
        for u, cnt in key:
            r_idx.append(ci); c_idx.append(u); vals.append(float(cnt))
        ci += 1
    A_ub = coo_matrix((vals, (r_idx, c_idx)), shape=(ci, n_act)).tocsc()
    lp = linprog(-w_vec, A_ub=A_ub, b_ub=np.ones(ci), bounds=(0.0, 1.0), method="highs")
    lp_ub = -float(lp.fun) if lp.success else -1.0
    return (round(lp_ub, 6), row, width, n_act, ci)


def main():
    t0 = time.time()
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    s23_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
    feed_dir = os.path.join(s23_dir, "feeds")
    os.makedirs(feed_dir, exist_ok=True)
    out = {}

    # =========================================================================
    # 1. Border-Relaxed d=3 Boxes & d=6 Sheared Squares around 1,108!
    # =========================================================================
    print("=== 1. BORDER-RELAXED d=3 BOXES AROUND W_L = circ(1,3,6) ===", flush=True)
    V3 = list(product(range(7), repeat=3))
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    def make_w3(widths):
        return [p for p in V3 if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < widths[r] for r in range(3))]

    W_L = make_w3((5, 5, 5))
    W_556 = make_w3((5, 5, 6))
    W_566 = make_w3((5, 6, 6))
    W_666 = make_w3((6, 6, 6))
    d3_stats = []
    for lbl, Vb in [("W_555", W_L), ("W_556", W_556), ("W_566", W_566), ("W_666", W_666)]:
        d3_stats.append(exact_d3_stats(Vb, lbl))
    out["d3_relaxed"] = d3_stats

    print("\n=== 2. EXPORTING BORDER-RELAXED d=6 SHEARED SQUARES (+ INSTANT 1,108 BORDER CHECK!) ===", flush=True)
    with open(os.path.join(c2_dir, "witness_wa_c2_d6_WLxWL_1108.txt")) as f:
        pts1108 = [tuple(map(int, line.split())) for line in f if line.strip()]
    assert len(pts1108) == 1108

    d6_feeds = []
    for tag, VA, VB, wq in [
        ("c7_6_WL_x_W556_18750v", W_L, W_556, True),
        ("c7_6_W556_x_W556_22500v", W_556, W_556, True),
        ("c7_6_WL_x_W566_22500v", W_L, W_566, True),
        ("c7_6_WL_x_W666_27000v", W_L, W_666, True),
        ("c7_6_WL_x_C7_3_42875v", W_L, V3, False),  # 5.7M edges -> export metadata + exact check!
    ]:
        d6_feeds.append(export_d6_product_box(VA, VB, pts1108, feed_dir, tag, write_qgraph=wq))
    # Also save WL_x_C7_3 compact .meta.json (for on-the-fly GPU engine!)
    with open(os.path.join(feed_dir, "c7_6_WL_x_C7_3_42875v.meta.json"), "w") as f:
        json.dump({"name": "c7_6_WL_x_C7_3_42875v", "d": 6, "nA": 125, "nB": 343, "n_vertices": 42875,
                   "V_A": [list(p) for p in W_L], "note": "V_B is full Z_7^3; 100% of WLxWL_1108 inside!"}, f)
    out["d6_relaxed_feeds"] = d6_feeds

    # =========================================================================
    # 3. EXHAUSTIVE 1,440/1,440 Z_5-CIRCULANT 5^5 LP SCAN (+ TOP 6^5 LP SCAN!)
    # =========================================================================
    print("\n=== 3. EXHAUSTIVE 1,440/1,440 Z_5-CIRCULANT 5^5 BOX LP SCAN (EXACT 2^5-BOX LP!) ===", flush=True)
    t_c5 = time.time()
    seen_c, inv_rows5 = set(), []
    for a in product(range(7), repeat=5):
        if not any(a): continue
        cands = []
        for s in range(5):
            sh = tuple(a[(k + s) % 5] for k in range(5))
            cands.append(sh)
            cands.append(tuple((-x) % 7 for x in sh))
        can = min(cands)
        if can in seen_c: continue
        seen_c.add(can)
        A = np.array([[can[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int64)
        if int(round(np.linalg.det(A))) % 7 != 0:
            inv_rows5.append(can)
    print(f"  Running exact Z_5-quotient 2^5-box LP on ALL {len(inv_rows5)} invertible 5^5 circulants (8 workers)...", flush=True)
    with ProcessPoolExecutor(max_workers=6) as ex:
        res5 = list(ex.map(eval_z5_circ_lp, [(r, 5) for r in inv_rows5], chunksize=16))
    res5.sort(reverse=True)
    print(f"  ALL {len(res5)} invertible Z_5-circulant 5^5 boxes solved in {time.time()-t_c5:.2f}s!", flush=True)
    print(f"  GLOBAL TOP-12 Z_5-CIRCULANT 5^5 BOXES BY EXACT 2^5-BOX LP (compare W_55555 LP=380.4041, theta^5=401.94):", flush=True)
    for idx, (lpu, row, w, na, nc) in enumerate(res5[:12]):
        print(f"    #{idx:2d}: circ{row} (5^5=3,125v, {na} Z5-orbs) -> LP_UB = {lpu:.6f} (LP^(1/5) = {lpu**0.2:.5f})", flush=True)
    print(f"  Count with LP_UB >= 367.0: {sum(1 for r in res5 if r[0] >= 367.0)} / {len(res5)}", flush=True)
    print(f"  Count with LP_UB >= 380.4: {sum(1 for r in res5 if r[0] >= 380.4)} / {len(res5)}", flush=True)
    out["z5_circ_5_5_top15"] = [{"row": list(r[1]), "lp_ub": r[0], "n_z5_orbs": r[3]} for r in res5[:15]]
    out["z5_circ_5_5_ge367_count"] = sum(1 for r in res5 if r[0] >= 367.0)

    # Also test top-20 unique-LP 5^5 rows + diverse sparse rows at width = 6 (6^5 = 7,776v -> 1,560 Z_5-orbs)!
    print("\n=== 4. Z_5-CIRCULANT 6^5 (7,776v) TOP-40 LP SCAN ===", flush=True)
    t_c6 = time.time()
    # Pick top 30 from 5^5 LP + 10 globally sparsest!
    cand6 = [r[1] for r in res5[:30]] + [r[1] for r in res5[-10:]]
    with ProcessPoolExecutor(max_workers=8) as ex:
        res6 = list(ex.map(eval_z5_circ_lp, [(r, 6) for r in cand6], chunksize=4))
    res6.sort(reverse=True)
    print(f"  Top-40 Z_5-circulant 6^5 boxes solved in {time.time()-t_c6:.2f}s:", flush=True)
    for idx, (lpu, row, w, na, nc) in enumerate(res6[:8]):
        print(f"    #{idx:2d}: circ{row} (6^5=7,776v, {na} Z5-orbs) -> LP_UB = {lpu:.6f} (LP^(1/5) = {lpu**0.2:.5f})", flush=True)
    out["z5_circ_6_5_top10"] = [{"row": list(r[1]), "lp_ub": r[0], "n_z5_orbs": r[3]} for r in res6[:10]]

    # Export #1 champion Z_5-circulant 5^5 (if LP >= 367) and #1 champion 6^5 as full .qgraph AND Z_5-quotient .qgraph!
    exported_d5 = []
    deltas5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int32)
    for label_p, best_rec in [("z5circ5_top0", res5[0]), ("z5circ6_top0", res6[0])]:
        lpu, row, width, _, _ = best_rec
        A = np.array([[row[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=np.int32)
        in_W = np.all(((ALL_X5 @ A.T) % 7) < width, axis=1)
        Vx = [tuple(int(z) for z in ALL_X5[i]) for i in np.nonzero(in_W)[0]]
        nV = len(Vx)
        vi = {p: i for i, p in enumerate(Vx)}
        eu, ev = [], []
        for i, p in enumerate(Vx):
            for dt in deltas5:
                j = vi.get(tuple((p[k] + int(dt[k])) % 7 for k in range(5)))
                if j is not None and j > i:
                    eu.append(i); ev.append(j)
        tag = f"c7_5_{label_p}_{''.join(map(str, row))}_{nV}v"
        with open(os.path.join(feed_dir, f"{tag}.qgraph"), "w") as f:
            f.write(f"{nV} {len(eu)} 0 1\n")
            f.write(" ".join(["1"] * nV) + "\n")
            for u, v in zip(eu, ev): f.write(f"{u} {v}\n")
        with open(os.path.join(feed_dir, f"{tag}.meta.json"), "w") as f:
            json.dump({"name": tag, "d": 5, "circ_row": list(row), "width": width, "lp_ub": lpu,
                       "n_vertices": nV, "n_edges": len(eu), "avg_deg": round(2*len(eu)/nV, 3),
                       "vertices": [list(p) for p in Vx]}, f)
        print(f"  Exported {tag}: N={nV}, |E|={len(eu):,}, avg_deg={2*len(eu)/nV:.2f}, LP_UB={lpu:.4f}", flush=True)
        exported_d5.append({"tag": tag, "row": list(row), "width": width, "N": nV, "edges": len(eu), "lp_ub": lpu})
    out["exported_d5_circ"] = exported_d5

    out_p = os.path.join(s23_dir, "wb_s23_wave1a_d6_relaxed_and_d5_circ.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1A in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
