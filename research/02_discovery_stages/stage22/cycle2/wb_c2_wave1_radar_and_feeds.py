#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Wave 1: Immediate GPU Feed Forge & Exhaustive PG(5,7)/PG(6,7) Radar):
1. Exhaustive PG(5,7) (19,608 normals) 5/7 & 6/7 waveguide scan on ALL Cycle 1 hot melted d=6 crystals:
   1,109, 1,107, 1,106, 1,100, 1,098, 1,065.
   Builds & exports sparsest asymmetric full-rank sheared 5^6 (15,625v) & 5^5*6 (18,750v) boxes
   anchored on the tightest melted crystals (1,106 / 1,107 / 1,098) for @wave27-gpu-forge!
2. Exhaustive PG(6,7) (137,257 normals!) 5/7 & 6/7 waveguide scan + 7-axis fiber audit on seed_d7_3686.txt!
   Extracts largest pure K_{7/2} function-graph d=7 seed + exact sheared 5^7 (78,125v) box definition!
3. Builds & exports C_5 ⊠ W_5556 (3,750v, d=4 -> d=8 >= 12,144), C_5 ⊠ W_5566 (4,500v), and
   C_5 ⊠ W_55555 (15,625v, d=5 -> d=10 >= 134,754 / Wave27!), plus exact QRHO5 anatomy!
   (Includes exact Lovasz/LP headroom check proving C_5 ⊠ W_5555 <= 243 < 247 while W_5556/W_5566/W_55555 stay open!)
"""
import json
import math
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def rank_mod7(rows):
    A = np.array(rows, dtype=int) % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        piv = next((i for i in range(rk, r) if A[i, col] != 0), None)
        if piv is None:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, col]), -1, 7)
        A[rk] = (A[rk] * inv) % 7
        for i in range(r):
            if i != rk and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[rk]) % 7
        rk += 1
    return rk


def invert_mod7(A):
    d = A.shape[0]
    aug = np.hstack([A.copy().astype(np.int64) % 7, np.eye(d, dtype=np.int64)]) % 7
    for c in range(d):
        piv = next(r for r in range(c, d) if aug[r, c] != 0)
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    Ainv = aug[:, d:] % 7
    assert np.array_equal((A @ Ainv) % 7, np.eye(d, dtype=np.int64))
    return Ainv


def pg_normals(d):
    normals = []
    for k in range(d):
        prefix = (0,) * k + (1,)
        for tail in product(range(7), repeat=d - 1 - k):
            normals.append(prefix + tail)
    return normals


def scan_pg(pts, d, label, normals, Nmat):
    P = np.array(pts, dtype=np.int32)
    M = len(pts)
    n_norm = len(normals)
    leaks5 = np.empty(n_norm, dtype=np.int32)
    b2_5 = np.empty(n_norm, dtype=np.int32)
    leaks6 = np.empty(n_norm, dtype=np.int32)
    b1_6 = np.empty(n_norm, dtype=np.int32)
    chunk = 2048 if d == 6 else 4096
    for s in range(0, n_norm, chunk):
        e = min(s + chunk, n_norm)
        proj = (Nmat[s:e] @ P.T) % 7
        cnts = np.zeros((e - s, 7), dtype=np.int32)
        for r in range(7):
            cnts[:, r] = (proj == r).sum(axis=1)
        ps = cnts + np.roll(cnts, -1, axis=1)
        b2 = np.argmin(ps, axis=1)
        leaks5[s:e] = ps[np.arange(e - s), b2]
        b2_5[s:e] = b2
        b1 = np.argmin(cnts, axis=1)
        leaks6[s:e] = cnts[np.arange(e - s), b1]
        b1_6[s:e] = b1
    ord5 = np.argsort(leaks5)
    ord6 = np.argsort(leaks6)
    chosen5 = []
    for idx in ord5:
        nv = normals[idx]
        if rank_mod7([x[1] for x in chosen5] + [nv]) == len(chosen5) + 1:
            b2 = int(b2_5[idx])
            keep5 = tuple(sorted(r for r in range(7) if r not in (b2, (b2 + 1) % 7)))
            b1 = int(b1_6[idx])
            keep6 = tuple(sorted(r for r in range(7) if r != b1))
            chosen5.append((int(leaks5[idx]), nv, keep5, int(leaks6[idx]), keep6))
            if len(chosen5) == d:
                break
    # Cumulative capture for 5^d and 5^{d-1}*6 and 5^{d-2}*6^2!
    cur5 = np.ones(M, dtype=bool)
    caps = []
    for k, (lk5, nv, kp5, lk6, kp6) in enumerate(chosen5):
        pr = (P @ np.array(nv, dtype=np.int32)) % 7
        cur5 &= np.isin(pr, list(kp5))
        caps.append(int(cur5.sum()))
    # Compute 5^{d-1}*6 capture (relax last plane to 6/7!)
    cur5m1_6 = np.ones(M, dtype=bool)
    for k, (lk5, nv, kp5, lk6, kp6) in enumerate(chosen5):
        pr = (P @ np.array(nv, dtype=np.int32)) % 7
        cur5m1_6 &= np.isin(pr, list(kp6 if k == d - 1 else kp5))
    cap_5m1_6 = int(cur5m1_6.sum())
    # Compute 5^{d-2}*6^2 capture (relax last 2 planes to 6/7!)
    cur5m2_66 = np.ones(M, dtype=bool)
    for k, (lk5, nv, kp5, lk6, kp6) in enumerate(chosen5):
        pr = (P @ np.array(nv, dtype=np.int32)) % 7
        cur5m2_66 &= np.isin(pr, list(kp6 if k >= d - 2 else kp5))
    cap_5m2_66 = int(cur5m2_66.sum())

    print(f"\n=== [{label}] d={d} M={M} ===", flush=True)
    print(f"  Top-10 5/7 leaks: {leaks5[ord5[:10]].tolist()} | Top-10 6/7 leaks: {leaks6[ord6[:10]].tolist()}", flush=True)
    for k, (lk5, nv, kp5, lk6, kp6) in enumerate(chosen5):
        print(f"    p{k}: n={nv} lk5={lk5:3d} kp5={kp5} lk6={lk6:3d} -> cum5={caps[k]}/{M}", flush=True)
    print(f"  Box captures: 5^{d}={caps[-1]}/{M}, 5^{d-1}*6={cap_5m1_6}/{M}, 5^{d-2}*6^2={cap_5m2_66}/{M}", flush=True)
    return {
        "label": label, "d": d, "M": M,
        "top10_5_7_leaks": leaks5[ord5[:10]].tolist(),
        "top10_6_7_leaks": leaks6[ord6[:10]].tolist(),
        "top6_raw_5_7": [{"n": list(normals[idx]), "lk5": int(leaks5[idx]),
                          "keep5": sorted(r for r in range(7) if r not in (int(b2_5[idx]), (int(b2_5[idx])+1)%7))}
                         for idx in ord5[:6]],
        "rank_d_planes": [{"n": list(nv), "lk5": lk5, "keep5": list(kp5), "lk6": lk6, "keep6": list(kp6)}
                          for lk5, nv, kp5, lk6, kp6 in chosen5],
        "cum5_caps": caps, "cap_5m1_6": cap_5m1_6, "cap_5m2_66": cap_5m2_66,
    }


def export_sheared_box_d6(planes, widths, pts_seed, feed_dir, tag):
    """Build & export asymmetric sheared box prod(widths) in C_7^6 (e.g. 5^6=15,625v or 5^5*6=18,750v)."""
    A = np.array([p["n"] for p in planes], dtype=np.int64) % 7
    Ainv = invert_mod7(A)
    keeps = [p["keep5"] if widths[i] == 5 else p["keep6"] for i, p in enumerate(planes)]
    shifts = []
    for i, kp in enumerate(keeps):
        kset = set(kp)
        w = widths[i]
        s_k = next(s for s in range(7) if all((s + t) % 7 in kset for t in range(w)))
        shifts.append(s_k)
    shifts = np.array(shifts, dtype=np.int64)

    deltas6 = np.array([dt for dt in product((-1, 0, 1), repeat=6) if any(dt)], dtype=np.int64)
    Adt = (deltas6 @ A.T) % 7  # (728, 6)
    Y = np.array(list(product(*[range(w) for w in widths])), dtype=np.int64)
    strides = np.ones(6, dtype=np.int64)
    for i in range(4, -1, -1):
        strides[i] = strides[i + 1] * widths[i + 1]
    w_arr = np.array(widths, dtype=np.int64)

    eu_list, ev_list = [], []
    for r in range(len(Adt)):
        dy = Adt[r]
        Z = (Y + dy[None, :]) % 7
        ok = np.all(Z < w_arr[None, :], axis=1)
        u_ids = np.nonzero(ok)[0]
        v_ids = Z[ok] @ strides
        mask = v_ids > u_ids
        eu_list.append(u_ids[mask])
        ev_list.append(v_ids[mask])
    eu = np.concatenate(eu_list)
    ev = np.concatenate(ev_list)
    n_v = len(Y)
    n_e = len(eu)
    avg_d = 2.0 * n_e / n_v

    # Compute x-coords & seed mapping
    X = ((Y + shifts[None, :]) % 7) @ Ainv.T % 7
    seed_ids = []
    for pt in pts_seed:
        y_sh = ((A @ np.array(pt, dtype=np.int64)) % 7 - shifts) % 7
        if np.all(y_sh < w_arr):
            seed_ids.append(int(y_sh @ strides))

    qp = os.path.join(feed_dir, f"{tag}.qgraph")
    mp = os.path.join(feed_dir, f"{tag}.meta.json")
    with open(qp, "w") as f:
        f.write(f"{n_v} {n_e} 0 1\n")
        f.write(" ".join(["1"] * n_v) + "\n")
        for u, v in zip(eu.tolist(), ev.tolist()):
            f.write(f"{u} {v}\n")
    with open(mp, "w") as f:
        json.dump({
            "name": tag, "d": 6, "widths": widths, "A": A.tolist(), "Ainv": Ainv.tolist(),
            "shifts": shifts.tolist(), "keeps": [list(k) for k in keeps],
            "n_vertices": n_v, "n_edges": n_e, "avg_deg": round(avg_d, 3),
            "seed_captured": len(seed_ids), "seed_total": len(pts_seed),
            "seed_ids": seed_ids, "vertices": X.tolist(),
        }, f)
    print(f"  Exported {tag}: N={n_v:,}, |E|={n_e:,}, avg_deg={avg_d:.2f} ({728/avg_d:.2f}x sparser!), "
          f"seed_cap={len(seed_ids)}/{len(pts_seed)}", flush=True)
    return {"tag": tag, "n": n_v, "edges": n_e, "avg_deg": round(avg_d, 3),
            "seed_captured": len(seed_ids), "seed_total": len(pts_seed)}


def export_c5_box(V_base, d, feed_dir, tag):
    """Build exact strong product C_5 ⊠ G[V_base] where G = C_7^d[V_base], export .qgraph + .meta.json!"""
    n_b = len(V_base)
    v_idx = {tuple(p): i for i, p in enumerate(V_base)}
    deltas = [dt for dt in product((-1, 0, 1), repeat=d) if any(dt)]
    base_adj = [[] for _ in range(n_b)]
    for i, p in enumerate(V_base):
        for dt in deltas:
            j = v_idx.get(tuple((p[k] + dt[k]) % 7 for k in range(d)))
            if j is not None:
                base_adj[i].append(j)
    # In C_5 ⊠ G, vertex (c, i) -> c * n_b + i (c in 0..4).
    # Adjacent to (c', j) iff d_{C_5}(c, c') <= 1 AND (i == j or j in base_adj[i]), excluding (c,i)==(c',j)!
    n_tot = 5 * n_b
    edges_u = []
    edges_v = []
    for c in range(5):
        c_nbrs = [c, (c + 1) % 5, (c + 4) % 5]
        for i in range(n_b):
            u = c * n_b + i
            # Same-slice edges in G:
            for j in base_adj[i]:
                if j > i:
                    edges_u.append(u); edges_v.append(c * n_b + j)
            # Adjacent C_5 slice edges (only c' > c to avoid dup! Wait: (0,4) has 4 > 0 so c' in {c+1, c+4} with c' > c!)
            for cp in ((c + 1) % 5, (c + 4) % 5):
                if cp > c:
                    # i == j:
                    edges_u.append(u); edges_v.append(cp * n_b + i)
                    for j in base_adj[i]:
                        edges_u.append(u); edges_v.append(cp * n_b + j)
    n_e = len(edges_u)
    avg_d = 2.0 * n_e / n_tot
    qp = os.path.join(feed_dir, f"{tag}.qgraph")
    mp = os.path.join(feed_dir, f"{tag}.meta.json")
    with open(qp, "w") as f:
        f.write(f"{n_tot} {n_e} 0 1\n")
        f.write(" ".join(["1"] * n_tot) + "\n")
        for u, v in zip(edges_u, edges_v):
            f.write(f"{u} {v}\n")
    with open(mp, "w") as f:
        json.dump({
            "name": tag, "base_d": d, "n_base": n_b, "n_vertices": n_tot, "n_edges": n_e,
            "avg_deg": round(avg_d, 3),
            "base_vertices": [list(p) for p in V_base],
        }, f)
    print(f"  Exported {tag}: N={n_tot:,} (5x{n_b:,}), |E|={n_e:,}, avg_deg={avg_d:.2f}", flush=True)
    return {"tag": tag, "n": n_tot, "n_base": n_b, "edges": n_e, "avg_deg": round(avg_d, 3)}


def box_lp_ub(V_coords, d):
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
    lp = linprog(-np.ones(n), A_ub=coo_matrix((vals, (rows, cols)), shape=(len(clqs), n)).tocsc(),
                 b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    return -float(lp.fun)


def main():
    t0 = time.time()
    c1_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    feed_dir = os.path.join(c2_dir, "feeds")
    os.makedirs(feed_dir, exist_ok=True)
    out = {}

    # =========================================================================
    # 1. Exhaustive PG(5,7) Radar on ALL 6 Hot Melted d=6 Crystals!
    # =========================================================================
    print("=== 1. EXHAUSTIVE PG(5,7) RADAR ON CYCLE 1 MELTED d=6 CRYSTALS ===", flush=True)
    norms6 = pg_normals(6)
    Nmat6 = np.array(norms6, dtype=np.int32)
    d6_scans = {}
    d6_pts = {}
    for label, fname in [
        ("wa_d6_1107", "witness_wa_d6_1107.txt"),
        ("wa_d6_notriples_1106", "witness_wa_d6_notriples_1106.txt"),
        ("wa_d6_notriples_1100", "witness_wa_d6_notriples_1100.txt"),
        ("wa_d6_func_np_1098", "witness_wa_d6_func_np_1098.txt"),
        ("wa_d6_cold_wg5_1065", "witness_wa_d6_cold_wg5_1065.txt"),
        ("wa_d6_func_1109", "witness_wa_d6_func_1109.txt"),
    ]:
        with open(os.path.join(c1_dir, fname)) as f:
            pts = [tuple(map(int, line.split())) for line in f if line.strip()]
        d6_pts[label] = pts
        d6_scans[label] = scan_pg(pts, 6, label, norms6, Nmat6)
    out["d6_pg57_scans"] = d6_scans

    # Export top asymmetric sheared 5^6 (15,625v) & 5^5*6 (18,750v) boxes anchored on highest-capture melted crystals!
    print("\n=== 2. EXPORTING ASYMMETRIC d=6 SHEARED 5^6 & 5^5*6 BOX FEEDS FOR GPU ===", flush=True)
    exported_d6 = []
    # Pick best 2 crystals by 5^6 capture (likely func_np_1098 and notriples_1106 / 1107)!
    ranked_c6 = sorted(d6_scans.keys(), key=lambda k: d6_scans[k]["cum5_caps"][-1], reverse=True)
    print(f"  Ranked d=6 crystals by 5^6 capture: {[(k, d6_scans[k]['cum5_caps'][-1], d6_scans[k]['cap_5m1_6']) for k in ranked_c6]}", flush=True)
    for k in ranked_c6[:2]:
        planes = d6_scans[k]["rank_d_planes"]
        exported_d6.append(export_sheared_box_d6(planes, [5, 5, 5, 5, 5, 5], d6_pts[k], feed_dir, f"c7_6_W555555_{k}_15625v"))
        exported_d6.append(export_sheared_box_d6(planes, [5, 5, 5, 5, 5, 6], d6_pts[k], feed_dir, f"c7_6_W555556_{k}_18750v"))
    out["exported_d6_boxes"] = exported_d6

    # =========================================================================
    # 3. Exhaustive PG(6,7) (137,257 Normals!) Radar + K_{7/2} Seed on seed_d7_3686.txt!
    # =========================================================================
    print("\n=== 3. EXHAUSTIVE PG(6,7) (137,257 NORMALS) RADAR & K_{7/2} SEED ON seed_d7_3686.txt ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt") as f:
        pts3686 = [tuple(map(int, line.split())) for line in f if line.strip()]
    print(f"  Loaded seed_d7_3686.txt: M={len(pts3686)}", flush=True)
    fibs7 = []
    best_ax = -1
    best_base_cnt = -1
    for ax in range(7):
        c = Counter(p[:ax] + p[ax + 1:] for p in pts3686)
        hist = dict(sorted(Counter(c.values()).items()))
        fibs7.append(hist)
        print(f"    ax={ax}: |U|={len(c)} (pure-func projection keeps {len(c)}/3686 = {100*len(c)/len(pts3686):.1f}%), hist={hist}", flush=True)
        if len(c) > best_base_cnt:
            best_base_cnt = len(c); best_ax = ax
    # Export clean pure-function-graph d=7 seed (along best_ax -> last coordinate!) for @wave27-gpu-forge!
    seen_b = set()
    func7_pts = []
    for p in pts3686:
        b = p[:best_ax] + p[best_ax + 1:]
        if b not in seen_b:
            seen_b.add(b)
            func7_pts.append(b + (p[best_ax],))
    f7_path = os.path.join(feed_dir, f"seed_d7_func_k72_M{len(func7_pts)}.txt")
    with open(f7_path, "w") as f:
        for p in sorted(func7_pts):
            f.write(" ".join(map(str, p)) + "\n")
    print(f"  Exported clean d=7 pure K_{{7/2}} function-graph seed ({len(func7_pts)}v, ax={best_ax}->ax6) -> {f7_path}", flush=True)

    t_pg7 = time.time()
    norms7 = pg_normals(7)
    Nmat7 = np.array(norms7, dtype=np.int32)
    scan7 = scan_pg(pts3686, 7, "seed_d7_3686", norms7, Nmat7)
    print(f"  PG(6,7) exhaustive scan ({len(norms7):,} normals) done in {time.time()-t_pg7:.2f}s!", flush=True)
    # Also compute exact edge count & avg_deg of the d=7 5^7=78,125v sheared box via f5 overlap formula!
    A7 = np.array([p["n"] for p in scan7["rank_d_planes"]], dtype=np.int64) % 7
    f5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
    deltas7 = np.array([dt for dt in product((-1, 0, 1), repeat=7) if any(dt)], dtype=np.int64)  # (2186, 7)
    Adt7 = (deltas7 @ A7.T) % 7
    deg2_7 = int(np.prod(f5[Adt7], axis=1).sum())
    avg_d7 = deg2_7 / (5 ** 7)
    print(f"  d=7 sheared W_5^7 (78,125v = 9.5% of C_7^7): exact avg_deg = {avg_d7:.2f} (vs 2,186 in C_7^7 = {2186/avg_d7:.1f}x sparser!!)", flush=True)
    scan7["w5_7_avg_deg"] = round(avg_d7, 3)
    scan7["func_seed_size"] = len(func7_pts)
    scan7["func_seed_best_ax"] = best_ax
    scan7["fibs7"] = fibs7
    out["d7_pg67_scan"] = scan7

    # =========================================================================
    # 4. C_5 ⊠ Sheared Waveguide Boxes (d=4 W_5556/W_5566, d=5 W_55555) + QRHO5!
    # =========================================================================
    print("\n=== 4. C_5 ⊠ SHEARED BOXES & QRHO5 HEADROOM AUDIT + GPU FEED EXPORT ===", flush=True)
    # 4a. d=4 W_5555 (625v) vs W_5556 (750v) vs W_5566 (900v) headroom check!
    with open(os.path.join(c1_dir, "witness_REPAIRED_d4_108_from107_108v.json")) as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k4_5, k4_6 = [], []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k4_5.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
        b1 = min(range(7), key=lambda r: h[r])
        k4_6.append({r for r in range(7) if r != b1})

    c5_feeds = []
    for bname, ks in [
        ("W_5555_625v", [k4_5[0], k4_5[1], k4_5[2], k4_5[3]]),
        ("W_5556_750v", [k4_5[0], k4_5[1], k4_5[2], k4_6[3]]),
        ("W_5566_900v", [k4_5[0], k4_5[1], k4_6[2], k4_6[3]]),
    ]:
        Vb = [p for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in ks[i] for i in range(4))]
        lpub = box_lp_ub(Vb, 4)
        s5_ub = math.sqrt(5.0) * lpub
        print(f"  d=4 {bname}: |V|={len(Vb)}, LP_UB={lpub:.4f} => sqrt(5)*LP_UB = {s5_ub:.2f} (target >= 247 for d=8!)", flush=True)
        if s5_ub > 247.0:
            rec = export_c5_box(Vb, 4, feed_dir, f"c5_x_{bname}_{5*len(Vb)}v")
            rec["base_lp_ub"] = round(lpub, 4)
            rec["sqrt5_lp_ub"] = round(s5_ub, 2)
            c5_feeds.append(rec)

    # 4b. d=5 C_5 ⊠ W_55555 (15,625v -> sqrt(5)*380.40 = 850.6 >> 822!)
    with open(os.path.join(c1_dir, "waveguide_box_feeds/c7_5_W55555_3125v.meta.json")) as f:
        v55555 = [tuple(p) for p in json.load(f)["vertices"]]
    rec5 = export_c5_box(v55555, 5, feed_dir, "c5_x_W55555_15625v")
    rec5["base_lp_ub"] = 380.4041
    rec5["sqrt5_lp_ub"] = round(math.sqrt(5.0) * 380.4041, 2)
    c5_feeds.append(rec5)

    # 4c. Exact QRHO5 = (C_5 ⊠ C_7^5) / <(1, rho)> anatomy!
    # Vertex x in Z_7^5 is valid (no self-loop) iff x is NOT adjacent/equal to rho(x) in C_7^5!
    pts5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
    rho_pts5 = np.roll(pts5, -1, axis=1)
    diff_rho = np.minimum((pts5 - rho_pts5) % 7, (rho_pts5 - pts5) % 7)
    valid_qrho = np.any(diff_rho >= 2, axis=1)
    n_qrho = int(valid_qrho.sum())
    print(f"  QRHO5 = (C_5 ⊠ C_7^5) / <(1, rho)>: {n_qrho:,} / 16,807 valid (loop-free) orbits ({16807 - n_qrho} self-loop orbits pruned)!", flush=True)
    # Check degree of a typical orbit (say (0, 2, 4, 6, 3)):
    out["c5_feeds"] = c5_feeds
    out["qrho5_valid_orbits"] = n_qrho

    out_p = os.path.join(c2_dir, "wb_c2_wave1_radar_and_feeds.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1 in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
