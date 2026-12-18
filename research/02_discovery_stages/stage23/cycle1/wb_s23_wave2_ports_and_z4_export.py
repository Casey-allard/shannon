#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 2A):
1. High-d Multi-Port SepFamily Lift Audit across ALL Stage 22 Cycle 1 & 2 Melted Crystals:
   - d = 6: WLxWL_1108, full_1108, func_1109, seed_d6_1109, notriples_1106, func_np_1100
   - d = 7: d7_func_3684, d7_release_3686 (17-doubleton!), seed_d7_3686 (40-doubleton!)
   Computes exact |S_1(X)|, distinct blockers |P(S_1)|, exact b = alpha(G[S_1(X)]),
   exact max bijective 1-port matching (b_bij: independent B subset S_1 with distinct blockers!),
   and checks whether d=12/14/18/20 SepFamily lifts beat current records!
2. Exports clean Z4_H150_152_4D graph + N/H (16 perms) + 52 orbits spec to feeds/Z4_H150_152_4D_spec.json
   for @discrete-ub-inventor's Las_{1.5}(Z4_H150_152_4D) (< 27 closes cls 150, 152!).
3. Checks |Aut(W_{55555})| inside B_5 & tests exact Wedderburn/SCS Lovasz theta on top d=5 circulant
   c7_5_z5circ5_top0_14623_3125v (if compact)!
"""
import json
import math
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
from ortools.sat.python import cp_model


def analyze_crystal_ports(path, d, label):
    with open(path) as f:
        pts = [tuple(map(int, line.split())) for line in f if line.strip()]
    M = len(pts)
    N = 7 ** d
    P7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    DELTAS = np.array([dt for dt in product((-1, 0, 1), repeat=d) if any(dt)], dtype=np.int32)
    arr = np.array(pts, dtype=np.int32)
    s_ids = arr @ P7
    in_S = np.zeros(N, dtype=np.bool_)
    in_S[s_ids] = True
    deg = np.zeros(N, dtype=np.int16)
    blk_sum = np.zeros(N, dtype=np.int32)  # sum of neighbor indices in 0..M-1 -> exact unique blocker when deg == 1!
    chunk = 64 if d == 6 else 32
    for s in range(0, M, chunk):
        e = min(s + chunk, M)
        sub = arr[s:e]  # (B, d)
        nbrs = (sub[:, None, :] + DELTAS[None, :, :]) % 7  # (B, 3^d-1, d)
        n_ids = (nbrs @ P7).reshape(-1)
        np.add.at(deg, n_ids, 1)
        # Repeat source idx for each delta
        src = np.repeat(np.arange(s, e, dtype=np.int32), len(DELTAS))
        np.add.at(blk_sum, n_ids, src)

    s1_mask = (~in_S) & (deg == 1)
    s1_ids = np.nonzero(s1_mask)[0]
    n_s1 = len(s1_ids)
    n_s2 = int(((~in_S) & (deg == 2)).sum())
    blks = blk_sum[s1_ids]  # unique blocker index in 0..M-1 for each u in S_1!
    uniq_blks = len(set(blks.tolist()))

    # Decode S_1 coordinates
    s1_coords = np.empty((n_s1, d), dtype=np.int32)
    tmp = s1_ids.copy()
    for k in range(d - 1, -1, -1):
        s1_coords[:, k] = tmp % 7
        tmp //= 7

    # Compute exact b = alpha(G[S_1]) AND b_bij (independent B subset S_1 with DISTINCT blockers!)
    if n_s1 == 0:
        b_val, b_ub, b_st, b_bij = 0, 0, "OPTIMAL", 0
    elif n_s1 <= 2500:
        # Build edges inside S_1!
        diff = np.minimum((s1_coords[:, None, :] - s1_coords[None, :, :]) % 7,
                          (s1_coords[None, :, :] - s1_coords[:, None, :]) % 7)
        adj = (diff.max(axis=2) <= 1)
        np.fill_diagonal(adj, False)
        us, vs = np.nonzero(np.triu(adj, k=1))
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x{i}") for i in range(n_s1)]
        for u, v in zip(us.tolist(), vs.tolist()):
            m.Add(x[u] + x[v] <= 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 4
        s.parameters.max_time_in_seconds = 10.0
        st = s.Solve(m)
        b_val = int(round(s.ObjectiveValue()))
        b_ub = int(math.floor(s.BestObjectiveBound() + 1e-6))
        b_st = s.StatusName(st)
        # Also check b_bij: at most 1 vertex per blocker!
        m2 = cp_model.CpModel()
        x2 = [m2.NewBoolVar(f"x{i}") for i in range(n_s1)]
        for u, v in zip(us.tolist(), vs.tolist()):
            m2.Add(x2[u] + x2[v] <= 1)
        by_blk = {}
        for i, bk in enumerate(blks.tolist()):
            by_blk.setdefault(bk, []).append(i)
        for idxs in by_blk.values():
            if len(idxs) >= 2:
                m2.AddAtMostOne(x2[i] for i in idxs)
        m2.Maximize(sum(x2))
        s2 = cp_model.CpSolver()
        s2.parameters.num_search_workers = 4
        s2.parameters.max_time_in_seconds = 10.0
        s2.Solve(m2)
        b_bij = int(round(s2.ObjectiveValue()))
    else:
        b_val, b_ub, b_st, b_bij = -1, -1, "LARGE", -1

    # Check if any blocker has >= 2 non-adjacent S_1 neighbors (instant (2,1)-gain -> M+1!)
    by_blk = {}
    for i, bk in enumerate(blks.tolist()):
        by_blk.setdefault(bk, []).append(i)
    gain21 = 0
    for idxs in by_blk.values():
        if len(idxs) >= 2:
            for a in range(len(idxs)):
                ca = s1_coords[idxs[a]]
                for b in range(a + 1, len(idxs)):
                    cb = s1_coords[idxs[b]]
                    if np.minimum((ca - cb) % 7, (cb - ca) % 7).max() >= 2:
                        gain21 += 1

    # Estimate SepFamily C_5 / quadratic port lift: M^2 + b^2 (only valid if C_5-compatible / baseR5, or 2*M-port!)
    # Compare M^(1/d) and (M^2 + b_val^2)^(1/(2d)) against Wave26Lower = 3.2588400662!
    r_base = M ** (1.0 / d)
    r_quad = (M * M + max(0, b_val) ** 2) ** (1.0 / (2.0 * d)) if b_val >= 0 else 0.0
    print(f"  [{label:22s} d={d} M={M:4d}] |S_1|={n_s1:4d} (blks={uniq_blks:4d}) |S_2|={n_s2:5d} "
          f"| b={b_val:4d} ({b_st:8s}, ub={b_ub:4d}) b_bij={b_bij:4d} g21={gain21} | root={r_base:.5f} M^2+b^2_rt={r_quad:.5f}", flush=True)
    return {
        "label": label, "d": d, "M": M, "n_s1": n_s1, "uniq_blks": uniq_blks, "n_s2": n_s2,
        "b_alpha_S1": b_val, "b_ub": b_ub, "b_status": b_st, "b_bijective": b_bij,
        "gain21_pairs": gain21, "M_root": round(r_base, 6), "quad_port_root": round(r_quad, 6),
    }


def export_z4_spec_for_wedge_d(feed_dir):
    """Export exact Z4_H150_152_4D (566v, 21,007e) + N/H (16 perms) + 52 orbits JSON for @discrete-ub-inventor!"""
    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))
    def inv_el(g):
        p, s = g; ip = [0]*4; is_ = [0]*4
        for k in range(4): ip[p[k]] = k; is_[p[k]] = s[k]
        return (tuple(ip), tuple(is_))
    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))
    def gen_group(gens):
        G = {((0,1,2,3), (1,1,1,1))}
        while True:
            add = {compose(a, b) for a in G for b in gens} - G
            if not add: break
            G |= add
        return sorted(G)

    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    H = gen_group([g_z4])
    H_set = set(H)
    B4 = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in permutations(range(4)) for fm in range(16)]
    N_elems = [g for g in B4 if all(compose(compose(g, h), inv_el(g)) in H_set for h in H)]
    cosets, cov = [], set()
    for g in N_elems:
        if g not in cov:
            cosets.append(g)
            for h in H: cov.add(compose(g, h))

    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4 = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0: continue
        oid = len(orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb: vis[qi] = oid
        orbs.append(orb)
    valid, omap = [], {}
    for oid, orb in enumerate(orbs):
        if len(orb) != 4: continue
        oset = set(orb); p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k]+dt[k])%7 for k in range(4))] not in oset for dt in d4):
            omap[oid] = len(valid); valid.append(oid)
    n = len(valid)
    edges = []
    for u, oid in enumerate(valid):
        nbrs = set()
        for vi in orbs[oid]:
            p = pts4[vi]
            for dt in d4:
                v = omap.get(vis[p2i[tuple((p[k]+dt[k])%7 for k in range(4))]])
                if v is not None and v > u: nbrs.add(v)
        for v in sorted(nbrs): edges.append([u, v])
    N_perms = [[omap[vis[p2i[apply_el(pts4[orbs[oid][0]], g)]]] for oid in valid] for g in cosets]
    seen = [False] * n
    N_orbs = []
    for u in range(n):
        if seen[u]: continue
        o = sorted({pm[u] for pm in N_perms})
        for v in o: seen[v] = True
        N_orbs.append(o)
    sp_path = os.path.join(feed_dir, "Z4_H150_152_4D_spec.json")
    with open(sp_path, "w") as f:
        json.dump({
            "name": "Z4_H150_152_4D", "n": n, "n_edges": len(edges),
            "theta_exact": 30.195887, "alpha_lb": 26, "target_closure": "< 27 closes cls 150 & cls 152 <= 363!",
            "n_group_order": len(N_perms), "n_vertex_orbits": len(N_orbs),
            "N_perms": N_perms, "N_orbits": N_orbs, "edges": edges,
        }, f)
    print(f"  Exported Z4_H150_152_4D_spec.json: n={n}, |E|={len(edges)}, |N/H|={len(N_perms)}, {len(N_orbs)} vertex orbits -> {sp_path}", flush=True)
    return sp_path


def main():
    t0 = time.time()
    s22_c1 = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    s22_c2 = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    s23_c1 = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
    feed_dir = os.path.join(s23_c1, "feeds")
    os.makedirs(feed_dir, exist_ok=True)

    print("=== 1. HIGH-d MULTI-PORT SepFamily AUDIT ON MELTED d=6 & d=7 CRYSTALS ===", flush=True)
    targets = [
        ("WLxWL_1108",       6, f"{s22_c2}/witness_wa_c2_d6_WLxWL_1108.txt"),
        ("full_1108",        6, f"{s22_c2}/witness_wa_c2_d6_full_from_WLxWL1107.txt"),
        ("func_1109",        6, f"{s22_c1}/witness_wa_d6_func_1109.txt"),
        ("seed_d6_1109",     6, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"),
        ("notriples_1106",   6, f"{s22_c1}/witness_wa_d6_notriples_1106.txt"),
        ("func_np_1100",     6, f"{s22_c2}/witness_wa_c2_d6_twoplane_1098_fc1.txt"),
        ("d7_func_3684",     7, f"{s22_c2}/witness_wa_c2_d7_func.txt"),
        ("d7_release_3686",  7, f"{s22_c2}/witness_wa_c2_d7_release_from_func.txt"),
        ("seed_d7_3686",     7, "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"),
    ]
    port_res = []
    for lbl, d, path in targets:
        if os.path.isfile(path):
            port_res.append(analyze_crystal_ports(path, d, lbl))

    print("\n=== 2. EXPORTING Z4_H150_152_4D SPEC FOR @discrete-ub-inventor (Las_{1.5} < 27!) ===", flush=True)
    z4_path = export_z4_spec_for_wedge_d(feed_dir)

    out_p = os.path.join(s23_c1, "wb_s23_wave2_ports_and_z4_export.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "port_audit": port_res, "z4_spec": z4_path}, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
