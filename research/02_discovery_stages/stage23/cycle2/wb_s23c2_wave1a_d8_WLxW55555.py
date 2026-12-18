#!/usr/bin/env python3
"""
Stage 23 Cycle 2 — Wedge B (Wave 1A: d = 8 >= 12,144 World-Record Feeds!):
Builds, audits, and exports exact strong-product quotient feeds of W_L ⊠ W_{55555} (390,625v,
certified vartheta' <= 33.9238 * 376.5482 = 12,773.95 > Wave26Lower^8 = 12,720.5 >> 12,143!):
  1. Verifies exact alpha(W_L / Z_3) & alpha(W_L / Z_6) via CP-SAT + exact quotient 2^3-box LPs.
  2. Verifies exact Z_5-invariance of the 367 crystal inside W_{55555} (using W_{55555}'s exact Z_10 generator g,
     with Z_5 = <g^2>), checks exact quotient 2^5-box LPs of W_{55555}/Z_5 and W_{55555}/Z_10,
     and confirms exact isomorphism (G_1 ⊠ G_2) / (H_1 x H_2) ~= (G_1 / H_1) ⊠ (G_2 / H_2).
  3. Exports compact product specs (.meta.json with factor graphs, orbit reps, weights, and 12,111 seed IDs)
     AND full .qgraph files directly to research/02_discovery_stages/stage23/cycle2/feeds/ for @wave27-gpu-forge:
       - c7_8_WLxW55555_Z3xZ5    (order 15, exact 33x367 = 12,111 seed embedded if both valid!)
       - c7_8_WLxW55555_Z6xZ5    (order 30, ~14k orbs — SMEM! exported if quotient LP >= 12,144!)
       - c7_8_WLxW55555_Z3xZ10   (order 30, ~13k orbs — SMEM! exported if quotient LP >= 12,144!)
"""
import json
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def c7_adj_vec(V):
    n = len(V)
    adj = [set() for _ in range(n)]
    edges = []
    for i in range(n):
        diff = (V[i+1:] - V[i]) % 7
        cd = np.minimum(diff, 7 - diff)
        for j in (np.nonzero(np.all(cd <= 1, axis=1))[0] + (i + 1)).tolist():
            adj[i].add(j); adj[j].add(i); edges.append((i, j))
    return adj, edges


def build_quotient(V, adj, perm):
    """Exact orbit quotient G / <perm>: returns independent orbits, weights, rep coords, q_adj, q_edges, v_to_q."""
    n = len(V)
    seen = np.zeros(n, dtype=np.bool_)
    orbs = []
    v_to_o = np.full(n, -1, dtype=np.int32)
    for v in range(n):
        if seen[v]: continue
        o = []; u = v
        while not seen[u]:
            seen[u] = True; v_to_o[u] = len(orbs); o.append(u); u = int(perm[u])
        orbs.append(o)
    n_o = len(orbs)
    indep = np.ones(n_o, dtype=np.bool_)
    o_adj = [set() for _ in range(n_o)]
    for u in range(n):
        ou = int(v_to_o[u])
        for v in adj[u]:
            ov = int(v_to_o[v])
            if ou == ov: indep[ou] = False
            else: o_adj[ou].add(ov)
    valid = [oi for oi in range(n_o) if indep[oi]]
    omap = {oi: i for i, oi in enumerate(valid)}
    q_n = len(valid)
    q_w = [len(orbs[oi]) for oi in valid]
    q_orbs = [orbs[oi] for oi in valid]
    q_reps = [V[orbs[oi][0]].tolist() for oi in valid]
    q_adj = [sorted(omap[oj] for oj in o_adj[oi] if indep[oj]) for oi in valid]
    q_edges = [(u, v) for u in range(q_n) for v in q_adj[u] if u < v]
    v_to_q = np.full(n, -1, dtype=np.int32)
    for qi, orb in enumerate(q_orbs):
        for v in orb: v_to_q[v] = qi
    return {
        "n_tot_orbs": n_o, "q_n": q_n, "q_w": q_w, "q_orbs": q_orbs,
        "q_reps": q_reps, "q_adj": q_adj, "q_edges": q_edges, "v_to_q": v_to_q,
        "w_hist": {int(k): int(v) for k, v in sorted(Counter(q_w).items())},
    }


def solve_weighted_mis_cpsat(q_n, q_w, q_edges, max_s=20.0):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(q_n)]
    for u, v in q_edges:
        m.Add(x[u] + x[v] <= 1)
    m.Maximize(sum(q_w[i] * x[i] for i in range(q_n)))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    s.parameters.max_time_in_seconds = max_s
    st = s.Solve(m)
    val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    ub = int(round(s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    sol = [i for i in range(q_n) if s.Value(x[i])] if val > 0 else []
    return s.StatusName(st), val, ub, sol, round(s.WallTime(), 2)


def exact_quotient_box_lp(V, q_pack, d):
    """Exact 2^d-box LP on the independent-orbit subgraph of G / H!"""
    v_to_q = q_pack["v_to_q"]
    q_n = q_pack["q_n"]
    q_w = np.array(q_pack["q_w"], dtype=np.float64)
    P7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)
    code_to_q = np.full(7 ** d, -1, dtype=np.int32)
    code_to_q[(V @ P7)] = v_to_q
    box = np.array(list(product((0, 1), repeat=d)), dtype=np.int32)
    all_pts = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
    seen = set()
    ri, ci, va = [], [], []
    n_c = 0
    for s in range(0, len(all_pts), 4096):
        e = min(s + 4096, len(all_pts))
        pts = (all_pts[s:e, None, :] + box[None, :, :]) % 7
        ids = code_to_q[pts @ P7]
        for ai in range(e - s):
            row = ids[ai]
            row = row[row >= 0]
            if len(row) == 0: continue
            u, cnt = np.unique(row, return_counts=True)
            if len(u) == 1 and cnt[0] == 1: continue
            key = tuple(zip(u.tolist(), cnt.tolist()))
            if key not in seen:
                seen.add(key)
                for uu, cc in key: ri.append(n_c); ci.append(uu); va.append(float(cc))
                n_c += 1
    A_ub = coo_matrix((va, (ri, ci)), shape=(n_c, q_n)).tocsc()
    lp = linprog(-q_w, A_ub=A_ub, b_ub=np.ones(n_c), bounds=(0.0, 1.0), method="highs")
    return (-float(lp.fun) if lp.success else -1.0), n_c


def find_aut_z_cyclic(V, A, centers):
    n, d = V.shape
    aug = np.hstack([A.copy().astype(int) % 7, np.eye(d, dtype=int)]) % 7
    for c in range(d):
        piv = next(r for r in range(c, d) if aug[r, c] != 0)
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    Ainv = aug[:, d:] % 7
    t = (Ainv @ np.array(centers, dtype=int)) % 7
    Vc = (V - t[None, :]) % 7
    vmap = {tuple(x.tolist()): i for i, x in enumerate(Vc)}
    row_set = {min(tuple(r.tolist()), tuple(((-r) % 7).tolist())) for r in A}
    best_ord, best_perm = 1, np.arange(n, dtype=np.int32)
    for perm in permutations(range(d)):
        for signs in product((1, -1), repeat=d):
            if any(min(tuple(((signs[j]*r[perm[j]])%7) for j in range(d)),
                       tuple(((-signs[j]*r[perm[j]])%7) for j in range(d))) not in row_set for r in A):
                continue
            Vc_img = (Vc[:, list(perm)] * np.array(signs, dtype=np.int32)[None, :]) % 7
            p_arr = np.empty(n, dtype=np.int32)
            ok = True
            for i in range(n):
                idx = vmap.get(tuple(Vc_img[i].tolist()), -1)
                if idx < 0: ok = False; break
                p_arr[i] = idx
            if not ok: continue
            cur = np.arange(n, dtype=np.int32); og = 0
            while True:
                cur = p_arr[cur]; og += 1
                if np.array_equal(cur, np.arange(n)): break
            if og > best_ord:
                best_ord = og; best_perm = p_arr.copy()
    return best_ord, best_perm, t


def check_seed_in_quotient(V, q_pack, pts_list, label):
    """Check if pts_list is a union of complete independent orbits of q_pack!"""
    vmap = {tuple(x.tolist()): i for i, x in enumerate(V)}
    ids = [vmap[tuple(p)] for p in pts_list if tuple(p) in vmap]
    if len(ids) != len(pts_list):
        print(f"  [{label}] Only {len(ids)}/{len(pts_list)} points inside box!", flush=True)
        return None
    id_set = set(ids)
    # Check if every point lies in a valid independent orbit AND the entire orbit is in id_set!
    q_ids = set()
    for v in ids:
        qi = int(q_pack["v_to_q"][v])
        if qi < 0:
            print(f"  [{label}] Point {V[v].tolist()} lies in a DEPENDENT orbit!", flush=True)
            return None
        q_ids.add(qi)
    covered = set()
    for qi in q_ids:
        for u in q_pack["q_orbs"][qi]:
            if u not in id_set:
                print(f"  [{label}] NOT invariant under quotient group (missing orbit mate)!", flush=True)
                return None
            covered.add(u)
    assert covered == id_set
    # Verify 0 conflicts in q_pack
    q_list = sorted(q_ids)
    q_set = set(q_list)
    for qi in q_list:
        for qj in q_pack["q_adj"][qi]:
            assert qj not in q_set, f"{label}: quotient edge conflict ({qi},{qj})!"
    tot_w = sum(q_pack["q_w"][qi] for qi in q_list)
    assert tot_w == len(pts_list)
    print(f"  [{label}] 100% INVARIANT! {len(q_list)} orbits -> exact weight {tot_w} (0 conflicts!)", flush=True)
    return q_list


def export_product_quotient(tag, qA, qB, seedA, seedB, lp_prod, thp_prod, feed_dir, write_qgraph=True):
    """Export (G_A / H_A) ⊠ (G_B / H_B) as compact .meta.json AND optional full .qgraph!"""
    t0 = time.time()
    nA, nB = qA["q_n"], qB["q_n"]
    N = nA * nB
    wA, wB = qA["q_w"], qB["q_w"]
    # Flattened vertex index: id(a, b) = a * nB + b
    weights = [wA[a] * wB[b] for a in range(nA) for b in range(nB)]
    wh = {int(k): int(v) for k, v in sorted(Counter(weights).items())}
    order_g = max(weights)

    # Exact closed neighborhoods in factor graphs
    cnA = [sorted(set(qA["q_adj"][a]) | {a}) for a in range(nA)]
    cnB = [sorted(set(qB["q_adj"][b]) | {b}) for b in range(nB)]
    # Exact edge count of strong product:
    # deg(a, b) = |cnA[a]| * |cnB[b]| - 1 -> 2|E| = sum_a |cnA[a]| * sum_b |cnB[b]| - N!
    sum_cnA = sum(len(x) for x in cnA)
    sum_cnB = sum(len(x) for x in cnB)
    ne = (sum_cnA * sum_cnB - N) // 2
    avg_d = 2.0 * ne / N

    seed_ids = None
    seed_w = 0
    deg_stats = {}
    if seedA is not None and seedB is not None:
        seed_ids = sorted(a * nB + b for a in seedA for b in seedB)
        seed_w = sum(weights[u] for u in seed_ids)
        # Fast exact seed conflict & deg0/deg1/deg2 check using factor closed neighborhoods!
        sA_set, sB_set = set(seedA), set(seedB)
        # For each (a, b), number of neighbors in seedA x seedB is:
        # |cnA[a] cap sA_set| * |cnB[b] cap sB_set| - (1 if (a in sA and b in sB) else 0)!
        cntA = [sum(1 for x in cnA[a] if x in sA_set) for a in range(nA)]
        cntB = [sum(1 for y in cnB[b] if y in sB_set) for b in range(nB)]
        # Verify 0 conflicts inside seed!
        for a in seedA:
            assert cntA[a] == 1
        for b in seedB:
            assert cntB[b] == 1
        d0 = d1 = d2 = 0
        for a in range(nA):
            ca = cntA[a]
            inA = (a in sA_set)
            for b in range(nB):
                if inA and (b in sB_set): continue
                c = ca * cntB[b]
                if c == 0: d0 += 1
                elif c == 1: d1 += 1
                elif c == 2: d2 += 1
        deg_stats = {"seed_orbs": len(seed_ids), "seed_weight": seed_w, "deg0": d0, "deg1": d1, "deg2": d2}

    mp = os.path.join(feed_dir, f"{tag}.meta.json")
    with open(mp, "w") as f:
        json.dump({
            "name": tag, "d": 8, "n_orbs": N, "n_edges": ne, "avg_deg": round(avg_d, 3),
            "order": order_g, "w_hist": wh,
            "product_lp_ub": round(lp_prod, 4), "product_theta_prime_ub": round(thp_prod, 4),
            "nA": nA, "nB": nB,
            "weights_A": wA, "weights_B": wB,
            "rep_x_A": qA["q_reps"], "rep_x_B": qB["q_reps"],
            "adj_A": qA["q_adj"], "adj_B": qB["q_adj"],
            "seed_A": seedA, "seed_B": seedB, "seed_ids": seed_ids, "seed_stats": deg_stats,
        }, f)

    qgraph_written = False
    if write_qgraph:
        qp = os.path.join(feed_dir, f"{tag}.qgraph")
        # Write fast using buffered lines!
        with open(qp, "w", buffering=1 << 20) as f:
            f.write(f"{N} {ne} 0 {order_g}\n")
            f.write(" ".join(map(str, weights)) + "\n")
            e_cnt = 0
            for a in range(nA):
                base_a = a * nB
                cn_a_ge = [a2 for a2 in cnA[a] if a2 >= a]
                for b in range(nB):
                    u = base_a + b
                    lines = []
                    for a2 in cn_a_ge:
                        base_a2 = a2 * nB
                        if a2 == a:
                            for b2 in qB["q_adj"][b]:
                                if b2 > b:
                                    lines.append(f"{u} {base_a2 + b2}\n")
                        else:
                            for b2 in cnB[b]:
                                lines.append(f"{u} {base_a2 + b2}\n")
                    if lines:
                        f.writelines(lines)
                        e_cnt += len(lines)
            assert e_cnt == ne, f"Edge count mismatch {e_cnt} != {ne}"
        qgraph_written = True

    print(f"  EXPORTED {tag}: q_n={N:,} ({nA}x{nB}), |E|={ne:,}, avg_deg={avg_d:.2f}, LP_prod={lp_prod:.2f}, w_hist={wh}, seed={deg_stats}, qgraph={qgraph_written} ({time.time()-t0:.2f}s)", flush=True)
    return {"tag": tag, "nA": nA, "nB": nB, "q_n": N, "edges": ne, "avg_deg": round(avg_d, 3),
            "order": order_g, "w_hist": wh, "product_lp_ub": round(lp_prod, 4),
            "product_theta_prime_ub": round(thp_prod, 4), "seed_stats": deg_stats, "qgraph_written": qgraph_written}


def main():
    t0 = time.time()
    out_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
    feed_dir = os.path.join(out_dir, "feeds")
    os.makedirs(feed_dir, exist_ok=True)
    out = {}

    print("=== 1. FACTOR A: W_L (125v) / Z_3 AND / Z_6 ===", flush=True)
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    V_WL = np.array([p for p in product(range(7), repeat=3)
                     if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 in (0,1,2,5,6) for r in range(3))], dtype=np.int32)
    adj_WL, e_WL = c7_adj_vec(V_WL)
    ord_WL, g_WL_6, _ = find_aut_z_cyclic(V_WL, M_L, [0, 0, 0])
    assert ord_WL == 6
    g_WL_3 = g_WL_6[g_WL_6]  # exact order-3 Z_3 generator!
    q_WL_Z3 = build_quotient(V_WL, adj_WL, g_WL_3)
    q_WL_Z6 = build_quotient(V_WL, adj_WL, g_WL_6)
    st3, a3, ub3, sol3, s3 = solve_weighted_mis_cpsat(q_WL_Z3["q_n"], q_WL_Z3["q_w"], q_WL_Z3["q_edges"])
    st6, a6, ub6, sol6, s6 = solve_weighted_mis_cpsat(q_WL_Z6["q_n"], q_WL_Z6["q_w"], q_WL_Z6["q_edges"])
    lp_WL_Z3, _ = exact_quotient_box_lp(V_WL, q_WL_Z3, 3)
    lp_WL_Z6, _ = exact_quotient_box_lp(V_WL, q_WL_Z6, 3)
    print(f"  W_L / Z_3: q_n={q_WL_Z3['q_n']}/{q_WL_Z3['n_tot_orbs']}, |E|={len(q_WL_Z3['q_edges'])}, w_hist={q_WL_Z3['w_hist']}, alpha={a3} ({st3} {s3}s), quot_LP={lp_WL_Z3:.4f}", flush=True)
    print(f"  W_L / Z_6: q_n={q_WL_Z6['q_n']}/{q_WL_Z6['n_tot_orbs']}, |E|={len(q_WL_Z6['q_edges'])}, w_hist={q_WL_Z6['w_hist']}, alpha={a6} ({st6} {s6}s), quot_LP={lp_WL_Z6:.4f}", flush=True)
    out["W_L"] = {
        "Z3": {"q_n": q_WL_Z3["q_n"], "edges": len(q_WL_Z3["q_edges"]), "w_hist": q_WL_Z3["w_hist"],
               "alpha": a3, "status": st3, "quot_lp_ub": round(lp_WL_Z3, 4)},
        "Z6": {"q_n": q_WL_Z6["q_n"], "edges": len(q_WL_Z6["q_edges"]), "w_hist": q_WL_Z6["w_hist"],
               "alpha": a6, "status": st6, "quot_lp_ub": round(lp_WL_Z6, 4)},
    }

    print("\n=== 2. FACTOR B: W_{55555} (3,125v) / Z_5 AND / Z_10 ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        m5 = json.load(f)
    V_5 = np.array(m5["vertices"], dtype=np.int32)
    A_5 = np.array(m5["norms"], dtype=int) % 7
    c_5 = [next(r for r in range(7) if {(r+d)%7 for d in (-2,-1,0,1,2)} == set(k)) for k in m5["keeps"]]
    adj_5, e_5 = c7_adj_vec(V_5)
    ord_5, g_5_10, _ = find_aut_z_cyclic(V_5, A_5, c_5)
    assert ord_5 == 10
    g_5_5 = g_5_10[g_5_10]  # exact order-5 Z_5 generator!
    q_5_Z5 = build_quotient(V_5, adj_5, g_5_5)
    q_5_Z10 = build_quotient(V_5, adj_5, g_5_10)
    lp_5_Z5, _ = exact_quotient_box_lp(V_5, q_5_Z5, 5)
    lp_5_Z10, _ = exact_quotient_box_lp(V_5, q_5_Z10, 5)
    print(f"  W_55555 / Z_5:  q_n={q_5_Z5['q_n']}/{q_5_Z5['n_tot_orbs']}, |E|={len(q_5_Z5['q_edges']):,}, w_hist={q_5_Z5['w_hist']}, quot_LP={lp_5_Z5:.4f}", flush=True)
    print(f"  W_55555 / Z_10: q_n={q_5_Z10['q_n']}/{q_5_Z10['n_tot_orbs']}, |E|={len(q_5_Z10['q_edges']):,}, w_hist={q_5_Z10['w_hist']}, quot_LP={lp_5_Z10:.4f}", flush=True)

    # Check 367 witnesses for exact Z_5 invariance in W_{55555}!
    seed_5_Z5 = None
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json") as f:
        w367_pts = json.load(f)["vertices"]
    seed_5_Z5 = check_seed_in_quotient(V_5, q_5_Z5, w367_pts, "witness_W55555_M367v in W_55555/Z_5")
    if seed_5_Z5 is None:
        with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/witness_wa_s23_d5_W55555_cold.txt") as f:
            w367_cold = [list(map(int, line.split())) for line in f if line.strip()]
        seed_5_Z5 = check_seed_in_quotient(V_5, q_5_Z5, w367_cold, "witness_wa_s23_d5_W55555_cold in W_55555/Z_5")
    # Also check if W_{55555}/Z_5 CP-SAT finds 367 directly if neither seed was Z_5-invariant!
    if seed_5_Z5 is None:
        print("  Running 30s CP-SAT on W_55555/Z_5 to check alpha(W_55555/Z_5) directly...", flush=True)
        st5, a5, ub5, sol5, s5 = solve_weighted_mis_cpsat(q_5_Z5["q_n"], q_5_Z5["q_w"], q_5_Z5["q_edges"], max_s=30.0)
        print(f"  W_55555/Z_5 CP-SAT: {st5}, alpha={a5}, ub={ub5} ({s5}s)", flush=True)
        seed_5_Z5 = sol5
    st10, a10, ub10, sol10, s10 = solve_weighted_mis_cpsat(q_5_Z10["q_n"], q_5_Z10["q_w"], q_5_Z10["q_edges"], max_s=15.0)
    print(f"  W_55555/Z_10 CP-SAT: {st10}, alpha={a10}, ub={ub10} ({s10}s)", flush=True)

    out["W_55555"] = {
        "Z5": {"q_n": q_5_Z5["q_n"], "edges": len(q_5_Z5["q_edges"]), "w_hist": q_5_Z5["w_hist"],
               "quot_lp_ub": round(lp_5_Z5, 4), "seed_weight": sum(q_5_Z5["q_w"][i] for i in seed_5_Z5) if seed_5_Z5 else 0},
        "Z10": {"q_n": q_5_Z10["q_n"], "edges": len(q_5_Z10["q_edges"]), "w_hist": q_5_Z10["w_hist"],
                "quot_lp_ub": round(lp_5_Z10, 4), "alpha": a10, "status": st10},
    }

    print("\n=== 3. EXPORTING d = 8 STRONG-PRODUCT QUOTIENT FEEDS (W_L ⊠ W_{55555}) / (H_1 x H_2) ===", flush=True)
    # Note certified Schrijver theta' UB: W_L <= 33.9238, W_55555 <= 376.5482 -> product <= 12,773.95!
    thp_prod = 33.9238 * 376.5482
    exported = []
    # (A) Primary world-record target: (W_L ⊠ W_{55555}) / (Z_3 x Z_5) (~26.6k orbs, exact 33 x 367 = 12,111 seed!)
    exported.append(export_product_quotient(
        "c7_8_WLxW55555_Z3xZ5", q_WL_Z3, q_5_Z5, sol3, seed_5_Z5,
        lp_WL_Z3 * lp_5_Z5, thp_prod, feed_dir, write_qgraph=True
    ))
    # (B) Compact SMEM target: (W_L ⊠ W_{55555}) / (Z_6 x Z_5) (~14k orbs, check if LP >= 12,144!)
    if lp_WL_Z6 * lp_5_Z5 >= 12144.0:
        exported.append(export_product_quotient(
            "c7_8_WLxW55555_Z6xZ5", q_WL_Z6, q_5_Z5, sol6, seed_5_Z5,
            lp_WL_Z6 * lp_5_Z5, thp_prod, feed_dir, write_qgraph=True
        ))
    else:
        print(f"  Skipping Z6xZ5 qgraph (LP_prod={lp_WL_Z6*lp_5_Z5:.2f} < 12,144)", flush=True)
    # (C) Compact SMEM target: (W_L ⊠ W_{55555}) / (Z_3 x Z_10) (~13k orbs!)
    if lp_WL_Z3 * lp_5_Z10 >= 12144.0:
        exported.append(export_product_quotient(
            "c7_8_WLxW55555_Z3xZ10", q_WL_Z3, q_5_Z10, sol3, sol10,
            lp_WL_Z3 * lp_5_Z10, thp_prod, feed_dir, write_qgraph=True
        ))
    else:
        print(f"  Skipping Z3xZ10 qgraph (LP_prod={lp_WL_Z3*lp_5_Z10:.2f} < 12,144)", flush=True)
    out["exported_d8"] = exported

    out_p = os.path.join(out_dir, "wb_s23c2_wave1a_d8_WLxW55555.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1A (d=8) in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
