#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B-2 & 2B-3:
Exact CP-SAT + Triangle/Clique-Cut solver for small Paley products:
  1. Paley(13) ⊠ (C_7^c)^2  (637v, ceiling <= 15; 15 -> alpha((C_7^c)^4)>=18 WR; M_2 gates Paley(13)⊠(C_7^c)^3!)
  2. Paley(13) ⊠ C_7^2      (637v, ceiling <= 38; 38 -> alpha(C_7^4)>=112 WR; N_2 gates Paley(13)⊠C_7^3!)
  3. Paley(17) ⊠ (C_7^c)^2  (833v, ceiling <= 17; unbalanced 17 -> >=18 WR!)
  4. Paley(17) ⊠ C_7^2      (833v, 43 -> alpha(C_7^4)>=109 WR!)
Also evaluates exact non-uniform quadratic lift max_{r,c} Q_{r,c}(u) on EVERY witness!
"""
import json, os, sys, time
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
os.makedirs(OUT_DIR, exist_ok=True)

def paley_qr(p):
    return set((x * x) % p for x in range(1, p))

def paley_qnr(p):
    qr = paley_qr(p)
    return [x for x in range(1, p) if x not in qr]

def paley_adj(p):
    qr = paley_qr(p)
    adj = [[False] * p for _ in range(p)]
    for i in range(p):
        for j in range(p):
            if i != j and ((i - j) % p) in qr:
                adj[i][j] = True
    return adj

def paley_triangles(p):
    adj = paley_adj(p)
    tris = []
    for a in range(p):
        for b in range(a + 1, p):
            if not adj[a][b]: continue
            for c in range(b + 1, p):
                if adj[a][c] and adj[b][c]:
                    tris.append((a, b, c))
    return tris

def paley_edges(p):
    adj = paley_adj(p)
    return [(a, b) for a in range(p) for b in range(a + 1, p) if adj[a][b]]

def best_paley_quad_lift(p, counts):
    """Exact max_{r in QNR, c in F_p} sum_x counts[x] * counts[(r*x + c) % p]."""
    best = (-1, None, None)
    for r in paley_qnr(p):
        for c in range(p):
            val = sum(counts[x] * counts[(r * x + c) % p] for x in range(p))
            if val > best[0]:
                best = (val, r, c)
    return best

def verify_paley_prod(p, is_comp, verts):
    """Zero-trust independent verification of an IS in Paley(p) ⊠ G^2."""
    qr = paley_qr(p)
    adj_set = {2, 3, 4, 5} if is_comp else {1, 6}
    for i in range(len(verts)):
        a0, a1, a2 = verts[i]
        for j in range(i + 1, len(verts)):
            b0, b1, b2 = verts[j]
            if (a0, a1, a2) == (b0, b1, b2):
                raise AssertionError("duplicate vertex")
            h_conf = (a0 == b0) or (((a0 - b0) % p) in qr)
            g1_conf = (a1 == b1) or (((a1 - b1) % 7) in adj_set)
            g2_conf = (a2 == b2) or (((a2 - b2) % 7) in adj_set)
            if h_conf and g1_conf and g2_conf:
                raise AssertionError(f"CONFLICT: {verts[i]} vs {verts[j]}")
    return True

def solve_paley_c7c2(p, tlim=180.0, target_lb=None):
    """Exact CP-SAT for Paley(p) ⊠ (C_7^c)^2."""
    t0 = time.time()
    tris_H = paley_triangles(p)
    edges_H = paley_edges(p)
    tris_G = [(a, (a + 2) % 7, (a + 4) % 7) for a in range(7)]  # 7 K_3's covering every edge of C_7^c

    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{h}_{a}_{b}") for b in range(7)] for a in range(7)] for h in range(p)]

    # Symmetry breaking: vertex-transitive, so WLOG (0, 0, 0) is in IS (assuming alpha >= 1)
    m.Add(x[0][0][0] == 1)

    # Check if every edge of Paley(p) is covered by tris_H (true for p=13, 17, 29!)
    covered_edges = set()
    for a, b, c in tris_H:
        covered_edges.add((a, b)); covered_edges.add((a, c)); covered_edges.add((b, c))
    uncovered = [e for e in edges_H if e not in covered_edges]
    assert len(uncovered) == 0, f"Uncovered edges in Paley({p})"

    # 1. Exact 27-cliques: K_3(H) ⊠ K_3(C_7^c) ⊠ K_3(C_7^c) — covers EVERY edge of Paley(p) ⊠ (C_7^c)^2!
    for ha, hb, hc in tris_H:
        for t1 in tris_G:
            for t2 in tris_G:
                m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in t1 for b in t2) <= 1)

    # 2. Exact K_3-slice cuts: alpha(K_3 ⊠ (C_7^c)^2) = alpha((C_7^c)^2) = 4!
    c_vars = [m.NewIntVar(0, 4, f"c_{h}") for h in range(p)]
    for h in range(p):
        m.Add(c_vars[h] == sum(x[h][a][b] for a in range(7) for b in range(7)))
    for ha, hb, hc in tris_H:
        m.Add(c_vars[ha] + c_vars[hb] + c_vars[hc] <= 4)

    # 3. Exact K_3-tube cuts: alpha(K_3 ⊠ K_3 ⊠ C_7^c) = alpha(C_7^c) = 2!
    for ha, hb, hc in tris_H:
        for t1 in tris_G:
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in t1 for b in range(7)) <= 2)
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in range(7) for b in t1) <= 2)

    # 4. Also C_5-subgraphs or max-slice symmetry break: WLOG c_0 >= c_h for all h!
    # Wait: since we ALREADY fixed (0,0,0) in IS, is WLOG c_0 = max_h c_h compatible with (0,0,0) in IS?
    # YES! Because Aut(Paley(p) ⊠ (C_7^c)^2) = Aut(Paley(p)) x Aut((C_7^c)^2):
    # first map a max-size slice to h=0 using Aut(Paley(p)), THEN translate a vertex in slice 0 to (0,0) using Z_7^2!
    for h in range(1, p):
        m.Add(c_vars[0] >= c_vars[h])

    tot = sum(c_vars)
    if target_lb is not None:
        m.Add(tot >= target_lb)
    m.Maximize(tot)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 16
    st = s.Solve(m)
    el = time.time() - t0
    sname = s.StatusName(st)
    res = {
        "graph": f"Paley({p}) ⊠ (C_7^c)^2",
        "p": p, "is_comp": True, "target_lb": target_lb,
        "status": sname, "elapsed_sec": round(el, 3),
        "best_bound": int(round(s.BestObjectiveBound())) if st != cp_model.INFEASIBLE else None,
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[h, a, b] for h in range(p) for a in range(7) for b in range(7) if s.Value(x[h][a][b]) == 1]
        verify_paley_prod(p, True, verts)
        counts = [int(s.Value(c_vars[h])) for h in range(p)]
        qval, r_best, c_best = best_paley_quad_lift(p, counts)
        res["M"] = len(verts)
        res["counts"] = counts
        res["max_quad_lift"] = qval
        res["best_rc"] = [r_best, c_best]
        res["slicing_ub_d3"] = (7 * len(verts)) // 3 if st == cp_model.OPTIMAL else (7 * res["best_bound"]) // 3
        res["vertices"] = verts
        print(f"[Paley({p}) ⊠ (C_7^c)^2] {sname} M={len(verts)} (ub={res['best_bound']}) counts={counts} max_Q={qval} (ceil(M^2/p)={(len(verts)**2+p-1)//p}) d3_slice_ub<={res['slicing_ub_d3']} ({el:.2f}s)", flush=True)
    else:
        print(f"[Paley({p}) ⊠ (C_7^c)^2] {sname} target_lb={target_lb} ({el:.2f}s)", flush=True)
    return res

def solve_paley_c7_2(p, tlim=180.0, target_lb=None):
    """Exact CP-SAT for Paley(p) ⊠ C_7^2."""
    t0 = time.time()
    tris_H = paley_triangles(p)
    edges_G = [(a, (a + 1) % 7) for a in range(7)]  # 7 K_2's covering every edge of C_7

    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{h}_{a}_{b}") for b in range(7)] for a in range(7)] for h in range(p)]
    m.Add(x[0][0][0] == 1)

    # 1. Exact 12-cliques: K_3(H) ⊠ K_2(C_7) ⊠ K_2(C_7) — covers EVERY edge!
    for ha, hb, hc in tris_H:
        for e1 in edges_G:
            for e2 in edges_G:
                m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in e1 for b in e2) <= 1)

    # 2. Exact K_3-slice cuts: alpha(K_3 ⊠ C_7^2) = alpha(C_7^2) = 10!
    c_vars = [m.NewIntVar(0, 10, f"c_{h}") for h in range(p)]
    for h in range(p):
        m.Add(c_vars[h] == sum(x[h][a][b] for a in range(7) for b in range(7)))
    for ha, hb, hc in tris_H:
        m.Add(c_vars[ha] + c_vars[hb] + c_vars[hc] <= 10)

    # 3. Exact K_3-tube cuts: alpha(K_3 ⊠ K_2 ⊠ C_7) = alpha(C_7) = 3!
    for ha, hb, hc in tris_H:
        for e1 in edges_G:
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in e1 for b in range(7)) <= 3)
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in range(7) for b in e1) <= 3)

    # 4. Symmetry break: WLOG c_0 >= c_h for all h
    for h in range(1, p):
        m.Add(c_vars[0] >= c_vars[h])

    # 5. Also for Paley(13): every non-edge in Paley(13)? No, check independent sets of Paley(p):
    # What is alpha(Paley(13)) = 3, and every vertex has 6 neighbors and 6 non-neighbors.
    # For any 5-cycle inside Paley(p)? Notice alpha(C_5 ⊠ C_7^2) = 23 (proven in Stage 20)!
    # Find induced/non-induced 5-cycles in Paley(p)! (Adding C_5 ⊠ C_7^2 <= 23 cuts is HUGE!)
    adj = paley_adj(p)
    c5_cuts = 0
    seen_c5 = set()
    for v0 in range(p):
        for v1 in range(v0 + 1, p):
            if not adj[v0][v1]: continue
            for v2 in range(v0 + 1, p):
                if v2 == v1 or not adj[v1][v2]: continue
                for v3 in range(v0 + 1, p):
                    if v3 in (v1, v2) or not adj[v2][v3]: continue
                    for v4 in range(v1 + 1, p):  # break direction v1 < v4
                        if v4 in (v2, v3) or not adj[v3][v4] or not adj[v4][v0]: continue
                        key = tuple(sorted((v0, v1, v2, v3, v4)))
                        # Wait: any subgraph containing a spanning C_5 has alpha(H[S] ⊠ C_7^2) <= alpha(C_5 ⊠ C_7^2) = 23!
                        if key not in seen_c5:
                            seen_c5.add(key)
                            m.Add(sum(c_vars[v] for v in key) <= 23)
                            c5_cuts += 1
    print(f"[Paley({p}) ⊠ C_7^2] Built model with {len(tris_H)} K_3-cuts (<=10) + {c5_cuts} C_5-sub-cuts (<=23)...", flush=True)

    tot = sum(c_vars)
    if target_lb is not None:
        m.Add(tot >= target_lb)
    m.Maximize(tot)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 16
    st = s.Solve(m)
    el = time.time() - t0
    sname = s.StatusName(st)
    res = {
        "graph": f"Paley({p}) ⊠ C_7^2",
        "p": p, "is_comp": False, "target_lb": target_lb,
        "status": sname, "elapsed_sec": round(el, 3),
        "best_bound": int(round(s.BestObjectiveBound())) if st != cp_model.INFEASIBLE else None,
        "c5_cuts": c5_cuts,
    }
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[h, a, b] for h in range(p) for a in range(7) for b in range(7) if s.Value(x[h][a][b]) == 1]
        verify_paley_prod(p, False, verts)
        counts = [int(s.Value(c_vars[h])) for h in range(p)]
        qval, r_best, c_best = best_paley_quad_lift(p, counts)
        res["M"] = len(verts)
        res["counts"] = counts
        res["max_quad_lift"] = qval
        res["best_rc"] = [r_best, c_best]
        res["slicing_ub_d3"] = (7 * len(verts)) // 2 if st == cp_model.OPTIMAL else (7 * res["best_bound"]) // 2
        res["vertices"] = verts
        print(f"[Paley({p}) ⊠ C_7^2] {sname} M={len(verts)} (ub={res['best_bound']}) counts={counts} max_Q={qval} (ceil(M^2/p)={(len(verts)**2+p-1)//p}) d3_slice_ub<={res['slicing_ub_d3']} ({el:.2f}s)", flush=True)
    else:
        print(f"[Paley({p}) ⊠ C_7^2] {sname} target_lb={target_lb} ({el:.2f}s)", flush=True)
    return res

def main():
    all_res = {}
    # Priority 1: Paley(13) ⊠ (C_7^c)^2 (637v)
    r1 = solve_paley_c7c2(13, tlim=180.0)
    all_res["paley13_c7c2"] = r1
    if "vertices" in r1:
        with open(f"{OUT_DIR}/witness_wb_c1_paley13_c7c2.json", "w") as f:
            json.dump(r1, f, indent=2)

    # Priority 2: Paley(13) ⊠ C_7^2 (637v)
    r2 = solve_paley_c7_2(13, tlim=240.0)
    all_res["paley13_c7_2"] = r2
    if "vertices" in r2:
        with open(f"{OUT_DIR}/witness_wb_c1_paley13_c7_2.json", "w") as f:
            json.dump(r2, f, indent=2)

    # Priority 3: Paley(17) ⊠ (C_7^c)^2 (833v)
    r3 = solve_paley_c7c2(17, tlim=180.0)
    all_res["paley17_c7c2"] = r3
    if "vertices" in r3:
        with open(f"{OUT_DIR}/witness_wb_c1_paley17_c7c2.json", "w") as f:
            json.dump(r3, f, indent=2)

    # Priority 4: Paley(17) ⊠ C_7^2 (833v)
    r4 = solve_paley_c7_2(17, tlim=240.0)
    all_res["paley17_c7_2"] = r4
    if "vertices" in r4:
        with open(f"{OUT_DIR}/witness_wb_c1_paley17_c7_2.json", "w") as f:
            json.dump(r4, f, indent=2)

    with open(f"{OUT_DIR}/wb_c1_s2b_paley_d2_summary.json", "w") as f:
        json.dump({k: {kk: vv for kk, vv in v.items() if kk != "vertices"} for k, v in all_res.items()}, f, indent=2)
    print(f"[DONE] Saved {OUT_DIR}/wb_c1_s2b_paley_d2_summary.json", flush=True)

if __name__ == "__main__":
    main()
