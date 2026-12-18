#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B-3 (EXACT Decision of alpha(Paley(13) ⊠ C_7^2) == 35 vs <= 34!):
Using alpha(Paley(13) ⊠ C_7) = 10 (exact, #429 — ALSO re-verified here in 0.1s!),
for ANY 35-vertex IS in Paley(13) ⊠ C_7^2:
  sum_{a=0}^6 (n_a + n_{a+1}) = 70 = 7 * 10 => n_a + n_{a+1} = 10 for all a in Z_7
  => since 7 is ODD, EVERY row and EVERY column of Z_7^2 has EXACTLY 5 vertices!!
If M=35 is INFEASIBLE, then alpha(Paley(13) ⊠ C_7^2) <= 34 => alpha(Paley(13) ⊠ C_7^3) <= floor(7*34/2) = 119 < 121,
INSTANTLY CLOSING Paley(13) ⊠ C_7^3 (< 1109) for @paley-complement-forge!
"""
import json, os, time
from ortools.sat.python import cp_model

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"

def paley_qr(p): return set((x*x)%p for x in range(1, p))
def paley_adj(p):
    qr = paley_qr(p)
    return [[(i!=j and ((i-j)%p) in qr) for j in range(p)] for i in range(p)]
def paley_triangles(p):
    adj = paley_adj(p)
    return [(a,b,c) for a in range(p) for b in range(a+1,p) if adj[a][b]
            for c in range(b+1,p) if adj[a][c] and adj[b][c]]

def verify_d1_exact():
    """Independently certify exact alpha(Paley(13) ⊠ C_7) = 10, alpha(Paley(17) ⊠ C_7) = 10,
    alpha(Paley(13) ⊠ C_7^c) = 6, alpha(Paley(17) ⊠ C_7^c) = 6!"""
    out = {}
    for p in (13, 17):
        tris_H = paley_triangles(p)
        for is_comp in (False, True):
            m = cp_model.CpModel()
            x = [[m.NewBoolVar(f"x_{h}_{a}") for a in range(7)] for h in range(p)]
            m.Add(x[0][0] == 1)
            clqs_G = [(a, (a+2)%7, (a+4)%7) for a in range(7)] if is_comp else [(a, (a+1)%7) for a in range(7)]
            for ha, hb, hc in tris_H:
                for cg in clqs_G:
                    m.Add(sum(x[h][a] for h in (ha, hb, hc) for a in cg) <= 1)
            m.Maximize(sum(x[h][a] for h in range(p) for a in range(7)))
            s = cp_model.CpSolver()
            s.parameters.num_search_workers = 8
            st = s.Solve(m)
            val = int(round(s.ObjectiveValue()))
            assert st == cp_model.OPTIMAL
            key = f"Paley({p})x{'C7c' if is_comp else 'C7'}"
            out[key] = val
            print(f"[d=1 EXACT] alpha({key}) = {val} (OPTIMAL)", flush=True)
    return out

def test_paley13_c7_2_target(target_M, tlim=90.0):
    t0 = time.time()
    p = 13
    tris_H = paley_triangles(p)
    edges_G = [(a, (a+1)%7) for a in range(7)]
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{h}_{a}_{b}") for b in range(7)] for a in range(7)] for h in range(p)]
    m.Add(x[0][0][0] == 1)

    # 12-cliques: K_3(H) x K_2 x K_2
    for ha, hb, hc in tris_H:
        for e1 in edges_G:
            for e2 in edges_G:
                m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in e1 for b in e2) <= 1)

    # K_3-slice <= 10 & K_3-tube <= 3
    c_vars = [m.NewIntVar(0, 10, f"c_{h}") for h in range(p)]
    for h in range(p):
        m.Add(c_vars[h] == sum(x[h][a][b] for a in range(7) for b in range(7)))
    for ha, hb, hc in tris_H:
        m.Add(c_vars[ha] + c_vars[hb] + c_vars[hc] <= 10)
        for e1 in edges_G:
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in e1 for b in range(7)) <= 3)
            m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in range(7) for b in e1) <= 3)

    # HUGE NEW CUTS from exact alpha(Paley(13) ⊠ C_7) = 10!!
    row = [m.NewIntVar(0, 10, f"r_{a}") for a in range(7)]
    col = [m.NewIntVar(0, 10, f"k_{b}") for b in range(7)]
    for a in range(7):
        m.Add(row[a] == sum(x[h][a][b] for h in range(p) for b in range(7)))
        m.Add(col[a] == sum(x[h][b][a] for h in range(p) for b in range(7)))
    for a in range(7):
        m.Add(row[a] + row[(a+1)%7] <= 10)
        m.Add(col[a] + col[(a+1)%7] <= 10)

    # Also exact cell bound: each (a,b) in Z_7^2 has at most alpha(Paley(13)) = 3 vertices,
    # and every K_2-cell (a,b)-(a,b+1) has <= 3, and every 2x2 box in Z_7^2 has <= 3!!
    for e1 in edges_G:
        for e2 in edges_G:
            m.Add(sum(x[h][a][b] for h in range(p) for a in e1 for b in e2) <= 3)

    # Symmetry breaking: c_0 >= c_h
    for h in range(1, p):
        m.Add(c_vars[0] >= c_vars[h])

    # If target_M == 35, exact zero-slack forces row[a] == 5 and col[a] == 5 for all a!
    m.Add(sum(c_vars) >= target_M)
    if target_M == 35:
        for a in range(7):
            m.Add(row[a] == 5)
            m.Add(col[a] == 5)

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tlim
    s.parameters.num_search_workers = 12
    st = s.Solve(m)
    sname = s.StatusName(st)
    el = time.time() - t0
    print(f"[Paley(13) ⊠ C_7^2 M>={target_M}] {sname} in {el:.2f}s (branches={s.NumBranches()}, conflicts={s.NumConflicts()})", flush=True)
    verts = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[h, a, b] for h in range(p) for a in range(7) for b in range(7) if s.Value(x[h][a][b]) == 1]
        cnts = [int(s.Value(c_vars[h])) for h in range(p)]
        print(f"  FOUND M={len(verts)} counts={cnts} rows={[s.Value(r) for r in row]} cols={[s.Value(k) for k in col]}", flush=True)
    return sname, el, verts

def main():
    d1 = verify_d1_exact()
    st35, el35, v35 = test_paley13_c7_2_target(35, tlim=90.0)
    res = {"d1_exact": d1, "M35": {"status": st35, "sec": round(el35, 3)}}
    if st35 == "INFEASIBLE":
        print("!!! PROVEN: alpha(Paley(13) ⊠ C_7^2) <= 34 => alpha(Paley(13) ⊠ C_7^3) <= 119 < 121 (CLOSES Paley(13) ⊠ C_7^3!) !!!", flush=True)
        res["paley13_c7_2_ub"] = 34
        res["paley13_c7_3_ub"] = 119
        # Also check M=34!
        st34, el34, v34 = test_paley13_c7_2_target(34, tlim=60.0)
        res["M34"] = {"status": st34, "sec": round(el34, 3)}
        if v34:
            res["M34"]["size"] = len(v34)
            with open(f"{OUT_DIR}/witness_wb_c1_paley13_c7_2_M{len(v34)}.json", "w") as f:
                json.dump({"M": len(v34), "vertices": v34}, f, indent=2)
    elif v35:
        with open(f"{OUT_DIR}/witness_wb_c1_paley13_c7_2_M35.json", "w") as f:
            json.dump({"M": len(v35), "vertices": v35}, f, indent=2)
    with open(f"{OUT_DIR}/wb_c1_s2b_paley13_c7_2_exact35.json", "w") as f:
        json.dump(res, f, indent=2)

if __name__ == "__main__":
    main()
