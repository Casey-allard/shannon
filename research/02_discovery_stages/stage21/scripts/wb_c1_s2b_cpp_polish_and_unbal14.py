#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B (Fast C++ Metropolis SA Polish + Exact Paley(13) Unbalanced Q Check):
1. Runs our C++ Metropolis SA + (2,1) forge (w=1) on:
   - Paley(13) ⊠ C_7^2      (637v, ub <= 35, CP-SAT got 33 -> push to 34/35!)
   - Paley(17) ⊠ C_7^2      (833v, ub <= 35, CP-SAT got 34 -> push to 35!)
   - C_5 ⊠ (C_7^c)^3       (1,715v, 19 vs 20 -> 500M SA check for 20!)
   - C_5 ⊠ C_7^3           (1,715v, 74 vs 75 -> check 75 & unbalanced Q_max!)
2. Exact CP-SAT check on Paley(13) ⊠ (C_7^c)^2 (exact alpha = 14):
   Can ANY 14-vertex (or <=14-vertex) IS achieve non-uniform quadratic lift max_{r,c} Q_{r,c} >= 17 or 18?
   (Proving exact max_Q over ALL IS in Paley(13) ⊠ (C_7^c)^2!)
"""
import json, os, subprocess, sys, time
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2b_paley13_17_d2 import (
    paley_qr, paley_qnr, paley_triangles, best_paley_quad_lift, verify_paley_prod
)

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"
TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work"
os.makedirs(TMP_DIR, exist_ok=True)

def build_prod_graph(H_type, d, is_comp):
    """Build vertex list and conflict edge list for H ⊠ G^d."""
    if H_type == "C5":
        p = 5
        h_adj = lambda a, b: a == b or ((a - b) % 5) in (1, 4)
    else:
        p = int(H_type.replace("Paley", ""))
        qr = paley_qr(p)
        h_adj = lambda a, b: a == b or ((a - b) % p) in qr
    g_adj = (lambda a, b: ((a - b) % 7) in (0, 2, 3, 4, 5)) if is_comp else (lambda a, b: ((a - b) % 7) in (0, 1, 6))

    import itertools
    g_verts = list(itertools.product(range(7), repeat=d))
    verts = [(h,) + gv for h in range(p) for gv in g_verts]
    n = len(verts)
    edges = []
    for i in range(n):
        v1 = verts[i]
        for j in range(i + 1, n):
            v2 = verts[j]
            if h_adj(v1[0], v2[0]) and all(g_adj(v1[k], v2[k]) for k in range(1, d + 1)):
                edges.append((i, j))
    return p, verts, edges

def run_sa_prod(name, H_type, d, is_comp, target_w, bpath, steps=1500000, restarts=16, threads=12):
    p, verts, edges = build_prod_graph(H_type, d, is_comp)
    n = len(verts)
    gpath = f"{TMP_DIR}/p_{name}.txt"
    opath = f"{TMP_DIR}/p_{name}_out.txt"
    with open(gpath, "w") as f:
        f.write(f"{n} {len(edges)}\n")
        f.write(" ".join(["1"] * n) + "\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
    t0 = time.time()
    try:
        subprocess.run([bpath, gpath, opath, str(target_w), str(threads), str(steps), str(restarts)],
                       check=True, stdout=subprocess.DEVNULL)
        with open(opath) as f:
            hdr = f.readline().split()
            best_M = int(hdr[0]); n_hits = int(hdr[1])
            sols = []
            for line in f:
                parts = list(map(int, line.split()))
                sols.append((parts[0], parts[2:]))
        el = time.time() - t0
        best_Q = 0; best_sol = None; best_cnts = None
        for M_val, ids in sols:
            pts = [list(verts[i]) for i in ids]
            cnts = [0] * p
            for pt in pts: cnts[pt[0]] += 1
            if H_type == "C5":
                q = max(cnts[k]**2 + (cnts[(k-1)%5]+cnts[(k+1)%5])*(cnts[(k-2)%5]+cnts[(k+2)%5]) for k in range(5))
            else:
                q = best_paley_quad_lift(p, cnts)[0]
            if M_val == best_M and q > best_Q:
                best_Q = q; best_sol = pts; best_cnts = cnts
            elif q > best_Q:
                best_Q = q; best_sol = pts; best_cnts = cnts
        print(f"[SA {name}] n={n} best_M={best_M} hits>={target_w}: {n_hits}, best_Q={best_Q}, counts={best_cnts} ({el:.1f}s)", flush=True)
        if best_sol is not None:
            # Verify 0 conflicts!
            if H_type != "C5":
                verify_paley_prod(p, is_comp, best_sol)
            with open(f"{OUT_DIR}/witness_wb_c1_sa_{name}_M{len(best_sol)}_Q{best_Q}.json", "w") as f:
                json.dump({"graph": name, "M": len(best_sol), "counts": best_cnts, "max_Q": best_Q, "vertices": best_sol}, f, indent=2)
        return {"graph": name, "n": n, "best_M": best_M, "n_hits": n_hits, "best_Q": best_Q, "counts": best_cnts, "sec": round(el, 2)}
    finally:
        for pp in (gpath, opath):
            if os.path.exists(pp): os.remove(pp)

def exact_max_Q_paley13_c7c2():
    """Exact CP-SAT proving whether ANY IS of Paley(13) ⊠ (C_7^c)^2 achieves Q_{r,c} >= 17 (or 18)!
    Because Aut(Paley(13)) acts transitively on all (r, c) with r in QNR_13, WLOG fix r=2, c=0!
    So we directly maximize Q_{2,0}(c) = sum_{x=0}^{12} c_x * c_{(2x)%13} over ALL IS of Paley(13) ⊠ (C_7^c)^2!"""
    print("\n=== EXACT max Q_{2,0} ON Paley(13) ⊠ (C_7^c)^2 (637v) ===", flush=True)
    t0 = time.time()
    p = 13
    tris_H = paley_triangles(p)
    tris_G = [(a, (a+2)%7, (a+4)%7) for a in range(7)]
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{h}_{a}_{b}") for b in range(7)] for a in range(7)] for h in range(p)]
    for ha, hb, hc in tris_H:
        for t1 in tris_G:
            for t2 in tris_G:
                m.Add(sum(x[h][a][b] for h in (ha, hb, hc) for a in t1 for b in t2) <= 1)
    c = [m.NewIntVar(0, 4, f"c_{h}") for h in range(p)]
    for h in range(p):
        m.Add(c[h] == sum(x[h][a][b] for a in range(7) for b in range(7)))
    for ha, hb, hc in tris_H:
        m.Add(c[ha] + c[hb] + c[hc] <= 4)
    # Exact quadratic objective Q_{2,0} = sum_h c[h] * c[(2*h)%13]
    prods = []
    for h in range(p):
        pr = m.NewIntVar(0, 16, f"pr_{h}")
        m.AddMultiplicationEquality(pr, [c[h], c[(2 * h) % p]])
        prods.append(pr)
    Q = m.NewIntVar(0, 20, "Q20")
    m.Add(Q == sum(prods))
    m.Add(Q >= 17)
    m.Maximize(Q)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 60.0
    s.parameters.num_search_workers = 12
    st = s.Solve(m)
    el = time.time() - t0
    sname = s.StatusName(st)
    print(f"  [Paley(13) ⊠ (C_7^c)^2 Q_{{2,0}} >= 17] {sname} in {el:.2f}s!", flush=True)
    res = {"status": sname, "sec": round(el, 3)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        verts = [[h, a, b] for h in range(p) for a in range(7) for b in range(7) if s.Value(x[h][a][b]) == 1]
        verify_paley_prod(p, True, verts)
        cnts = [int(s.Value(c[h])) for h in range(p)]
        qval = int(round(s.ObjectiveValue()))
        res.update({"M": len(verts), "counts": cnts, "Q20": qval})
        print(f"  !!! FOUND Paley(13)⊠(C_7^c)^2 Q={qval} (M={len(verts)}, counts={cnts}) !!!", flush=True)
        with open(f"{OUT_DIR}/witness_wb_c1_paley13_c7c2_Q{qval}_M{len(verts)}.json", "w") as f:
            json.dump({"M": len(verts), "counts": cnts, "Q20": qval, "vertices": verts}, f, indent=2)
    return res

def main():
    bpath = f"{TMP_DIR}/sa_prod_polish"
    env = os.environ.copy(); env["TMPDIR"] = TMP_DIR
    subprocess.run(["g++", "-O3", "-march=native", "-pthread",
                    "/home/callard/shannon/research/02_discovery_stages/stage21/scripts/wb_c1_s2a_z5_cpp_forge.cpp",
                    "-o", bpath], check=True, env=env)
    out = {}
    try:
        out["paley13_c7_2"] = run_sa_prod("paley13_c7_2", "Paley13", 2, False, 34, bpath, steps=1000000, restarts=16, threads=12)
        out["paley17_c7_2"] = run_sa_prod("paley17_c7_2", "Paley17", 2, False, 35, bpath, steps=1000000, restarts=16, threads=12)
        out["c5_c7c_3"] = run_sa_prod("c5_c7c_3", "C5", 3, True, 19, bpath, steps=1500000, restarts=16, threads=12)
        out["c5_c7_3"] = run_sa_prod("c5_c7_3", "C5", 3, False, 74, bpath, steps=1500000, restarts=16, threads=12)
    finally:
        if os.path.exists(bpath): os.remove(bpath)
    out["paley13_c7c2_exact_Q17"] = exact_max_Q_paley13_c7c2()
    with open(f"{OUT_DIR}/wb_c1_s2b_cpp_polish_and_unbal14.json", "w") as f:
        json.dump(out, f, indent=2)
    print("[DONE 2B C++ Polish & Unbalanced Q17]", flush=True)

if __name__ == "__main__":
    main()
