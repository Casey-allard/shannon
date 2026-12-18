#!/usr/bin/env python3
"""Stage 21 Cycle 1 — Wedge B Strike 2B (Pure CDCL SAT via CaDiCaL195 with native C++ conf_budget!):
  1. C_5 ⊠ (C_7^c)^3 M = 20 across ALL 29 exact Aut-orbits of 9-sets in C_5 ⊠ (C_7^c)^2!
     (Native C++ conf_budget per orbit, zero GIL lock!)
  2. Paley(13) ⊠ C_7^2 M = 35 (exact row==5, col==5, 2x2 box <= 3, native conf_budget)!
"""
import ast, json, os, re, time
from pysat.solvers import Cadical195
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1"

def paley_qr(p): return set((x*x)%p for x in range(1, p))

def test_c5_c7c3_20_cadical(conf_lim=150000):
    print("=== CaDiCaL195 TEST 1: C_5 ⊠ (C_7^c)^3 M = 20 (29 exact 9-slab orbits!) ===", flush=True)
    log_path = "/home/callard/.gemini/antigravity-cli/brain/bf87cedc-0589-4ee6-a57e-0906351b863a/.system_generated/tasks/task-122.log"
    orbits = []
    for line in open(log_path):
        m = re.search(r"rep=(\[.*\])", line)
        if m:
            orbits.append(ast.literal_eval(m.group(1)))
    print(f"  Loaded {len(orbits)} exact 9-set orbits!", flush=True)

    results = []
    t_all = time.time()
    for oi, W in enumerate(orbits):
        W_set = set(W)
        vpool = IDPool()
        x = [[[[None for _ in range(7)] for _ in range(7)] for _ in range(7)] for _ in range(5)]
        active = []
        for k in range(5):
            for a in range(7):
                for b in range(7):
                    for c in range(7):
                        if a in (0, 2, 4):
                            if (k, b, c) in W_set:
                                x[k][a][b][c] = vpool.id((k, a, b, c))
                                active.append((k, a, b, c, x[k][a][b][c]))
                        else:
                            x[k][a][b][c] = vpool.id((k, a, b, c))
                            active.append((k, a, b, c, x[k][a][b][c]))
        cnf = []
        for (k, b, c) in W:
            lits = [x[k][0][b][c], x[k][2][b][c], x[k][4][b][c]]
            cnf.append(lits)
            cnf.append([-lits[0], -lits[1]])
            cnf.append([-lits[0], -lits[2]])
            cnf.append([-lits[1], -lits[2]])

        for i in range(len(active)):
            k1, a1, b1, c1, v1 = active[i]
            for j in range(i + 1, len(active)):
                k2, a2, b2, c2, v2 = active[j]
                if ((k1 - k2) % 5 in (0, 1, 4)) and ((a1 - a2) % 7 in (0,2,3,4,5)) and ((b1 - b2) % 7 in (0,2,3,4,5)) and ((c1 - c2) % 7 in (0,2,3,4,5)):
                    cnf.append([-v1, -v2])

        # Exact c_k == 4 for all k = 0..4!
        for k in range(5):
            lits = [x[k][a][b][c] for a in range(7) for b in range(7) for c in range(7) if x[k][a][b][c] is not None]
            cnf.extend(CardEnc.equals(lits=lits, bound=4, vpool=vpool, encoding=EncType.seqcounter).clauses)

        # Proven Axis-0 layer lower bounds: n_0, n_4, n_5, n_6 >= 2!
        for a in (0, 4, 5, 6):
            lits = [x[k][a][b][c] for k in range(5) for b in range(7) for c in range(7) if x[k][a][b][c] is not None]
            cnf.extend(CardEnc.atleast(lits=lits, bound=2, vpool=vpool, encoding=EncType.seqcounter).clauses)

        with Cadical195(bootstrap_with=cnf) as solver:
            solver.conf_budget(conf_lim)
            t1 = time.time()
            res = solver.solve_limited()
            el = time.time() - t1
            st_str = "SAT" if res is True else ("UNSAT" if res is False else "BUDGET_EXCEEDED")
            print(f"  [Orbit #{oi:2d}/29] {st_str} in {el:.2f}s (vars={vpool.top}, cls={len(cnf)})", flush=True)
            results.append({"orbit": oi, "status": st_str, "sec": round(el, 3)})
            if res is True:
                mod = set(solver.get_model())
                verts = [[k, a, b, c] for (k, a, b, c, v) in active if v in mod]
                print(f"  !!! BREAKTHROUGH: alpha(C_5 ⊠ (C_7^c)^3) = 20 FOUND ON ORBIT #{oi} !!!", flush=True)
                with open(f"{OUT_DIR}/witness_wb_c1_c5_c7c3_M20.json", "w") as f:
                    json.dump({"M": 20, "c5_adj": "std_014", "orbit": oi, "vertices": verts}, f, indent=2)
                break
            if oi == 3 and all(r["status"] == "BUDGET_EXCEEDED" for r in results):
                print("  [Kill-switch] First 4 orbits exceeded conflict budget -> stopping sweep.", flush=True)
                break
    return results, time.time() - t_all

def test_paley13_c7_2_35_cadical(conf_lim=300000):
    print("\n=== CaDiCaL195 TEST 2: Paley(13) ⊠ C_7^2 M = 35 (row==5, col==5) ===", flush=True)
    p = 13
    qr = paley_qr(p)
    vpool = IDPool()
    x = [[[vpool.id((h, a, b)) for b in range(7)] for a in range(7)] for h in range(p)]
    cnf = [[x[0][0][0]]]
    verts = [(h, a, b) for h in range(p) for a in range(7) for b in range(7)]
    for i in range(len(verts)):
        h1, a1, b1 = verts[i]
        v1 = x[h1][a1][b1]
        for j in range(i + 1, len(verts)):
            h2, a2, b2 = verts[j]
            if (h1 == h2 or ((h1 - h2) % p) in qr) and ((a1 - a2) % 7 in (0, 1, 6)) and ((b1 - b2) % 7 in (0, 1, 6)):
                cnf.append([-v1, -x[h2][a2][b2]])
    for a in range(7):
        cnf.extend(CardEnc.equals(lits=[x[h][a][b] for h in range(p) for b in range(7)], bound=5, vpool=vpool, encoding=EncType.seqcounter).clauses)
        cnf.extend(CardEnc.equals(lits=[x[h][b][a] for h in range(p) for b in range(7)], bound=5, vpool=vpool, encoding=EncType.seqcounter).clauses)
    for a in range(7):
        for b in range(7):
            box = [x[h][(a+da)%7][(b+db)%7] for h in range(p) for da in (0,1) for db in (0,1)]
            cnf.extend(CardEnc.atmost(lits=box, bound=3, vpool=vpool, encoding=EncType.seqcounter).clauses)

    with Cadical195(bootstrap_with=cnf) as solver:
        solver.conf_budget(conf_lim)
        t1 = time.time()
        res = solver.solve_limited()
        el = time.time() - t1
        st_str = "SAT" if res is True else ("UNSAT" if res is False else "BUDGET_EXCEEDED")
        print(f"  [Paley(13) ⊠ C_7^2 M=35] {st_str} in {el:.2f}s (vars={vpool.top}, cls={len(cnf)})", flush=True)
        return st_str, el

def main():
    r2, el2 = test_c5_c7c3_20_cadical(conf_lim=200000)
    r1, el1 = test_paley13_c7_2_35_cadical(conf_lim=300000)
    with open(f"{OUT_DIR}/wb_c1_s2b_cadical_exact.json", "w") as f:
        json.dump({
            "c5_c7c3_M20_orbits": r2, "c5_c7c3_total_sec": round(el2, 3),
            "paley13_c7_2_M35": {"status": r1, "sec": round(el1, 3)},
        }, f, indent=2)
    print("[DONE CaDiCaL195 Strikes]", flush=True)

if __name__ == "__main__":
    main()
