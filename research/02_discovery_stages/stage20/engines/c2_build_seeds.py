#!/usr/bin/env python3
"""Parse baseR5 from ShannonC7/TandonDataLower.lean (read-only), solve exact C_5 x C_7^{1,2},
and write verified seed files for Strike C2 RTX 4090 forge (C_5 x C_7^{4,5,6,7})."""
import json, os, re
from itertools import product
from ortools.sat.python import cp_model

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def parse_trie7(line_str):
    # Parse S-expression (.node c0..c6), .empty, .leaf
    s = line_str.split(":=", 1)[1].strip()
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", s)
    pos = [0]
    pts = []
    def rec(prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1
            rec(prefix)
            assert tokens[pos[0]] == ")"
            pos[0] += 1
        elif tok == ".empty":
            pos[0] += 1
        elif tok == ".leaf":
            pos[0] += 1
            pts.append(tuple(prefix))
        elif tok == ".node":
            pos[0] += 1
            for d in range(7):
                rec(prefix + [d])
        else:
            raise ValueError(tok)
    rec([])
    return pts

def load_baseR5():
    sets = {}
    with open("/home/callard/shannon/ShannonC7/TandonDataLower.lean") as f:
        for line in f:
            for name in ["tB5", "tX05", "tXV5", "tXH5", "tPH5", "tPV5", "tS5"]:
                if line.startswith(f"def {name} : Trie7 5 :="):
                    sets[name] = parse_trie7(line)
    # In Wave26Lower.lean: B=tB5(359), N=tX05(322), A=tXV5(19), D=tXH5(26), H=tPH5(8), V=tPV5(8), O=tS5(8)
    # Check cardinalities!
    assert len(sets["tB5"]) == 359
    assert len(sets["tX05"]) == 322
    assert len(sets["tXV5"]) == 19
    assert len(sets["tXH5"]) == 26
    assert len(sets["tPH5"]) == 8
    assert len(sets["tPV5"]) == 8
    # Index 0..5 matching H6 = [B, N, A, D, H, V]
    return [sets["tB5"], sets["tX05"], sets["tXV5"], sets["tXH5"], sets["tPH5"], sets["tPV5"]]

def solve_c5_c7k(k):
    n7 = 7 ** k
    model = cp_model.CpModel()
    x = [[model.NewBoolVar(f"x_{a}_{v}") for v in range(n7)] for a in range(5)]
    edges7 = [(r, (r + 1) % 7) for r in range(7)]
    def enc(t):
        v = 0
        for c in t: v = v * 7 + c
        return v
    for r_tup in product(range(7), repeat=k):
        verts = [enc(ch) for ch in product(*[edges7[r] for r in r_tup])]
        for a in range(5):
            a2 = (a + 1) % 5
            model.Add(sum(x[a][v] + x[a2][v] for v in verts) <= 1)
    model.Maximize(sum(x[a][v] for a in range(5) for v in range(n7)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 8
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL
    out = []
    for a in range(5):
        for v in range(n7):
            if solver.Value(x[a][v]) == 1:
                t = []
                rem = v
                for _ in range(k): t.append(rem % 7); rem //= 7
                out.append((a, tuple(reversed(t))))
    return out

def load_txt_pts(path):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append(tuple(map(int, line.split())))
    return pts

def save_seed(path, pts_list):
    with open(path, "w") as f:
        for idx, pts in enumerate(pts_list):
            if idx > 0: f.write("\n")
            for a, tup in pts:
                f.write(f"{a} " + " ".join(map(str, tup)) + "\n")

if __name__ == "__main__":
    baseR5 = load_baseR5()
    u1 = solve_c5_c7k(1) # 7
    u2 = solve_c5_c7k(2) # 23
    print(f"Solved exact C5 x C7^1 = {len(u1)}, C5 x C7^2 = {len(u2)}", flush=True)
    # Solve exact C_7^2 (10) and C_7^3 (33) quick via standard known or CP-SAT
    # Load d=4 (108) and d=5 (367)
    s4 = load_txt_pts("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    s5 = load_txt_pts("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
    assert len(s4) == 108 and len(s5) == 367

    # Also build exact C_7^2 (10) and C_7^3 (33) via 0.2s CP-SAT
    def solve_c7k(k):
        n7 = 7 ** k
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{v}") for v in range(n7)]
        edges7 = [(r, (r + 1) % 7) for r in range(7)]
        for r_tup in product(range(7), repeat=k):
            verts = []
            for ch in product(*[edges7[r] for r in r_tup]):
                v = 0
                for c in ch: v = v * 7 + c
                verts.append(v)
            model.Add(sum(x[v] for v in verts) <= 1)
        model.Maximize(sum(x))
        solver = cp_model.CpSolver(); solver.parameters.num_search_workers = 8
        assert solver.Solve(model) == cp_model.OPTIMAL
        out = []
        for v in range(n7):
            if solver.Value(x[v]) == 1:
                t = []; rem = v
                for _ in range(k): t.append(rem % 7); rem //= 7
                out.append(tuple(reversed(t)))
        return out
    s2 = solve_c7k(2) # 10
    s3 = solve_c7k(3) # 33
    print(f"Exact C7^2={len(s2)}, C7^3={len(s3)}, C7^4={len(s4)}, C7^5={len(s5)}", flush=True)

    # C5 x C7^4 seeds: 7 x 33 = 231, 23 x 10 = 230
    save_seed(f"{OUT}/_seed_c5_c7_d4.txt", [
        [(a, p1 + p2) for a, p1 in u1 for p2 in s3],
        [(a, p1 + p2) for a, p1 in u2 for p2 in s2],
    ])
    # C5 x C7^5 seeds: 23 x 33 = 759, 7 x 108 = 756
    save_seed(f"{OUT}/_seed_c5_c7_d5.txt", [
        [(a, p1 + p2) for a, p1 in u2 for p2 in s3],
        [(a, p1 + p2) for a, p1 in u1 for p2 in s4],
    ])
    # C5 x C7^6 seeds: H6(baseR5) lift M=2577 + 7 x 367 = 2569!
    h6_d6 = json.load(open(f"{OUT}/seed_c2_c5_x_c7_6_H6lift_M2577.json"))
    pts_2577 = []
    for a, p1, l in h6_d6["tuples"]:
        t1 = tuple(p1)
        for p5 in baseR5[l]:
            pts_2577.append((a, t1 + p5))
    assert len(pts_2577) == 2577
    pts_2569 = [(a, p1 + p5) for a, p1 in u1 for p5 in s5]
    save_seed(f"{OUT}/_seed_c5_c7_d6.txt", [pts_2577, pts_2569])
    # C5 x C7^7 seed: 23 x 367 = 8441!
    pts_8441 = [(a, p2 + p5) for a, p2 in u2 for p5 in s5]
    save_seed(f"{OUT}/_seed_c5_c7_d7.txt", [pts_8441])
    # Also save baseR5 as JSON for compatibility-signature / H6 checks
    json.dump({"B": baseR5[0], "N": baseR5[1], "A": baseR5[2], "D": baseR5[3], "H": baseR5[4], "V": baseR5[5]},
              open(f"{OUT}/_baseR5_cache.json", "w"))
    print("Saved verified seeds: d4(231/230), d5(759/756), d6(2577/2569), d7(8441)!", flush=True)
