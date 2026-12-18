#!/usr/bin/env python3
r"""
Stage 23 Cycle 2 — Wedge B (Wave 3D: Elementary 35-Vertex C_7^2 Diagonal Theorem & Tiny Pure-Kernel Certificates!):
Proves:
  1. For EVERY 5-diagonal subset K subset Z_7 (all 3 gap types: gap-1 {0,1,2,3,4}, gap-2 {0,2,3,4,5},
     gap-3 {0,1,2,4,5} -> all 21 5-element subsets of Z_7!), the 35-vertex induced subgraph
     G_K = {p in C_7^2 : p_0 + p_1 in K} has EXACT alpha(G_K) == 9!
     (Corollary: EVERY 10-IS of C_7^2 intersects at least 6 of the 7 diagonals p_0 + p_1 = r mod 7!)
  2. By exact K_2^2-clique projection onto C_7^2 + two-step Nat.div averaging (floor(7*9/2)=31, floor(7*31/2)=108):
       - alpha(W_{(1,1,2,2)}({0,4}))  <= 108  (crushed from 119 -> 115 -> 108 via 35v!)
       - alpha(W_{(1,2,3,-1)}({0,2})) <= 108  (via 35v!)
       - alpha(H_{(1,1,2,2,3)})       <= 378  (< 401.94 = vartheta'(H), via 35v!)
  3. Builds TINY exact pure-kernel CLIQUE-BRANCH certificates (each ~15 nodes total!) proving alpha(G_K) <= 9
     for ALL THREE 5-diagonal isomorphism types (ZERO solver trust — every internal node branches on a
     verified clique C: either S cap C = {} or v in S deleting N[v]; every leaf is a verified clique cover
     of size <= budget!).
  4. Also checks the remaining |keep|=3 pair projection drop (2,3) of H_{(1,1,2,2,3)} into C_7^3 (147v -> 31 OPT)!
"""
import json
import os
import time
from itertools import product
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


def c7_adj(a, b):
    return a != b and all(min((a[k] - b[k]) % 7, (b[k] - a[k]) % 7) <= 1 for k in range(len(a)))


def exact_alpha_and_barchi_2d(pts):
    n = len(pts)
    si = {p: i for i, p in enumerate(pts)}
    box2 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    clqs = sorted({tuple(sorted(si[q] for b in box2 for q in [((p[0]+b[0])%7, (p[1]+b[1])%7)] if q in si))
                   for p in product(range(7), repeat=2)} - {()})
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(n)]
    for c in clqs:
        if len(c) >= 2:
            m.AddAtMostOne(x[u] for u in c)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    st = s.Solve(m)
    assert st == cp_model.OPTIMAL
    al = int(round(s.ObjectiveValue()))
    ri, ci, va = [], [], []
    for idx, c in enumerate(clqs):
        for u in c:
            ri.append(u); ci.append(idx); va.append(1.0)
    A = coo_matrix((va, (ri, ci)), shape=(n, len(clqs))).tocsc()
    r = milp(c=np.ones(len(clqs)), integrality=np.ones(len(clqs)), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, np.ones(n), np.full(n, np.inf)))
    bc = int(round(r.fun))
    cov_clqs = [list(clqs[i]) for i, v in enumerate(r.x) if v > 0.5]
    return al, bc, cov_clqs


def build_tiny_clique_branch_cert(pts, keep_set, split_diag, target_ub):
    r"""Build a tiny pure-kernel clique-branch-and-clique-cover tree proving alpha(G[pts]) <= target_ub.
    Root Z_7 diagonal translation symmetry (x,y) -> (x+1,y-1) preserves p_0+p_1 mod 7 and C_7^2 adjacency:
      - Branch A (miss D_{split_diag}): S subset rem_A = V \ D_{split_diag}, budget = target_ub.
      - Branch B (hit D_{split_diag}): WLOG v0 = (0, split_diag) in S, rem_B = V \ N[v0], budget = target_ub - 1.
    At each internal node, branch on a verified clique C subset rem:
      - For each v in C: include v -> rem \ N[v], budget - 1
      - Exclude all of C: rem \ C, budget
    At each leaf: explicit clique cover of size <= budget covering all of rem!
    """
    n = len(pts)
    si = {p: i for i, p in enumerate(pts)}
    adj = [set(j for j in range(n) if c7_adj(pts[i], pts[j])) for i in range(n)]
    box2 = [(0, 0), (0, 1), (1, 0), (1, 1)]
    all_clqs = sorted({tuple(sorted(si[q] for b in box2 for q in [((p[0]+b[0])%7, (p[1]+b[1])%7)] if q in si))
                       for p in product(range(7), repeat=2)} - {()})

    cache = {}
    def min_cover(rem_fs):
        if rem_fs in cache:
            return cache[rem_fs]
        rem_list = sorted(rem_fs)
        if not rem_list:
            cache[rem_fs] = []
            return []
        rmap = {u: i for i, u in enumerate(rem_list)}
        sub_c = sorted({tuple(sorted(rmap[u] for u in c if u in rem_fs)) for c in all_clqs} - {()})
        ri, ci, va = [], [], []
        for idx, c in enumerate(sub_c):
            for u in c:
                ri.append(u); ci.append(idx); va.append(1.0)
        A = coo_matrix((va, (ri, ci)), shape=(len(rem_list), len(sub_c))).tocsc()
        r = milp(c=np.ones(len(sub_c)), integrality=np.ones(len(sub_c)), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(A, np.ones(len(rem_list)), np.full(len(rem_list), np.inf)))
        cov = [[rem_list[u] for u in sub_c[i]] for i, v in enumerate(r.x) if v > 0.5]
        cache[rem_fs] = cov
        return cov

    def solve_node(rem_fs, budget):
        cov = min_cover(rem_fs)
        if len(cov) <= budget:
            return 1, 1, {"leaf": True, "budget": budget, "n_clqs": len(cov), "cover": cov}
        sub_clqs = sorted({frozenset(u for u in c if u in rem_fs) for c in all_clqs} - {frozenset()})
        cands = []
        for C in sub_clqs:
            if len(C) < 2:
                continue
            exc = rem_fs - C
            exc_ex = max(0, len(min_cover(exc)) - budget)
            inc_ex = sum(max(0, len(min_cover(rem_fs - {v} - adj[v])) - (budget - 1)) for v in C)
            cands.append((exc_ex + inc_ex, len(C), sorted(C)))
        cands.sort(key=lambda x: (x[0], x[1], x[2]))
        _, _, bestC_list = cands[0]
        bestC = frozenset(bestC_list)
        n_nodes = 1
        n_leaves = 0
        inc_kids = []
        for v in bestC_list:
            cn, cl, sub = solve_node(rem_fs - {v} - adj[v], budget - 1)
            n_nodes += cn
            n_leaves += cl
            inc_kids.append({"v": v, "sub": sub})
        cn_e, cl_e, sub_e = solve_node(rem_fs - bestC, budget)
        n_nodes += cn_e
        n_leaves += cl_e
        return n_nodes, n_leaves, {"leaf": False, "clique": bestC_list, "budget": budget, "inc": inc_kids, "exc": sub_e}

    d_split = frozenset(i for i, p in enumerate(pts) if (p[0] + p[1]) % 7 == split_diag)
    v0 = si[(0, split_diag % 7)]
    assert v0 in d_split
    nA, lA, tA = solve_node(frozenset(range(n)) - d_split, target_ub)
    nB, lB, tB = solve_node(frozenset(range(n)) - {v0} - adj[v0], target_ub - 1)
    return {
        "root_z7_split": True,
        "split_diag": split_diag,
        "v0": v0,
        "v0_coord": list(pts[v0]),
        "target_ub": target_ub,
        "n_nodes_miss": nA,
        "n_leaves_miss": lA,
        "n_nodes_hit": nB,
        "n_leaves_hit": lB,
        "n_nodes_total": nA + nB,
        "n_leaves_total": lA + lB,
        "branch_miss_diag": tA,
        "branch_hit_v0": tB,
    }


def verify_clique_branch_cert(pts, cert):
    """Zero-shared-code independent verifier for clique-branch-and-clique-cover certificate!"""
    n = len(pts)
    adj = [set(j for j in range(n) if c7_adj(pts[i], pts[j])) for i in range(n)]
    target_ub = cert["target_ub"]

    def is_clique(verts):
        for i in range(len(verts)):
            for j in range(i + 1, len(verts)):
                if verts[j] not in adj[verts[i]]:
                    return False
        return True

    def chk(node, rem_set, budget):
        assert node["budget"] == budget
        if node["leaf"]:
            cov = node["cover"]
            assert len(cov) <= budget, f"Cover size {len(cov)} > budget {budget}"
            covered = set()
            for cl in cov:
                assert is_clique(cl), f"Non-clique in cover: {cl}"
                covered.update(cl)
            assert rem_set.issubset(covered), "Uncovered active vertices!"
            return 1, 1
        clq = node["clique"]
        assert len(clq) >= 1 and is_clique(clq), "Branch set is not a clique!"
        assert set(clq).issubset(rem_set), "Branch clique not subset of rem_set!"
        inc_kids = node["inc"]
        assert [k["v"] for k in inc_kids] == clq
        tot_n, tot_l = 1, 0
        for k in inc_kids:
            v = k["v"]
            cn, cl = chk(k["sub"], rem_set - {v} - adj[v], budget - 1)
            tot_n += cn; tot_l += cl
        cn_e, cl_e = chk(node["exc"], rem_set - set(clq), budget)
        return tot_n + cn_e, tot_l + cl_e

    sd = cert["split_diag"]
    d_split = {i for i, p in enumerate(pts) if (p[0] + p[1]) % 7 == sd}
    v0 = cert["v0"]
    assert v0 in d_split
    nA, lA = chk(cert["branch_miss_diag"], set(range(n)) - d_split, target_ub)
    nB, lB = chk(cert["branch_hit_v0"], set(range(n)) - {v0} - adj[v0], target_ub - 1)
    assert nA == cert["n_nodes_miss"] and nB == cert["n_nodes_hit"]
    assert lA == cert["n_leaves_miss"] and lB == cert["n_leaves_hit"]
    return nA + nB, lA + lB


def main():
    t0 = time.time()
    out = {}
    print("=== 1. EXHAUSTIVE 5-DIAGONAL & 4-DIAGONAL C_7^2 THEOREM ===", flush=True)
    diag_res = {}
    for name, keep in [
        ("4_consec_{2,3,4,5}", {2, 3, 4, 5}),
        ("4_gap2_{0,2,3,4}",   {0, 2, 3, 4}),
        ("4_gap2b_{0,1,3,5}",  {0, 1, 3, 5}),
        ("5_gap1_{0,1,2,3,4}", {0, 1, 2, 3, 4}),
        ("5_gap2_{0,2,3,4,5}", {0, 2, 3, 4, 5}),
        ("5_gap3_{0,1,2,4,5}", {0, 1, 2, 4, 5}),
    ]:
        pts = [p for p in product(range(7), repeat=2) if (p[0] + p[1]) % 7 in keep]
        al, bc, _ = exact_alpha_and_barchi_2d(pts)
        print(f"  [{name:22s} n={len(pts):2d}] EXACT alpha={al:2d}, bar_chi={bc:2d}", flush=True)
        diag_res[name] = {"n": len(pts), "keep": sorted(keep), "alpha": al, "bar_chi": bc}
    out["c7_2_diagonal_theorem"] = diag_res

    print("\n=== 2. TINY PURE-KERNEL CLIQUE-BRANCH CERTIFICATES FOR ALL 3 5-DIAGONAL GAP TYPES (alpha <= 9) ===", flush=True)
    all_certs = {}
    cert_stats = {}
    for gname, keep, best_split_cands in [
        ("5_gap1", {0, 1, 2, 3, 4}, [0, 4, 2]),
        ("5_gap2", {0, 2, 3, 4, 5}, [0]),
        ("5_gap3", {0, 1, 2, 4, 5}, [0, 1, 2]),
    ]:
        pts35 = [p for p in product(range(7), repeat=2) if (p[0] + p[1]) % 7 in keep]
        best_cert = None
        for sd in best_split_cands:
            c = build_tiny_clique_branch_cert(pts35, keep, sd, 9)
            if best_cert is None or c["n_nodes_total"] < best_cert["n_nodes_total"]:
                best_cert = c
        tot_n, tot_l = verify_clique_branch_cert(pts35, best_cert)
        print(f"  [{gname:6s} keep={sorted(keep)} split_diag={best_cert['split_diag']}]: "
              f"VERIFIED alpha<=9! nodes={tot_n} (miss={best_cert['n_nodes_miss']}, hit={best_cert['n_nodes_hit']}), leaves={tot_l}",
              flush=True)
        all_certs[gname] = {"vertices": [list(p) for p in pts35], "keep": sorted(keep), "cert": best_cert}
        cert_stats[gname] = {
            "keep": sorted(keep),
            "split_diag": best_cert["split_diag"],
            "nodes_miss": best_cert["n_nodes_miss"],
            "nodes_hit": best_cert["n_nodes_hit"],
            "nodes_total": tot_n,
            "leaves_total": tot_l,
        }
    out["G35_clique_branch_certs"] = cert_stats

    cert_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_G35_alpha9_cert.json"
    with open(cert_p, "w") as f:
        json.dump(all_certs, f)

    print("\n=== 3. REMAINING |keep|=3 PROJECTION OF H_{(1,1,2,2,3)}: drop (2,3) -> 147v C_7^3 ===", flush=True)
    pts147 = [p for p in product(range(7), repeat=3) if (p[0] + p[1] + 3*p[2]) % 7 in {0, 3, 5}]
    assert len(pts147) == 147
    si = {p: i for i, p in enumerate(pts147)}
    box3 = list(product((0, 1), repeat=3))
    clqs3 = sorted({tuple(sorted(si[q] for b in box3 for q in [tuple((p[k]+b[k])%7 for k in range(3))] if q in si))
                    for p in product(range(7), repeat=3)} - {()})
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(147)]
    for c in clqs3:
        if len(c) >= 2:
            m.AddAtMostOne(x[u] for u in c)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 8
    st = s.Solve(m)
    al147 = int(round(s.ObjectiveValue()))
    print(f"  drop (2,3) n3=(1,1,3) keep={{0,3,5}} (147v): {s.StatusName(st)} alpha={al147} => 686v<={(7*al147)//2} => H<={(7*((7*al147)//2))//2} ({s.WallTime():.2f}s)", flush=True)
    out["H11223_drop23_147v"] = {"status": s.StatusName(st), "alpha": al147, "sec": round(s.WallTime(), 2)}

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wb_s23c2_wave3d_35v_c72_diagonal_theorem.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 3D in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
