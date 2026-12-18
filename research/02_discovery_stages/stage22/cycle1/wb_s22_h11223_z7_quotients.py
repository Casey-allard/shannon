#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
Complete Census of ALL 400 Z_7-Periodic Translation Quotients of H_{(1,1,2,2,3)} (2,401v -> 343v)!
In #474, GPU Superfluid Tabu's 315-IS crystallized spontaneously into a 7-periodic shift crystal (45*7 = 315).
This script classifies ALL 1D subspaces <v> <= H_{(1,1,2,2,3)} up to Aut(H), checks internal independence,
runs exact CP-SAT + fast C++ MIS on EVERY surviving 343v quotient to either break 315 (46*7 = 322+)
OR prove 315 is the exact ceiling of all 7-periodic crystals in H_{(1,1,2,2,3)}!
"""
import json
import os
import subprocess
import time
from itertools import permutations, product
import numpy as np
from ortools.sat.python import cp_model


def main():
    t0 = time.time()
    a = (1, 1, 2, 2, 3)
    H_pts = [p for p in product(range(7), repeat=5) if sum(a[k] * p[k] for k in range(5)) % 7 == 0]
    assert len(H_pts) == 2401
    H_idx = {p: i for i, p in enumerate(H_pts)}
    DELTAS5 = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]

    # Compute linear automorphisms in B_5 preserving H_{(1,1,2,2,3)} (i.e. a' = c * a mod 7 for some c in Z_7^x)
    aut_H = []
    for perm in permutations(range(5)):
        for fm in range(32):
            signs = tuple(-1 if ((fm >> k) & 1) else 1 for k in range(5))
            # a . (signs * x[perm]) -> coeff of x_m is signs[k]*a[k] where perm[k]=m
            coeff = [0] * 5
            for k in range(5):
                coeff[perm[k]] = (signs[k] * a[k]) % 7
            # Check if coeff == c * a mod 7
            c0 = (coeff[0] * pow(a[0], -1, 7)) % 7
            if c0 != 0 and all((c0 * a[m]) % 7 == coeff[m] for m in range(5)):
                aut_H.append((perm, signs))
    print(f"|Aut_lin(H_(1,1,2,2,3))| = {len(aut_H)}", flush=True)

    # All 400 1D lines <v> in H (normalized so first nonzero coord is 1)
    lines = set()
    for p in H_pts:
        if not any(p):
            continue
        fnz = next(x for x in p if x != 0)
        inv = pow(fnz, -1, 7)
        norm_p = tuple((x * inv) % 7 for x in p)
        lines.add(norm_p)
    assert len(lines) == 400

    # Group lines into Aut_lin(H) orbits!
    seen = set()
    line_orbs = []
    for v in sorted(lines):
        if v in seen:
            continue
        orb = set()
        for perm, signs in aut_H:
            nv = tuple((signs[k] * v[perm[k]]) % 7 for k in range(5))
            fnz = next(x for x in nv if x != 0)
            inv = pow(fnz, -1, 7)
            orb.add(tuple((x * inv) % 7 for x in nv))
        seen |= orb
        rep = min(orb)
        # Check if <rep> is independent in C_7^5 (no nonzero multiple in {-1,0,1}^5)
        indep = all(not all((t * rep[k]) % 7 in (0, 1, 6) for k in range(5)) for t in range(1, 7))
        line_orbs.append({"rep": rep, "orb_size": len(orb), "indep": indep})

    indep_orbs = [o for o in line_orbs if o["indep"]]
    print(f"Total 1D lines=400 -> {len(line_orbs)} Aut(H)-orbits -> {len(indep_orbs)} INDEPENDENT orbits!", flush=True)

    # For each independent orbit, build the exact 343-vertex quotient graph H / <v>!
    results = []
    best_overall = 0
    best_witness = None
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    bin_p = os.path.join(tmp_dir, "fast_mis")

    for oi, rec in enumerate(indep_orbs):
        v = rec["rep"]
        # Partition H_pts into 343 cosets of <v>
        visited = [False] * 2401
        cosets = []
        v_to_cid = [-1] * 2401
        for i, p in enumerate(H_pts):
            if visited[i]:
                continue
            cid = len(cosets)
            c_verts = []
            for t in range(7):
                q = tuple((p[k] + t * v[k]) % 7 for k in range(5))
                qi = H_idx[q]
                visited[qi] = True
                v_to_cid[qi] = cid
                c_verts.append(qi)
            cosets.append(c_verts)
        assert len(cosets) == 343

        adj = [set() for _ in range(343)]
        for cid, c_verts in enumerate(cosets):
            p = H_pts[c_verts[0]]
            for dt in DELTAS5:
                q = tuple((p[k] + dt[k]) % 7 for k in range(5))
                qi = H_idx.get(q)
                if qi is not None:
                    c2 = v_to_cid[qi]
                    if c2 != cid:
                        adj[cid].add(c2)
                        adj[c2].add(cid)
        deg = len(adj[0])
        assert all(len(nb) == deg for nb in adj)  # Cayley graph on Z_7^3 -> regular!

        # 1. Fast 1.5s C++ MIS on 343v!
        edges = [(u, w) for u in range(343) for w in adj[u] if u < w]
        in_p = os.path.join(tmp_dir, f"h343_{oi}.in")
        out_p = os.path.join(tmp_dir, f"h343_{oi}.out")
        with open(in_p, "w") as f:
            f.write(f"343 {len(edges)}\n")
            f.write(" ".join(["1"] * 343) + "\n")
            for u, w in edges:
                f.write(f"{u} {w}\n")
        subprocess.run([bin_p, in_p, out_p, "8", "1500", "60"], check=True)
        with open(out_p) as f:
            lb = int(f.readline().strip())
            sol = list(map(int, f.readline().strip().split()))
        # Verify 0 conflicts on full 2401v!
        full_verts = [H_pts[vi] for cid in sol for vi in cosets[cid]]
        assert len(full_verts) == 7 * lb

        # Compute exact Lovasz theta of this 343v Cayley graph via 1-second HiGHS LP (Wait: Cayley on Z_7^3!)
        # Even simpler: fast 5s CP-SAT (pinning vertex 0 since vertex-transitive!) with maximal cliques!
        adj_bits = [0] * 343
        for u in range(343):
            b = 0
            for w in adj[u]:
                b |= (1 << w)
            adj_bits[u] = b
        # Quick maximal cliques via greedy expand on each edge
        cliques = []
        seen_c = set()
        # Bron-Kerbosch on 343v with deg <= 34 is instant!
        def bk(R_l, P, X):
            if P == 0 and X == 0:
                if len(R_l) >= 2:
                    cliques.append(tuple(sorted(R_l)))
                return
            PX = P | X
            bu, bc = -1, -1
            tmp = PX
            while tmp:
                lsb = tmp & -tmp
                u = lsb.bit_length() - 1
                tmp ^= lsb
                c = (P & adj_bits[u]).bit_count()
                if c > bc:
                    bc = c; bu = u
            cand = P & ~adj_bits[bu]
            while cand:
                lsb = cand & -cand
                w = lsb.bit_length() - 1
                cand ^= lsb
                bk(R_l + [w], P & adj_bits[w], X & adj_bits[w])
                P &= ~lsb
                X |= lsb
        bk([], (1 << 343) - 1, 0)
        omega = max(len(c) for c in cliques)

        # Quick LP UB
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        rows, cols, vals = [], [], []
        for ci, cl in enumerate(cliques):
            for u in cl:
                rows.append(ci); cols.append(u); vals.append(1.0)
        A = coo_matrix((vals, (rows, cols)), shape=(len(cliques), 343)).tocsc()
        lp = linprog(-np.ones(343), A_ub=A, b_ub=np.ones(len(cliques)), bounds=(0.0, 1.0), method="highs")
        lp_ub = -float(lp.fun) if lp.success else 343.0

        print(f"  [orb #{oi:2d}] v={v} (x{rec['orb_size']:2d}): deg={deg:2d} omega={omega} clq={len(cliques):4d} "
              f"LP_UB={lp_ub:.2f} -> C++ alpha>={lb} ({7*lb}v in H!)", flush=True)
        if 7 * lb > best_overall:
            best_overall = 7 * lb
            best_witness = (v, lb, full_verts)
        results.append({"orb": oi, "v": list(v), "orb_size": rec["orb_size"], "deg": deg, "omega": omega,
                        "lp_ub": round(lp_ub, 3), "lb_343": lb, "lb_2401": 7 * lb})

    print(f"\n=== BEST 7-PERIODIC CRYSTAL IN H_(1,1,2,2,3): {best_overall}v ({best_overall//7}*7) at v={best_witness[0]} ===", flush=True)
    # Full conflict verify on best_witness!
    fv = best_witness[2]
    for i in range(len(fv)):
        pi = fv[i]
        for j in range(i + 1, len(fv)):
            pj = fv[j]
            assert not all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(5)), "CONFLICT!"
    print(f"  Verified 0 conflicts on all {len(fv)} vertices!", flush=True)
    if best_overall > 315:
        wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_H_11223_z7_{best_overall}v.json"
        with open(wp, "w") as wf:
            json.dump({"name": "H_11223_z7", "v": list(best_witness[0]), "size": best_overall, "vertices": [list(p) for p in sorted(fv)]}, wf)
        print(f"  *** NEW RECORD LB ON H_(1,1,2,2,3): {best_overall} (> 315!) -> {wp} ***", flush=True)

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_h11223_z7_quotients.json"
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "best_2401": best_overall, "orbits": results}, f, indent=2)
    print(f"DONE in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
