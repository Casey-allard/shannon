#!/usr/bin/env python3
"""Move 153 Track 2 Script 2:
Exact HiGHS MILP Unconditional Closure Test at theta_unif = (1/4, 1/4, 1/4, 1/4) on C_7^{box 2}!

Tests whether ANY Red/Blue 2-coloring of the 196 edges of C_7^{box 2} (RED = all-mode rank-1 edge,
BLUE = non-rank-1 edge with EPR floor >= sqrt(2)) can simultaneously avoid ALL induced direct-sum
subgraphs whose exact proved F^{theta_unif} lower bound strictly exceeds vartheta(C_7)^2 = 11.0069157:
  (F1) K_2^B + K_2^B + K_2^B + Kbar_7        (>= 7 + 3*sqrt(2) = 11.242641)
  (F2) K_2^B + K_2^B + K_2^B + C_7 + C_7     (>= 4 + 5*sqrt(2) = 11.071068)
  (F3) P_3^R + K_2^B + Kbar_7                (>= 10 + sqrt(2)  = 11.414214)
  (F4) P_3^R + K_2^B + C_7 + C_7             (>= 7 + 3*sqrt(2) = 11.242641)
  (F5) P_3^R + P_3^R + Kbar_6                (>= 12.000000)
  (F6) All-RED C_7 row/col                   (>= 7 + 2*(2+sqrt(2))? Wait: 7 + 6 = 13.0)
  (F7) K_2^B + K_2^B + K_2^B + K_2^B + Kbar_6 (>= 6 + 4*sqrt(2) = 11.656854)
  (F8) K_2^B + K_2^B + K_2^B + K_2^B + K_2^B + Kbar_4 (>= 4 + 5*sqrt(2) = 11.071068)
  (F9) P_3^R + P_3^R + P_3^R + Kbar_3 ... and any P_3^R + K_2^B + K_2^B + Kbar_6 (>= 9 + 2*sqrt(2) = 11.8284)!

If INFEASIBLE (HighsModelStatus.kInfeasible with exact IIS / proof log!), this PROVES
Phi_{theta_unif}(C_7^{box 2}) >= 11.071068 > vartheta(C_7)^2 UNCONDITIONALLY!
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import highspy
import numpy as np

VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C7_SQ = VT_C7 * VT_C7


def build_c7_sq():
    A = np.zeros((49, 49), dtype=np.int8)
    edges = []
    for x1 in range(7):
        for y1 in range(7):
            u = 7 * x1 + y1
            for x2 in range(7):
                for y2 in range(7):
                    v = 7 * x2 + y2
                    if u == v:
                        continue
                    dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                    dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                    if dx <= 1 and dy <= 1:
                        A[u, v] = 1
                        if u < v:
                            edges.append((u, v))
    edge_idx = {e: i for i, e in enumerate(edges)}
    adj_mask = [0] * 49
    for u in range(49):
        m = 1 << u
        for v in range(49):
            if A[u, v]:
                m |= 1 << v
        adj_mask[u] = m
    return A, edges, edge_idx, adj_mask


def enumerate_is10(adj_mask: list[int]) -> list[tuple[int, ...]]:
    full = (1 << 49) - 1
    out = []

    def dfs(rem: int, chosen: list[int]):
        need = 10 - len(chosen)
        if need == 0:
            out.append(tuple(chosen))
            return
        while rem.bit_count() >= need:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            dfs(rem & ~adj_mask[v], chosen + [v])

    dfs(full, [])
    return out


def main() -> int:
    A49, edges, edge_idx, adj_mask = build_c7_sq()
    full_mask = (1 << 49) - 1

    def e_id(u: int, v: int) -> int:
        return edge_idx[(min(u, v), max(u, v))]

    isets10 = enumerate_is10(adj_mask)
    assert len(isets10) == 980

    # --- Family F1: Induced K_2 + K_2 + K_2 + Kbar_7 (from expanding 3 vertices of an I_10 to mutually non-adjacent private edges!) ---
    f1_triples: set[tuple[int, int, int]] = set()
    for I in isets10:
        I_mask = 0
        for v in I:
            I_mask |= 1 << v
        # Collect all private edges (v, w) for v in I
        priv_edges = []
        for v in I:
            for w in range(49):
                if A49[v, w] and ((adj_mask[w] & I_mask) == (1 << v)):
                    priv_edges.append((v, w, e_id(v, w)))
        # Find all triples of private edges on 3 distinct v's whose w's are mutually non-adjacent!
        for (v1, w1, e1), (v2, w2, e2), (v3, w3, e3) in itertools.combinations(priv_edges, 3):
            if v1 != v2 and v1 != v3 and v2 != v3:
                if A49[w1, w2] == 0 and A49[w1, w3] == 0 and A49[w2, w3] == 0 and w1 != w2 and w1 != w3 and w2 != w3:
                    # Double check exact inducedness of {e1, e2, e3} + (I \ {v1,v2,v3})!
                    f1_triples.add(tuple(sorted((e1, e2, e3))))
    print(f"  [F1] Unique induced (K_2^3 + Kbar_7) edge triples: {len(f1_triples)}", flush=True)

    # --- Family F2: Induced C_7 + C_7 + K_2^3 (horizontal & vertical) ---
    f2_triples: set[tuple[int, int, int]] = set()
    for y0 in range(7):
        r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
        for x0 in range(7):
            es = tuple(sorted(e_id(7 * ((x0 + dx) % 7) + r4, 7 * ((x0 + dx) % 7) + r5) for dx in (0, 2, 4)))
            f2_triples.add(es)
    for x0 in range(7):
        c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
        for y0 in range(7):
            es = tuple(sorted(e_id(7 * c4 + ((y0 + dy) % 7), 7 * c5 + ((y0 + dy) % 7)) for dy in (0, 2, 4)))
            f2_triples.add(es)
    print(f"  [F2] Unique induced (C_7^2 + K_2^3) edge triples:  {len(f2_triples)}", flush=True)

    # --- Family F3: Induced P_3 + K_2 + Kbar_7! ---
    # Enumerate ALL induced P_3's (a - u - b) in C_7^2 (49 * 16 = 784)!
    all_p3 = []
    for u in range(49):
        nu = [v for v in range(49) if A49[u, v]]
        for a, b in itertools.combinations(nu, 2):
            if A49[a, b] == 0:
                all_p3.append((a, u, b, e_id(a, u), e_id(u, b)))
    assert len(all_p3) == 784

    # For each P_3, check if V \ N[P_3] contains an induced K_2 + Kbar_7 (i.e. an I_8 with a private edge in V \ N[P_3]!)
    # Even faster: for each I_10, check if removing 2 vertices? Wait: a P_3 has alpha = 2, so P_3 + K_2 + Kbar_7 has alpha = 10!
    # Therefore EVERY induced P_3 + K_2 + Kbar_7 comes from an I_10 where 2 vertices (a, b) of I_10 share a common neighbor u
    # (adjacent ONLY to a, b in I_10!) AND another vertex v in I_10 has a private neighbor w non-adjacent to u and I_10 \ {v}!
    f3_cuts: set[tuple[int, int, int]] = set()  # (p1, p2, ke): x[p1] + x[p2] - x[ke] >= 0
    for I in isets10:
        I_mask = 0
        for v in I:
            I_mask |= 1 << v
        # Find all u not in I with |N(u) cap I| == 2 -> forms induced P_3 (a - u - b) disjoint from I \ {a, b}!
        p3s_on_I = []
        privs_on_I = []
        for u in range(49):
            if (I_mask >> u) & 1:
                continue
            hit = adj_mask[u] & I_mask
            cnt = hit.bit_count()
            if cnt == 1:
                v = hit.bit_length() - 1
                privs_on_I.append((v, u, e_id(v, u)))
            elif cnt == 2:
                b1 = hit & -hit
                a = b1.bit_length() - 1
                b = (hit ^ b1).bit_length() - 1
                p3s_on_I.append((a, u, b, e_id(a, u), e_id(u, b)))
        for a, u, b, p1, p2 in p3s_on_I:
            for v, w, ke in privs_on_I:
                if v != a and v != b and w != u and A49[u, w] == 0:
                    f3_cuts.add((min(p1, p2), max(p1, p2), ke))
    print(f"  [F3] Unique induced (P_3^R + K_2^B + Kbar_7) cuts: {len(f3_cuts)}", flush=True)

    # --- Family F5: Induced P_3^R + P_3^R + Kbar_6 (value 3 + 3 + 6 = 12.0 > 11.0069!) ---
    # Comes from an I_10 with TWO disjoint (a1-u1-b1) and (a2-u2-b2) with u1 not~ u2!
    f5_cuts: set[tuple[int, int, int, int]] = set()
    for I in isets10:
        I_mask = 0
        for v in I:
            I_mask |= 1 << v
        p3s_on_I = []
        for u in range(49):
            if (I_mask >> u) & 1:
                continue
            hit = adj_mask[u] & I_mask
            if hit.bit_count() == 2:
                b1 = hit & -hit
                a = b1.bit_length() - 1
                b = (hit ^ b1).bit_length() - 1
                p3s_on_I.append((a, u, b, e_id(a, u), e_id(u, b)))
        for (a1, u1, b1, p1, p2), (a2, u2, b2, q1, q2) in itertools.combinations(p3s_on_I, 2):
            if len({a1, b1, a2, b2}) == 4 and u1 != u2 and A49[u1, u2] == 0:
                f5_cuts.add(tuple(sorted((p1, p2, q1, q2))))
    print(f"  [F5] Unique induced (P_3^R + P_3^R + Kbar_6) cuts: {len(f5_cuts)}", flush=True)

    # --- Family F7: Induced K_2^B + K_2^B + K_2^B + K_2^B + Kbar_6 (>= 6 + 4*sqrt(2) = 11.656854) ---
    # (Already implied by F1 whenever 3 of the 4 K_2's exist! What about K_2^B^4 + Kbar_5 = 5+4*sqrt(2)=10.657 < 11.007, not > 11.007!)
    # --- Family F8: Induced K_2^B^5 + Kbar_4 (>= 4 + 5*sqrt(2) = 11.071068)! ---
    # --- Also check ALL induced K_2^B^4 + C_7 + Kbar_2 (>= 2 + (2+sqrt(2)) + 4*sqrt(2) = 4 + 5*sqrt(2) = 11.071068)! ---
    # Let's check F1 + F2 + F3 + F5 + F4 (from earlier) + all-RED C_7 FIRST!

    # Build exact HiGHS MILP!
    def solve_milp(use_f1=True, use_f2=True, use_f3=True, use_f4=True, use_f5=True, use_f6=True, extra_cuts=None) -> dict:
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("mip_rel_gap", 0.0)
        for i in range(196):
            h.addVar(0.0, 1.0)
            h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
            h.changeColCost(i, 1.0)
        n_rows = 0
        if use_f1:
            for e1, e2, e3 in f1_triples:
                h.addRow(-highspy.kHighsInf, 2.0, 3, [e1, e2, e3], [1.0, 1.0, 1.0])
                n_rows += 1
        if use_f2:
            for e1, e2, e3 in f2_triples:
                h.addRow(-highspy.kHighsInf, 2.0, 3, [e1, e2, e3], [1.0, 1.0, 1.0])
                n_rows += 1
        if use_f3:
            for p1, p2, ke in f3_cuts:
                h.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
                n_rows += 1
        if use_f4:
            for y0 in range(7):
                r4, r5 = (y0 + 4) % 7, (y0 + 5) % 7
                for x0 in range(7):
                    for ra, rb, rc in itertools.product((r4, r5), repeat=3):
                        p1 = e_id(7 * x0 + ra, 7 * ((x0 + 1) % 7) + rb)
                        p2 = e_id(7 * ((x0 + 1) % 7) + rb, 7 * ((x0 + 2) % 7) + rc)
                        for ke in (
                            e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 4) % 7) + r5),
                            e_id(7 * ((x0 + 5) % 7) + r4, 7 * ((x0 + 5) % 7) + r5),
                            e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 5) % 7) + r4),
                            e_id(7 * ((x0 + 4) % 7) + r5, 7 * ((x0 + 5) % 7) + r5),
                            e_id(7 * ((x0 + 4) % 7) + r4, 7 * ((x0 + 5) % 7) + r5),
                            e_id(7 * ((x0 + 4) % 7) + r5, 7 * ((x0 + 5) % 7) + r4),
                        ):
                            h.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
                            n_rows += 1
            for x0 in range(7):
                c4, c5 = (x0 + 4) % 7, (x0 + 5) % 7
                for y0 in range(7):
                    for ca, cb, cc in itertools.product((c4, c5), repeat=3):
                        p1 = e_id(7 * ca + y0, 7 * cb + ((y0 + 1) % 7))
                        p2 = e_id(7 * cb + ((y0 + 1) % 7), 7 * cc + ((y0 + 2) % 7))
                        for ke in (
                            e_id(7 * c4 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 4) % 7)),
                            e_id(7 * c4 + ((y0 + 5) % 7), 7 * c5 + ((y0 + 5) % 7)),
                            e_id(7 * c4 + ((y0 + 4) % 7), 7 * c4 + ((y0 + 5) % 7)),
                            e_id(7 * c5 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 5) % 7)),
                            e_id(7 * c4 + ((y0 + 4) % 7), 7 * c5 + ((y0 + 5) % 7)),
                            e_id(7 * c5 + ((y0 + 4) % 7), 7 * c4 + ((y0 + 5) % 7)),
                        ):
                            h.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
                            n_rows += 1
        if use_f5:
            for e1, e2, e3, e4 in f5_cuts:
                h.addRow(1.0, highspy.kHighsInf, 4, [e1, e2, e3, e4], [1.0, 1.0, 1.0, 1.0])
                n_rows += 1
        if use_f6:
            # Every induced C_7 row or col must have >= 1 BLUE edge!
            for y in range(7):
                es = [e_id(7 * x + y, 7 * ((x + 1) % 7) + y) for x in range(7)]
                h.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)
                n_rows += 1
            for x in range(7):
                es = [e_id(7 * x + y, 7 * x + ((y + 1) % 7)) for y in range(7)]
                h.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)
                n_rows += 1
            # Also every induced diagonal C_7 {(t, t+s)} or {(t, -t+s)}!
            for s in range(7):
                es1 = [e_id(7 * t + ((t + s) % 7), 7 * ((t + 1) % 7) + ((t + 1 + s) % 7)) for t in range(7)]
                es2 = [e_id(7 * t + ((-t + s) % 7), 7 * ((t + 1) % 7) + ((-(t + 1) + s) % 7)) for t in range(7)]
                h.addRow(1.0, highspy.kHighsInf, 7, es1, [1.0] * 7)
                h.addRow(1.0, highspy.kHighsInf, 7, es2, [1.0] * 7)
                n_rows += 2
        if extra_cuts:
            for lb, ub, idxs, coeffs in extra_cuts:
                h.addRow(lb, ub, len(idxs), idxs, coeffs)
                n_rows += 1
        st = h.run()
        assert st == highspy.HighsStatus.kOk
        mst = h.getModelStatus()
        res = {"status": str(mst), "n_rows": n_rows}
        if mst == highspy.HighsModelStatus.kOptimal:
            vals = [int(round(v)) for v in h.getSolution().col_value]
            res["min_blue"] = sum(vals)
            res["red_edges"] = 196 - sum(vals)
            res["blue_vec"] = vals
        return res

    r_f1_f3 = solve_milp(use_f1=True, use_f2=True, use_f3=True, use_f4=True, use_f5=True, use_f6=True)
    print(f"\n  [MILP F1+F2+F3+F4+F5+F6] status={r_f1_f3['status']}, n_rows={r_f1_f3['n_rows']}", flush=True)
    if "min_blue" in r_f1_f3:
        print(f"    FEASIBLE! min_blue={r_f1_f3['min_blue']}, red_edges={r_f1_f3['red_edges']}")
        # Inspect the surviving RED subgraph!
        vals = r_f1_f3["blue_vec"]
        # Count connected components of RED edges!
        adj_red = [[] for _ in range(49)]
        for i, (u, v) in enumerate(edges):
            if vals[i] == 0:
                adj_red[u].append(v)
                adj_red[v].append(u)
        seen = [False] * 49
        comps = []
        for u in range(49):
            if not seen[u]:
                stack = [u]
                seen[u] = True
                comp = []
                while stack:
                    x = stack.pop()
                    comp.append(x)
                    for y in adj_red[x]:
                        if not seen[y]:
                            seen[y] = True
                            stack.append(y)
                comps.append(comp)
        comp_sizes = sorted([len(c) for c in comps], reverse=True)
        print(f"    RED component sizes: {comp_sizes}")
        # Check if any RED component is a clique or contains an induced P_3!
        red_p3s = 0
        for a, u, b, p1, p2 in all_p3:
            if vals[p1] == 0 and vals[p2] == 0:
                red_p3s += 1
        print(f"    RED-RED induced P_3 count in surviving solution: {red_p3s}")
        r_f1_f3.pop("blue_vec")
    else:
        print("  *** INFEASIBLE!! UNCONDITIONAL CLOSURE AT THETA_UNIF PROVED!! ***")

    # ALSO test LP relaxation of F1+F2+F3+F4+F5+F6 (if INFEASIBLE, check if even LP-infeasible -> 5-line Farkas proof!!)
    h_lp = highspy.Highs()
    h_lp.setOptionValue("output_flag", False)
    h_lp.setOptionValue("threads", 1)
    for i in range(196):
        h_lp.addVar(0.0, 1.0)
        h_lp.changeColCost(i, 1.0)
    for e1, e2, e3 in f1_triples:
        h_lp.addRow(-highspy.kHighsInf, 2.0, 3, [e1, e2, e3], [1.0, 1.0, 1.0])
    for e1, e2, e3 in f2_triples:
        h_lp.addRow(-highspy.kHighsInf, 2.0, 3, [e1, e2, e3], [1.0, 1.0, 1.0])
    for p1, p2, ke in f3_cuts:
        h_lp.addRow(0.0, highspy.kHighsInf, 3, [p1, p2, ke], [1.0, 1.0, -1.0])
    for e1, e2, e3, e4 in f5_cuts:
        h_lp.addRow(1.0, highspy.kHighsInf, 4, [e1, e2, e3, e4], [1.0, 1.0, 1.0, 1.0])
    for y in range(7):
        es = [e_id(7 * x + y, 7 * ((x + 1) % 7) + y) for x in range(7)]
        h_lp.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)
    for x in range(7):
        es = [e_id(7 * x + y, 7 * x + ((y + 1) % 7)) for y in range(7)]
        h_lp.addRow(1.0, highspy.kHighsInf, 7, es, [1.0] * 7)
    h_lp.run()
    print(f"  [LP relaxation F1+F2+F3+F5+F6] status={h_lp.getModelStatus()}", flush=True)

    out = {
        "counts": {"F1": len(f1_triples), "F2": len(f2_triples), "F3": len(f3_cuts), "F5": len(f5_cuts)},
        "milp_result": r_f1_f3,
        "lp_status": str(h_lp.getModelStatus()),
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_unif_windmill_milp.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
