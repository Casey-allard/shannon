#!/usr/bin/env python3
"""Round 2 structured family: test the 62 promising k=2 linear-quotient planes
(greedy independent set 7 -> M=343; theta allows 8 -> M=392) left open by the
READ-ONLY prior campaign pod2_d5_push.  For each plane H we reconstruct the
quotient difference set F subset of Z7^3 and run an exact bitset branch-and-
bound maximum-clique (independent set in the conflict graph) search for size
8.  A hit I of size 8 in the quotient lifts to M=392 in Z7^5 (which would
immediately beat the certified baseline).  All results are exact or marked
time/node-limited.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error k2_alpha8_probe.py [limit_per_plane_seconds] [max_planes]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
PRIOR_POD = CAMPAIGN_ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod2_d5_push/agents/lq-pod2"
NPZ = PRIOR_POD / "lead_k2_all_valid.npz"
DIG = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int64)
B = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
B_NZ = B[1:]  # first row is all-zero vector


def build_quotient_F(p1, p2, r1, r2):
    npiv = [c for c in range(5) if c not in (p1, p2)]
    # pi(x)_j = x_j - x_p1*r1_j - x_p2*r2_j for j in npiv (r1[p1]=1 etc.)
    Y = (B_NZ[:, npiv] - B_NZ[:, [p1]] * r1[None, npiv] - B_NZ[:, [p2]] * r2[None, npiv]) % 7
    codes = Y[:, 0] * 49 + Y[:, 1] * 7 + Y[:, 2]
    return set(int(x) for x in codes), npiv


def lift_quotient_independent(I_codes, p1, p2, r1, r2, npiv):
    """Return all 49*|I| points x in Z7^5 with pi(x) in I_codes."""
    pts = []
    # enumerate x in Z7^5 (16807) and check projected code; simple exact
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    for e in range(7):
                        x = [a, b, c, d, e]
                        # pi(x)
                        y0 = (x[npiv[0]] - x[p1] * int(r1[npiv[0]]) - x[p2] * int(r2[npiv[0]])) % 7
                        y1 = (x[npiv[1]] - x[p1] * int(r1[npiv[1]]) - x[p2] * int(r2[npiv[1]])) % 7
                        y2 = (x[npiv[2]] - x[p1] * int(r1[npiv[2]]) - x[p2] * int(r2[npiv[2]])) % 7
                        code = y0 * 49 + y1 * 7 + y2
                        if code in I_codes:
                            pts.append([a, b, c, d, e])
    return pts


def max_clique_target(adj_masks, target=8, time_limit=2.0, node_limit=2_000_000):
    """Exact branch-and-bound for a clique of size >= target in graph adj_masks
    (bitset per vertex).  Returns (found_set_or_None, nodes, timed_out, limit_hit)."""
    n = len(adj_masks)
    nodes = 0
    t0 = time.time()
    found = None
    timed_out = False
    limit_hit = False

    def expand(R, P, depth):
        nonlocal nodes, found, timed_out, limit_hit
        if found is not None:
            return
        nodes += 1
        if nodes % 4096 == 0:
            if time.time() - t0 > time_limit:
                timed_out = True
                return
            if nodes > node_limit:
                limit_hit = True
                return
        # greedy coloring of P in graph adj_masks
        order = []
        bounds = []
        color = 0
        rem = P
        while rem:
            color += 1
            avail = rem
            while avail:
                vbit = avail & -avail
                v = vbit.bit_length() - 1
                order.append(v)
                bounds.append(color)
                rem ^= vbit
                avail &= ~vbit
                avail &= ~adj_masks[v]
        # try vertices from highest color to lowest
        for idx in range(len(order) - 1, -1, -1):
            if found is not None:
                return
            if timed_out or limit_hit:
                return
            if depth + bounds[idx] < target:
                break
            v = order[idx]
            vbit = 1 << v
            if not (P & vbit):
                continue
            newR = R + (v,)
            if len(newR) >= target:
                found = newR
                return
            newP = P & adj_masks[v]
            if newP:
                expand(newR, newP, depth + 1)
            P &= ~vbit

    P = (1 << n) - 1
    expand((), P, 0)
    return found, nodes, timed_out, limit_hit


def main():
    time_limit = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    max_planes = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    d = np.load(NPZ)
    arr = d["arr"]
    pivots = d["pivots"]
    greedy_col = 12
    promising = arr[arr[:, greedy_col] == 7]
    print("promising greedy-7 planes:", len(promising), "of", len(arr), flush=True)
    # precompute difference codes SUB[v,u]=enc(DIG[v]-DIG[u])
    SUB = np.empty((343, 343), dtype=np.int16)
    for v in range(343):
        diff = (DIG[v][None, :] - DIG) % 7
        SUB[v] = diff[:, 0] * 49 + diff[:, 1] * 7 + diff[:, 2]
    results = []
    t0 = time.time()
    for pi, row in enumerate(promising[:max_planes]):
        piv_idx = int(row[0])
        p1, p2 = int(pivots[piv_idx][0]), int(pivots[piv_idx][1])
        r1 = row[1:6].astype(np.int64)
        r2 = row[6:11].astype(np.int64)
        F, npiv = build_quotient_F(p1, p2, r1, r2)
        assert len(F) == int(row[11])
        # nonconflict adjacency masks
        adj = []
        Fbool = np.zeros(343, dtype=bool)
        Fbool[list(F)] = True
        for v in range(343):
            mask = 0
            # w != v nonconflicting iff SUB[w,v] not in F
            ok = ~Fbool[SUB[:, v].astype(np.int64)]
            ok[v] = False
            idxs = np.flatnonzero(ok).tolist()
            for w in idxs:
                mask |= (1 << w)
            adj.append(mask)
        found, nodes, timed_out, limit_hit = max_clique_target(adj, 8, time_limit)
        rec = {
            "plane_index": pi, "row_index_in_arr": int(np.flatnonzero(arr[:, greedy_col] == 7)[pi]),
            "pivot": [p1, p2], "r1": r1.tolist(), "r2": r2.tolist(),
            "F_size": len(F), "nodes": nodes,
            "found_size8": found is not None,
            "timed_out": timed_out, "node_limit_hit": limit_hit,
            "found_I_codes": list(found) if found is not None else None,
            "seconds": round(time.time() - t0, 2),
        }
        results.append(rec)
        print(f"plane {pi}: piv={p1,p2} |F|={len(F)} nodes={nodes} found8={found is not None} "
              f"timeout={timed_out} limit={limit_hit} elapsed={time.time()-t0:.1f}", flush=True)
        if found is not None:
            I_codes = list(found)
            pts = lift_quotient_independent(set(I_codes), p1, p2, r1, r2, npiv)
            assert len(pts) == 392
            rec["witness_points"] = pts
            (AGENT_DIR / "k2_alpha8_FOUND.json").write_text(json.dumps({
                "plane": rec, "points": pts, "M": len(pts),
                "description": "k=2 linear-quotient coset code alpha=8 -> M=392"},
                separators=(",", ":")) + "\n")
            print("FOUND M=392 candidate plane", pi, flush=True)
            break
    out = {
        "planes_tested": len(results),
        "time_limit_per_plane": time_limit,
        "found_any_size8": any(r["found_size8"] for r in results),
        "complete_exact_no_size8_planes": sum(1 for r in results
                                               if not r["found_size8"] and not r["timed_out"] and not r["node_limit_hit"]),
        "timed_out_planes": sum(1 for r in results if r["timed_out"]),
        "node_limit_planes": sum(1 for r in results if r["node_limit_hit"]),
        "results": results,
        "seconds": round(time.time() - t0, 1),
    }
    (AGENT_DIR / "k2_alpha8_probe_output.json").write_text(json.dumps(out, indent=1) + "\n")
    print("DONE", {k: out[k] for k in ["planes_tested", "found_any_size8",
                                       "complete_exact_no_size8_planes",
                                       "timed_out_planes", "node_limit_planes"]}, flush=True)


if __name__ == "__main__":
    main()
