#!/usr/bin/env python3
"""Try to close the 3 k=2 quotient planes (greedy-7, |F| sparse) that timed
out in the bitset branch-and-bound probe, using HiGHS MILP on the 343-node
quotient conflict graph.  If MILP finds an independent set of size 8, lifts it
to a d=5 M=392 witness (pinned verifier needed before claiming).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error k2_alpha8_milp.py [time_limit]
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN_ROOT = AGENT_DIR.parents[4]
PRIOR_POD = CAMPAIGN_ROOT.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod2_d5_push/agents/lq-pod2"
NPZ = PRIOR_POD / "lead_k2_all_valid.npz"
DIG = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int64)
B = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
B_NZ = B[1:]


def build_quotient_F(p1, p2, r1, r2):
    npiv = [c for c in range(5) if c not in (p1, p2)]
    Y = (B_NZ[:, npiv] - B_NZ[:, [p1]] * r1[None, npiv] - B_NZ[:, [p2]] * r2[None, npiv]) % 7
    codes = Y[:, 0] * 49 + Y[:, 1] * 7 + Y[:, 2]
    return set(int(x) for x in codes), npiv


def lift_quotient_independent(I_codes, p1, p2, r1, r2, npiv):
    pts = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    for e in range(7):
                        x = [a, b, c, d, e]
                        y0 = (x[npiv[0]] - x[p1] * int(r1[npiv[0]]) - x[p2] * int(r2[npiv[0]])) % 7
                        y1 = (x[npiv[1]] - x[p1] * int(r1[npiv[1]]) - x[p2] * int(r2[npiv[1]])) % 7
                        y2 = (x[npiv[2]] - x[p1] * int(r1[npiv[2]]) - x[p2] * int(r2[npiv[2]])) % 7
                        code = y0 * 49 + y1 * 7 + y2
                        if code in I_codes:
                            pts.append([a, b, c, d, e])
    return pts


def main():
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
    d = np.load(NPZ)
    arr = d["arr"]
    pivots = d["pivots"]
    prom = arr[arr[:, 12] == 7]
    timed = [6, 48, 55]
    SUB = np.empty((343, 343), dtype=np.int16)
    for v in range(343):
        diff = (DIG[v][None, :] - DIG) % 7
        SUB[v] = diff[:, 0] * 49 + diff[:, 1] * 7 + diff[:, 2]
    out = []
    for pi in timed:
        row = prom[pi]
        p1, p2 = int(pivots[int(row[0])][0]), int(pivots[int(row[0])][1])
        r1 = row[1:6].astype(np.int64)
        r2 = row[6:11].astype(np.int64)
        F, npiv = build_quotient_F(p1, p2, r1, r2)
        Fbool = np.zeros(343, dtype=bool)
        Fbool[list(F)] = True
        rows = []
        cols = []
        for u in range(343):
            # v > u conflict if SUB[v,u] in F? need directed both; F should be symmetric (cube symmetric)
            cs = np.flatnonzero(Fbool[SUB[:, u].astype(np.int64)])
            for v in cs.tolist():
                if v > u:
                    rows.append(len(rows) // 2 if False else 0)
        # build edge list cleanly
        eu = []
        ev = []
        for u in range(343):
            for v in range(u + 1, 343):
                if Fbool[SUB[v, u]]:
                    eu.append(u); ev.append(v)
        nedge = len(eu)
        rr = np.repeat(np.arange(nedge), 2)
        cc = np.empty(2 * nedge, dtype=np.int64)
        cc[0::2] = eu
        cc[1::2] = ev
        A = coo_matrix((np.ones(2 * nedge), (rr, cc)), shape=(nedge, 343)).tocsr()
        c = -np.ones(343)
        t0 = time.time()
        res = milp(c=c, integrality=np.ones(343), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, -np.inf, 1),
                   options={"time_limit": tl, "mip_rel_gap": 0.0, "disp": False})
        dt = time.time() - t0
        rec = {
            "plane_index": pi, "pivot": [p1, p2], "r1": r1.tolist(), "r2": r2.tolist(),
            "F_size": len(F), "edges": nedge,
            "status": int(res.status), "message": str(res.message),
            "fun": None if res.fun is None else float(res.fun),
            "seconds": round(dt, 2),
        }
        if res.x is not None:
            sel = [int(i) for i in np.flatnonzero(res.x > 0.5)]
            rec["selected"] = sel
            rec["independent_size"] = len(sel)
            if len(sel) >= 8:
                # verify independence in quotient
                for a_i in range(len(sel)):
                    for b_i in range(a_i + 1, len(sel)):
                        assert not Fbool[SUB[sel[b_i], sel[a_i]]]
                pts = lift_quotient_independent(set(sel), p1, p2, r1, r2, npiv)
                rec["lifted_points"] = len(pts)
                (AGENT_DIR / "k2_alpha8_FOUND_M392.json").write_text(json.dumps({
                    "plane": rec, "points": pts, "M": len(pts)}, separators=(",", ":")) + "\n")
                print("FOUND M=392 plane", pi, "size", len(sel), flush=True)
        out.append(rec)
        print(rec, flush=True)
    (AGENT_DIR / "k2_alpha8_milp_output.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
