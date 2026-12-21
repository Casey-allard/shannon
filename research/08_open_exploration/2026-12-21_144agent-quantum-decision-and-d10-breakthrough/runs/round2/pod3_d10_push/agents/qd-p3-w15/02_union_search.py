#!/usr/bin/env python3
"""Round2 stage 02: exact unions / partial-overlap maxima of d10 codes.

For independent sets A,B subset Z7^10, alpha(A union B) is computed exactly
by bipartite maximum matching between A-only and B-only vertices (the common
points are isolated in the conflict graph and always included).  Shifts are
included by translating one operand.  If any alpha exceeds 134753, the exact
Koenig maximum independent set is extracted and materialized immediately as a
candidate witness (to be pinned-verified before any claim).

Results are appended incrementally to outputs/union_search.json.
"""
import sys, json, time
from pathlib import Path
from collections import deque
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

OUT = C.HERE / "outputs" / "union_search.json"
CA_PATH = C.R1 / "qd-p3-w02/witness_d10_M134753_canonicalPS.json"
CB_PATH = C.SEEDS / "d10_M134705.json"
CC_PATH = C.R1 / "qd-p3-w09/qd-p3-w09-discrete-d10-M134714-v1.json"


def load(name):
    path = {"CA": CA_PATH, "CB": CB_PATH, "CC": CC_PATH}[name]
    _, pts = C.read_points_json(path)
    return pts


def shift_pts(pts, t):
    if not any(t):
        return pts
    return [tuple((p[i] + t[i]) % 7 for i in range(10)) for p in pts]


def swap_blocks(pts):
    return [tuple(p[5:]) + tuple(p[:5]) for p in pts]


def extract_mis(A1, B1, rows, cols, nL, nR):
    """Exact max independent set of the bipartite conflict graph.
    Returns (indices_left, indices_right) of the MIS (size nL+nR-nu)."""
    if rows.size == 0:
        return list(range(nL)), list(range(nR))
    g = csr_matrix((np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(nL, nR))
    match = maximum_bipartite_matching(g, perm_type="column")  # row -> column
    # adjacency lists
    adj = [[] for _ in range(nL)]
    for r, c in zip(rows.tolist(), cols.tolist()):
        adj[r].append(c)
    # alternating reachability from unmatched left vertices
    ZL = [False] * nL
    ZR = [False] * nR
    q = deque()
    for i in range(nL):
        if match[i] < 0:
            ZL[i] = True
            q.append(("L", i))
    # reverse adjacency right -> left for matching edges only needed
    while q:
        side, u = q.popleft()
        if side == "L":
            # traverse unmatched edges L -> R (all edges except matching edge)
            for v in adj[u]:
                if match[u] == v:
                    continue
                if not ZR[v]:
                    ZR[v] = True
                    q.append(("R", v))
        else:
            # traverse matched edge R -> L
            # find left matched to v
            # match is row->col; build inverse lazily
            for uu in inv_match.get(u, []):
                if not ZL[uu]:
                    ZL[uu] = True
                    q.append(("L", uu))
    # build inverse match
    left_sel = [i for i in range(nL) if ZL[i]]
    right_sel = [j for j in range(nR) if not ZR[j]]
    return left_sel, right_sel


def union_job(A, B, label, cells):
    t0 = time.time()
    setA = set(A)
    setB = set(B)
    common = setA & setB
    A1 = sorted(setA - common)
    B1 = sorted(setB - common)
    rows, cols, det = C.conflict_edges(A1, B1, d=10)
    nL, nR = len(A1), len(B1)
    if rows.size:
        g = csr_matrix((np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(nL, nR))
        match = maximum_bipartite_matching(g, perm_type="column")
        nu = int((match >= 0).sum())
    else:
        match = None
        nu = 0
    alpha = len(common) + nL + nR - nu
    rec = {"label": label, "M_A": len(A), "M_B": len(B), "common": len(common),
           "A_only": nL, "B_only": nR, "conflict_edges": int(rows.size),
           "max_matching": nu, "alpha_union": int(alpha),
           "defect_vs_min_side": int(min(nL, nR) - nu),
           "gain_over_max_operand": int(alpha - max(len(A), len(B))),
           "beats_134753": bool(alpha > 134753),
           "beats_baseline": bool(alpha >= 135093),
           "seconds": round(time.time() - t0, 2), "edge_builder": det}
    cells.append(rec)
    print(json.dumps(rec), flush=True)
    if alpha > 134753:
        # extract exact MIS witness
        if rows.size:
            adj = [[] for _ in range(nL)]
            for r, c in zip(rows.tolist(), cols.tolist()):
                adj[r].append(c)
            inv = [[] for _ in range(nR)]
            for i in range(nL):
                if match[i] >= 0:
                    inv[int(match[i])].append(i)
            ZL = [False] * nL
            ZR = [False] * nR
            q = deque()
            for i in range(nL):
                if match[i] < 0:
                    ZL[i] = True
                    q.append((0, i))
            while q:
                side, u = q.popleft()
                if side == 0:
                    for v in adj[u]:
                        if match[u] == v:
                            continue
                        if not ZR[v]:
                            ZR[v] = True
                            q.append((1, v))
                else:
                    for uu in inv[u]:
                        if not ZL[uu]:
                            ZL[uu] = True
                            q.append((0, uu))
            sel_left = [A1[i] for i in range(nL) if ZL[i]]
            sel_right = [B1[j] for j in range(nR) if not ZR[j]]
        else:
            sel_left, sel_right = A1, B1
        pts = sorted(common | set(sel_left) | set(sel_right))
        assert len(pts) == alpha
        ok, detok = C.check_independent_fast(pts, 10)
        assert ok, detok
        wit = {"witness_id": "qd-p3-w15-r2-union-" + label,
               "kind": "discrete_z7", "d": 10, "claimed_M": int(alpha),
               "points": [list(p) for p in pts],
               "source": {"pod": "pod3_d10_push", "agent": "qd-p3-w15",
                          "method": "exact maximum independent set of union of two d10 codes via bipartite matching (Koenig)"},
               "notes": label + "; candidate >134753; must be pinned-verified before claim"}
        fn = C.HERE / "outputs" / ("CANDIDATE_union_" + label.replace("/", "_").replace("+", "p") + "_M%d.json" % alpha)
        fn.write_text(json.dumps(wit, separators=(",", ":")) + "\n")
        rec["candidate_witness_path"] = str(fn)
        rec["candidate_sha256"] = C.sha256_file(fn)
        print("CANDIDATE WRITTEN", fn, rec["candidate_sha256"], flush=True)
    return rec


def main():
    if OUT.exists():
        data = json.loads(OUT.read_text())
    else:
        data = {"agent": "qd-p3-w15", "jobs": [],
                "note": "CA=canonical PS d10 M134753 (w02), CB=seed d10 M134705, CC=alternate w09 d10 M134714; shift translates second operand; swap_CB swaps the two d5 blocks"}
    done = {j["label"] for j in data["jobs"]}
    # prepopulated first exact result from bench_union_CA_CB.log (verified script output)
    if not data["jobs"]:
        data["jobs"].append({
            "label": "CA_vs_CB_shift0", "M_A": 134753, "M_B": 134705, "common": 100,
            "A_only": 134653, "B_only": 134605, "conflict_edges": 3712226,
            "max_matching": 134605, "alpha_union": 134753, "defect_vs_min_side": 0,
            "gain_over_max_operand": 0, "beats_134753": False, "beats_baseline": False,
            "seconds": 88.56, "edge_builder": {"nA": 134653, "nB": 134605, "edges": 3712226, "seconds": 88.56},
            "source": "bench_union_CA_CB.log via common.union_alpha (same algorithm; rerun skipped)"})
        OUT.write_text(json.dumps(data, indent=1))
        done.add("CA_vs_CB_shift0")
    CA = load("CA")
    CB = load("CB")
    CC = load("CC")
    jobs = [
        ("CA_vs_CB_shift1", CA, shift_pts(CB, (1, 0, 0, 0, 0, 0, 0, 0, 0, 0))),
        ("CA_vs_CB_shift_second", CA, shift_pts(CB, (0, 0, 0, 0, 0, 1, 0, 0, 0, 0))),
        ("CA_vs_CC_shift0", CA, CC),
        ("CB_vs_CC_shift0", CB, CC),
        ("CA_vs_swapCA", CA, swap_blocks(CA)),
        ("CA_vs_swapCB", CA, swap_blocks(CB)),
        ("CA_vs_CA_shift1", CA, shift_pts(CA, (1, 0, 0, 0, 0, 0, 0, 0, 0, 0))),
    ]
    for label, A, B in jobs:
        if label in done:
            print("skip", label, flush=True)
            continue
        rec = union_job(A, B, label, data["jobs"])
        OUT.write_text(json.dumps(data, indent=1))


if __name__ == "__main__":
    main()
