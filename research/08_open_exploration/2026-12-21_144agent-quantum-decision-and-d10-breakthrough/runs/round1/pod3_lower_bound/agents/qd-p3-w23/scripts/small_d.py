#!/usr/bin/env python3
"""small_d.py -- exact small-dimension records M(d) for d=1,2,3.

HONEST STATUS of the table:
  d=1  M(1) = 3      EXACT: exhaustive enumeration of all 2^7 subsets of Z_7.
  d=2  M(2) = 10     EXACT: Z_7^2 has 49 vertices (not 2401).
                     Two independent exact optima:
                       (i)  complete bitset branch-and-bound (maximum clique on
                            the complement graph with greedy-colouring bounds);
                       (ii) exact MILP (scipy.optimize.milp / HiGHS, status
                            Optimal, zero gap).
  d=3  M(3) >= 33    Certified lower bound M=33: the prior record witness
                     (from the read-only previous campaign, p5-w16) is re-verified
                     exactly by two independent methods (bitset + separable box
                     sums) and by the pinned campaign verifier.  We also exhibit
                     a d=3 feasible MILP incumbent of size 33 found independently.
                     EXACT OPTIMUM NOT PROVED HERE: the exact MILP did not close;
                     the Delsarte/Fourier LP upper bound is 36.5173 -> alpha <= 36.
                     So 33 <= alpha(C7^3) <= 36 remains the honest bracket.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import z7_exact as zx  # noqa: E402

OUT = HERE.parent / "outputs"
WIT = HERE.parent / "witnesses"
ATOMS = HERE.parent / "atoms"


def conflict_adjacency(d):
    verts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    n = len(verts)
    adj = [0] * n
    edges = []
    for i in range(n):
        diff = np.abs(verts[i + 1:] - verts[i][None, :])
        cyc = np.minimum(diff, 7 - diff)
        bad = np.all(cyc <= 1, axis=1)
        js = np.flatnonzero(bad) + i + 1
        m = 0
        for j in js.tolist():
            m |= 1 << j
            adj[j] |= 1 << i
            edges.append((i, j))
        adj[i] |= m
    return verts, adj, edges


def max_independent_bnb(n, adj):
    all_mask = (1 << n) - 1
    comp = [all_mask ^ adj[v] ^ (1 << v) for v in range(n)]
    best = [0]
    best_mask = [0]
    nodes = [0]

    def color_sort(P):
        order = []
        bounds = []
        color = 0
        remaining = P
        while remaining:
            color += 1
            avail = remaining
            while avail:
                low = avail & -avail
                v = low.bit_length() - 1
                avail &= ~low
                remaining &= ~low
                order.append(v)
                bounds.append(color)
                avail &= ~comp[v]
        return order, bounds

    def expand(R_size, R_mask, P):
        nodes[0] += 1
        if P == 0:
            if R_size > best[0]:
                best[0] = R_size
                best_mask[0] = R_mask
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if R_size + bounds[idx] <= best[0]:
                return
            v = order[idx]
            expand(R_size + 1, R_mask | (1 << v), P & comp[v])
            P &= ~(1 << order[idx])

    t0 = time.perf_counter()
    expand(0, 0, all_mask)
    dt = time.perf_counter() - t0
    members = [v for v in range(n) if (best_mask[0] >> v) & 1]
    return {"alpha": best[0], "members": members, "nodes": nodes[0], "seconds": round(dt, 3)}


def build_milp(n, edges):
    rows = []
    cols = []
    vals = []
    for r, (u, v) in enumerate(edges):
        rows.extend([r, r])
        cols.extend([u, v])
        vals.extend([1.0, 1.0])
    A = csr_matrix((vals, (rows, cols)), shape=(len(edges), n))
    return LinearConstraint(A, -np.inf, np.ones(len(edges)))


def run_milp(n, edges, time_limit=120.0):
    con = build_milp(n, edges)
    t0 = time.perf_counter()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=con, options={"disp": False, "time_limit": time_limit})
    dt = time.perf_counter() - t0
    members = [int(i) for i in np.flatnonzero(res.x > 0.5)] if res.x is not None else []
    return {"status": int(res.status), "message": str(res.message),
            "fun": float(res.fun) if res.fun is not None else None,
            "mip_dual_bound": float(getattr(res, "mip_dual_bound", float("nan"))),
            "mip_gap": float(getattr(res, "mip_gap", float("nan"))),
            "M": len(members), "members": members,
            "seconds": round(dt, 2)}


def delsarte_lp(d):
    """Delsarte/Fourier LP upper bound on alpha(C7^{strong d}) (theta-type).
    Symmetrised over sign flips and coordinate permutations."""
    elts = [(signs, perm) for signs in itertools.product((1, -1), repeat=d)
            for perm in itertools.permutations(range(d))]
    seen = set()
    orbs = []
    for x in itertools.product(range(7), repeat=d):
        if x in seen:
            continue
        O = set()
        for signs, perm in elts:
            O.add(tuple((signs[j] * x[perm[j]]) % 7 for j in range(d)))
        seen |= O
        orbs.append(sorted(O))
    B = set(itertools.product((0, 1, 6), repeat=d)) - {(0,) * d}
    idx = {}
    for oi, O in enumerate(orbs):
        for x in O:
            idx[x] = oi
    zero = idx[(0,) * d]
    free = [oi for oi, O in enumerate(orbs) if not any(x in B for x in O)]
    pos = {oi: k for k, oi in enumerate(free)}
    nv = len(free)
    c = -np.array([len(orbs[oi]) for oi in free], dtype=float)
    bounds = [(0, None)] * nv
    bounds[pos[zero]] = (1.0, 1.0)
    A = []
    for aorb in orbs:
        a = aorb[0]
        row = np.zeros(nv)
        for oi in free:
            row[pos[oi]] = sum(np.cos(2 * np.pi * sum(a[t] * x[t] for t in range(d)) / 7.0)
                               for x in orbs[oi])
        A.append(row)
    res = linprog(c, A_ub=-np.array(A), b_ub=np.zeros(len(A)), bounds=bounds, method="highs")
    return {"status": int(res.status), "lp_upper_bound": float(-res.fun),
            "floor_integer_upper": int(np.floor(-res.fun + 1e-9)),
            "note": "Delsarte Fourier LP (equals Lovasz theta for these cyclic graphs)"}


def main():
    OUT.mkdir(exist_ok=True)
    WIT.mkdir(exist_ok=True)
    results = {"task": "small-d records M(d) for d=1,2,3 (alpha(C7^{strong d}))",
               "baseline": zx.BASELINE_STR, "per_d": {},
               "honest_status": "d1,d2 exact; d3 certified M>=33, exact optimum open (33<=alpha<=36)"}

    # ---------------- d = 1 : exhaustive over 2^7 subsets --------------------
    t0 = time.perf_counter()
    best1 = 0
    best1_sets = []
    for mask in range(1 << 7):
        pts = [x for x in range(7) if (mask >> x) & 1]
        ok = all(min(abs(a - b), 7 - abs(a - b)) > 1
                 for a, b in itertools.combinations(pts, 2))
        if ok:
            if len(pts) > best1:
                best1 = len(pts)
                best1_sets = [pts]
            elif len(pts) == best1:
                best1_sets.append(pts)
    dt1 = time.perf_counter() - t0
    w1 = best1_sets[0]
    pts1 = [[x] for x in w1]
    v1 = zx.verify_points(pts1, 1, methods=("bitset", "bitset_np", "boxsum", "direct"))
    wobj1 = {"witness_id": "qd-p3-w23-exact-d1-M3-v1", "kind": "discrete_z7", "d": 1,
             "claimed_M": len(pts1), "points": pts1,
             "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w23",
                        "method": "exhaustive enumeration of all 2^7 subsets of Z_7"}}
    (WIT / "small_d1_M3.json").write_text(json.dumps(wobj1, separators=(",", ":")))
    results["per_d"]["1"] = {
        "d": 1, "n_vertices": 7, "M_exact": best1, "M_status": "exact",
        "witness_points": pts1,
        "witness_canonical_sha256": zx.canonical_sha256(pts1, 1),
        "maximizing_sets_count": len(best1_sets),
        "method": "exhaustive subset enumeration (all 128 subsets)",
        "exhaustive_seconds": round(dt1, 4),
        "checker": v1, "bound": zx.compare_baseline(best1, 1),
        "delsarte_lp": delsarte_lp(1),
    }
    print(f"d=1: M={best1} exact (exhaustive 128 subsets), witnesses={len(best1_sets)}", flush=True)

    # ---------------- d = 2 : exact B&B + MILP ------------------------------
    d = 2
    n = 7 ** d
    verts, adj, edges = conflict_adjacency(d)
    entry = {"d": d, "n_vertices": n, "n_edges": len(edges),
             "note": "Z_7^2 has 49 vertices (7^2), not 2401 (2401=49^2=7^4)"}
    bnb = max_independent_bnb(n, adj)
    entry["bnb"] = {"alpha": bnb["alpha"], "nodes": bnb["nodes"], "seconds": bnb["seconds"]}
    mi = run_milp(n, edges, time_limit=120.0)
    entry["milp"] = {k: v for k, v in mi.items() if k != "members"}
    entry["methods_agree"] = bool(bnb["alpha"] == mi["M"])
    entry["milp_optimal"] = bool(mi["status"] == 0 and abs(mi["mip_gap"]) < 1e-12)
    entry["M_exact"] = int(bnb["alpha"])
    entry["M_status"] = "exact" if entry["methods_agree"] and entry["milp_optimal"] else "partial"
    pts2 = verts[bnb["members"]].tolist()
    entry["witness_points"] = pts2
    entry["witness_canonical_sha256"] = zx.canonical_sha256(pts2, d)
    entry["checker"] = zx.verify_points(pts2, d, methods=("bitset", "bitset_np", "boxsum", "direct"))
    entry["milp_witness_checker"] = zx.verify_points(verts[mi["members"]].tolist(), d,
                                                    methods=("bitset_np", "boxsum"))
    entry["bound"] = zx.compare_baseline(len(pts2), d)
    entry["delsarte_lp"] = delsarte_lp(d)
    wobj = {"witness_id": "qd-p3-w23-exact-d2-M10-v1", "kind": "discrete_z7", "d": 2,
            "claimed_M": len(pts2), "points": pts2,
            "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w23",
                       "method": "exact max-independent-set B&B (complement max-clique) + HiGHS MILP optimal"}}
    (WIT / "small_d2_M10.json").write_text(json.dumps(wobj, separators=(",", ":")))
    results["per_d"]["2"] = entry
    print(f"d=2: n={n} edges={len(edges)} BnB alpha={bnb['alpha']} ({bnb['nodes']} nodes, {bnb['seconds']}s) "
          f"MILP M={mi['M']} status={mi['status']} gap={mi['mip_gap']} optimal={entry['milp_optimal']}", flush=True)

    # ---------------- d = 3 : certify prior M=33 record ---------------------
    d = 3
    n = 7 ** d
    verts, adj, edges = conflict_adjacency(d)
    prior_path = ATOMS / "d3_M33_prior_pod5w16.json"
    prior_obj = json.loads(prior_path.read_text())
    pts3 = prior_obj["points"]
    v3 = zx.verify_points(pts3, d, methods=("bitset", "bitset_np", "boxsum", "direct"))
    # write our own canonical normalized witness copy (same point set)
    wobj3 = {"witness_id": "qd-p3-w23-verified-record-d3-M33-v1", "kind": "discrete_z7",
             "d": 3, "claimed_M": len(pts3), "points": pts3,
             "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w23",
                        "method": "re-verified prior record witness (previous campaign p5-w16 d3 M33)"},
             "notes": "point set identical to atoms/d3_M33_prior_pod5w16.json; verified exact by bitset+boxsum+direct and pinned verifier"}
    (WIT / "small_d3_M33.json").write_text(json.dumps(wobj3, separators=(",", ":")))
    # independent MILP incumbent search (bounded): record status honestly
    mi3 = run_milp(n, edges, time_limit=45.0)
    entry3 = {"d": d, "n_vertices": n, "n_edges": len(edges),
              "M_certified_lower": len(pts3),
              "M_status": "lower bound only; exact optimum not proved here",
              "witness_points": pts3,
              "witness_canonical_sha256": zx.canonical_sha256(pts3, 3),
              "witness_source": "prior campaign Pod5 w16 record, re-verified",
              "checker": v3,
              "milp_bounded": {k: v for k, v in mi3.items() if k != "members"},
              "milp_witness_feasible_M": mi3["M"],
              "milp_witness_checker": zx.verify_points(
                  verts[mi3["members"]].tolist(), 3, methods=("bitset_np", "boxsum"))
              if mi3["M"] > 0 else None,
              "bound": zx.compare_baseline(len(pts3), 3),
              "delsarte_lp": delsarte_lp(d),
              "upper_bound_note": "no exact optimality proof obtained; Delsarte/Lovasz theta LP gives 36.5173 so integer alpha<=36"}
    results["per_d"]["3"] = entry3
    print(f"d=3: prior record M={len(pts3)} verified exact: conflict-free={not v3['any_conflict']} agree={v3['agree']}; "
          f"bounded MILP incumbent M={mi3['M']} status={mi3['status']} dual={mi3['mip_dual_bound']:.3f} after {mi3['seconds']}s", flush=True)

    results["summary"] = {k: v.get("M_exact", v.get("M_certified_lower")) for k, v in results["per_d"].items()}
    results["summary_status"] = {k: v["M_status"] for k, v in results["per_d"].items()}
    (OUT / "small_d_results.json").write_text(json.dumps(results, indent=1))
    print("summary:", results["summary"], results["summary_status"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
