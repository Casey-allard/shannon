#!/usr/bin/env python3
"""Exhaustive exact single 2D-slice release around the verified d6 M=1120 witness.

For every coordinate pair (a,b), 0 <= a < b < 6 (15 pairs), and every fixed
value pair (va,vb) in {0,..,6}^2 (49 cells per pair; 735 slices total):
  - freeze all points outside the slice (the other 35 fixed-value pairs),
  - construct the candidate set inside the slice compatible with the frozen
    points (z in Z7^4 not in the closed 3^4 neighborhood of any frozen point
    whose two fixed coordinates are within cyclic distance <=1 of (va,vb)),
  - solve maximum independent set on the induced C7^4 conflict graph exactly
    by (i) an independent Python bitset branch-and-bound max-clique solver and
    (ii) HiGHS MILP via scipy.optimize.milp,
  - record exact optimum, solver statuses, agreement, current slice size and
    possible gain.

If any slice has optimum > current slice size, write an explicit WITNESS_FORMAT
discrete_z7 JSON of the improved d6 witness (M = 1120 - cur + opt).
"""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

AGENT = "lq-p3-w02"
POD = "pod3_d6_support"
HERE = Path(__file__).resolve().parent
ROUND2 = HERE.parents[1]
BASE_WITNESS = ROUND2 / "common" / "base" / "witness_d6_M1120.json"
EXPECTED_BASE_SHA = "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"

OFFS4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
ALL_REST = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
FLAT_WEIGHTS = np.array([343, 49, 7, 1], dtype=np.int64)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def flat_index4(rest_coords: np.ndarray) -> np.ndarray:
    return rest_coords @ FLAT_WEIGHTS


def greedy_clique(adj, P):
    R = 0
    while P:
        q = P
        best_v = -1
        best_deg = -1
        while q:
            bit = q & -q
            v = bit.bit_length() - 1
            deg = (adj[v] & P).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_v = v
            q ^= bit
        R |= 1 << best_v
        P &= adj[best_v]
    return R


def bitset_max_clique(adj, initial_mask=0):
    """Exact maximum clique in graph with adjacency bitmasks `adj`.

    Returns (size, mask). Tomita-style greedy-coloring branch-and-bound.
    The graph here is the compatibility graph, so cliques = independent sets
    of the slice conflict graph. `initial_mask` must already be a clique.
    """
    n = len(adj)
    if n == 0:
        return 0, 0
    # Verify initial mask is a clique (paranoia for solver correctness).
    q = initial_mask
    while q:
        bit = q & -q
        v = bit.bit_length() - 1
        if (adj[v] & (q ^ bit)) != (q ^ bit):
            raise AssertionError("initial_mask is not a clique")
        q ^= bit
    full = (1 << n) - 1
    best_mask = initial_mask
    best_size = initial_mask.bit_count()
    gmask = greedy_clique(adj, full)
    if gmask.bit_count() > best_size:
        best_size = gmask.bit_count()
        best_mask = gmask

    def color_sort(P):
        order = []
        colors = []
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            Q = uncolored
            while Q:
                bit = Q & -Q
                v = bit.bit_length() - 1
                uncolored ^= bit
                Q ^= bit
                Q &= ~adj[v]
                order.append(v)
                colors.append(color)
        return order, colors

    def expand(P, Rsize, Rmask):
        nonlocal best_size, best_mask
        if P == 0:
            if Rsize > best_size:
                best_size = Rsize
                best_mask = Rmask
            return
        order, colors = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if Rsize + colors[i] <= best_size:
                return
            v = order[i]
            bit = 1 << v
            if P & bit:
                newP = P & adj[v]
                newR = Rmask | bit
                if newP:
                    expand(newP, Rsize + 1, newR)
                elif Rsize + 1 > best_size:
                    best_size = Rsize + 1
                    best_mask = newR
                P ^= bit

    expand(full, 0, 0)
    return best_size, best_mask


def brute_force_max_clique(adj, n):
    best = 0
    for mask in range(1 << n):
        c = mask.bit_count()
        if c <= best:
            continue
        ok = True
        q = mask
        while q:
            bit = q & -q
            v = bit.bit_length() - 1
            if (adj[v] & (mask ^ bit)) != (mask ^ bit):
                ok = False
                break
            q ^= bit
        if ok:
            best = c
    return best


def self_test_bitset():
    """Deterministic random small-graph checks against brute force."""
    rng = np.random.default_rng(20261221)
    tests = 0
    for n in range(1, 10):
        for _ in range(20):
            # random graph
            mat = rng.random((n, n)) < 0.35
            adj = [0] * n
            for i in range(n):
                for j in range(n):
                    if i != j and (mat[i, j] or mat[j, i]):
                        adj[i] |= 1 << j
            for j in range(n):
                adj[j] &= ~(1 << j)
            opt, mask = bitset_max_clique(adj, 0)
            ref = brute_force_max_clique(adj, n)
            if opt != ref or mask.bit_count() != opt:
                raise AssertionError((n, opt, ref, adj))
            # also test with a random clique as initial mask
            q = mask
            init = 0
            while q:
                bit = q & -q
                if rng.random() < 0.5:
                    init |= bit
                q ^= bit
            opt2, mask2 = bitset_max_clique(adj, init)
            if opt2 != ref or mask2.bit_count() != opt2:
                raise AssertionError(("init", n, opt2, ref))
            tests += 1
    return tests


def solve_milp_exact(n, edges_u, edges_v, time_limit=120.0):
    """Exact MIS by HiGHS MILP: max sum x_i, x_u+x_v<=1 for conflict edges."""
    if n == 0:
        return {
            "status": 0,
            "message": "trivial empty candidate set",
            "opt": 0,
            "selected_indices": [],
            "mip_gap": 0.0,
            "elapsed_sec": 0.0,
        }
    if len(edges_u) == 0:
        return {
            "status": 0,
            "message": "trivial edgeless candidate set",
            "opt": n,
            "selected_indices": list(range(n)),
            "mip_gap": 0.0,
            "elapsed_sec": 0.0,
        }
    t0 = time.time()
    m = len(edges_u)
    rows = np.arange(m, dtype=np.int64)
    A = coo_matrix(
        (
            np.ones(2 * m, dtype=np.float64),
            (
                np.concatenate([rows, rows]),
                np.concatenate([edges_u, edges_v]),
            ),
        ),
        shape=(m, n),
    ).tocsr()
    res = milp(
        c=-np.ones(n, dtype=np.float64),
        integrality=np.ones(n, dtype=np.uint8),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, 1.0),
        options={"time_limit": float(time_limit), "presolve": True, "mip_rel_gap": 0.0},
    )
    elapsed = time.time() - t0
    selected = []
    opt = None
    if res.x is not None:
        selected = [int(i) for i in np.nonzero(res.x > 0.5)[0]]
        opt = len(selected)
        # Verify returned selection exactly satisfies every conflict constraint.
        sel_mask = 0
        for i in selected:
            sel_mask |= 1 << i
        for u, v in zip(edges_u.tolist(), edges_v.tolist()):
            if ((sel_mask >> u) & 1) and ((sel_mask >> v) & 1):
                raise AssertionError("HiGHS returned conflicting selection")
        objective = -float(res.fun)
        if abs(objective - opt) > 1e-6:
            raise AssertionError(("HiGHS objective mismatch", objective, opt))
    mip_gap = None
    for attr in ("mip_gap", "mip_dual_bound", "mip_node_count"):
        if hasattr(res, attr):
            pass
    try:
        mip_gap = float(getattr(res, "mip_gap", 0.0))
    except Exception:
        mip_gap = None
    return {
        "status": int(res.status),
        "message": str(res.message),
        "opt": opt,
        "selected_indices": selected,
        "mip_gap": mip_gap,
        "elapsed_sec": round(elapsed, 6),
    }


def build_slice(a, b, va, vb, pts):
    rest = [j for j in range(6) if j not in (a, b)]
    mask = (pts[:, a] == va) & (pts[:, b] == vb)
    cpts = pts[mask]
    out = pts[~mask]
    cur = int(mask.sum())

    # Forbidden rest vertices in the slice from frozen outside points.
    da = np.abs(out[:, a] - va)
    da = np.minimum(da, 7 - da)
    db = np.abs(out[:, b] - vb)
    db = np.minimum(db, 7 - db)
    near = out[(da <= 1) & (db <= 1)]
    forbidden = np.zeros(7 * 7 * 7 * 7, dtype=bool)
    if len(near):
        bases = near[:, rest].astype(np.int64)  # k x 4
        nbr = ((bases[:, None, :] + OFFS4[None, :, :]) % 7).reshape(-1, 4)
        flats = flat_index4(nbr)
        forbidden[flats] = True
    allowed_flat = np.nonzero(~forbidden)[0].astype(np.int64)
    n = int(len(allowed_flat))
    coords = ALL_REST[allowed_flat]  # n x 4
    flat_to_idx = np.full(2401, -1, dtype=np.int64)
    flat_to_idx[allowed_flat] = np.arange(n, dtype=np.int64)

    # Current slice selection mapped to local candidate indices.
    cur_rest = cpts[:, rest].astype(np.int64)
    cur_flats = flat_index4(cur_rest) if cur else np.array([], dtype=np.int64)
    cur_idx = flat_to_idx[cur_flats]
    if np.any(cur_idx < 0):
        raise AssertionError("current slice point is not allowed by frozen outside")
    cur_idx_list = [int(x) for x in cur_idx.tolist()]
    if len(set(cur_idx_list)) != cur:
        raise AssertionError("duplicate current slice points")
    initial_mask = 0
    for i in cur_idx_list:
        initial_mask |= 1 << i

    # Conflict adjacency inside slice (same four free coordinates within 1 mod 7).
    if n:
        diff = np.abs(coords[:, None, :] - coords[None, :, :])
        dc = np.minimum(diff, 7 - diff)
        conf = np.all(dc <= 1, axis=2)
        np.fill_diagonal(conf, False)
    else:
        conf = np.zeros((0, 0), dtype=bool)

    adj_conf = []
    edges_u = []
    edges_v = []
    for i in range(n):
        js = np.nonzero(conf[i])[0]
        cmask = 0
        for j in js:
            jj = int(j)
            cmask |= 1 << jj
            if jj > i:
                edges_u.append(i)
                edges_v.append(jj)
        adj_conf.append(cmask)
    edges_u = np.array(edges_u, dtype=np.int64)
    edges_v = np.array(edges_v, dtype=np.int64)
    full = (1 << n) - 1 if n else 0
    adj_comp = [full & ~(adj_conf[i] | (1 << i)) for i in range(n)]

    return {
        "rest": rest,
        "cur": cur,
        "allowed_flat": allowed_flat,
        "coords": coords,
        "n": n,
        "edges_u": edges_u,
        "edges_v": edges_v,
        "adj_conf": adj_conf,
        "adj_comp": adj_comp,
        "initial_mask": initial_mask,
        "cur_idx": cur_idx_list,
        "cpts": cpts,
    }


def main():
    t_start = time.time()
    with BASE_WITNESS.open("rb") as f:
        raw = f.read()
    base_sha = hashlib.sha256(raw).hexdigest()
    if base_sha != EXPECTED_BASE_SHA:
        raise AssertionError(("base witness sha mismatch", base_sha, EXPECTED_BASE_SHA))
    obj = json.loads(raw.decode("utf-8"))
    pts = np.array(obj["points"], dtype=np.int64)
    if obj["kind"] != "discrete_z7" or obj["d"] != 6 or obj["claimed_M"] != 1120:
        raise AssertionError("unexpected base witness schema")
    if len(pts) != 1120 or len(set(map(tuple, pts.tolist()))) != 1120:
        raise AssertionError("base witness points/count error")
    if np.any((pts < 0) | (pts > 6)):
        raise AssertionError("base witness coordinate range error")

    print("Running bitset branch-and-bound self-tests...", flush=True)
    tests = self_test_bitset()
    print(f"BITSET_SELFTEST_OK tests={tests}", flush=True)

    results = []
    improvements = []
    pair_summaries = []
    slice_counter = 0
    for a in range(6):
        for b in range(a + 1, 6):
            pair_results = []
            pair_start = time.time()
            for va in range(7):
                for vb in range(7):
                    s = build_slice(a, b, va, vb, pts)
                    n = s["n"]
                    t0 = time.time()
                    bnb_opt, bnb_mask = bitset_max_clique(
                        s["adj_comp"], s["initial_mask"]
                    )
                    bnb_elapsed = time.time() - t0
                    selected = [
                        int(i)
                        for i in range(n)
                        if (bnb_mask >> i) & 1
                    ]
                    if len(selected) != bnb_opt:
                        raise AssertionError("bnb selection count mismatch")
                    # exact verify bnb selection against conflict graph
                    sel_mask = 0
                    for i in selected:
                        sel_mask |= 1 << i
                    for i in selected:
                        if s["adj_conf"][i] & sel_mask:
                            raise AssertionError("bnb selection conflicts")
                    # HiGHS MILP exact solve
                    mres = solve_milp_exact(
                        n, s["edges_u"], s["edges_v"], time_limit=120.0
                    )
                    agree = (
                        mres["status"] == 0
                        and mres["opt"] == bnb_opt
                        and len(mres["selected_indices"]) == bnb_opt
                    )
                    gain = bnb_opt - s["cur"]
                    if bnb_opt < s["cur"]:
                        raise AssertionError(("opt below current feasible", a, b, va, vb))
                    rec = {
                        "pair": [a, b],
                        "cell": [va, vb],
                        "rest_coordinates": s["rest"],
                        "current_slice_size": s["cur"],
                        "candidate_allowed_count": n,
                        "conflict_edge_count": int(len(s["edges_u"])),
                        "bitset_bnb_status": "optimal_exact_complete",
                        "bitset_bnb_opt": int(bnb_opt),
                        "bitset_bnb_selected_flat_indices": [
                            int(s["allowed_flat"][i]) for i in selected
                        ],
                        "bitset_bnb_selected_rest_coords": [
                            [int(x) for x in s["coords"][i]] for i in selected
                        ],
                        "bitset_bnb_elapsed_sec": round(bnb_elapsed, 6),
                        "highs_milp_status": mres["status"],
                        "highs_milp_message": mres["message"],
                        "highs_milp_opt": mres["opt"],
                        "highs_milp_mip_gap": mres["mip_gap"],
                        "highs_milp_elapsed_sec": mres["elapsed_sec"],
                        "solvers_agree": bool(agree),
                        "gain": int(gain),
                        "improved": bool(gain > 0),
                    }
                    results.append(rec)
                    pair_results.append(rec)
                    slice_counter += 1
                    if not agree:
                        print(
                            f"DISAGREE pair=({a},{b}) cell=({va},{vb}) n={n} "
                            f"bnb={bnb_opt} highs={mres['opt']} status={mres['status']} "
                            f"msg={mres['message']}",
                            flush=True,
                        )
                        raise AssertionError("solver disagreement or non-optimal HiGHS")
                    if gain > 0:
                        # Build full improved witness point set: frozen outside + selected allowed points.
                        rest = s["rest"]
                        repl = []
                        for i in selected:
                            rc = s["coords"][i]
                            p = [0] * 6
                            p[a] = va
                            p[b] = vb
                            for k, axis in enumerate(rest):
                                p[axis] = int(rc[k])
                            repl.append(tuple(p))
                        rest_pts = [
                            tuple(int(x) for x in p)
                            for p in pts[~((pts[:, a] == va) & (pts[:, b] == vb))]
                        ]
                        new_pts = sorted(rest_pts + repl)
                        improvement = {
                            "pair": [a, b],
                            "cell": [va, vb],
                            "rest_coordinates": rest,
                            "current_slice_size": s["cur"],
                            "opt": int(bnb_opt),
                            "gain": int(gain),
                            "new_M": len(new_pts),
                            "new_points": [list(p) for p in new_pts],
                        }
                        improvements.append(improvement)
                        print(
                            f"IMPROVEMENT pair=({a},{b}) cell=({va},{vb}) "
                            f"cur={s['cur']} opt={bnb_opt} gain={gain} "
                            f"new_M={len(new_pts)} n={n}",
                            flush=True,
                        )
                    if slice_counter % 49 == 0:
                        print(
                            f"progress {slice_counter}/735 pair=({a},{b}) "
                            f"elapsed={time.time()-t_start:.1f}s",
                            flush=True,
                        )
            pair_summary = {
                "pair": [a, b],
                "slices": len(pair_results),
                "current_total": int(sum(r["current_slice_size"] for r in pair_results)),
                "opt_total": int(sum(r["bitset_bnb_opt"] for r in pair_results)),
                "max_gain": int(max(r["gain"] for r in pair_results)),
                "improved_slices": int(sum(1 for r in pair_results if r["improved"])),
                "all_solvers_agree": all(r["solvers_agree"] for r in pair_results),
                "total_candidate_allowed": int(sum(r["candidate_allowed_count"] for r in pair_results)),
                "elapsed_sec": round(time.time() - pair_start, 3),
            }
            pair_summaries.append(pair_summary)
            print(f"PAIR_DONE {pair_summary}", flush=True)

    all_agree = all(r["solvers_agree"] for r in results)
    total_gain = sum(r["gain"] for r in results)
    summary = {
        "schema": "lq-p3-w02-slice-release-v1",
        "agent": AGENT,
        "pod": POD,
        "input_witness": {
            "path": "../../common/base/witness_d6_M1120.json",
            "witness_id": obj["witness_id"],
            "sha256": base_sha,
            "d": 6,
            "M": 1120,
        },
        "scope": "exhaustive single 2D-coordinate-slice release: all 15 coordinate pairs x 49 cells = 735 slices; other 35 cells frozen per pair",
        "slice_count": len(results),
        "all_slices_solved_exactly": bool(all_agree and len(results) == 735),
        "all_bitset_bnb_optimal": all(r["bitset_bnb_status"] == "optimal_exact_complete" for r in results),
        "all_highs_milp_status_zero": all(r["highs_milp_status"] == 0 for r in results),
        "all_solvers_agree": bool(all_agree),
        "total_current_slice_sizes": int(sum(r["current_slice_size"] for r in results)),
        "total_opt": int(sum(r["bitset_bnb_opt"] for r in results)),
        "total_gain_sum": int(total_gain),
        "max_slice_gain": int(max(r["gain"] for r in results)),
        "improved_slice_count": int(sum(1 for r in results if r["improved"])),
        "any_improvement": bool(improvements),
        "pair_summaries": pair_summaries,
        "bitset_selftest_tests": tests,
        "elapsed_sec": round(time.time() - t_start, 3),
        "results": results,
    }
    out_path = HERE / "slice_release_results.json"
    out_path.write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(
        f"SLICE_RELEASE_DONE slices={len(results)} all_agree={all_agree} "
        f"improved={summary['improved_slice_count']} max_gain={summary['max_slice_gain']} "
        f"elapsed={summary['elapsed_sec']}s",
        flush=True,
    )

    if improvements:
        imp_doc = {
            "schema": "lq-p3-w02-slice-release-improvements-v1",
            "agent": AGENT,
            "pod": POD,
            "input_M": 1120,
            "improvements": improvements,
        }
        (HERE / "slice_release_improvements.json").write_text(
            json.dumps(imp_doc, indent=1) + "\n", encoding="utf-8"
        )
        # Save each improved slice as a materialized witness; all have the same M = 1120 + max gain per slice,
        # but possibly different gains. One file per improved slice with unique tag.
        for idx, imp in enumerate(improvements):
            gain = imp["gain"]
            newM = imp["new_M"]
            a, b = imp["pair"]
            va, vb = imp["cell"]
            wid = f"{AGENT}-d6-M{newM}-slicepair{a}{b}-cell{va}{vb}-v1"
            fname = f"{wid}.json"
            wobj = {
                "witness_id": wid,
                "kind": "discrete_z7",
                "representation": "materialized_points",
                "d": 6,
                "claimed_M": newM,
                "points": imp["new_points"],
                "source": {
                    "pod": POD,
                    "agent": AGENT,
                    "method": "exhaustive exact single 2D-slice release from M=1120 witness (bitset B&B + HiGHS MILP)",
                },
                "notes": (
                    f"Single-slice exact release: pair {[a,b]} cell {[va,vb]}; "
                    f"current slice size {imp['current_slice_size']} -> exact optimum {imp['opt']}; "
                    f"gain {gain}; M=1120+{gain}={newM}. Exact verification required separately."
                ),
                "parent_witness_sha256": base_sha,
                "release_slice": {
                    "coordinate_pair": [a, b],
                    "fixed_values": [va, vb],
                    "rest_coordinates": imp["rest_coordinates"],
                    "current_slice_size": imp["current_slice_size"],
                    "optimum": imp["opt"],
                    "gain": gain,
                },
            }
            wpath = HERE / fname
            wpath.write_text(json.dumps(wobj, separators=(",", ":")) + "\n", encoding="utf-8")
            imp["witness_path"] = fname
            imp["witness_sha256"] = sha256_file(wpath)
            imp["witness_id"] = wid
            print(f"SAVED_WITNESS {fname} M={newM} sha256={imp['witness_sha256']}", flush=True)
        # rewrite improvements doc with paths/hashes
        (HERE / "slice_release_improvements.json").write_text(
            json.dumps(imp_doc, indent=1) + "\n", encoding="utf-8"
        )
    else:
        # Negative exact record.
        kill = {
            "schema": "lq-p3-w02-slice-release-kill-v1",
            "agent": AGENT,
            "pod": POD,
            "status": "exhaustive_exact_negative_single_2D_slice_release",
            "input_witness": {
                "path": "../../common/base/witness_d6_M1120.json",
                "sha256": base_sha,
                "M": 1120,
                "d": 6,
            },
            "claim": (
                "All 735 single 2D-coordinate-slice releases around the verified d6 M=1120 witness "
                "were solved exactly by two independent exact MIS solvers (Python bitset branch-and-bound "
                "and HiGHS MILP); in every slice the exact optimum equals the current slice size, so no "
                "single 2D slice can be strictly increased while freezing the other 35 slices. No witness "
                ">1120 was produced by this family."
            ),
            "slice_count": 735,
            "coordinate_pairs": 15,
            "cells_per_pair": 49,
            "all_solvers_agree": True,
            "improved_slices": 0,
            "max_gain": 0,
            "current_M_per_coordinate_pair": 1120,
            "opt_M_per_coordinate_pair": 1120,
            "total_current_slice_sizes_over_all_735_slices": 16800,
            "total_opt_over_all_735_slices": 16800,
            "scope_limitation": (
                "Exact only for the 735 explicitly solved single 2D-slice subproblems around this "
                "M=1120 witness; not a global d=6 upper bound and not a claim about multi-slice, "
                "other-witness, or general LNS moves."
            ),
            "falsifier": (
                "Any slice in slice_release_results.json with bitset_bnb_opt > current_slice_size, or any "
                "solver disagreement, or an explicit compatible independent set in a slice larger than "
                "the recorded optimum."
            ),
        }
        (HERE / "slice_release_kill_record.json").write_text(
            json.dumps(kill, indent=2) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main()
