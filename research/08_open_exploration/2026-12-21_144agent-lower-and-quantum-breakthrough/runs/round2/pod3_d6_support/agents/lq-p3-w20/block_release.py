#!/usr/bin/env python3
"""Exact coordinate/affine block releases from the d=6 M=1120 seed.

For a block R of seed points, keep K=S\\R, form the candidate pool of all
vertices with zero conflict to K (this includes R and every outside vertex
whose blocker set is contained in R), and solve alpha(pool) exactly with the
bitset branch-and-bound solver.  If alpha>|R|, (S\\R) union A is an exact
independent set of size >1120 and is immediately double-verified and saved.
"""
from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import random
import time
from collections import Counter

import numpy as np

import d6lib as L
from pool_mis import candidate_after_removal, pool_alpha


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["coord_fibers", "affine_hyperplanes", "affine_lines"], required=True)
    ap.add_argument("--free-axes", default=None, help="comma-separated free axes for coord_fibers; default all combos of --k")
    ap.add_argument("--k", type=int, default=1, help="number of free axes for coord_fibers")
    ap.add_argument("--max-nodes", type=int, default=2_000_000)
    ap.add_argument("--sample-count", type=int, default=200, help="for affine_hyperplanes/affine_lines")
    ap.add_argument("--rng-seed", type=int, default=20261221)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    pts = L.load_points()
    ids = np.array(L.ids_from_points(pts), dtype=np.int64)
    counts = L.counts_from_centers(ids)
    inS = L.membership(ids)
    coords = L.COORDS[ids].astype(np.int16)
    rng = random.Random(args.rng_seed)
    best_M = 1120
    best_ids = ids.tolist()
    best_method = "base M=1120 (unchanged)"
    records = []
    gains = []
    stats = Counter()
    max_pool = 0
    aborted_pools = []

    def evaluate(label, R, extra=None):
        nonlocal best_M, best_ids, best_method, max_pool
        R = np.asarray(R, dtype=np.int64)
        r = len(R)
        if r == 0:
            stats["empty_R_skipped"] += 1
            return None
        ca, cand = candidate_after_removal(counts, R)
        n = len(cand)
        max_pool = max(max_pool, n)
        extras = n - r
        stats["blocks_evaluated"] += 1
        if extras == 0:
            stats["trivial_no_extra"] += 1
            return {"label": label, "r": r, "pool": n, "extras": 0, "alpha": r, "gain": 0, "exact": True, "result_total": 1120, "nodes": 0}
        res = pool_alpha(cand, max_nodes=args.max_nodes)
        alpha = res["alpha"]
        exact = res["exact"]
        gain = alpha - r
        stats["exact_pool_solves"] += 1
        if not exact:
            stats["nonexact_budget_hits"] += 1
            aborted_pools.append({"label": label, "r": r, "pool": n, "alpha_lower": alpha, "nodes": res["nodes"]})
        rec = {"label": label, "r": r, "pool": n, "extras": extras, "alpha": alpha,
               "gain": gain, "exact": bool(exact), "result_total": 1120 - r + alpha,
               "nodes": res["nodes"]}
        if extra:
            rec.update(extra)
        if exact and gain > 0:
            new_ids = [int(x) for x in ids if int(x) not in set(int(y) for y in R)] + res["chosen_global_ids"]
            assert len(new_ids) == 1120 - r + alpha
            ver = L.verify_ids_double(new_ids)
            assert ver["both_zero_conflict"], ver
            rec["verification"] = ver
            rec["new_ids"] = new_ids
            gains.append(rec)
            print(f"GAIN {label}: r={r} pool={n} alpha={alpha} total={len(new_ids)}", flush=True)
            if len(new_ids) > best_M:
                best_M = len(new_ids)
                best_ids = new_ids
                best_method = f"exact block release ({label}), max_nodes={args.max_nodes}"
                wf = L.HERE / f"lq-p3-w20-d6-M{best_M}-v1.json"
                L.write_json(wf, L.witness_json(best_ids, f"lq-p3-w20-d6-M{best_M}-v1", best_method,
                    "Exact integer independent set in Z7^6 from exact block-release LNS atop base M=1120; verified by centers-bitset closed-neighborhood and direct pairwise methods."))
                print(f"NEW BEST M={best_M} witness={wf.name}", flush=True)
        return rec

    if args.mode == "coord_fibers":
        if args.free_axes:
            combos = [tuple(int(x) for x in args.free_axes.split(","))]
        else:
            combos = list(itertools.combinations(range(L.D), args.k))
        for free in combos:
            others = [j for j in range(L.D) if j not in free]
            key = np.zeros(len(ids), dtype=np.int64)
            for j in others:
                key = key * 7 + coords[:, j]
            # Group seed ids by fiber key.
            order = np.argsort(key)
            sk = key[order]
            si = ids[order]
            uniq, starts = np.unique(sk, return_index=True)
            ends = np.r_[starts[1:], len(sk)]
            for u, a, b in zip(uniq, starts, ends):
                R = si[a:b]
                # Decode fixed coordinates for the label.
                val = int(u)
                fixed = []
                for j in reversed(others):
                    fixed.append(val % 7); val //= 7
                fixed.reverse()
                label = f"free{free},fix{tuple(others)}={tuple(fixed)}"
                rec = evaluate(label, R, {"free_axes": list(free), "fixed_axes": others, "fixed_values": fixed})
                if rec is not None:
                    records.append(rec)
        stats["axis_combos"] = len(combos)
    elif args.mode == "affine_hyperplanes":
        # Primitive directions in F7^6 modulo nonzero scalar: first nonzero =1.
        all_dirs = []
        for vec in itertools.product(range(7), repeat=6):
            if vec == (0,) * 6:
                continue
            first = next(x for x in vec if x != 0)
            if first == 1:
                all_dirs.append(vec)
        assert len(all_dirs) == (7 ** 6 - 1) // 6
        dirs = rng.sample(all_dirs, min(args.sample_count, len(all_dirs)))
        for vec in dirs:
            v = np.array(vec, dtype=np.int32)
            vals = (coords.astype(np.int32) @ v) % 7
            for t in range(7):
                R = ids[vals == t]
                rec = evaluate(f"affine dir{vec}={t}", R, {"direction": list(vec), "value": t})
                if rec is not None:
                    records.append(rec)
        stats["directions_sampled"] = len(dirs)
    else:  # affine_lines through seed points
        for rep in range(args.sample_count):
            v = np.array([rng.randrange(7) for _ in range(6)], dtype=np.int16)
            if not np.any(v):
                v[0] = 1
            # scale so first nonzero is 1 (same line direction)
            first = next(int(x) for x in v if int(x) != 0)
            inv = pow(first, -1, 7)
            v = (v * inv) % 7
            base = ids[rng.randrange(len(ids))]
            # line points base + t*v mod7
            line = []
            for t in range(7):
                p = tuple((int(coords_base) + t * int(vj)) % 7 for coords_base, vj in zip(L.COORDS[base], v))
                line.append(L.encode(p))
            line_set = set(line)
            R = np.array([gid for gid in ids if int(gid) in line_set], dtype=np.int64)
            rec = evaluate(f"affineline rep{rep} base{int(base)} dir{tuple(int(x) for x in v)}", R,
                           {"base": int(base), "direction": [int(x) for x in v]})
            if rec is not None:
                records.append(rec)
    tag = args.tag or args.mode
    hist_gain = Counter(r["gain"] for r in records)
    hist_exact = Counter(r["exact"] for r in records)
    out = {
        "script": "block_release.py", "mode": args.mode, "tag": tag,
        "timestamp_utc": ts, "elapsed_s": time.time() - t0,
        "base_sha256": L.sha256_file(L.BASE_PATH), "max_nodes": args.max_nodes,
        "stats": dict(stats), "max_pool_size_seen": max_pool,
        "blocks_recorded": len(records),
        "hist_result_total": {str(k): v for k, v in sorted(Counter(r["result_total"] for r in records).items())},
        "hist_gain": {str(k): v for k, v in sorted(hist_gain.items())},
        "hist_exact": {str(k): v for k, v in hist_exact.items()},
        "best_M": best_M, "found_gt_1120": best_M > 1120, "best_method": best_method,
        "gains": [{k: v for k, v in g.items() if k != "new_ids"} for g in gains],
        "aborted_pools_first_50": aborted_pools[:50],
        "records": [r for r in records if r["gain"] != 0 or not r["exact"]][:200],
        "current_best_double_verification": L.verify_ids_double(best_ids),
    }
    if best_M > 1120:
        out["witness_file"] = str(L.HERE / f"lq-p3-w20-d6-M{best_M}-v1.json")
    outp = L.HERE / f"block_{tag}.json"
    L.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("records", "gains", "aborted_pools_first_50", "current_best_double_verification")}, indent=2))


if __name__ == "__main__":
    main()
