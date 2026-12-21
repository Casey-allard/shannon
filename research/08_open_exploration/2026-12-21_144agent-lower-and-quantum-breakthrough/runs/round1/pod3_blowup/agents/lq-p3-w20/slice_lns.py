#!/usr/bin/env python3
"""Exact slice-removal LNS from the M=108 seed.

For R = seed points lying in a coordinate slice or affine F7-hyperplane, keep
K=S\\R and solve alpha(Cand(K)) exactly, where Cand(K) is every vertex
nonconflicting with K.  Since R is independent and contained in Cand(K), no
move loses size; alpha>|R| is an improvement.
"""
from __future__ import annotations

import argparse
import datetime as dt
import itertools
import json
import random
import time
from collections import Counter
from pathlib import Path

import z7lib as z
from lns_walk import exact_pool_alpha, candidates_from_kept, FULL


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["axis_slices", "affine_hyperplanes"], default="axis_slices")
    ap.add_argument("--sample-directions", type=int, default=400)
    ap.add_argument("--rng-seed", type=int, default=20261221)
    ap.add_argument("--tag", default=None)
    args = ap.parse_args()
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    closed = z.build_closed_masks()
    seed_pts = z.parse_seed()
    pts = seed_pts[:]
    S = [z.encode(p) for p in pts]
    S_bits = 0
    for gid in S:
        S_bits |= 1 << gid
    cache = {}
    records = []
    gains = []
    best_M = 108

    def test_R(label, R_bits):
        nonlocal best_M, S, S_bits, pts
        r = R_bits.bit_count()
        if r == 0:
            return
        kept = S_bits & ~R_bits
        cand_bits, cand = candidates_from_kept(kept, closed)
        alpha, chosen = exact_pool_alpha(cand, closed, cache)
        total = 108 - r + alpha
        rec = {"label": label, "R_size": r, "pool_size": len(cand), "alpha": alpha, "gain": alpha - r, "resulting_total": total}
        if alpha > r:
            new_bits = kept
            for gid in chosen:
                new_bits |= 1 << gid
            new_ids = sorted(z7lib_mask(new_bits))
            ver = z.verify_ids_double(new_ids, closed)
            assert ver["both_zero_conflict"] and len(new_ids) == total
            rec["verification"] = ver
            rec["new_ids"] = new_ids
            gains.append(rec)
            print(f"GAIN {label}: r={r} pool={len(cand)} alpha={alpha} total={total}", flush=True)
            if total > best_M:
                best_M = total
                S = new_ids
                S_bits = new_bits
                pts = [z.decode(i) for i in S]
                wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{best_M}-v1.json"
                z.write_json(wf, {
                    "witness_id": f"lq-p3-w20-d4-M{best_M}-v1", "kind": "discrete_z7", "d": 4, "claimed_M": best_M,
                    "points": [list(p) for p in pts],
                    "source": {"pod": "pod3_blowup", "agent": "lq-p3-w20", "method": f"exact affine-slice removal LNS ({label})"},
                    "notes": "Exact integer independent set in Z7^4, verified by centers-bitset and direct pairwise methods.",
                })
                print(f"NEW BEST M={best_M}", flush=True)
        records.append(rec)

    # Use the original seed for the full census; stop/adjust if a gain changes S
    # (in that case subsequent records refer to the improved current state).
    if args.mode == "axis_slices":
        for axis in range(z.D):
            for val in range(z.N):
                R_bits = 0
                for gid, p in zip(S, pts):
                    if p[axis] == val:
                        R_bits |= 1 << gid
                test_R(f"axis{axis}={val}", R_bits)
    else:
        # Primitive direction vectors in F7^4 modulo nonzero scalars.
        directions = []
        for vec in itertools.product(range(z.N), repeat=z.D):
            if vec == (0, 0, 0, 0):
                continue
            # canonical representative: first nonzero entry is 1
            first = next(x for x in vec if x != 0)
            if first != 1:
                continue
            directions.append(vec)
        assert len(directions) == (7 ** 4 - 1) // 6  # 400
        rng = random.Random(args.rng_seed)
        if args.sample_directions < len(directions):
            dirs = rng.sample(directions, args.sample_directions)
        else:
            dirs = directions
        for vec in dirs:
            vals = [sum(vec[j] * p[j] for j in range(z.D)) % z.N for p in pts]
            for val in range(z.N):
                R_bits = 0
                for gid, vv in zip(S, vals):
                    if vv == val:
                        R_bits |= 1 << gid
                test_R(f"dir{vec}={val}", R_bits)
    hist_gain = Counter(r["gain"] for r in records)
    hist_total = Counter(r["resulting_total"] for r in records)
    out = {
        "script": "slice_lns.py", "timestamp_utc": ts, "mode": args.mode, "elapsed_s": time.time() - t0,
        "seed_sha256": z.seed_sha256(), "slices_tested": len(records),
        "best_M": best_M, "best_ge_109": best_M >= 109, "best_ge_113": best_M >= 113,
        "hist_gain": {str(k): v for k, v in sorted(hist_gain.items())},
        "hist_resulting_total": {str(k): v for k, v in sorted(hist_total.items())},
        "gains": gains,
        "records_first_or_nonzero": [r for r in records if r["gain"] != 0][:50],
        "max_pool_size": max(r["pool_size"] for r in records),
        "current_state_M_at_end": len(S),
        "current_state_verification": z.verify_ids_double(S, closed),
    }
    tag = args.tag or args.mode
    outp = z.HERE / f"slice_lns_{tag}.json"
    z.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("gains", "records_first_or_nonzero", "current_state_verification")}, indent=2))


def z7lib_mask(bits):
    while bits:
        b = bits & -bits
        yield b.bit_length() - 1
        bits ^= b


if __name__ == "__main__":
    main()
