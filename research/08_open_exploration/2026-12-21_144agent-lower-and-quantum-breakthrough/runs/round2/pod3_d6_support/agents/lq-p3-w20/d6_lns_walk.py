#!/usr/bin/env python3
"""Fixed-RNG iterated exact large-neighborhood search for d=6 from M=1120.

State S is independent. At each proposal we sample 1-3 outside vertices,
remove their blocker union R subset S, form the unblocked candidate pool, and
substitute an exact maximum independent set A of that pool. Since R itself is
in the pool, alpha(pool)>=|R| and accepted moves never decrease size. Equal-size
moves traverse the plateau; alpha>|R| is an exact improvement.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import random
import time
from collections import Counter

import numpy as np

import d6lib as L
from pool_mis import pool_alpha


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rng-seed", type=int, default=2026122101)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--p-two", type=float, default=0.65)
    ap.add_argument("--p-three", type=float, default=0.10)
    ap.add_argument("--max-nodes", type=int, default=300000)
    ap.add_argument("--tag", default="lns")
    args = ap.parse_args()
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    rng = random.Random(args.rng_seed)
    pts = L.load_points()
    ids = np.array(L.ids_from_points(pts), dtype=np.int64)
    counts = L.counts_from_centers(ids)
    inS = L.membership(ids)
    assert np.all(counts[inS] == 1)
    best_M = len(ids)
    best_ids = ids.tolist()
    state_sig = hashlib.sha256(inS.tobytes()).digest()
    seen_states = {state_sig}
    hist_gain = Counter()
    hist_R = Counter()
    hist_pool = Counter()
    aborted = []
    gain_events = []
    accepted_ties = 0
    same_state = 0
    steps_done = 0

    for step in range(args.steps):
        steps_done = step + 1
        outside = np.flatnonzero(~inS)
        cv = counts[outside]
        assert cv.min() >= 1, int(cv.min())
        uniq, mult = np.unique(cv, return_counts=True)
        # First vertex: probability of count bucket proportional to n_c / c^2.
        weights = [float(mult[i]) / (int(uniq[i]) ** 2) for i in range(len(uniq))]
        x = rng.random() * sum(weights)
        acc = 0.0
        bi = 0
        for i, w in enumerate(weights):
            acc += w
            if acc >= x:
                bi = i
                break
        csel = int(uniq[bi])
        members = outside[cv == csel]
        v0 = int(members[rng.randrange(len(members))])
        proposers = [v0]
        p = rng.random()
        if p < args.p_three:
            t = 3
        elif p < args.p_three + args.p_two:
            t = 2
        else:
            t = 1
        # Additional vertices weighted by 1/c.
        w2 = [float(mult[i]) / int(uniq[i]) for i in range(len(uniq))]
        for _ in range(t - 1):
            x2 = rng.random() * sum(w2)
            acc2 = 0.0
            bi2 = 0
            for i, w in enumerate(w2):
                acc2 += w
                if acc2 >= x2:
                    bi2 = i
                    break
            mem = outside[cv == int(uniq[bi2])]
            proposers.append(int(mem[rng.randrange(len(mem))]))
        R_set = set()
        for v in proposers:
            nb = L.neigh_idx(v)
            blk = nb[inS[nb]]
            assert len(blk) == int(counts[v]), (len(blk), int(counts[v]))
            R_set.update(int(z) for z in blk)
        R = np.array(sorted(R_set), dtype=np.int64)
        r = len(R)
        assert r >= 1
        # Build candidate pool = count zero after removing R from centers.
        ca = counts.copy()
        for rid in R:
            ca[L.neigh_idx(int(rid))] -= 1
        cand = np.flatnonzero(ca == 0)
        # All removed R centers must be candidates; kept S centers must have count1.
        assert np.all(ca[R] == 0)
        kept_mask = inS.copy(); kept_mask[R] = False
        assert np.all(ca[kept_mask] == 1)
        n = len(cand)
        res = pool_alpha(cand, max_nodes=args.max_nodes)
        alpha, chosen, exact = res["alpha"], res["chosen_global_ids"], res["exact"]
        if not exact:
            aborted.append({"step": step, "R": r, "pool": n, "alpha_lower": alpha, "nodes": res["nodes"]})
        if not exact and alpha <= r:
            # Cannot certify a nondecreasing replacement; skip this proposal.
            continue
        gain = alpha - r
        hist_gain[gain] += 1
        hist_R[r] += 1
        hist_pool[min(n, 500)] += 1
        kept_ids = [int(x) for x in ids[kept_mask]] if False else []
        # Use current membership array, not the initial ids array.
        kept_ids = [int(x) for x in np.flatnonzero(kept_mask)]
        new_ids = sorted(kept_ids + [int(x) for x in chosen])
        new_size = len(new_ids)
        assert new_size == int(kept_mask.sum()) + alpha
        new_inS = np.zeros(L.NV, dtype=bool)
        new_inS[np.asarray(new_ids, dtype=np.int64)] = True
        new_sig = hashlib.sha256(new_inS.tobytes()).digest()
        changed = new_sig != state_sig
        if gain > 0:
            event = {"step": step, "M": new_size, "gain": gain, "R_size": r,
                     "pool_size": n, "exact": bool(exact), "proposers": proposers,
                     "elapsed_s": time.time() - t0}
            gain_events.append(event)
            print(f"GAIN step {step}: M={new_size} (+{gain}) R={r} pool={n} exact={exact} t={time.time()-t0:.1f}s", flush=True)
        elif changed:
            accepted_ties += 1
        else:
            same_state += 1
        # Apply the move (always nondecreasing; even same state is harmless).
        if changed:
            removed = np.flatnonzero(inS & ~new_inS)
            added = np.flatnonzero(new_inS & ~inS)
            for rid in removed:
                counts[L.neigh_idx(int(rid))] -= 1
            for aid in added:
                counts[L.neigh_idx(int(aid))] += 1
            inS = new_inS
            state_sig = new_sig
            seen_states.add(state_sig)
        if new_size > best_M:
            # Full independent double verification (bitmask and direct pairwise).
            ver = L.verify_ids_double(new_ids)
            assert ver["both_zero_conflict"], ver
            best_M = new_size
            best_ids = new_ids
            wf = L.HERE / f"lq-p3-w20-d6-M{best_M}-{args.tag}-v1.json"
            L.write_json(wf, L.witness_json(best_ids, f"lq-p3-w20-d6-M{best_M}-{args.tag}-v1",
                f"iterated exact LNS plateau walk, rng_seed={args.rng_seed}, step={step}, max_nodes={args.max_nodes}",
                "Exact integer independent set in Z7^6; verified by centers-bitset closed-neighborhood and direct pairwise cyclic methods."))
            print(f"NEW BEST M={best_M} witness={wf.name}", flush=True)
        if step % 50 == 0:
            print(f"progress step={step} size={int(inS.sum())} best={best_M} ties={accepted_ties} states={len(seen_states)} aborted={len(aborted)} t={time.time()-t0:.1f}s", flush=True)

    final_ver = L.verify_ids_double(best_ids)
    out = {
        "script": "d6_lns_walk.py", "tag": args.tag, "timestamp_utc": ts,
        "rng_seed": args.rng_seed, "steps_requested": args.steps, "steps_completed": steps_done,
        "p_two": args.p_two, "p_three": args.p_three, "max_nodes": args.max_nodes,
        "elapsed_s": time.time() - t0, "base_sha256": L.sha256_file(L.BASE_PATH),
        "best_M": best_M, "found_gt_1120": best_M > 1120,
        "best_ge_1198": best_M >= 1198,
        "gain_events": gain_events,
        "accepted_equal_size_new_states": accepted_ties,
        "same_state_proposals": same_state,
        "distinct_states_visited": len(seen_states),
        "hist_gain": {str(k): v for k, v in sorted(hist_gain.items())},
        "hist_R_size": {str(k): v for k, v in sorted(hist_R.items())},
        "hist_pool_size_capped500": {str(k): v for k, v in sorted(hist_pool.items())},
        "aborted_nonexact_count": len(aborted),
        "aborted_nonexact_first_20": aborted[:20],
        "best_final_verification": final_ver,
    }
    if best_M > 1120:
        out["witness_file"] = str(L.HERE / f"lq-p3-w20-d6-M{best_M}-{args.tag}-v1.json")
    outp = L.HERE / f"d6_lns_{args.tag}.json"
    L.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("best_final_verification", "aborted_nonexact_first_20")}, indent=2))


if __name__ == "__main__":
    main()
