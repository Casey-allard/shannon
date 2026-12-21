#!/usr/bin/env python3
"""Iterated exact large-neighborhood search (plateau walk) from the M=108 seed.

At each step with current independent set S:
  * pick one or two outside vertices v (preferring small current blocker sets);
  * let R = union of their blocker sets in S, K = S minus R;
  * compute Cand = all vertices not conflicting with K (includes R);
  * solve alpha(Cand) EXACTLY by bitset branch-and-bound;
  * replace S by K union A where A is the exact maximum independent set in Cand.

Since R itself is independent and lies in Cand, alpha(Cand) >= |R|: the walk
never decreases size. alpha>|R| is a strict improvement. Equal-size moves
allow passage across the plateau of optimal/near-optimal packings.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import random
import time
from collections import Counter
from pathlib import Path

import z7lib as z
from mis_bitset import max_clique, mask_to_vertices

FULL = (1 << z.NV) - 1


def exact_pool_alpha(cand: list[int], closed: list[int], cache: dict[int, tuple[int, list[int]]]):
    """Exact maximum independent set of induced conflict graph on cand."""
    key = 0
    for gid in cand:
        key |= 1 << gid
    hit = cache.get(key)
    if hit is not None:
        return hit
    n = len(cand)
    if n == 0:
        ans = (0, [])
        cache[key] = ans
        return ans
    pos = {gid: i for i, gid in enumerate(cand)}
    comp = [0] * n
    for i, gid in enumerate(cand):
        gm = key & ~closed[gid]
        row = 0
        while gm:
            b = gm & -gm
            j = pos.get(b.bit_length() - 1)
            if j is not None:
                row |= 1 << j
            gm ^= b
        comp[i] = row
    omega, mask = max_clique(comp, n)
    chosen = sorted(cand[i] for i in mask_to_vertices(mask))
    # Independent exact verification of the chosen set within the pool.
    assert len(chosen) == omega and len(set(chosen)) == omega
    for ii in range(omega):
        for jj in range(ii + 1, omega):
            assert not ((closed[chosen[ii]] >> chosen[jj]) & 1)
    ans = (omega, chosen)
    cache[key] = ans
    return ans


def candidates_from_kept(kept_bits: int, closed: list[int]) -> tuple[int, list[int]]:
    blocked = 0
    m = kept_bits
    while m:
        b = m & -m
        blocked |= closed[b.bit_length() - 1]
        m ^= b
    cand_bits = FULL & ~blocked
    # kept vertices are in blocked, so cand has no kept vertex.
    assert cand_bits & kept_bits == 0
    cand = []
    x = cand_bits
    while x:
        b = x & -x
        cand.append(b.bit_length() - 1)
        x ^= b
    return cand_bits, cand


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rng-seed", type=int, default=2026122101)
    ap.add_argument("--steps", type=int, default=250)
    ap.add_argument("--tag", default=None)
    ap.add_argument("--p-two", type=float, default=0.65, help="probability of a two-vertex blocker union")
    ap.add_argument("--p-three", type=float, default=0.10, help="probability of a three-vertex blocker union")
    args = ap.parse_args()
    t0 = time.time()
    ts = dt.datetime.now(dt.timezone.utc).isoformat()
    rng = random.Random(args.rng_seed)
    closed = z.build_closed_masks()
    seed_pts = z.parse_seed()
    S = [z.encode(p) for p in seed_pts]
    S_set = set(S)
    S_bits = 0
    for gid in S:
        S_bits |= 1 << gid
    assert len(S) == 108 and z.verify_ids_double(S, closed)["both_zero_conflict"]
    best_ids = S[:]
    best_M = len(S)
    cache: dict[int, tuple[int, list[int]]] = {}
    events = []
    hist_gain = Counter()
    hist_pool = Counter()
    hist_R = Counter()
    accepted_ties = 0
    same_state = 0
    seen_states = {S_bits}

    def outside_info():
        outs = [v for v in range(z.NV) if not ((S_bits >> v) & 1)]
        # blocker masks and sizes; closed[v] includes v but v not in S
        bms = [(v, closed[v] & S_bits) for v in outs]
        sizes = Counter(bm.bit_count() for _, bm in bms)
        return bms, sizes

    for step in range(args.steps):
        bms, sizes = outside_info()
        # Weighted pick favouring small current blocker sets; avoid blocker size 0
        # (none should exist for a maximal set, but handle defensively).
        weights = []
        for v, bm in bms:
            c = bm.bit_count()
            if c == 0:
                # Immediate pure addition: handle through R=empty below.
                weights.append(1e12)
            else:
                weights.append(1.0 / (c * c))
        u = rng.random() * sum(weights)
        acc = 0.0
        idx = 0
        for i, w in enumerate(weights):
            acc += w
            if acc >= u:
                idx = i
                break
        v0, bm0 = bms[idx]
        R_bits = bm0
        chosen_out = [v0]
        p = rng.random()
        if p < args.p_three:
            t = 3
        elif p < args.p_three + args.p_two:
            t = 2
        else:
            t = 1
        for _ in range(t - 1):
            # pick another outside vertex with probability proportional to 1/c
            wts = [1.0 / max(1, bm.bit_count()) for _, bm in bms]
            u2 = rng.random() * sum(wts)
            a2 = 0.0
            j2 = 0
            for j, w in enumerate(wts):
                a2 += w
                if a2 >= u2:
                    j2 = j
                    break
            chosen_out.append(bms[j2][0])
            R_bits |= bms[j2][1]
        r = R_bits.bit_count()
        kept_bits = S_bits & ~R_bits
        cand_bits, cand = candidates_from_kept(kept_bits, closed)
        # R and outside chosen vertices must be candidates.
        for gid in S:
            if (R_bits >> gid) & 1:
                assert (cand_bits >> gid) & 1
        for gid in chosen_out:
            assert (cand_bits >> gid) & 1
        alpha, chosen = exact_pool_alpha(cand, closed, cache)
        gain = alpha - r
        hist_gain[gain] += 1
        hist_pool[len(cand)] += 1
        hist_R[r] += 1
        assert gain >= 0, (alpha, r, cand)
        new_bits = kept_bits
        for gid in chosen:
            new_bits |= 1 << gid
        assert new_bits.bit_count() == len(S) - r + alpha
        new_ids = sorted(mask_to_vertices(new_bits))
        # Accept all non-decreasing moves. If alpha==r and the set didn't change,
        # count as a stalled proposal and continue.
        accepted = True
        if new_bits == S_bits:
            same_state += 1
        if alpha > r:
            events.append({
                "step": step,
                "M": len(new_ids),
                "gain": gain,
                "R_size": r,
                "pool_size": len(cand),
                "outside_proposers": chosen_out,
                "elapsed_s": time.time() - t0,
            })
            print(f"GAIN step {step}: M={len(new_ids)} (+{gain}), R={r}, pool={len(cand)}, t={time.time()-t0:.1f}s", flush=True)
        elif new_bits != S_bits:
            accepted_ties += 1
        if accepted:
            S = new_ids
            S_set = set(S)
            S_bits = new_bits
            seen_states.add(S_bits)
        if len(S) > best_M:
            best_M = len(S)
            best_ids = S[:]
            ver = z.verify_ids_double(best_ids, closed)
            assert ver["both_zero_conflict"], ver
            wf = z.HERE / f"lq-p3-w20-discrete_z7-d4-M{best_M}-v1.json"
            z.write_json(wf, {
                "witness_id": f"lq-p3-w20-d4-M{best_M}-v1",
                "kind": "discrete_z7", "d": 4, "claimed_M": best_M,
                "points": [list(z.decode(i)) for i in best_ids],
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w20", "method": f"iterated exact LNS plateau walk rng_seed={args.rng_seed} step={step}"},
                "notes": "Exact integer independent set in Z7^4; zero-conflict verified by centers-bitset closed-neighborhood and direct pairwise methods.",
            })
            print(f"NEW BEST M={best_M}, witness written {wf.name}", flush=True)
            if best_M >= 113:
                print("REACHED >=113; continuing is unnecessary for baseline beat, stopping this trajectory.", flush=True)
                break

    final_ver = z.verify_ids_double(best_ids, closed)
    assert final_ver["both_zero_conflict"]
    tag = args.tag or f"seed{args.rng_seed}"
    out = {
        "script": "lns_walk.py",
        "timestamp_utc": ts,
        "tag": tag,
        "rng_seed": args.rng_seed,
        "steps_requested": args.steps,
        "steps_completed": step + 1,
        "elapsed_s": time.time() - t0,
        "seed_sha256": z.seed_sha256(),
        "best_M": best_M,
        "best_ge_109": best_M >= 109,
        "best_ge_113": best_M >= 113,
        "gain_events": events,
        "hist_gain": {str(k): v for k, v in sorted(hist_gain.items())},
        "hist_pool_size_capped_at_200": {str(min(k, 200)): v for k, v in sorted(Counter({min(int(k), 200): v for k, v in hist_pool.items()}).items())},
        "hist_R_size": {str(k): v for k, v in sorted(hist_R.items())},
        "accepted_ties_to_new_state": accepted_ties,
        "same_state_proposals": same_state,
        "distinct_states_visited": len(seen_states),
        "exact_pool_cache_entries": len(cache),
        "best_final_verification": final_ver,
    }
    outp = z.HERE / f"lns_walk_{tag}.json"
    z.write_json(outp, out)
    print(json.dumps({k: v for k, v in out.items() if k not in ("hist_pool_size_capped_at_200", "best_final_verification")}, indent=2))
    print("verification:", final_ver["M"], final_ver["both_zero_conflict"])


if __name__ == "__main__":
    main()
