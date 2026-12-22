#!/usr/bin/env python3
"""Phase 85 w1: fresh random-gauge structural SA / column replacement /
column-SA / ILS / beam-evolution / order search on n15 D563.

Every candidate is an arbitrary 5x15 matrix over F7.  Hitting (all 16806
nonzero codewords hit a coordinate in {3,4}) is checked with exact 16806-bit
column masks on the raw basis (basis-invariant, rejects rank<5 too).  Feasible
matrices are canonicalized to RREF and evaluated exactly by fast15 (MITM signed
kernel D + trie DP).  New float bests are gated by high-precision Decimal
against the exact baseline .68748495605098631939137398114887346069579409853181...

Moves: random-gauge GL(5,7) basis mixing + single/multi entry edits, row
replacements, canonical entry edits, column shears, constructive single-column
replacement (hitting-preserving), random column replacement, sparse row
additions, crossover, coordinate-order swaps/shuffles, multi-edit kicks and
gauge-hillclimb + column-finish hitting repair (new fresh random basins).
"""
from __future__ import annotations
import argparse
import json
import math
import random
import sys
import time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n15_lib85 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def raw_bad_mask(hm, M):
    u = 0
    masks = hm.masks
    n = len(M[0])
    pows = [1, 7, 49, 343, 2401]
    for j in range(n):
        v = 0
        for i in range(len(M)):
            v += M[i][j] * pows[i]
        u |= masks[v]
    return hm.nbits - u.bit_count(), hm.ALL ^ u


def gauge(M, rng):
    A = [list(row) for row in M]
    for _ in range(rng.randint(2, 10)):
        i = rng.randrange(5)
        j = rng.randrange(5)
        if i == j:
            a = rng.choice((2, 3, 4, 5, 6))
            A[i] = [(x * a) % 7 for x in A[i]]
        else:
            a = rng.randrange(1, 7)
            Aj = A[j]
            A[i] = [(A[i][c] + a * Aj[c]) % 7 for c in range(15)]
    return A


def gauge_entry(M, rng, mult=1):
    R = gauge(M, rng)
    for _ in range(mult):
        i = rng.randrange(5)
        j = rng.randrange(15)
        d = rng.randrange(1, 7)
        R[i][j] = (R[i][j] + d) % 7
    return R


def kick_matrix(K, rng, k):
    M = gauge(K, rng)
    for _ in range(k):
        M = gauge_entry(M, rng, mult=1)
    return M


def finish_col(hm, trans, M, bm, rng, tries=24):
    """Try replacing a column with an allowed vector hitting every bad word."""
    allowed = L.allowed_bits(trans, bm)
    if allowed == 0:
        return None
    for j in rng.sample(range(15), 15):
        for _ in range(tries):
            v = L.pick_set_bit(allowed, rng)
            if v is None or v == 0:
                continue
            R = [list(row) for row in M]
            vv = v
            for i in range(5):
                R[i][j] = vv % 7
                vv //= 7
            b, _ = raw_bad_mask(hm, R)
            if b == 0:
                return R
    return None


def repair(hm, trans, M, rng, maxsteps=120, ncand=60):
    """Gauge hillclimb on bad count + exact column-finish; returns raw hitting basis or None."""
    M = [list(row) for row in M]
    cur, bm = raw_bad_mask(hm, M)
    for st in range(maxsteps):
        if cur == 0:
            return M, st
        if cur <= 96:
            R = finish_col(hm, trans, M, bm, rng)
            if R is not None:
                return R, st
        best = cur
        bM = None
        for _ in range(ncand):
            R = gauge_entry(M, rng)
            b, _ = raw_bad_mask(hm, R)
            if b < best:
                best = b
                bM = R
        if bM is not None:
            M = bM
            cur, bm = raw_bad_mask(hm, M)
        else:
            M = gauge_entry(M, rng, mult=rng.randint(1, 3))
            cur, bm = raw_bad_mask(hm, M)
    return (M, maxsteps) if cur == 0 else (None, maxsteps)


def col_construct(hm, trans, K, rng):
    """Replace one column by a hitting-covering column vector from trans masks."""
    cm = L.col_masks(hm, K)
    unc = []
    for j in range(15):
        u = 0
        for k in range(15):
            if k != j:
                u |= cm[k]
        unc.append((hm.ALL ^ u).bit_count())
    order = sorted(range(15), key=lambda j: unc[j])
    # first the 5 easiest columns, then the rest if needed
    for j in order:
        U = 0
        for k in range(15):
            if k != j:
                U |= cm[k]
        U = hm.ALL ^ U
        allowed = L.allowed_bits(trans, U)
        curcol = 0
        for i in range(5):
            curcol += int(K[i][j]) * (7 ** i)
        alts = allowed & ~(1 << curcol)
        if alts:
            # pick uniformly among allowed alternative column vectors
            v = L.pick_set_bit(alts, rng)
            if v is None:
                continue
            R = [list(row) for row in K]
            vv = v
            for i in range(5):
                R[i][j] = vv % 7
                vv //= 7
            return R
    return None


def propose(K, pivots, archive, rng, kind):
    if kind in ("gauge_entry", "gauge_multi"):
        M = gauge(K, rng)
        k = 1 if kind == "gauge_entry" else rng.choice((2, 3, 4))
        if kind == "gauge_multi":
            for _ in range(k):
                i = rng.randrange(5)
                j = rng.randrange(15)
                d = rng.randrange(1, 7)
                M[i][j] = (M[i][j] + d) % 7
        else:
            i = rng.randrange(5)
            j = rng.randrange(15)
            d = rng.randrange(1, 7)
            M[i][j] = (M[i][j] + d) % 7
        return M
    if kind in ("canon_entry", "canon_multi"):
        R = [list(row) for row in K]
        free = [c for c in range(15) if c not in pivots]
        k = 1 if kind == "canon_entry" else rng.choice((2, 3, 4))
        for _ in range(k):
            i = rng.randrange(5)
            j = rng.choice(free)
            d = rng.randrange(1, 7)
            R[i][j] = (R[i][j] + d) % 7
        return R
    if kind == "col_shear":
        R = [list(row) for row in K]
        j, k = rng.sample(range(15), 2)
        a = rng.randrange(1, 7)
        for i in range(5):
            R[i][j] = (R[i][j] + a * R[i][k]) % 7
        return R
    if kind == "col_random":
        R = [list(row) for row in K]
        j = rng.randrange(15)
        v = rng.randrange(1, 16807)
        for i in range(5):
            R[i][j] = v % 7
            v //= 7
        return R
    if kind == "row_sparse":
        R = [list(row) for row in K]
        i = rng.randrange(5)
        k = rng.randint(1, 4)
        cols = rng.sample(range(15), k)
        for j in cols:
            R[i][j] = (R[i][j] + rng.randrange(1, 7)) % 7
        return R
    if kind == "row_replace":
        M = gauge(K, rng)
        i = rng.randrange(5)
        if rng.random() < 0.5:
            w = rng.randint(1, 5)
            row = [0] * 15
            for j in rng.sample(range(15), w):
                row[j] = rng.randrange(1, 7)
        else:
            row = [rng.randrange(7) for _ in range(15)]
        M[i] = row
        return M
    if kind == "crossover":
        if len(archive) < 2:
            return None
        P1 = rng.choice(archive)
        P2 = rng.choice(archive)
        if P1 is P2:
            P2 = rng.choice(archive)
        A = gauge(P1["K"], rng)
        B = gauge(P2["K"], rng)
        # take a random subset of 1 or 2 rows from B, rest from A
        k = rng.choice((1, 2))
        for i in rng.sample(range(5), k):
            A[i] = B[i][:]
        return A
    if kind == "order_swap":
        R = [list(row) for row in K]
        a, b = rng.sample(range(15), 2)
        for i in range(5):
            R[i][a], R[i][b] = R[i][b], R[i][a]
        return R
    if kind == "order_shuffle":
        R = [list(row) for row in K]
        p = list(range(15))
        rng.shuffle(p)
        return [[row[c] for c in p] for row in R]
    if kind == "kick":
        return kick_matrix(K, rng, rng.randint(2, 7))
    return None


WEIGHTS = {
    "gauge_sa": {
        "gauge_entry": 36, "gauge_multi": 8, "canon_entry": 8,
        "canon_multi": 4, "col_shear": 12, "col_construct": 12,
        "row_sparse": 5, "row_replace": 2, "crossover": 3,
        "order_swap": 6, "order_shuffle": 2, "kick": 1, "repair": 2,
    },
    "wide_ils": {
        "gauge_entry": 24, "gauge_multi": 8, "canon_entry": 5,
        "canon_multi": 4, "col_shear": 8, "col_construct": 14,
        "col_random": 4, "row_sparse": 5, "row_replace": 4,
        "crossover": 7, "order_swap": 5, "order_shuffle": 2,
        "kick": 4, "repair": 5,
    },
    "beam_evo": {
        "gauge_entry": 26, "gauge_multi": 9, "canon_entry": 6,
        "canon_multi": 5, "col_shear": 8, "col_construct": 16,
        "col_random": 3, "row_sparse": 5, "row_replace": 4,
        "crossover": 9, "order_swap": 6, "order_shuffle": 3,
        "kick": 3, "repair": 4,
    },
}


def weighted_choice(rng, weights):
    tot = sum(weights.values())
    x = rng.random() * tot
    acc = 0.0
    for k, w in weights.items():
        acc += w
        if x <= acc:
            return k
    return list(weights)[-1]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, Decimal):
        return L.dec_to_str(o)
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", default="gauge_sa",
                    choices=["gauge_sa", "wide_ils", "beam_evo"])
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--polish-final", type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.seconds
    rng = random.Random(args.seed)
    ev = L.Eval85()
    hm = ev.hm
    trans = L.transpose_masks(hm)
    base = ev.eval_K(L.K15)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    best = dict(base)
    best_dec = base_dec
    best_decimal_str = L.BASELINE_RPHI_DECIMAL_STR
    archive = {base["K"]: base}
    history = []
    move_stats = {k: {"attempts": 0, "feasible": 0, "accepted": 0,
                      "best": None} for k in WEIGHTS[args.mode]}
    repair_stats = {"attempts": 0, "success": 0, "steps": 0,
                    "eval_best": None}
    chain_log = []
    total_accepted = 0
    state_path = OUT / f"03_{args.tag}_state.json"
    final_path = OUT / f"03_{args.tag}.json"
    weights = WEIGHTS[args.mode]
    chain = 0
    last_save = time.time()

    def top_archive(k=80):
        return sorted(archive.values(), key=lambda r: r["R_phi"])[:k]

    def save_state(complete=False):
        nonlocal last_save
        arch = top_archive(80)
        state = {
            "phase": 85, "worker": "c7-pod-e/p85-w1", "tag": args.tag,
            "mode": args.mode, "seed": args.seed,
            "seconds_budget": args.seconds,
            "seconds_elapsed": round(time.time() - t0, 2),
            "complete": complete,
            "counts": dict(ev.counts),
            "eval_seconds": ev.eval_seconds,
            "move_stats": clean(move_stats),
            "repair_stats": clean(repair_stats),
            "accepted_total": total_accepted,
            "chain": chain,
            "best": L.sanitize(best),
            "best_decimal_R_phi": best_decimal_str,
            "baseline": L.sanitize(base),
            "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
            "strict_decimal_improvement": bool(best_dec < base_dec),
            "history": clean(history),
            "chain_log": clean(chain_log[-200:]),
            "archive_top": [L.sanitize(r) for r in arch],
            "distinct_cached_keys": len(ev.cache),
            "distinct_hitting_keys": sum(1 for v in ev.cache.values() if v is not None),
        }
        tmp = (final_path if complete else state_path).with_suffix(".tmp")
        tmp.write_text(json.dumps(clean(state), indent=1))
        tmp.replace(final_path if complete else state_path)
        last_save = time.time()

    save_state(False)
    print("START", args.tag, args.mode, "seed", args.seed,
          "base", base["R_phi"], "D", base["D"], flush=True)
    while time.time() < deadline:
        chain += 1
        # start record: baseline / archive sample
        rr = rng.random()
        if chain == 1 or rr < 0.30:
            start = base
        else:
            ar = top_archive(min(len(archive), 40))
            # bias to top entries
            idx = int((rng.random() ** 2) * len(ar))
            start = ar[min(idx, len(ar) - 1)]
        cur = start
        curval = cur["R_phi"]
        if args.mode == "gauge_sa":
            T0 = rng.choice((0.0003, 0.0008, 0.0015, 0.003, 0.006, 0.012))
            Lsteps = rng.choice((180, 260, 360, 480))
        elif args.mode == "wide_ils":
            T0 = rng.choice((0.001, 0.003, 0.006, 0.012, 0.025, 0.05))
            Lsteps = rng.choice((140, 200, 280, 400))
        else:
            T0 = rng.choice((0.0008, 0.002, 0.005, 0.01, 0.02))
            Lsteps = rng.choice((160, 240, 320, 420))
        # occasional kicking chain start
        if chain > 2 and rng.random() < 0.15:
            M = kick_matrix(start["K"], rng, rng.randint(2, 6))
            R, rs = repair(hm, trans, M, rng)
            repair_stats["steps"] += rs
            if R is not None:
                rec, _ = ev.eval_K(R)
                if rec is not None:
                    cur = rec
                    curval = rec["R_phi"]
                    archive.setdefault(rec["K"], rec)
        chain_best = curval
        steps_done = 0
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            steps_done = st + 1
            kind = weighted_choice(rng, weights)
            move_stats[kind]["attempts"] += 1
            rec = None
            if kind == "repair":
                repair_stats["attempts"] += 1
                M = kick_matrix(cur["K"], rng, rng.randint(2, 7))
                R, rs = repair(hm, trans, M, rng)
                repair_stats["steps"] += rs
                if R is not None:
                    rec, info = ev.eval_K(R)
                    if rec is not None:
                        repair_stats["success"] += 1
            else:
                if kind == "col_construct":
                    C = col_construct(hm, trans, cur["K"], rng)
                else:
                    C = propose(cur["K"], cur["pivots"], top_archive(40), rng, kind)
                if C is None:
                    continue
                rec, info = ev.eval_K(C)
            if rec is None:
                continue
            move_stats[kind]["feasible"] += 1
            b = move_stats[kind]["best"]
            if b is None or rec["R_phi"] < b:
                move_stats[kind]["best"] = rec["R_phi"]
            if kind == "repair":
                eb = repair_stats["eval_best"]
                if eb is None or rec["R_phi"] < eb:
                    repair_stats["eval_best"] = rec["R_phi"]
            if rec["K"] not in archive:
                archive[rec["K"]] = rec
                if len(archive) > 4000:
                    # prune to top 600 by R_phi
                    keep = top_archive(600)
                    archive = {r["K"]: r for r in keep}
            # Decimal-gated best update
            if rec["R_phi"] < best["R_phi"] - 1e-12:
                ds = L.decimal_stats(rec["K"])
                if ds["R_phi"] < best_dec:
                    best_dec = ds["R_phi"]
                    best = dict(rec)
                    best["decimal_R_phi"] = L.dec_to_str(ds["R_phi"])
                    best["decimal_R2"] = L.dec_to_str(ds["R2"])
                    best["decimal_R_J"] = L.dec_to_str(ds["R_J"])
                    best["decimal_R_full"] = L.dec_to_str(ds["R_full"])
                    best_decimal_str = best["decimal_R_phi"]
                    history.append({
                        "chain": chain, "step": st, "kind": kind,
                        "seconds": round(time.time() - t0, 2),
                        "R_phi": best["R_phi"], "D": best["D"],
                        "decimal_R_phi": best_decimal_str,
                        "K": L.sanitize(best)["K"],
                    })
                    print("*** STRICT NEW BEST", args.tag, "chain", chain,
                          "step", st, "kind", kind, "R_phi", best["R_phi"],
                          "D", best["D"], "sec", round(time.time() - t0, 1),
                          flush=True)
                    save_state(False)
            # SA acceptance
            diff = rec["R_phi"] - curval
            temp = T0 * (1.0 - st / max(1, Lsteps)) + 1e-5
            if diff <= 0.0 or rng.random() < math.exp(-diff / max(temp, 1e-12)):
                cur = rec
                curval = rec["R_phi"]
                move_stats[kind]["accepted"] += 1
                total_accepted += 1
                if curval < chain_best:
                    chain_best = curval
            if time.time() - last_save > 5.0:
                save_state(False)
        chain_log.append({
            "chain": chain, "start": start["R_phi"], "T0": T0,
            "L": steps_done, "chain_best": chain_best,
            "global_best": best["R_phi"], "seconds": round(time.time() - t0, 2),
            "counts": dict(ev.counts), "accepted_total": total_accepted,
        })
        print("CHAIN", args.tag, chain, "start", round(start["R_phi"], 6),
              "T0", T0, "L", steps_done, "chain_best", round(chain_best, 9),
              "best", round(best["R_phi"], 9), "D", best["D"],
              "props", ev.counts["proposals"], "evals", ev.counts["evals"],
              "sec", round(time.time() - t0, 1), flush=True)
        save_state(False)
    save_state(True)
    print("DONE", args.tag, "best", best["R_phi"], "D", best["D"],
          "strict_decimal_improvement", bool(best_dec < base_dec),
          "counts", ev.counts, "seconds", round(time.time() - t0, 2),
          flush=True)


if __name__ == "__main__":
    main()
