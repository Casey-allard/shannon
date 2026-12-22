#!/usr/bin/env python3
"""Phase 90 w1: deep FRESH random-gauge structural SA / column-SA / ILS /
beam-evolution / order search around the CURRENT n9 record K_ORDER (rank3,
pivots[0,2,4], D=47, hitting bad 0/342; D may change freely).

Every candidate is an arbitrary 3x9 matrix over F7.  Hitting is checked with
exact 342-bit column masks on the raw basis (basis-invariant, rejects rank<3).
Feasible matrices are canonicalized to RREF and evaluated exactly by fast9
(direct 3^6 signed-kernel D + trie DP).  New float bests are gated by
high-precision Decimal against the converged exact baseline
.418965287216710978404973951786552010057955954587119094621847036944813...
"""
from __future__ import annotations
import argparse
import json
import math
import random
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib90 as L
import order_util90 as OU

getcontext().prec = 300

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
N = 9
R = 3
P = 7
VDIG = [((v % 7), ((v // 7) % 7), ((v // 49) % 7)) for v in range(343)]


def raw_bad_mask(hm, M):
    u = 0
    masks = hm.masks
    for j in range(N):
        v = M[0][j] + 7 * M[1][j] + 49 * M[2][j]
        u |= masks[v]
    return hm.nbits - u.bit_count(), hm.ALL ^ u


def cols_codes(M):
    return [M[0][j] + 7 * M[1][j] + 49 * M[2][j] for j in range(N)]


def gauge(M, rng):
    A = [list(row) for row in M]
    for _ in range(rng.randint(2, 6)):
        i = rng.randrange(R)
        j = rng.randrange(R)
        if i == j:
            a = rng.choice((2, 3, 4, 5, 6))
            ai = A[i]
            for c in range(N):
                ai[c] = (ai[c] * a) % 7
        else:
            a = rng.randrange(1, 7)
            ai = A[i]
            aj = A[j]
            for c in range(N):
                ai[c] = (ai[c] + a * aj[c]) % 7
    return A


def gauge_entry(M, rng, mult=1):
    Rm = gauge(M, rng)
    for _ in range(mult):
        i = rng.randrange(R)
        j = rng.randrange(N)
        Rm[i][j] = (Rm[i][j] + rng.randrange(1, 7)) % 7
    return Rm


def kick_matrix(K, rng, k):
    M = gauge(K, rng)
    for _ in range(k):
        i = rng.randrange(R)
        j = rng.randrange(N)
        M[i][j] = (M[i][j] + rng.randrange(1, 7)) % 7
    return M


def set_col(M, j, v):
    digs = VDIG[v]
    Rm = [list(row) for row in M]
    Rm[0][j] = digs[0]
    Rm[1][j] = digs[1]
    Rm[2][j] = digs[2]
    return Rm


def finish_col(trans, M, bm, rng, tries=12):
    """Replace one column by a vector hitting every currently bad word."""
    allowed = L.allowed_bits(trans, bm)
    if allowed == 0:
        return None
    for _ in range(tries):
        v = L.pick_set_bit(allowed, rng)
        if v is None:
            return None
        j = rng.randrange(N)
        Rm = set_col(M, j, v)
        key, piv = L.rref_key(Rm)
        if key is not None:
            return Rm
    return None


def repair(hm, trans, M, rng, maxsteps=80, ncand=24):
    """Gauge hillclimb on bad count + exact column-finish; raw hitting basis."""
    M = [list(row) for row in M]
    cur, bm = raw_bad_mask(hm, M)
    for st in range(maxsteps):
        if cur == 0:
            return M, st
        Rm = finish_col(trans, M, bm, rng)
        if Rm is not None:
            return Rm, st
        best = cur
        bM = None
        for _ in range(ncand):
            cand = gauge_entry(M, rng)
            b, _ = raw_bad_mask(hm, cand)
            if b < best:
                best = b
                bM = cand
        if bM is not None:
            M = bM
            cur, bm = raw_bad_mask(hm, M)
        else:
            M = gauge_entry(M, rng, mult=rng.randint(1, 3))
            cur, bm = raw_bad_mask(hm, M)
    return (M, maxsteps) if cur == 0 else (None, maxsteps)


def col_construct(hm, trans, K, rng):
    """Replace one column by a covering column vector from trans masks."""
    cm = [hm.masks[c] for c in cols_codes(K)]
    if rng.random() < 0.6:
        uncs = []
        for j in range(N):
            u = 0
            for k in range(N):
                if k != j:
                    u |= cm[k]
            uncs.append((hm.ALL ^ u).bit_count())
        order = sorted(range(N), key=lambda j: uncs[j] + rng.random() * 3.0)
        cands = order[:6]
    else:
        cands = rng.sample(range(N), N)
    curcodes = cols_codes(K)
    for j in cands:
        u = 0
        for k in range(N):
            if k != j:
                u |= cm[k]
        U = hm.ALL ^ u
        allowed = L.allowed_bits(trans, U)
        alts = allowed & ~(1 << curcodes[j])
        if alts:
            v = L.pick_set_bit(alts, rng)
            if v is not None:
                return set_col(K, j, v)
    return None


def col_pair_construct(hm, trans, K, rng):
    """Replace two columns: random/covering first, covering second."""
    cm = [hm.masks[c] for c in cols_codes(K)]
    j, k = rng.sample(range(N), 2)
    U0 = 0
    for m in range(N):
        if m != j and m != k:
            U0 |= cm[m]
    for _ in range(4):
        a0 = L.allowed_bits(trans, U0)
        if a0 and rng.random() < 0.5:
            v = L.pick_set_bit(a0, rng)
        else:
            v = rng.randrange(1, 343)
        rem = U0 & ~hm.masks[v]
        if rem == 0:
            w = rng.randrange(343)
        else:
            a1 = L.allowed_bits(trans, rem)
            if a1 == 0:
                continue
            w = L.pick_set_bit(a1, rng)
        Rm = [list(row) for row in K]
        for i in range(3):
            Rm[i][j] = VDIG[v][i]
            Rm[i][k] = VDIG[w][i]
        return Rm
    return None


def col_multi_construct(hm, trans, K, rng, kk):
    """Constructively replace kk columns: greedy covering vectors for the
    first kk-1, exact covering vector for the last; every column is a
    nonzero vector in F7^3.  Returns a matrix (rank checked at eval)."""
    cm = [hm.masks[c] for c in cols_codes(K)]
    cols = rng.sample(range(N), kk)
    U = hm.ALL
    for m in range(N):
        if m not in cols:
            U &= ~cm[m]
    Rm = [list(row) for row in K]
    for idx in range(kk - 1):
        if rng.random() < 0.6:
            a = L.allowed_bits(trans, U)
            if a:
                v = L.pick_set_bit(a, rng)
            else:
                v = rng.randrange(1, 343)
        else:
            v = rng.randrange(1, 343)
        dg = VDIG[v]
        for i in range(3):
            Rm[i][cols[idx]] = dg[i]
        U &= ~hm.masks[v]
    if U == 0:
        v = rng.randrange(1, 343)
    else:
        a = L.allowed_bits(trans, U)
        if a == 0:
            return None
        v = L.pick_set_bit(a, rng)
    dg = VDIG[v]
    for i in range(3):
        Rm[i][cols[-1]] = dg[i]
    return Rm


def propose(K, pivots, archive, rng, kind, hm, trans):
    if kind in ("gauge_entry", "gauge_multi"):
        M = gauge(K, rng)
        k = 1 if kind == "gauge_entry" else rng.choice((2, 3, 4))
        for _ in range(k):
            i = rng.randrange(R)
            j = rng.randrange(N)
            M[i][j] = (M[i][j] + rng.randrange(1, 7)) % 7
        return M
    if kind in ("canon_entry", "canon_multi"):
        Rm = [list(row) for row in K]
        pivset = set(pivots)
        if rng.random() < 0.75:
            cols = [c for c in range(N) if c not in pivset]
        else:
            cols = list(range(N))
        k = 1 if kind == "canon_entry" else rng.choice((2, 3, 4))
        for _ in range(k):
            i = rng.randrange(R)
            j = rng.choice(cols)
            Rm[i][j] = (Rm[i][j] + rng.randrange(1, 7)) % 7
        return Rm
    if kind == "rank1":
        u = [rng.randrange(7) for _ in range(R)]
        if not any(u):
            u[rng.randrange(R)] = rng.randrange(1, 7)
        if rng.random() < 0.7:
            w = [0] * N
            for j in rng.sample(range(N), rng.randint(1, 4)):
                w[j] = rng.randrange(1, 7)
        else:
            w = [rng.randrange(7) for _ in range(N)]
        Rm = [list(row) for row in K]
        for i in range(R):
            for j in range(N):
                Rm[i][j] = (Rm[i][j] + u[i] * w[j]) % 7
        return Rm
    if kind == "col_shear":
        Rm = [list(row) for row in K]
        j, k = rng.sample(range(N), 2)
        a = rng.randrange(1, 7)
        for i in range(R):
            Rm[i][j] = (Rm[i][j] + a * Rm[i][k]) % 7
        return Rm
    if kind == "col_random":
        Rm = [list(row) for row in K]
        j = rng.randrange(N)
        d0, d1, d2 = VDIG[rng.randrange(1, 343)]
        Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2
        return Rm
    if kind == "col_scale":
        Rm = [list(row) for row in K]
        j = rng.randrange(N)
        a = rng.choice((2, 3, 4, 5, 6))
        for i in range(R):
            Rm[i][j] = (Rm[i][j] * a) % 7
        return Rm
    if kind == "row_sparse":
        Rm = [list(row) for row in K]
        i = rng.randrange(R)
        k = rng.randint(1, 4)
        for j in rng.sample(range(N), k):
            Rm[i][j] = (Rm[i][j] + rng.randrange(1, 7)) % 7
        return Rm
    if kind == "row_replace":
        M = gauge(K, rng)
        i = rng.randrange(R)
        if rng.random() < 0.6:
            w = rng.randint(1, 6)
            row = [0] * N
            for j in rng.sample(range(N), w):
                row[j] = rng.randrange(1, 7)
        else:
            row = [rng.randrange(7) for _ in range(N)]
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
        k = rng.choice((1, 2))
        for i in rng.sample(range(R), k):
            A[i] = B[i][:]
        return A
    if kind == "order_swap":
        Rm = [list(row) for row in K]
        a, b = rng.sample(range(N), 2)
        for i in range(R):
            Rm[i][a], Rm[i][b] = Rm[i][b], Rm[i][a]
        return Rm
    if kind == "order_shuffle":
        Rm = [list(row) for row in K]
        p = list(range(N))
        rng.shuffle(p)
        return [[row[c] for c in p] for row in Rm]
    if kind == "order_insert":
        Rm = [list(row) for row in K]
        a, b = rng.sample(range(N), 2)
        p = list(range(N))
        c = p.pop(a)
        p.insert(b, c)
        return [[row[c] for c in p] for row in Rm]
    if kind == "two_entry":
        Rm = [list(row) for row in K]
        for _ in range(2):
            i = rng.randrange(R)
            j = rng.randrange(N)
            Rm[i][j] = (Rm[i][j] + rng.randrange(1, 7)) % 7
        return Rm
    if kind == "entry_triple":
        Rm = [list(row) for row in K]
        for _ in range(3):
            i = rng.randrange(R)
            j = rng.randrange(N)
            Rm[i][j] = (Rm[i][j] + rng.randrange(1, 7)) % 7
        return Rm
    if kind == "gauge_two_entry":
        M = gauge(K, rng)
        for _ in range(2):
            i = rng.randrange(R)
            j = rng.randrange(N)
            M[i][j] = (M[i][j] + rng.randrange(1, 7)) % 7
        return M
    if kind == "col_two_random":
        Rm = [list(row) for row in K]
        for j in rng.sample(range(N), 2):
            dg = VDIG[rng.randrange(1, 343)]
            for i in range(R):
                Rm[i][j] = dg[i]
        return Rm
    if kind == "kick":
        return kick_matrix(K, rng, rng.randint(2, 7))
    return None


def col_all(ev, trans, K, rng):
    """Exhaustively evaluate all feasible single-column replacements of K,
    return the best replacement matrix (and its rec), or None."""
    hm = ev.hm
    cm = [hm.masks[c] for c in cols_codes(K)]
    curcodes = cols_codes(K)
    best = None
    bestM = None
    for j in range(N):
        u = 0
        for k in range(N):
            if k != j:
                u |= cm[k]
        allowed = L.allowed_bits(trans, hm.ALL ^ u)
        allowed &= ~(1 << curcodes[j])
        for v in L.bits_to_list(allowed):
            Rm = set_col(K, j, v)
            rec, info = ev.eval_K(Rm, check_hit=False)
            if rec is None:
                continue
            if best is None or rec["R_phi"] < best["R_phi"]:
                best = rec
                bestM = Rm
    return bestM, best


WEIGHTS = {
    "gauge_sa": {
        "gauge_entry": 26, "gauge_multi": 10, "canon_entry": 8,
        "canon_multi": 4, "col_shear": 10, "col_construct": 14,
        "col_all": 2, "col_pair": 8, "col_scale": 3, "row_sparse": 5, "row_replace": 2,
        "crossover": 3, "order_swap": 6, "order_shuffle": 2,
        "order_insert": 3, "order_dp": 2, "kick": 2, "repair": 2, "rank1": 2,
    },
    "wide_ils": {
        "gauge_entry": 18, "gauge_multi": 8, "canon_entry": 4,
        "canon_multi": 4, "col_shear": 8, "col_construct": 18,
        "col_all": 3, "col_pair": 12, "col_random": 3, "col_scale": 3, "row_sparse": 5,
        "row_replace": 4, "crossover": 8, "order_swap": 5,
        "order_shuffle": 2, "order_insert": 3, "order_dp": 2, "kick": 4, "repair": 5,
        "rank1": 3,
    },
    "beam_evo": {
        "gauge_entry": 20, "gauge_multi": 8, "canon_entry": 6,
        "canon_multi": 5, "col_shear": 8, "col_construct": 16,
        "col_all": 3, "col_pair": 12, "col_random": 2, "col_scale": 2, "row_sparse": 4,
        "row_replace": 4, "crossover": 12, "order_swap": 6,
        "order_shuffle": 3, "order_insert": 4, "order_dp": 2, "kick": 3, "repair": 4,
        "rank1": 3,
    },
    "col_sa": {
        "col_construct": 28, "col_pair": 22, "col_all": 6, "col_shear": 14,
        "col_random": 5, "col_scale": 3, "gauge_entry": 8, "canon_entry": 3, "row_sparse": 3,
        "crossover": 4, "order_swap": 6, "order_shuffle": 3,
        "order_insert": 4, "order_dp": 2, "repair": 4, "kick": 2, "rank1": 2,
    },
    "polish_ils": {
        "col_all": 16, "col_pair": 16, "col_construct": 14, "col_shear": 10,
        "col_scale": 2,
        "gauge_entry": 10, "canon_entry": 5, "canon_multi": 3, "row_sparse": 4,
        "row_replace": 2, "crossover": 4, "order_swap": 8,
        "order_shuffle": 3, "order_insert": 4, "order_dp": 4, "repair": 6, "kick": 4,
        "rank1": 3,
    },
    "order_ils": {
        "col_all": 8, "col_pair": 12, "col_construct": 12, "col_shear": 6,
        "col_random": 4, "col_scale": 2, "gauge_entry": 8, "canon_entry": 4,
        "canon_multi": 3, "row_sparse": 4, "row_replace": 2, "crossover": 6,
        "order_swap": 14, "order_shuffle": 4, "order_insert": 8, "order_dp": 10,
        "repair": 4, "kick": 3, "rank1": 2,
    },
    "deep_mix": {
        "gauge_entry": 14, "gauge_multi": 7, "canon_entry": 5, "canon_multi": 4,
        "two_entry": 10, "entry_triple": 6, "gauge_two_entry": 8,
        "col_construct": 12, "col_triple_construct": 8, "col_quad_construct": 5,
        "col_pair": 10, "col_all": 2, "col_shear": 8, "col_random": 3,
        "col_two_random": 4, "col_scale": 2, "row_sparse": 5, "row_replace": 3,
        "crossover": 7, "order_swap": 6, "order_shuffle": 2, "order_insert": 3,
        "order_dp": 2, "kick": 5, "repair": 5, "rank1": 3,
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
                    choices=["gauge_sa", "wide_ils", "beam_evo", "col_sa",
                             "polish_ils", "order_ils", "deep_mix"])
    ap.add_argument("--seconds", type=float, default=240.0)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--fresh-prob", type=float, default=0.0)
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.seconds
    rng = random.Random(args.seed)
    ev = L.Eval88()
    hm = ev.hm
    trans = L.transpose_masks(hm)
    base = ev.eval_K(L.K9)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL_STR)
    best = dict(base)
    best_dec = base_dec
    best_decimal_str = L.BASELINE_RPHI_DECIMAL_STR
    best_float_seen = base["R_phi"]
    archive = {base["K"]: base}
    history = []
    move_stats = {k: {"attempts": 0, "feasible": 0, "accepted": 0,
                      "best": None} for k in WEIGHTS[args.mode]}
    repair_stats = {"attempts": 0, "success": 0, "steps": 0, "eval_best": None}
    chain_log = []
    total_accepted = 0
    state_path = OUT / f"03_{args.tag}_state.json"
    final_path = OUT / f"03_{args.tag}.json"
    weights = WEIGHTS[args.mode]
    chain = 0
    last_save = time.time()

    def top_archive(k=80):
        return sorted(archive.values(), key=lambda r: r["R_phi"])[:k]

    def diverse_by(metric, k=80, sep=1e-11):
        vals = sorted(archive.values(), key=lambda r: r[metric])
        out = []
        last = None
        for r in vals:
            v = r[metric]
            if last is None or abs(v - last) > sep:
                out.append(r)
                last = v
                if len(out) >= k:
                    break
        return out

    def d_summary():
        hist = {}
        best_by_D = {}
        for rec in ev.cache.values():
            if rec is None:
                continue
            d = rec["D"]
            hist[str(d)] = hist.get(str(d), 0) + 1
            if str(d) not in best_by_D or rec["R_phi"] < best_by_D[str(d)]["R_phi"]:
                best_by_D[str(d)] = {"R_phi": rec["R_phi"],
                                     "R2": rec["R2"],
                                     "K": [[int(x) for x in row] for row in rec["K"]]}
        return hist, best_by_D

    def trim_archive():
        nonlocal archive
        if len(archive) <= 6500:
            return
        sel = {}
        for metric, kk in (("R_phi", 1700), ("R2", 350), ("R_J", 250),
                           ("R_full", 250), ("HminusL", 150)):
            for r in sorted(archive.values(), key=lambda q: q[metric])[:kk]:
                sel[r["K"]] = r
        archive = sel

    def save_state(complete=False):
        nonlocal last_save
        arch = diverse_by("R_phi", 120)
        dh, bd = d_summary()
        state = {
            "phase": 90, "worker": "c7-pod-e/p90-w1", "tag": args.tag,
            "mode": args.mode, "seed": args.seed,
            "seconds_budget": args.seconds,
            "seconds_elapsed": round(time.time() - t0, 2),
            "complete": complete,
            "counts": dict(ev.counts),
            "eval_seconds": round(ev.eval_seconds, 2),
            "move_stats": clean(move_stats),
            "repair_stats": clean(repair_stats),
            "accepted_total": total_accepted,
            "chain": chain,
            "best": L.sanitize(best),
            "best_decimal_R_phi": best_decimal_str,
            "baseline": L.sanitize(base),
            "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL_STR,
            "strict_decimal_improvement": bool(best_dec < base_dec - Decimal("1e-60")),
            "history": clean(history),
            "chain_log": clean(chain_log[-300:]),
            "archive_top": [L.sanitize(r) for r in arch],
            "distinct_cached_keys": len(ev.cache),
            "distinct_hitting_keys": sum(1 for v in ev.cache.values() if v is not None),
            "D_histogram_feasible": dh,
            "best_by_D": clean(bd),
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
        rr = rng.random()
        if chain == 1 or rr < 0.30:
            start = base
        else:
            rr2 = rng.random()
            if rr2 < 0.45:
                ar = diverse_by("R_phi", 160)
            elif rr2 < 0.65:
                ar = diverse_by("R2", 120)
            elif rr2 < 0.77:
                ar = diverse_by("R_full", 100)
            elif rr2 < 0.87:
                ar = diverse_by("R_J", 100)
            else:
                ar = list(archive.values())
            if not ar:
                ar = [base]
            idx = int((rng.random() ** 1.5) * len(ar))
            start = ar[min(idx, len(ar) - 1)]
        cur = start
        curval = cur["R_phi"]
        if args.fresh_prob > 0.0 and rng.random() < args.fresh_prob:
            for _ in range(6):
                M = [[rng.randrange(7) for _ in range(N)] for _ in range(R)]
                Rm, rs = repair(hm, trans, M, rng)
                repair_stats["attempts"] += 1
                repair_stats["steps"] += rs
                if Rm is not None:
                    rec, _ = ev.eval_K(Rm)
                    if rec is not None:
                        repair_stats["success"] += 1
                        cur = rec
                        curval = rec["R_phi"]
                        archive.setdefault(rec["K"], rec)
                        break
        if args.mode == "gauge_sa":
            T0 = rng.choice((0.0003, 0.0008, 0.0015, 0.003, 0.006, 0.012))
            Lsteps = rng.choice((300, 450, 600, 900))
        elif args.mode == "wide_ils":
            T0 = rng.choice((0.001, 0.003, 0.006, 0.012, 0.025, 0.05))
            Lsteps = rng.choice((220, 320, 450, 650))
        elif args.mode == "col_sa":
            T0 = rng.choice((0.0005, 0.001, 0.002, 0.004, 0.008, 0.016))
            Lsteps = rng.choice((300, 450, 650, 900))
        elif args.mode == "polish_ils":
            T0 = rng.choice((0.0003, 0.0008, 0.002, 0.004, 0.01, 0.02))
            Lsteps = rng.choice((200, 320, 450, 600))
        elif args.mode == "order_ils":
            T0 = rng.choice((0.0005, 0.001, 0.003, 0.006, 0.012))
            Lsteps = rng.choice((260, 400, 560, 760))
        elif args.mode == "deep_mix":
            T0 = rng.choice((0.0004, 0.001, 0.003, 0.008, 0.016, 0.03))
            Lsteps = rng.choice((260, 380, 520, 700, 900))
        else:
            T0 = rng.choice((0.0008, 0.002, 0.005, 0.01, 0.02))
            Lsteps = rng.choice((250, 380, 520, 700))
        if chain > 2 and rng.random() < 0.20:
            M = kick_matrix(start["K"], rng, rng.randint(2, 6))
            Rm, rs = repair(hm, trans, M, rng)
            repair_stats["steps"] += rs
            if Rm is not None:
                rec, _ = ev.eval_K(Rm)
                if rec is not None:
                    cur = rec
                    curval = rec["R_phi"]
                    archive.setdefault(rec["K"], rec)
        chain_best = curval
        steps_done = 0
        elites = diverse_by("R_phi", 80)
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            steps_done = st + 1
            if st % 32 == 0 and st:
                elites = diverse_by("R_phi", 80)
            kind = weighted_choice(rng, weights)
            move_stats[kind]["attempts"] += 1
            rec = None
            info = None
            if kind == "repair":
                repair_stats["attempts"] += 1
                M = kick_matrix(cur["K"], rng, rng.randint(2, 7))
                Rm, rs = repair(hm, trans, M, rng)
                repair_stats["steps"] += rs
                if Rm is not None:
                    rec, info = ev.eval_K(Rm)
                    if rec is not None:
                        repair_stats["success"] += 1
            elif kind == "col_construct":
                C = col_construct(hm, trans, cur["K"], rng)
                if C is not None:
                    rec, info = ev.eval_K(C, check_hit=False)
            elif kind == "col_pair":
                C = col_pair_construct(hm, trans, cur["K"], rng)
                if C is not None:
                    rec, info = ev.eval_K(C, check_hit=False)
            elif kind == "col_all":
                C, b = col_all(ev, trans, cur["K"], rng)
                rec = b
            elif kind == "col_exhaust":
                C, b = col_all(ev, trans, cur["K"], rng)
                rec = b
            elif kind == "order_dp":
                od = OU.order_dp_float(cur["K"])
                if od is None or od["optimal_order"] == list(range(N)):
                    continue
                C = [[row[c] for c in od["optimal_order"]] for row in cur["K"]]
                rec, info = ev.eval_K(C)
            elif kind == "col_triple_construct":
                C = col_multi_construct(hm, trans, cur["K"], rng, 3)
                if C is not None:
                    rec, info = ev.eval_K(C, check_hit=False)
            elif kind == "col_quad_construct":
                C = col_multi_construct(hm, trans, cur["K"], rng, 4)
                if C is not None:
                    rec, info = ev.eval_K(C, check_hit=False)
            else:
                C = propose(cur["K"], cur["pivots"], elites, rng, kind, hm, trans)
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
                trim_archive()
            if rec["R_phi"] < best_float_seen - 1e-13:
                best_float_seen = rec["R_phi"]
                ds = L.decimal_stats(rec["K"], prec=80)
                if ds["R_phi"] < best_dec - Decimal("1e-60"):
                    best_dec = ds["R_phi"]
                    best = dict(rec)
                    ds2 = L.decimal_stats(rec["K"], prec=160)
                    best["decimal_R_phi"] = L.dec_to_str(ds2["R_phi"])
                    best["decimal_R2"] = L.dec_to_str(ds2["R2"])
                    best["decimal_R_J"] = L.dec_to_str(ds2["R_J"])
                    best["decimal_R_full"] = L.dec_to_str(ds2["R_full"])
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
            diff = rec["R_phi"] - curval
            temp = T0 * (1.0 - st / max(1, Lsteps)) + 1e-6
            if diff <= 0.0 or rng.random() < math.exp(-diff / max(temp, 1e-12)):
                cur = rec
                curval = rec["R_phi"]
                move_stats[kind]["accepted"] += 1
                total_accepted += 1
                if curval < chain_best:
                    chain_best = curval
            if time.time() - last_save > 8.0:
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
              "archive", len(archive), "sec", round(time.time() - t0, 1), flush=True)
        save_state(False)
    save_state(True)
    print("DONE", args.tag, "best", best["R_phi"], "D", best["D"],
          "strict_decimal_improvement",
          bool(best_dec < base_dec - Decimal("1e-60")),
          "counts", ev.counts, "seconds", round(time.time() - t0, 2), flush=True)


if __name__ == '__main__':
    main()
