#!/usr/bin/env python3
"""Phase 86 w1: fresh random-gauge structural SA / column-SA / ILS / beam /
evolution / order search on n12 D153 (rank4, hitting all 2400 nonzero words,
D may change freely).

Every candidate is an arbitrary 4x12 matrix over F7.  Hitting is checked with
exact 2400-bit column masks on the raw basis (basis-invariant, rejects rank<4
too).  Feasible matrices are canonicalized to RREF and evaluated exactly by
fast12 (MITM signed kernel D + trie DP).  New float bests are gated by
high-precision Decimal against the converged exact baseline
.5590882802896152056630725901889...

Moves: random-gauge GL(4,7) row mixing + single/multi entry edits, canonical
entry edits, column shears, constructive single-column replacement (allowed
from transposed hit masks), constructive two-column replacement, random
column replacement, sparse row additions, row replacements, crossover,
coordinate-order swaps/shuffles, multi-edit kicks and gauge-hillclimb +
column-finish hitting repair.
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
import n12_lib86 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
N = 12
R = 4
P = 7
VDIG = [((v % 7), ((v // 7) % 7), ((v // 49) % 7), (v // 343)) for v in range(2401)]
K9C1 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
        [0, 1, 2, 0, 0, 4, 0, 5, 3],
        [0, 0, 0, 0, 0, 0, 1, 2, 3]]


def raw_bad_mask(hm, M):
    u = 0
    masks = hm.masks
    n = len(M[0])
    for j in range(n):
        v = M[0][j] + 7 * M[1][j] + 49 * M[2][j] + 343 * M[3][j]
        u |= masks[v]
    return hm.nbits - u.bit_count(), hm.ALL ^ u


def cols_codes(M):
    return [M[0][j] + 7 * M[1][j] + 49 * M[2][j] + 343 * M[3][j] for j in range(N)]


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


def finish_col(trans, M, bm, rng, tries=16):
    """Replace one column by a vector hitting every currently bad word."""
    allowed = L.allowed_bits(trans, bm)
    if allowed == 0:
        return None
    for j in rng.sample(range(N), N):
        for _ in range(tries):
            v = L.pick_set_bit(allowed, rng)
            if v is None:
                continue
            d0, d1, d2, d3 = VDIG[v]
            Rm = [row[:] for row in M]
            Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2; Rm[3][j] = d3
            b, _ = raw_bad_mask(F_HM, Rm)
            if b == 0:
                return Rm
    return None


F_HM = None


def repair(hm, trans, M, rng, maxsteps=80, ncand=24):
    """Gauge hillclimb on bad count + exact column-finish; raw hitting basis."""
    global F_HM
    F_HM = hm
    M = [list(row) for row in M]
    cur, bm = raw_bad_mask(hm, M)
    for st in range(maxsteps):
        if cur == 0:
            return M, st
        if cur <= 200:
            Rm = finish_col(trans, M, bm, rng)
            if Rm is not None:
                return Rm, st
        best = cur
        bM = None
        for _ in range(ncand):
            Rm = gauge_entry(M, rng)
            b, _ = raw_bad_mask(hm, Rm)
            if b < best:
                best = b
                bM = Rm
        if bM is not None:
            M = bM
            cur, bm = raw_bad_mask(hm, M)
        else:
            # random multi-entry perturbation
            M = gauge_entry(M, rng, mult=rng.randint(1, 3))
            cur, bm = raw_bad_mask(hm, M)
    return (M, maxsteps) if cur == 0 else (None, maxsteps)


def col_construct(hm, trans, K, rng):
    """Replace one column by a covering column vector from trans masks."""
    cm = [hm.masks[c] for c in cols_codes(K)]
    rr = rng.random()
    if rr < 0.6:
        # weighted toward columns with few uncovered words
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
    for j in cands:
        u = 0
        for k in range(N):
            if k != j:
                u |= cm[k]
        U = hm.ALL ^ u
        allowed = L.allowed_bits(trans, U)
        curcol = cols_codes(K)[j]
        alts = allowed & ~(1 << curcol)
        if alts:
            v = L.pick_set_bit(alts, rng)
            if v is None:
                continue
            d0, d1, d2, d3 = VDIG[v]
            Rm = [list(row) for row in K]
            Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2; Rm[3][j] = d3
            return Rm
    return None


def col_pair_construct(hm, trans, K, rng):
    """Replace two columns: random first, covering second from trans masks."""
    cm = [hm.masks[c] for c in cols_codes(K)]
    j, k = rng.sample(range(N), 2)
    U0 = 0
    for m in range(N):
        if m != j and m != k:
            U0 |= cm[m]
    if rng.random() < 0.7:
        # choose first vector to cover some currently-uncovered words
        allowed1 = L.allowed_bits(trans, hm.ALL ^ U0)
        if allowed1:
            v = L.pick_set_bit(allowed1, rng)
        else:
            v = rng.randrange(2401)
    else:
        v = rng.randrange(2401)
    covered = U0 | hm.masks[v]
    U1 = hm.ALL ^ covered
    if U1 == 0:
        w = rng.randrange(2401)
    else:
        allowed2 = L.allowed_bits(trans, U1)
        if allowed2 == 0:
            return None
        w = L.pick_set_bit(allowed2, rng)
    Rm = [list(row) for row in K]
    d0, d1, d2, d3 = VDIG[v]
    Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2; Rm[3][j] = d3
    e0, e1, e2, e3 = VDIG[w]
    Rm[0][k] = e0; Rm[1][k] = e1; Rm[2][k] = e2; Rm[3][k] = e3
    return Rm


def propose(K, pivots, archive, rng, kind):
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
        d0, d1, d2, d3 = VDIG[rng.randrange(1, 2401)]
        Rm[0][j] = d0; Rm[1][j] = d1; Rm[2][j] = d2; Rm[3][j] = d3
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
        if rng.random() < 0.5:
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
    if kind == "kick":
        return kick_matrix(K, rng, rng.randint(2, 7))
    if kind == "lift9":
        # pad n9 C1 (D41, Rphi .42968) to 12 columns and add random sparse columns
        M = [row + [0, 0, 0] for row in K9C1]
        M.append([0] * N)
        for j in range(9, 12):
            c = rng.randrange(1, 2401)
            d0, d1, d2, d3 = VDIG[c]
            M[0][j] = d0; M[1][j] = d1; M[2][j] = d2; M[3][j] = d3
        for _ in range(rng.randint(0, 4)):
            i = rng.randrange(R)
            j = rng.randrange(N)
            M[i][j] = (M[i][j] + rng.randrange(1, 7)) % 7
        return M
    return None


WEIGHTS = {
    "gauge_sa": {
        "gauge_entry": 32, "gauge_multi": 8, "canon_entry": 8,
        "canon_multi": 4, "col_shear": 10, "col_construct": 12,
        "col_pair": 8, "row_sparse": 5, "row_replace": 2,
        "crossover": 3, "order_swap": 6, "order_shuffle": 2,
        "kick": 1, "repair": 2,
    },
    "wide_ils": {
        "gauge_entry": 22, "gauge_multi": 8, "canon_entry": 5,
        "canon_multi": 4, "col_shear": 8, "col_construct": 14,
        "col_pair": 10, "col_random": 3, "row_sparse": 5,
        "row_replace": 4, "crossover": 7, "order_swap": 5,
        "order_shuffle": 2, "kick": 4, "repair": 5, "lift9": 1,
    },
    "beam_evo": {
        "gauge_entry": 24, "gauge_multi": 9, "canon_entry": 6,
        "canon_multi": 5, "col_shear": 8, "col_construct": 14,
        "col_pair": 10, "col_random": 2, "row_sparse": 4,
        "row_replace": 4, "crossover": 10, "order_swap": 6,
        "order_shuffle": 3, "kick": 3, "repair": 4,
    },
    "col_sa": {
        "col_construct": 30, "col_pair": 24, "col_shear": 16,
        "col_random": 6, "gauge_entry": 10, "canon_entry": 4,
        "row_sparse": 4, "crossover": 4, "order_swap": 6,
        "order_shuffle": 3, "repair": 5, "kick": 2,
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
                    choices=["gauge_sa", "wide_ils", "beam_evo", "col_sa"])
    ap.add_argument("--seconds", type=float, default=180.0)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--tag", required=True)
    args = ap.parse_args()
    t0 = time.time()
    deadline = t0 + args.seconds
    rng = random.Random(args.seed)
    ev = L.Eval86()
    hm = ev.hm
    trans = L.transpose_masks(hm)
    base = ev.eval_K(L.K12)[0]
    base_dec = Decimal(L.BASELINE_RPHI_DECIMAL130)
    best = dict(base)
    best_dec = base_dec
    best_decimal_str = L.BASELINE_RPHI_DECIMAL130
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

    def diverse_top(k=80, sep=1e-11):
        """Best states with distinct R_phi levels (dedupe exact-tie plateau)."""
        vals = sorted(archive.values(), key=lambda r: r["R_phi"])
        out = []
        last = None
        for r in vals:
            v = r["R_phi"]
            if last is None or v > last + sep:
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
                best_by_D[str(d)] = {"R_phi": rec["R_phi"], "K": [[int(x) for x in row] for row in rec["K"]]}
        return hist, best_by_D

    def save_state(complete=False):
        nonlocal last_save
        arch = diverse_top(120)
        dh, bd = d_summary()
        state = {
            "phase": 86, "worker": "c7-pod-e/p86-w1", "tag": args.tag,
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
            "baseline_decimal_R_phi": L.BASELINE_RPHI_DECIMAL130,
            "strict_decimal_improvement": bool(best_dec < base_dec),
            "history": clean(history),
            "chain_log": clean(chain_log[-250:]),
            "archive_top": [L.sanitize(r) for r in arch],
            "distinct_cached_keys": len(ev.cache),
            "distinct_hitting_keys": sum(1 for v in ev.cache.values() if v is not None),
            "D_histogram_feasible": dh,
            "best_by_D": bd,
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
        if chain == 1 or rr < 0.35:
            start = base
        else:
            ar = diverse_top(160)
            idx = int((rng.random() ** 1.5) * len(ar))
            start = ar[min(idx, len(ar) - 1)]
        cur = start
        curval = cur["R_phi"]
        if args.mode == "gauge_sa":
            T0 = rng.choice((0.0003, 0.0008, 0.0015, 0.003, 0.006, 0.012))
            Lsteps = rng.choice((300, 450, 600, 900))
        elif args.mode == "wide_ils":
            T0 = rng.choice((0.001, 0.003, 0.006, 0.012, 0.025, 0.05))
            Lsteps = rng.choice((220, 320, 450, 650))
        elif args.mode == "col_sa":
            T0 = rng.choice((0.0005, 0.001, 0.002, 0.004, 0.008, 0.016))
            Lsteps = rng.choice((300, 450, 650, 900))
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
        elites = diverse_top(80)
        for st in range(Lsteps):
            if time.time() >= deadline:
                break
            steps_done = st + 1
            if st % 32 == 0 and st:
                elites = diverse_top(80)
            kind = weighted_choice(rng, weights)
            move_stats[kind]["attempts"] += 1
            rec = None
            if kind == "repair":
                repair_stats["attempts"] += 1
                M = kick_matrix(cur["K"], rng, rng.randint(2, 7))
                Rm, rs = repair(hm, trans, M, rng)
                repair_stats["steps"] += rs
                if Rm is not None:
                    rec, info = ev.eval_K(Rm)
                    if rec is not None:
                        repair_stats["success"] += 1
                else:
                    rec = None
            elif kind == "col_construct":
                C = col_construct(hm, trans, cur["K"], rng)
                rec = ev.eval_K(C)[0] if C is not None else None
            elif kind == "col_pair":
                C = col_pair_construct(hm, trans, cur["K"], rng)
                rec = ev.eval_K(C)[0] if C is not None else None
            else:
                C = propose(cur["K"], cur["pivots"], elites, rng, kind)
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
                if len(archive) > 8000:
                    keep = top_archive(1500)
                    archive = {r["K"]: r for r in keep}
            # Decimal-gated best update
            if rec["R_phi"] < best["R_phi"] - 2e-14:
                ds = L.decimal_stats(rec["K"], prec=80)
                if ds["R_phi"] < best_dec:
                    best_dec = ds["R_phi"]
                    best = dict(rec)
                    hist_rec = L.sanitize(best)
                    hist_rec["decimal_R_phi"] = L.dec_to_str(ds["R_phi"])
                    best["decimal_R_phi"] = hist_rec["decimal_R_phi"]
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
              "sec", round(time.time() - t0, 1), flush=True)
        save_state(False)
    save_state(True)
    print("DONE", args.tag, "best", best["R_phi"], "D", best["D"],
          "strict_decimal_improvement", bool(best_dec < base_dec),
          "counts", ev.counts, "seconds", round(time.time() - t0, 2),
          flush=True)


if __name__ == "__main__":
    main()
