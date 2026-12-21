#!/usr/bin/env python3
"""Iterated local search / LNS refill of large first-layer cosets.

For a used coset u with existing fiber S_u (size k=358 or 363) and exact allowed
set A_u = {v : all blockers of (u,v) lie in {u}xS_u}, we search for an
independent set T in C7^5[A_u] with |T| > k.  A valid T with |T|>k directly
yields a d10 witness of size 134705 - k + |T| > 134705.

Usage:
  CUDA_VISIBLE_DEVICES="" python3 -B -W error refill_search.py \
      [--seed-size 358|363] [--max-cosets N] [--seconds S] [--seed S]
"""
import argparse
import itertools
import json
import time
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed-size", type=int, default=358)
    ap.add_argument("--max-cosets", type=int, default=4)
    ap.add_argument("--seconds", type=float, default=25.0)
    ap.add_argument("--rng", type=int, default=12345)
    args = ap.parse_args()
    rng = np.random.default_rng(args.rng)

    t0 = time.time()
    data = np.load(AGENT_DIR / "coset_allowed.npz")
    uidx = data["uidx"]
    sizes = data["sizes"]
    allowed_words = data["allowed"]
    allowed_all = np.unpackbits(allowed_words, axis=1, bitorder="little")[:, :16807].astype(bool)

    seed_doc = json.loads(SEED.read_text())
    seedpts = [tuple(p) for p in seed_doc["points"]]

    def enc(p):
        return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])

    def dec5(i):
        p = [0] * 5
        for k in range(4, -1, -1):
            p[k] = i % 7
            i //= 7
        return tuple(p)

    groups = {}
    for p in seedpts:
        groups.setdefault(enc(p[:5]), set()).add(p[5:])
    # neighbor index array
    digits = np.zeros((16807, 5), dtype=np.int64)
    idx = np.arange(16807, dtype=np.int64)
    for k in range(4, -1, -1):
        digits[:, k] = idx % 7
        idx //= 7
    POW = np.array([7 ** (4 - k) for k in range(5)], dtype=np.int64)  # weight of digit k in enc5
    NB = np.zeros((16807, 243), dtype=np.int32)
    c = 0
    for dl in itertools.product((-1, 0, 1), repeat=5):
        NB[:, c] = (((digits + np.array(dl)) % 7) * POW).sum(axis=1)
        c += 1
    print("NB built", round(time.time() - t0, 2))

    rows = [r for r in range(len(uidx)) if sizes[r] == args.seed_size]
    rows = rows[: args.max_cosets]
    print("candidate rows:", len(rows), "seed size", args.seed_size)

    results = []
    for row in rows:
        uenc = int(uidx[row])
        u = dec5(uenc)
        seed_v = sorted(groups[uenc])
        k = len(seed_v)
        A = allowed_all[row]
        assert int(A.sum()) > k
        counts = np.zeros(16807, dtype=np.int16)
        S = np.zeros(16807, dtype=bool)
        for v in seed_v:
            vi = enc(v)
            S[vi] = True
            counts[NB[vi]] += 1
        cur = k
        best = k
        best_set = [enc(v) for v in seed_v]
        t_start = time.time()
        iters = 0
        accepts = 0
        while time.time() - t_start < args.seconds:
            iters += 1
            # choose destroy size r
            hi1 = min(80, cur)
            if hi1 >= 2:
                r = int(rng.integers(2, hi1 + 1)) if (iters % 7) else int(rng.integers(min(50, hi1), hi1 + 1))
            else:
                r = 1
            cur_list = np.flatnonzero(S)
            rem = rng.choice(cur_list, size=min(r, len(cur_list)), replace=False)
            for vi in rem:
                S[vi] = False
                counts[NB[vi]] -= 1
            cur -= len(rem)
            # greedy refill with a few randomized orders, keep best refill
            best_refill_size = -1
            best_refill_added = None
            ntrial = 2
            base_S = S.copy()
            base_counts = counts.copy()
            base_cur = cur
            for trial in range(ntrial):
                S = base_S.copy()
                counts = base_counts.copy()
                ccur = base_cur
                added = []
                while True:
                    cand = np.flatnonzero(A & (counts == 0) & ~S)
                    if len(cand) == 0:
                        break
                    v = int(cand[rng.integers(len(cand))])
                    S[v] = True
                    counts[NB[v]] += 1
                    ccur += 1
                    added.append(v)
                if ccur > best_refill_size:
                    best_refill_size = ccur
                    best_refill_added = (S.copy(), counts.copy(), added)
            S, counts, added = best_refill_added
            cur = best_refill_size
            if cur >= best:
                if cur > best:
                    best = cur
                    best_set = list(np.flatnonzero(S))
                    print(f"  row {row} u={u}: NEW BEST {best} (seed {k}) iters {iters} t={time.time()-t_start:.1f}")
                accepts += 1
            else:
                # revert to pre-destroy state
                for vi in rem:
                    S[vi] = True
                    counts[NB[vi]] += 1
                cur = base_cur
        print(f"row {row} u={u} seed {k}: best {best} iters {iters}")
        results.append({
            "row": row, "u": list(u), "seed_size": k, "best": best,
            "gain": best - k, "iters": iters,
            "best_set_v": [list(dec5(int(v))) for v in best_set] if best > k else None,
        })
        if best > k:
            print("*** POSITIVE REFILL row", row, "u", u, "size", best, ">", k)
            out = {"positive": results}
            (AGENT_DIR / f"refill_search_pos_{args.seed_size}_{row}.json").write_text(json.dumps(out))
    # summary
    (AGENT_DIR / f"refill_search_{args.seed_size}.json").write_text(
        json.dumps({"seed_size": args.seed_size, "rows": len(rows),
                    "results": [{kk: vv for kk, vv in r.items() if kk != "best_set_v"} for r in results],
                    "positive": [r for r in results if r["gain"] > 0]}, indent=1))
    print("done; total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
