#!/usr/bin/env python3
"""Simulated annealing over single-point insert/remove moves in the compressed
5D-prefix / 1D-tail representation of Z_7^6 codes.

Insert move (q,t): add point (prefix q, tail t) and remove every conflicting
tail from all 5D-neighbors of q (and adjacent tails from q itself).  The
energy change is delta = +1 - (#removed tails).  Validity is preserved by
construction.  Remove move: delete one existing point (delta=-1).
Maintains c[q,u] = number of 5D-neighbors p of q carrying tail u, so the
insertion loss is O(1) to evaluate.
"""
import argparse
import json
import math
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d6_lift_lib as L
import numpy as np

HERE = L.HERE
D5N = L.D5N
POWERS5 = L.POWERS5
OFFS5 = L.OFFS5


def build_nbrs():
    idx = np.arange(D5N, dtype=np.int64)
    digits = np.empty((D5N, 5), dtype=np.int64)
    for k in range(4, -1, -1):
        digits[:, k] = (idx // (7 ** (4 - k))) % 7
    nbrs = np.empty((D5N, len(OFFS5)), dtype=np.int32)
    for j, off in enumerate(OFFS5):
        nd = (digits + np.array(off, dtype=np.int64)) % 7
        nbrs[:, j] = (nd * POWERS5).sum(axis=1)
    return nbrs


def compute_c(state, nbrs):
    """c[q,u] = # of 5D neighbors p of q with tail u in T_p."""
    ind = np.zeros((D5N, 7), dtype=np.int16)
    for u in range(7):
        ind[:, u] = (state >> u) & 1
    c = np.zeros((D5N, 7), dtype=np.int16)
    for u in range(7):
        arr = ind[:, u]
        # F[q] = sum_{off != 0} arr[q+off]
        grid = arr.reshape(L.SHAPE5)
        s = np.zeros(D5N, dtype=np.int16)
        for off in OFFS5:
            sh = grid
            for ax, d in enumerate(off):
                if d:
                    sh = np.roll(sh, d, axis=ax)
            s += sh.reshape(-1)
        c[:, u] = s
    return c


NBLIST = [[((t + d) % 7) for d in (-1, 0, 1)] for t in range(7)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-seconds", type=float, default=120.0)
    ap.add_argument("--t-high", type=float, default=1.0)
    ap.add_argument("--t-low", type=float, default=0.12)
    ap.add_argument("--cycle-moves", type=int, default=200000)
    ap.add_argument("--out", default="d6_sa_log.json")
    ap.add_argument("--init-witness", default=None)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    t0 = time.time()
    nbrs = build_nbrs()
    if args.init_witness:
        with open(args.init_witness, "r", encoding="utf-8") as fh:
            w = json.load(fh)
        init_state = {}
        for p in w["points"]:
            v = L.encode_prefix(p[1:])
            init_state[v] = init_state.get(v, 0) | (1 << p[0])
        state = np.zeros(D5N, dtype=np.int64)
        for p, m in init_state.items():
            state[p] = m
    else:
        init_state, _, _ = L.load_start_state()
        state = np.zeros(D5N, dtype=np.int64)
        for p, m in init_state.items():
            state[p] = m
    M = int(sum(int(x).bit_count() for x in state))
    M0 = M
    c = compute_c(state, nbrs)
    best_state = state.copy()
    best_M = M
    log = {"M0": M0, "M_best": best_M, "seed": args.seed,
           "improvements": [], "cycles": []}
    print("start M=%d active=%d" % (M, int((state > 0).sum())), flush=True)

    # precompute neighbor arrays as python lists for speed in loop?
    nb_rows = [nbrs[i] for i in range(D5N)]
    moves = 0
    accepted = 0
    since_improve = 0
    cycle = 0
    cycle_pos = 0
    T = args.t_high
    last_log = t0

    while time.time() - t0 < args.max_seconds:
        cycle += 1
        for cycle_pos in range(args.cycle_moves):
            if (cycle_pos & 255) == 0:
                if time.time() - t0 >= args.max_seconds:
                    break
                # temperature schedule within cycle
                frac = cycle_pos / float(args.cycle_moves)
                T = args.t_high * ((args.t_low / args.t_high) ** frac)
            moves += 1
            if rng.random() < 0.12:
                # remove move
                p = rng.randrange(D5N)
                m = int(state[p])
                if m == 0:
                    continue
                t = rng.choice([i for i in range(7) if (m >> i) & 1])
                if rng.random() < math.exp(-1.0 / T):
                    state[p] = m & ~(1 << t)
                    M -= 1
                    c[nb_rows[p], t] -= 1
                    accepted += 1
                    since_improve += 1
                continue
            q = rng.randrange(D5N)
            mq = int(state[q])
            # choose random t not already in T_q, or any
            t = rng.randrange(7)
            if (mq >> t) & 1:
                continue
            # removals at neighbors
            changes = []  # (p, removed_mask)
            total_removed = 0
            Nt = int(L.NB[t])
            for p in nb_rows[q]:
                p = int(p)
                mp = int(state[p])
                rem = mp & Nt
                if rem:
                    changes.append((p, rem))
                    total_removed += rem.bit_count()
            remq = mq & Nt  # includes t if present, but t absent here
            if remq:
                total_removed += remq.bit_count()
            delta = 1 - total_removed
            if delta >= 0 or rng.random() < math.exp(delta / T):
                # apply
                for p, rem in changes:
                    state[p] &= ~np.int64(rem)
                    for u in range(7):
                        if (rem >> u) & 1:
                            c[nb_rows[p], u] -= 1
                if remq:
                    state[q] &= ~np.int64(remq)
                    for u in range(7):
                        if (remq >> u) & 1:
                            c[nb_rows[q], u] -= 1
                state[q] |= np.int64(1 << t)
                c[nb_rows[q], t] += 1
                M += delta
                accepted += 1
                since_improve += 1
                if M > best_M:
                    best_M = M
                    best_state = state.copy()
                    log["improvements"].append({
                        "move": moves, "M": best_M,
                        "elapsed": round(time.time() - t0, 3),
                        "T": T, "cycle": cycle})
                    print("IMPROVED M=%d at move %d t=%.1fs T=%.3f" %
                          (best_M, moves, time.time() - t0, T), flush=True)
                    # save witness immediately
                    st = {i: int(best_state[i]) for i in range(D5N) if best_state[i]}
                    pts = L.state_to_points(st)
                    assert len(pts) == best_M
                    ok, msg = L.verify_points(pts, 6)
                    assert ok, msg
                    wit = {
                        "witness_id": "pod1-d6-M%d-lq-p1-w15-sa-v1" % best_M,
                        "kind": "discrete_z7",
                        "d": 6,
                        "claimed_M": best_M,
                        "points": [list(p) for p in pts],
                        "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w15",
                                   "method": "compressed 5D-prefix/1D-tail single-point simulated annealing"},
                        "notes": ("Exact 0-conflict integer points in Z7^6 from SA in compressed "
                                  "prefix/tail representation; "
                                  + ("intermediate record above 1120, NOT beating certified baseline (needs M>=1198)."
                                     if best_M < 1198 else "beats certified-baseline threshold M=1198; needs independent red-team confirmation.")),
                    }
                    with open(os.path.join(HERE, "witness_d6_M%d.json" % best_M), "w", encoding="utf-8") as fh:
                        json.dump(wit, fh)
                    since_improve = 0
            if time.time() - last_log > 15.0:
                last_log = time.time()
                print("t=%.1fs moves=%d acc=%d M=%d best=%d T=%.3f" %
                      (time.time() - t0, moves, accepted, M, best_M, T), flush=True)
        # end cycle: if stuck far below best, restart from best with prob or always
        log["cycles"].append({
            "cycle": cycle, "moves": moves, "accepted": accepted,
            "M_end": M, "M_best": best_M, "elapsed": round(time.time() - t0, 3)})
        print("cycle %d end: moves=%d acc=%d M=%d best=%d t=%.1fs" %
              (cycle, moves, accepted, M, best_M, time.time() - t0), flush=True)
        # restart from best state each cycle (recompute c)
        state = best_state.copy()
        M = best_M
        c = compute_c(state, nbrs)
        since_improve = 0

    log["moves"] = moves
    log["accepted"] = accepted
    log["elapsed"] = round(time.time() - t0, 3)
    log["M_end"] = M
    log["M_best"] = best_M
    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(log, fh, indent=2)
    print("DONE moves=%d acc=%d best=%d elapsed=%.1f" % (moves, accepted, best_M, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
