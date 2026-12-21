#!/usr/bin/env python3
"""Large-neighborhood / greedy re-optimization search in the compressed
prefix(5D)-tail(2D) representation of Z_7^7 codes.

State: state[p] = 49-bit independent set T_p of C7^2 tails for each of the
7^5 = 16807 five-dimensional prefixes p.  U[p] = union of closed tail
neighborhoods NB_TAIL[t], t in T_p.  For a prefix p, the currently allowed
tail cells are ALL ^ OR_{q close p, q != p} U[q].
"""
import argparse
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lift_lib as L
import numpy as np

HERE = L.HERE
D5N = L.D5N
FULL = L.FULL49

POWERS5 = np.array([7 ** 4, 7 ** 3, 7 ** 2, 7, 1], dtype=np.int64)
OFFS5 = np.array(L._OFFSETS5, dtype=np.int16)  # (242,5)


def build_nbrs():
    idx = np.arange(D5N, dtype=np.int64)
    digits = np.empty((D5N, 5), dtype=np.int64)
    for k in range(4, -1, -1):
        digits[:, k] = (idx // (7 ** (4 - k))) % 7
    # (16807,242)
    nbrs = np.empty((D5N, len(OFFS5)), dtype=np.int32)
    for j, off in enumerate(OFFS5):
        nd = (digits + off) % 7
        nbrs[:, j] = (nd * POWERS5).sum(axis=1)
    return nbrs


def tail_U(mask):
    u = 0
    m = mask
    while m:
        lb = m & -m
        t = lb.bit_length() - 1
        m ^= lb
        u |= L.NB_TAIL[t]
    return u


class State:
    def __init__(self, nbrs, initial=None):
        self.nbrs = nbrs
        self.state = np.zeros(D5N, dtype=np.int64)
        self.U = np.zeros(D5N, dtype=np.int64)
        self.total = 0
        if initial:
            for p, m in initial.items():
                self.state[p] = m
                self.U[p] = tail_U(m)
                self.total += m.bit_count()

    def clone(self):
        s = State(self.nbrs)
        s.state = self.state.copy()
        s.U = self.U.copy()
        s.total = self.total
        return s

    def allowed(self, p):
        Fm = int(np.bitwise_or.reduce(self.U[self.nbrs[p]]))
        a = FULL ^ Fm
        # a is bounded 49 bits; Fm may include extra? U only 49 bits so xor ok
        return a

    def set_tail(self, p, mask):
        self.total += mask.bit_count() - int(self.state[p]).bit_count()
        self.state[p] = mask
        self.U[p] = tail_U(mask)

    def release(self, plist):
        for p in plist:
            if self.state[p]:
                self.set_tail(p, 0)

    def try_insert_greedy(self, p, rng=None, randomized=False):
        a = self.allowed(p)
        if a == 0:
            return 0
        sz, cells = L.max_independent_allowed(a)
        if rng is not None and randomized and sz > 0:
            # With small probability pick a random-subset independent set
            # (still maximal-ish); usually exact MIS.
            if rng.random() < 0.25:
                cells = random_independent_subset(a, rng)
                sz = cells.bit_count()
        if sz:
            self.set_tail(p, cells)
        return sz

    def to_points(self):
        return L.state_to_points(self.state)


def random_independent_subset(allowed, rng):
    """Greedy random independent set in the subgraph induced on allowed."""
    m = allowed
    out = 0
    while m:
        # random vertex; bias: choose among first few? simple random order
        bits = [i for i in range(49) if (m >> i) & 1]
        v = rng.choice(bits)
        lb = 1 << v
        out |= lb
        m &= ~L.NB_TAIL[v]
    return out


def ball_prefixes(center, r):
    """All 5D prefixes within Chebyshev distance r of center (r=1 or 2)."""
    cd = np.array(L.decode_prefix(center), dtype=np.int16)
    ds = range(-r, r + 1)
    out = []
    for da in ds:
        for db in ds:
            for dc in ds:
                for dd in ds:
                    for de in ds:
                        q = (((cd[0] + da) % 7) * 7 ** 4 + ((cd[1] + db) % 7) * 7 ** 3 +
                             ((cd[2] + dc) % 7) * 7 ** 2 + ((cd[3] + dd) % 7) * 7 +
                             ((cd[4] + de) % 7))
                        out.append(int(q))
    return out


def verify_points(pts, d=7):
    """Exact check: duplicates and pairwise conflicts (chunked)."""
    if len(set(pts)) != len(pts):
        return False, "duplicates"
    arr = np.array(pts, dtype=np.int16)
    if arr.shape[1] != d or arr.min() < 0 or arr.max() > 6:
        return False, "bad coordinate range"
    N = len(pts)
    for start in range(0, N, 256):
        blk = arr[start:start + 256]
        diff = np.abs(blk[:, None, :] - arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        bad = np.all(diff <= 1, axis=2)
        for i in range(blk.shape[0]):
            bad[i, start + i] = False
        if bad.any():
            return False, "conflict in chunk %d" % start
    return True, "ok"


def save_witness(state, M, method, path):
    pts = state.to_points()
    assert len(pts) == M
    ok, msg = verify_points(pts)
    assert ok, msg
    wit = {
        "witness_id": "pod1-d7-M%d-lq-p1-w15-v1" % M,
        "kind": "discrete_z7",
        "d": 7,
        "claimed_M": M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w15",
            "method": method,
        },
        "notes": ("Verified 0-conflict integer points in Z7^7. "
                  + ("Intermediate integer record above seed 3686; NOT beating certified baseline (needs M>=3904)."
                     if M < 3904 else "Beats certified baseline threshold M=3904; requires independent red-team check.")),
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(wit, fh)
    return wit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--iters", type=int, default=2000)
    ap.add_argument("--mode", default="mixed")
    ap.add_argument("--max-seconds", type=float, default=600.0)
    ap.add_argument("--out", default="lns_log.json")
    ap.add_argument("--witness-prefix", default="witness_d7")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    t0 = time.time()
    nbrs = build_nbrs()
    state = State(nbrs, L.load_d7_seed())
    best = state.clone()
    M0 = state.total
    log = {"M0": M0, "M_best": M0, "iters": 0, "improvements": [],
           "mode": args.mode, "seed": args.seed}
    print("start M=%d" % M0, flush=True)

    active = np.nonzero(state.state)[0]
    it = 0
    while it < args.iters and time.time() - t0 < args.max_seconds:
        it += 1
        trial = state.clone()
        mode = args.mode
        if mode == "mixed":
            mode = rng.choice(["ball1", "ball2", "blockers", "active_random"])
        if mode == "ball1":
            c = int(rng.choice(np.nonzero(state.state)[0]))
            ballp = ball_prefixes(c, 1)
            R = [p for p in ballp if state.state[p]]
            # candidate includes all prefixes in ball (active and inactive)
            cand = ballp[:]
            rng.shuffle(cand)
        elif mode == "ball2":
            c = int(rng.choice(np.nonzero(state.state)[0]))
            ballp = ball_prefixes(c, 2)
            R = [p for p in ballp if state.state[p]]
            inact = [p for p in ballp if state.state[p] == 0]
            rng.shuffle(inact)
            cand = R[:] + inact[:rng.randint(0, 60)]
            rng.shuffle(cand)
        elif mode == "blockers":
            # choose random inactive prefix; release its active neighbors
            while True:
                q = rng.randrange(D5N)
                if state.state[q] == 0:
                    break
            blockers = [int(x) for x in nbrs[q] if state.state[x]]
            R = blockers
            cand = blockers + [q]
            # also include a few inactive neighbors of q
            inact_nbr = [int(x) for x in nbrs[q] if state.state[x] == 0]
            rng.shuffle(inact_nbr)
            cand += inact_nbr[:rng.randint(0, 8)]
            rng.shuffle(cand)
        elif mode == "active_random":
            k = rng.randint(1, 8)
            act = list(np.nonzero(state.state)[0])
            R = [int(x) for x in rng.sample(act, k)]
            cand = R[:]
            rng.shuffle(cand)
        else:
            raise ValueError(mode)
        # release R
        for p in R:
            if trial.state[p]:
                trial.set_tail(p, 0)
        # random greedy reinsertion
        for p in cand:
            if trial.state[p]:
                continue
            trial.try_insert_greedy(p, rng=rng, randomized=True)
        if trial.total > state.total:
            # accept improving or equal sometimes for plateau moves
            state = trial
            if state.total > best.total:
                best = state.clone()
                log["M_best"] = best.total
                log["improvements"].append({
                    "iter": it, "M": best.total, "mode": mode,
                    "elapsed": round(time.time() - t0, 3)})
                print("IMPROVED M=%d at iter %d mode %s t=%.1fs" %
                      (best.total, it, mode, time.time() - t0), flush=True)
                wit = save_witness(best, best.total, "compressed prefix-tail LNS (%s)" % mode,
                                   os.path.join(HERE, "%s_M%d.json" % (args.witness_prefix, best.total)))
                # keep latest file as witness_d7_Mxxx.json
        elif trial.total == state.total and rng.random() < 0.3:
            state = trial
        # occasionally restart from best on long stagnation
        if it % 500 == 0:
            log["iters"] = it
            log["elapsed"] = round(time.time() - t0, 3)
            print("iter %d cur=%d best=%d t=%.1fs" % (it, state.total, best.total, time.time() - t0), flush=True)
        # Reset to best if state drifted much below
        if state.total < best.total - 30 and rng.random() < 0.02:
            state = best.clone()

    log["iters"] = it
    log["elapsed"] = round(time.time() - t0, 3)
    log["M_final"] = state.total
    log["M_best"] = best.total
    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(log, fh, indent=2)
    print("DONE iters=%d best=%d elapsed=%.1f" % (it, best.total, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
