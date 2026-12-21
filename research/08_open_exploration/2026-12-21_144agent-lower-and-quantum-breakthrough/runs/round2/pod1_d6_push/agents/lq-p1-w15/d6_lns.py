#!/usr/bin/env python3
"""LNS / plateau search in the compressed 5D-prefix / 1D-tail representation
of Z_7^6 codes, starting from the M=1120 witness.

State: state[p] = 7-bit independent set T_p of tail values for each of the
7^5=16807 prefixes p=(x1..x5).  A prefix p can choose any T subset of the
allowed tail mask ALLOWED(p) = FULL7 ^ OR_{q close p, q!=p} U[q], where
U[q] = OR_{t in T_q} NB[t] (closed neighborhood in C7).
"""
import argparse
import collections
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import d6_lift_lib as L
import numpy as np

HERE = L.HERE
D5N = L.D5N
FULL7 = L.FULL7
POWERS5 = L.POWERS5
OFFS5 = L.OFFS5

# Precompute best independent tail set for each 7-bit allowed mask.
BEST_MASK = [0] * 128
BEST_SIZE = [0] * 128
OPTIMAL_MASKS = [[] for _ in range(128)]
for _a in range(128):
    _best = 0
    _opts = []
    for _m in L.INDEP7:
        if _m & ~_a == 0:
            s = _m.bit_count()
            if s > _best:
                _best = s
                _opts = [_m]
            elif s == _best:
                _opts.append(_m)
    BEST_MASK[_a] = _opts[0] if _opts else 0
    BEST_SIZE[_a] = _best
    OPTIMAL_MASKS[_a] = _opts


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


def tail_U(mask):
    u = 0
    m = mask
    while m:
        lb = m & -m
        t = lb.bit_length() - 1
        m ^= lb
        u |= L.NB[t]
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
        return FULL7 ^ Fm

    def set_tail(self, p, mask):
        self.total += mask.bit_count() - int(self.state[p]).bit_count()
        self.state[p] = mask
        self.U[p] = tail_U(mask)

    def release(self, plist):
        for p in plist:
            if self.state[p]:
                self.set_tail(p, 0)

    def greedy_insert(self, p, rng=None):
        a = self.allowed(p)
        if a == 0:
            return 0
        if rng is not None and rng.random() < 0.30:
            # choose uniformly among optimal independent sets sometimes
            opts = OPTIMAL_MASKS[a]
            cells = rng.choice(opts)
        else:
            cells = BEST_MASK[a]
        if cells:
            self.set_tail(p, cells)
        return BEST_SIZE[a] if cells else 0

    def to_points(self):
        return L.state_to_points(self.state)


def ball_prefixes(center, r):
    cd = np.array(L.decode_prefix(center), dtype=np.int64)
    out = []
    for da in range(-r, r + 1):
        for db in range(-r, r + 1):
            for dc in range(-r, r + 1):
                for dd in range(-r, r + 1):
                    for de in range(-r, r + 1):
                        out.append(int(
                            (((cd[0] + da) % 7) * 7 ** 4 + ((cd[1] + db) % 7) * 7 ** 3 +
                             ((cd[2] + dc) % 7) * 7 ** 2 + ((cd[3] + dd) % 7) * 7 +
                             ((cd[4] + de) % 7))))
    return out


def save_witness(state, M, method, path):
    pts = state.to_points()
    assert len(pts) == M
    ok, msg = L.verify_points(pts, 6)
    assert ok, msg
    wit = {
        "witness_id": "pod1-d6-M%d-lq-p1-w15-v1" % M,
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w15",
            "method": method,
        },
        "notes": ("Exact 0-conflict integer points in Z7^6, obtained in the compressed "
                  "5D-prefix / 1D-tail representation (tail coordinate x0) from the "
                  "M=1120 start witness. " + (
                      "Intermediate record above 1120; NOT beating certified baseline (needs M>=1198)."
                      if M < 1198 else "Beats certified-baseline threshold M=1198; requires independent red-team confirmation.")),
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(wit, fh)
    return wit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--iters", type=int, default=5000)
    ap.add_argument("--max-seconds", type=float, default=300.0)
    ap.add_argument("--mode", default="mixed")
    ap.add_argument("--out", default="d6_lns_log.json")
    ap.add_argument("--witness-prefix", default="witness_d6")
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
        state = State(nbrs, init_state)
    else:
        init_state, _, _ = L.load_start_state()
        state = State(nbrs, init_state)
    best = state.clone()
    M0 = state.total
    log = {"M0": M0, "M_best": M0, "iters": 0, "improvements": [],
           "mode": args.mode, "seed": args.seed}
    print("start M=%d active=%d" % (M0, int((state.state > 0).sum())), flush=True)

    it = 0
    since_improve = 0
    while it < args.iters and time.time() - t0 < args.max_seconds:
        it += 1
        trial = state.clone()
        mode = args.mode
        if mode == "mixed":
            mode = rng.choices(
                ["ball1", "ball2", "blockers", "active_random", "cluster", "gibbs"],
                weights=[20, 12, 28, 14, 18, 8])[0]
        if mode == "gibbs":
            # single-prefix random moves, sometimes non-maximal (SA-like)
            act = np.nonzero(state.state)[0]
            p = int(rng.choice(act))
            a = state.allowed(p)
            old = int(state.state[p])
            # random independent subset of allowed, biased larger
            opts = OPTIMAL_MASKS[a]
            r = rng.random()
            if r < 0.55 and opts:
                new = rng.choice(opts)
            elif r < 0.85:
                # random independent set of allowed
                allopts = [m for m in L.INDEP7 if m & ~a == 0]
                new = rng.choice(allopts)
            else:
                new = 0
            if new == old:
                continue
            delta = new.bit_count() - old.bit_count()
            T = max(0.15, 0.9 * (1 - since_improve / 3000.0))
            if delta >= 0 or rng.random() < pow(2.718281828, delta / T):
                trial.set_tail(p, new)
        else:
            act = np.nonzero(state.state)[0]
            if mode == "ball1":
                c = int(rng.choice(act))
                ballp = ball_prefixes(c, 1)
                R = [p for p in ballp if state.state[p]]
                cand = ballp[:]
                rng.shuffle(cand)
            elif mode == "ball2":
                c = int(rng.choice(act))
                ballp = ball_prefixes(c, 2)
                R = [p for p in ballp if state.state[p]]
                inact = [p for p in ballp if state.state[p] == 0]
                rng.shuffle(inact)
                cand = R[:] + inact[:rng.randint(0, 80)]
                rng.shuffle(cand)
            elif mode == "blockers":
                while True:
                    q = rng.randrange(D5N)
                    if state.state[q] == 0:
                        break
                blockers = [int(x) for x in nbrs[q] if state.state[x]]
                R = blockers
                cand = blockers + [q]
                inact_nbr = [int(x) for x in nbrs[q] if state.state[x] == 0]
                rng.shuffle(inact_nbr)
                cand += inact_nbr[:rng.randint(0, 12)]
                rng.shuffle(cand)
            elif mode == "active_random":
                k = rng.randint(1, 12)
                R = [int(x) for x in rng.sample(list(act), min(k, len(act)))]
                cand = R[:]
                rng.shuffle(cand)
            elif mode == "cluster":
                # release active prefixes within radius 1 of a random active
                # prefix AND one random neighbor direction; add inactive ball pts
                c = int(rng.choice(act))
                ballp = ball_prefixes(c, 1)
                R = [p for p in ballp if state.state[p]]
                if R:
                    R = rng.sample(R, max(1, int(len(R) * rng.uniform(0.4, 1.0))))
                cand = R[:] + [p for p in ballp if state.state[p] == 0 and rng.random() < 0.3]
                rng.shuffle(cand)
            else:
                raise ValueError(mode)
            for p in R:
                if trial.state[p]:
                    trial.set_tail(p, 0)
            for p in cand:
                if trial.state[p]:
                    continue
                trial.greedy_insert(p, rng=rng)
        if trial.total > state.total:
            state = trial
            since_improve = 0
            if state.total > best.total:
                best = state.clone()
                log["M_best"] = best.total
                log["improvements"].append({
                    "iter": it, "M": best.total, "mode": mode,
                    "elapsed": round(time.time() - t0, 3)})
                print("IMPROVED M=%d at iter %d mode %s t=%.1fs" %
                      (best.total, it, mode, time.time() - t0), flush=True)
                save_witness(best, best.total,
                             "compressed 5D-prefix/1D-tail LNS (%s)" % mode,
                             os.path.join(HERE, "%s_M%d.json" % (args.witness_prefix, best.total)))
        elif trial.total == state.total and rng.random() < 0.25:
            state = trial
        else:
            since_improve += 1
        if it % 1000 == 0:
            log["iters"] = it
            log["elapsed"] = round(time.time() - t0, 3)
            print("iter %d cur=%d best=%d t=%.1fs" % (it, state.total, best.total, time.time() - t0), flush=True)
        if since_improve > 6000:
            state = best.clone()
            since_improve = 0

    log["iters"] = it
    log["elapsed"] = round(time.time() - t0, 3)
    log["M_final"] = state.total
    log["M_best"] = best.total
    with open(os.path.join(HERE, args.out), "w", encoding="utf-8") as fh:
        json.dump(log, fh, indent=2)
    print("DONE iters=%d best=%d elapsed=%.1f" % (it, best.total, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
