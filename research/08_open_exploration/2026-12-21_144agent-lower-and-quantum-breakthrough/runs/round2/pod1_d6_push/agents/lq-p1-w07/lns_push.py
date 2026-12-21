"""LNS / plateau search from the d6 M=1120 witness (lq-p1-w07, Round 2).

Adapted from the R1 successful LNS move mix (ball / random / local moves) and
augmented with exact-MIS refill on small freed pools, immediate WITNESS_FORMAT
checkpointing, two-method exact verification, and SHA-256 receipts.
"""
import argparse
import hashlib
import json
import random
import time
from pathlib import Path

import numpy as np

from z7core import Core, unflatten, verify_direct, verify_bitmask
from lns_exact_probe import max_independent

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
D = 6


def flatten_pts(pts):
    v = 0
    out = []
    for p in pts:
        out.append(p[0] + 7 * (p[1] + 7 * (p[2] + 7 * (p[3] + 7 * (p[4] + 7 * p[5])))))
    return out


def load_points(path):
    obj = json.loads(Path(path).read_text())
    return [tuple(int(x) for x in p) for p in obj["points"]]


class State:
    def __init__(self, points):
        self.core = Core(D)
        self.core.populate(points)
        self.cnt = self.core.cnt
        self.c = self.core.contrib  # (6,7,729)
        self.N = self.core.N
        self.S = set(self.core.S)
        self.idx_cache = {}

    def nbr(self, v):
        r = self.idx_cache.get(v)
        if r is not None:
            return r
        p = unflatten(int(v), D)
        c = self.c
        r = c[0, p[0]] + c[1, p[1]] + c[2, p[2]] + c[3, p[3]] + c[4, p[4]] + c[5, p[5]]
        # keep a small bounded cache (neighbourhoods of current selected/free
        # points recur heavily inside one refill)
        if len(self.idx_cache) > 20000:
            self.idx_cache.clear()
        self.idx_cache[v] = r
        return r

    def remove(self, R):
        for v in R:
            self.cnt[self.nbr(v)] -= 1
            self.S.discard(int(v))

    def add(self, I):
        for v in I:
            self.cnt[self.nbr(v)] += 1
            self.S.add(int(v))

    def points(self):
        return [unflatten(v, D) for v in self.S]


def greedy_refill(st, rng, tries=3, mode="rand"):
    cnt = st.cnt
    C = np.flatnonzero(cnt == 0)
    if len(C) == 0:
        return []
    best = []
    deg = None
    if mode == "deg":
        # closed-neighbour free degree for each free vertex
        deg = np.zeros(st.N, dtype=np.int16)
        for v in C:
            deg[st.nbr(int(v))] += 1
    for t in range(tries):
        lcnt = np.zeros(st.N, dtype=np.int16)
        if t == 0 and mode == "deg":
            order = C[np.argsort(deg[C], kind="stable")]
        elif t == 0 and mode == "degmax":
            order = C[np.argsort(-deg[C], kind="stable")]
        else:
            order = rng.permutation(C)
        I = []
        for v in order:
            if lcnt[v] == 0:
                I.append(int(v))
                lcnt[st.nbr(int(v))] += 1
        if len(I) > len(best):
            best = I
    return best


def exact_refill(st, rng, node_limit=30000):
    F = np.flatnonzero(st.cnt == 0)
    if len(F) == 0:
        return []
    T, exact = max_independent(F, D, randomize_rng=rng, node_limit=node_limit)
    return [int(x) for x in T], bool(exact)


def write_witness(points, M, method, extra_notes=""):
    pts = [list(map(int, p)) for p in points]
    wid = f"lq-p1-w07-d6-M{M}-{extra_notes.strip().replace(' ', '-')[:20] or 'lns'}-v1"
    # unique and stable id per M; if file exists update atomically
    obj = {
        "witness_id": f"lq-p1-w07-d6-M{M}-lns-v1",
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": pts,
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w07",
            "method": method,
        },
        "notes": extra_notes,
    }
    out = HERE / f"witness_d6_M{M}.json"
    out.write_text(json.dumps(obj, indent=2) + "\n")
    h = hashlib.sha256(out.read_bytes()).hexdigest()
    (HERE / f"witness_d6_M{M}.json.sha256").write_text(f"{h}  {out.name}\n")
    return out, h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--iters", type=int, default=100000)
    ap.add_argument("--time", type=float, default=600.0)
    ap.add_argument("--tag", type=str, default="s")
    ap.add_argument("--start", type=str, default=None)
    ap.add_argument("--exact-cap", type=int, default=28)
    ap.add_argument("--log-every", type=int, default=500)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    prng = random.Random(args.seed)
    start_path = Path(args.start) if args.start else START
    pts = load_points(start_path)
    st = State(pts)
    M0 = len(st.S)
    best_M = M0
    best_pts = st.points()
    logdir = HERE / "logs"
    logdir.mkdir(exist_ok=True)
    logpath = logdir / f"lns_{args.tag}_s{args.seed}.txt"
    logf = open(logpath, "w")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    log(f"start M={M0} seed={args.seed} iters={args.iters} time={args.time} start={start_path.name}")
    t0 = time.time()
    accepted = 0
    gains = 0
    sideways = 0
    exact_used = 0
    slice_moves = 0
    for it in range(1, args.iters + 1):
        if time.time() - t0 > args.time:
            log("time budget reached")
            break
        u = prng.random()
        Sarr = np.fromiter(st.S, dtype=np.int64)
        if len(Sarr) == 0:
            break
        move = ""
        if u < 0.55:
            # ball move on a low-blocker vertex
            v = int(rng.integers(0, st.N))
            for _ in range(30):
                cv = int(st.cnt[v])
                if 2 <= cv <= 9:
                    break
                v = int(rng.integers(0, st.N))
            nb = st.nbr(v)
            R = [int(x) for x in nb if int(x) in st.S]
            if not R:
                continue
            move = "ball"
        elif u < 0.85:
            k = prng.randint(4, 40)
            k = min(k, len(Sarr))
            R = [int(x) for x in rng.choice(Sarr, size=k, replace=False)]
            move = "rand"
        elif u < 0.995:
            v = int(rng.integers(0, st.N))
            for _ in range(20):
                cv = int(st.cnt[v])
                if 2 <= cv <= 12:
                    break
                v = int(rng.integers(0, st.N))
            nb = st.nbr(v)
            R = [int(x) for x in nb if int(x) in st.S]
            Rset = set(R)
            extra = [int(x) for x in Sarr if int(x) not in Rset]
            if extra:
                kk = min(prng.randint(1, 20), len(extra))
                R += [int(x) for x in rng.choice(np.array(extra, dtype=np.int64), size=kk, replace=False)]
            if not R:
                continue
            move = "local"
        else:
            # occasional full slice removal (coordinate 0..5, value 0..6)
            j = prng.randint(0, 5)
            a = prng.randint(0, 6)
            R = []
            for v in Sarr:
                p = unflatten(int(v), D)
                if p[j] == a:
                    R.append(int(v))
            if not R:
                continue
            move = "slice"
            slice_moves += 1
        if not R:
            continue
        R = list(dict.fromkeys(R))
        st.remove(R)
        F = np.flatnonzero(st.cnt == 0)
        nF = len(F)
        I = None
        if nF <= args.exact_cap:
            I, exact_flag = exact_refill(st, rng, node_limit=30000)
            if exact_flag:
                exact_used += 1
        if I is None:
            mode = "rand" if prng.random() < 0.8 else "deg"
            I = greedy_refill(st, rng, tries=3 if mode == "rand" else 2, mode=mode)
        if len(I) >= len(R):
            st.add(I)
            accepted += 1
            if len(I) > len(R):
                gains += 1
                cur = len(st.S)
                log(f"iter {it} GAIN [{move}] {len(R)} -> {len(I)} F={nF} M={cur} t={time.time()-t0:.1f}s")
                if cur > best_M:
                    pts_now = st.points()
                    vd = verify_direct(pts_now, D)
                    if not vd[0]:
                        log(f"ERROR direct verify failed: {vd}")
                        raise SystemExit(1)
                    vb = verify_bitmask(pts_now, D)
                    if not vb[0]:
                        log(f"ERROR bitmask verify failed: {vb}")
                        raise SystemExit(1)
                    best_M = cur
                    best_pts = pts_now
                    out, h = write_witness(pts_now, cur, "LNS from M=1120 seed (" + move + ")",
                                           f"seed={args.seed} iter={it} tag={args.tag} move={move}")
                    log(f"  NEW BEST M={cur} saved {out.name} sha256={h[:16]}.. verify_direct={vd[1]} verify_bitmask={vb[1]}")
            else:
                sideways += 1
        else:
            st.add(R)
        if it % args.log_every == 0:
            log(f"iter {it} M={len(st.S)} best={best_M} acc={accepted} gains={gains} "
                f"sideways={sideways} exact={exact_used} slices={slice_moves} t={time.time()-t0:.1f}s")
    log(f"done iters={it} best_M={best_M} accepted={accepted} gains={gains} "
        f"sideways={sideways} exact={exact_used} slices={slice_moves} time={time.time()-t0:.1f}s")
    logf.close()


if __name__ == "__main__":
    main()
