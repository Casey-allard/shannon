"""Randomised large-neighbourhood search for Z7^6 independent sets starting
from the M=1118 seed.  Every new best set is exact-verified (two methods) and
written to disk immediately.

Moves:
  * ball(v): remove R = S cap N[v] (the blockers of a sampled vertex v), then
    greedily refill the unlocked candidates;
  * rand(k): remove k random points of S, greedily refill;
  * local(v,k): remove blockers of v plus k random extra S-points, refill.
Sideways moves (size unchanged) are accepted to diffuse on the plateau.
"""
import argparse, itertools, json, os, random, sys, time
import numpy as np
import common

D6 = 6
N = 7 ** D6
W = (7 ** np.arange(D6)).astype(np.int64)
OFFS = np.array(list(itertools.product((-1, 0, 1), repeat=D6)), dtype=np.int64)  # 729 x 6
DIG = np.empty((N, D6), dtype=np.int8)
for j in range(D6):
    DIG[:, j] = (np.arange(N) // (7 ** j)) % 7
# neighbour index table per vertex is computed on the fly
def nbrs_of(v):
    return (((DIG[v].astype(np.int64) + OFFS) % 7) @ W)

class State:
    def __init__(self, idxs):
        self.count = np.zeros(N, dtype=np.int16)
        self.S = set(int(v) for v in idxs)
        for v in self.S:
            self.count[nbrs_of(v)] += 1
    def remove(self, R):
        for v in R:
            self.count[nbrs_of(v)] -= 1
            self.S.discard(v)
    def add(self, I):
        for v in I:
            self.count[nbrs_of(v)] += 1
            self.S.add(v)

class RNG:
    def __init__(self, seed):
        self.r = random.Random(seed)
        self.np = np.random.default_rng(seed)

def greedy_refill(count, st_rng, tries=4, mode="rand"):
    """Find a large independent set among free vertices (count == 0)."""
    C = np.nonzero(count == 0)[0]
    if len(C) == 0:
        return []
    avail = np.zeros(N, dtype=bool)
    avail[C] = True
    best = []
    deg = None
    for t in range(tries):
        if mode == "deg" and deg is None:
            deg = np.zeros(N, dtype=np.int32)
            # degree in induced free graph (closed-neighbour count - 1)
            for v in C:
                deg[v] = 75
            # proper computation below
            d = np.zeros(N, dtype=np.int32)
            cntC = np.zeros(N, dtype=np.int16)
            for v in C:
                cntC[nbrs_of(v)] += 1
            deg = cntC
        av = avail.copy()
        I = []
        if t == 0 and mode in ("deg", "degmax"):
            if mode == "deg":
                order = C[np.argsort(deg[C], kind="stable")]
            else:
                order = C[np.argsort(-deg[C], kind="stable")]
        else:
            order = st_rng.np.permutation(C)
        for v in order:
            if av[v]:
                I.append(int(v))
                av[nbrs_of(v)] = False
        if len(I) > len(best):
            best = I
        if t >= 1 and len(best) > 0:
            # early stop after a few random tries
            pass
    return best

def idx_to_pts(idxs):
    return DIG[np.array(list(idxs), dtype=np.int64)].astype(np.int64).tolist()

def verify_idx(idxs):
    pts = idx_to_pts(idxs)
    v = common.verify_two_methods(pts, 6)
    assert v["both_ok"], v
    return v, pts

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--iters", type=int, default=5000)
    ap.add_argument("--time", type=float, default=120.0)
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--tag", type=str, default="lns")
    ap.add_argument("--start", type=str, default=None)
    args = ap.parse_args()

    rng = RNG(args.seed)
    if args.start and os.path.exists(args.start):
        pts = np.loadtxt(args.start, dtype=np.int64)
    else:
        pts = common.load_seed(6)
    idxs = [int(v) for v in common.point_index(pts, 6)]
    idxs = list(dict.fromkeys(idxs))
    st = State(idxs)
    M0 = len(st.S)
    best_M = M0
    best_S = set(st.S)
    print(f"start M={M0} seed={args.seed} iters={args.iters} time={args.time}", flush=True)
    t0 = time.time()
    it = 0
    accepted = 0
    sideways = 0
    for it in range(1, args.iters + 1):
        if time.time() - t0 > args.time:
            print("time budget reached", flush=True)
            break
        # sample move type
        u = rng.r.random()
        Sset = st.S
        Sarr = np.fromiter(Sset, dtype=np.int64)
        if u < 0.55:
            # ball move: sample a vertex v with small blocker count (not in S)
            # rejection sample from count==2..6
            for _ in range(30):
                v = int(rng.np.integers(0, N))
                if st.count[v] >= 2 and st.count[v] <= 9:
                    break
            nb = nbrs_of(v)
            R = [int(x) for x in nb if int(x) in Sset]
            if not R:
                continue
        elif u < 0.85:
            k = rng.r.randint(args.kmin, args.kmax)
            k = min(k, len(Sarr))
            R = [int(x) for x in rng.np.choice(Sarr, size=k, replace=False)]
        else:
            # local: blockers of a low-count vertex plus extra random
            for _ in range(20):
                v = int(rng.np.integers(0, N))
                if 2 <= st.count[v] <= 12:
                    break
            nb = nbrs_of(v)
            R = [int(x) for x in nb if int(x) in Sset]
            k = rng.r.randint(1, max(2, args.kmax // 2))
            extra = [int(x) for x in Sarr if int(x) not in set(R)]
            if extra:
                kk = min(k, len(extra))
                R += rng.r.sample(extra, kk)
        if not R:
            continue
        R = list(dict.fromkeys(R))
        st.remove(R)
        mode = "rand" if rng.r.random() < 0.8 else "deg"
        I = greedy_refill(st.count, rng, tries=3 if mode == "rand" else 2, mode=mode)
        if len(I) >= len(R):
            st.add(I)
            accepted += 1
            if len(I) > len(R):
                sideways += 1
                cur = len(st.S)
                print(f"iter {it} GAIN {len(R)} -> {len(I)}  M={cur}  t={time.time()-t0:.1f}s", flush=True)
                if cur > best_M:
                    best_M = cur
                    best_S = set(st.S)
                    v, pts = verify_idx(best_S)
                    out = os.path.join(common.ROOT, "output", f"lns_{args.tag}_M{best_M}.txt")
                    np.savetxt(out, np.array(pts, dtype=np.int64), fmt="%d")
                    print(f"  saved {out} sha={v['sha256'][:16]}", flush=True)
            else:
                sideways += 1
        else:
            st.add(R)   # rollback (I not added yet)
        if it % 500 == 0:
            print(f"iter {it} M={len(st.S)} best={best_M} acc={accepted} gain={sideways} t={time.time()-t0:.1f}s", flush=True)
    print(f"done iters={it} best_M={best_M} accepted={accepted} gains={sideways} time={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
