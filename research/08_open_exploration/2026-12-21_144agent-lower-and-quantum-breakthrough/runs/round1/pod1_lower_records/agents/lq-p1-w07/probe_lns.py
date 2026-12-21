"""Probe LNS ruin-and-recreate on the d6 M=1118 seed."""
import time
import numpy as np
from z7core import Core, load_points, SEED_D6, flatten, unflatten


def greedy_fill(core, F, rng, trials=3):
    """Randomized greedy independent set inside currently free pool F."""
    best = []
    N = core.N
    lcnt = np.zeros(N, dtype=np.int16)
    for _ in range(trials):
        lcnt[:] = 0
        order = rng.permutation(F)
        T = []
        for u in order:
            if lcnt[u] == 0:
                T.append(int(u))
                idx = core.nbr_indices(int(u))
                lcnt[idx] += 1
        if len(T) > len(best):
            best = T
    return best


def main():
    rng = np.random.default_rng(20261221)
    core = Core(6)
    core.populate(load_points(SEED_D6, 6))
    print("start", len(core.S))
    for k in [2, 3, 4, 6, 8, 12, 16, 20, 30]:
        fs = []
        gains = []
        accepts = 0
        t0 = time.time()
        iters = 50
        for it in range(iters):
            R = rng.choice(core.S, size=k, replace=False).tolist()
            for v in R:
                core.remove(v)
            F = core.free_vertices()
            fs.append(len(F))
            T = greedy_fill(core, F, rng, trials=2)
            g = len(T) - k
            gains.append(g)
            if g > 0:
                print("  IMPROVEMENT at k", k, "it", it, "new size", len(core.S) + g, "F", len(F), "T", len(T))
            if g >= 0:
                for u in T:
                    core.add(unflatten(u, 6))
                accepts += 1
            else:
                for v in R:
                    core.add(unflatten(v, 6))
        print(f"k={k} iters={iters} F(min/mean/max)={min(fs)}/{np.mean(fs):.1f}/{max(fs)} "
              f"gains={sorted(gains)} accepts={accepts} size={len(core.S)} t={time.time()-t0:.2f}")


if __name__ == "__main__":
    main()
