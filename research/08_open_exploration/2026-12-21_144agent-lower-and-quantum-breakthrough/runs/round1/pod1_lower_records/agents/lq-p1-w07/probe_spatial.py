"""Probe structured (spatial / fiber) LNS removals on the d6 M=1118 seed."""
import itertools
import time
import numpy as np
from z7core import Core, load_points, SEED_D6, unflatten
from probe_lns import greedy_fill


def main():
    rng = np.random.default_rng(12345)
    core = Core(6)
    pts = load_points(SEED_D6, 6)
    core.populate(pts)
    def curP():
        return np.array([unflatten(v, 6) for v in core.S], dtype=np.int16)

    # pair-fiber size histogram and probe removing every pair fiber
    print("== pair fibers ==")
    allsizes = []
    best_gain = -10
    for j1, j2 in itertools.combinations(range(6), 2):
        for a in range(7):
            for b in range(7):
                P = curP()
                sel = np.flatnonzero((P[:, j1] == a))
                R = [int(core.S[i]) for i in sel if P[i, j2] == b]
                allsizes.append(len(R))
                if not R:
                    continue
                for v in R:
                    core.remove(v)
                F = core.free_vertices()
                T = greedy_fill(core, F, rng, trials=5)
                g = len(T) - len(R)
                if g > best_gain:
                    best_gain = g
                    print(f" pair fiber ({j1},{j2})=({a},{b}) k={len(R)} F={len(F)} T={len(T)} gain={g}")
                if len(T) >= len(R):
                    for u in T:
                        core.add(unflatten(u, 6))
                else:
                    for v in R:
                        core.add(unflatten(v, 6))
    print("pair fiber sizes min/mean/max", min(allsizes), np.mean(allsizes), max(allsizes),
          "best_gain", best_gain, "size", len(core.S))

    # single-coordinate slices: remove a random subset? first full slice too large except coord0 has min 95.
    # L_inf balls around selected points: all selected within radius r
    print("== L_inf balls around selected points ==")
    for r in [1, 2, 3]:
        sizes = []
        gains = []
        t0 = time.time()
        centers = rng.choice(len(core.S), size=min(100, len(core.S)), replace=False)
        for ci in centers:
            P = curP()
            c = P[ci]
            d = np.abs(P - c).astype(np.int16)
            d = np.minimum(d, 7 - d).max(axis=1)
            R = [int(core.S[i]) for i in np.flatnonzero(d <= r)]
            sizes.append(len(R))
            for v in R:
                core.remove(v)
            F = core.free_vertices()
            T = greedy_fill(core, F, rng, trials=5)
            g = len(T) - len(R)
            gains.append((len(R), len(F), len(T), g))
            if g > 0:
                print(f" IMPROVEMENT ball r={r} center={ci} k={len(R)} F={len(F)} T={len(T)} gain={g}")
            if len(T) >= len(R):
                for u in T:
                    core.add(unflatten(u, 6))
            else:
                for v in R:
                    core.add(unflatten(v, 6))
        print(f"r={r}: k min/mean/max {min(sizes)}/{np.mean(sizes):.1f}/{max(sizes)} "
              f"best gain {max(g[3] for g in gains)} t={time.time()-t0:.2f} size={len(core.S)}")

    # nearest k selected to random selected center under L1 torus metric
    print("== L1 nearest-k neighborhoods ==")
    for k in [8, 12, 16, 24, 32, 48]:
        Fs = []
        gains = []
        t0 = time.time()
        for it in range(80):
            P = curP()
            ci = int(rng.integers(len(core.S)))
            c = P[ci]
            d = np.abs(P - c).astype(np.int16)
            d = np.minimum(d, 7 - d).sum(axis=1)
            order = np.argsort(d, kind="stable")
            R = [int(core.S[i]) for i in order[:k]]
            for v in R:
                core.remove(v)
            F = core.free_vertices()
            Fs.append(len(F))
            T = greedy_fill(core, F, rng, trials=5)
            g = len(T) - len(R)
            gains.append(g)
            if g > 0:
                print(f" IMPROVEMENT L1 k={k} it={it} F={len(F)} T={len(T)} gain={g}")
            if len(T) >= len(R):
                for u in T:
                    core.add(unflatten(u, 6))
            else:
                for v in R:
                    core.add(unflatten(v, 6))
        print(f"k={k}: F mean/max {np.mean(Fs):.1f}/{max(Fs)} best gain {max(gains)} "
              f"gains+ {sum(g > 0 for g in gains)} t={time.time()-t0:.2f} size={len(core.S)}")


if __name__ == "__main__":
    main()
