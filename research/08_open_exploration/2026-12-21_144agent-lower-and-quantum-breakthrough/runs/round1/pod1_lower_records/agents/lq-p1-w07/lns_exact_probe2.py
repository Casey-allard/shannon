"""Exact-MIS LNS probe with bounded node limits and flushed logs."""
import itertools
import sys
import time
import numpy as np
from z7core import Core, load_points, SEED_D6, unflatten
from probe_lns import greedy_fill
from lns_exact_probe import max_independent


def P_cur(core):
    return np.array([unflatten(v, 6) for v in core.S], dtype=np.int16)


def main():
    section = sys.argv[1] if len(sys.argv) > 1 else "small"
    rng = np.random.default_rng(777)
    core = Core(6)
    core.populate(load_points(SEED_D6, 6))

    def try_move(R, rnd=False, greedy_trials=0, exact_cap=40, node_limit=100_000):
        k = len(R)
        for v in R:
            core.remove(v)
        F = core.free_vertices()
        exact = True
        if len(F) <= exact_cap:
            T, exact = max_independent(F, 6, randomize_rng=rng if rnd else None, node_limit=node_limit)
        else:
            T = greedy_fill(core, F, rng, trials=max(3, greedy_trials))
        if greedy_trials:
            Tg = greedy_fill(core, F, rng, trials=greedy_trials)
            if len(Tg) > len(T):
                T = Tg
        g = len(T) - k
        if g >= 0:
            for u in T:
                core.add(unflatten(u, 6))
        else:
            for v in R:
                core.add(unflatten(v, 6))
        return g, len(F), len(T), exact

    if section == "small":
        for k in [1, 2, 3, 4, 6, 8, 12, 16, 20]:
            t0 = time.time()
            gs = []
            fs = []
            offs = []
            for it in range(100):
                R = [int(v) for v in rng.choice(core.S, size=k, replace=False)]
                g, nf, nt, exact = try_move(R)
                gs.append(g); fs.append(nf); offs.append(nt)
            print(f"k={k} gs={sorted(set(gs))} maxF={max(fs)} meanF={np.mean(fs):.1f} maxT={max(offs)} t={time.time()-t0:.2f} size={len(core.S)}", flush=True)
    elif section == "fibers":
        t0 = time.time()
        bestg = -9
        cnt = 0
        for j1, j2 in itertools.combinations(range(6), 2):
            for a in range(7):
                for b in range(7):
                    P = P_cur(core)
                    sel = np.flatnonzero(P[:, j1] == a)
                    sel = sel[P[sel, j2] == b]
                    R = [int(core.S[i]) for i in sel]
                    if not R:
                        continue
                    cnt += 1
                    g, nf, nt, exact = try_move(R, rnd=True, greedy_trials=3, exact_cap=34, node_limit=30_000)
                    if g > bestg:
                        bestg = g
                        print(f" new best gain={g} fiber({j1},{j2})=({a},{b}) k={len(R)} F={nf} T={nt} exact={exact}", flush=True)
                    if cnt % 100 == 0:
                        print("  progress", cnt, "g", g, "best", bestg, "t", round(time.time()-t0,1), flush=True)
        print("pair fibers done t", round(time.time() - t0, 2), "best gain", bestg, "size", len(core.S), flush=True)
    elif section == "kicks":
        t0 = time.time()
        gs = []; ks = []; fs = []
        for it in range(300):
            u = int(rng.integers(core.N))
            if core.cnt[u] == 0:
                core.add(unflatten(u, 6)); gs.append(1); continue
            idx = core.nbr_indices(u)
            R = [int(v) for v in idx if int(v) in core.Sset]
            if len(R) > 60:
                continue
            g, nf, nt, exact = try_move(R, rnd=True, greedy_trials=3, exact_cap=30, node_limit=30_000)
            gs.append(g); ks.append(len(R)); fs.append(nf)
            if g > 0:
                print(" KICK IMPROVEMENT", g, "k", len(R), "F", nf, "T", nt, "size", len(core.S), flush=True)
                break
            if it % 25 == 0:
                print("  kick it", it, "g", g, "k", len(R), "F", nf, "t", round(time.time()-t0,1), flush=True)
        print("kicks: k mean/max", np.mean(ks), max(ks), "F max", max(fs),
              "gain hist", dict(zip(*np.unique(gs, return_counts=True))), "t", round(time.time() - t0, 2),
              "size", len(core.S), flush=True)


if __name__ == "__main__":
    main()
