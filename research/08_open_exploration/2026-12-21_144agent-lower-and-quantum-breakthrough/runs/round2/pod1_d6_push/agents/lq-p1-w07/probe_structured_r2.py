"""Structured exact-MIS destroy-neighborhood probes from the M=1120 witness."""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

from z7core import Core, unflatten, verify_direct
from lns_exact_probe import max_independent

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
D = 6


def load_points(path):
    obj = json.loads(Path(path).read_text())
    return [tuple(int(x) for x in p) for p in obj["points"]]


def greedy_pool(core, rng, trials=5):
    F = core.free_vertices()
    best = []
    for _ in range(trials):
        lcnt = np.zeros(core.N, dtype=np.int16)
        T = []
        for u in rng.permutation(F):
            if lcnt[u] == 0:
                T.append(int(u))
                lcnt[core.nbr_indices(int(u))] += 1
        if len(T) > len(best):
            best = T
    return F, best


def save_candidate(core, method):
    M = len(core.S)
    path = HERE / f"candidate_M{M}.json"
    obj = {
        "witness_id": f"lq-p1-w07-d6-M{M}-structured-v1",
        "kind": "discrete_z7", "d": D, "claimed_M": M,
        "points": [list(p) for p in core.points()],
        "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w07", "method": method},
        "notes": "structured probe candidate",
    }
    path.write_text(json.dumps(obj, indent=2) + "\n")
    print("SAVED", path, flush=True)


def try_move(core, R, rng, exact_cap=36, node_limit=40000, greedy_trials=3, method=""):
    k = len(R)
    for v in R:
        core.remove(v)
    F = core.free_vertices()
    nF = len(F)
    exact = False
    if nF <= exact_cap:
        T, exact = max_independent(F, D, randomize_rng=rng, node_limit=node_limit)
    else:
        _, T = greedy_pool(core, rng, trials=max(3, greedy_trials))
    if greedy_trials:
        _, Tg = greedy_pool(core, rng, trials=greedy_trials)
        if len(Tg) > len(T):
            T = Tg
    g = len(T) - k
    if g >= 0:
        for u in T:
            core.add(unflatten(u, D))
        if g > 0:
            print(f"GAIN {g} method={method} k={k} F={nF} T={len(T)} M={len(core.S)} exact={exact}", flush=True)
            save_candidate(core, method)
    else:
        for v in R:
            core.add(unflatten(v, D))
    return int(g), int(nF), int(len(T)), bool(exact)


def main():
    section = sys.argv[1] if len(sys.argv) > 1 else "fibers"
    rng = np.random.default_rng(11202026)
    pts = load_points(START)
    core = Core(D)
    core.populate(pts)
    print("start", len(core.S), flush=True)

    if section == "fibers":
        t0 = time.time()
        best = -10
        cnt = 0
        for j1, j2 in itertools.combinations(range(D), 2):
            for a in range(7):
                for b in range(7):
                    P = np.array([unflatten(v, D) for v in core.S], dtype=np.int16)
                    sel = np.flatnonzero(P[:, j1] == a)
                    sel = sel[P[sel, j2] == b]
                    R = [int(core.S[i]) for i in sel]
                    if not R:
                        continue
                    cnt += 1
                    g, nf, nt, exact = try_move(core, R, rng, exact_cap=36,
                                                node_limit=40000, greedy_trials=3,
                                                method=f"pairfiber({j1},{j2})=({a},{b})")
                    if g > best:
                        best = g
                        print(f"new best gain={g} fiber({j1},{j2})=({a},{b}) k={len(R)} F={nf} T={nt} exact={exact}", flush=True)
        print(f"pair fibers done nonempty={cnt} best_gain={best} M={len(core.S)} t={time.time()-t0:.2f}s", flush=True)

    elif section == "balls23":
        t0 = time.time()
        # group all nonselected vertices by blocker set R of selected points, for |R| in 2..3
        groups = {}
        N = core.N
        cntarr = core.cnt
        sel_bit = np.zeros(N, dtype=bool)
        sel_bit[core.S] = True
        for v in range(N):
            c = int(cntarr[v])
            if c in (2, 3):
                idx = core.nbr_indices(unflatten(v, D))
                R = tuple(sorted(int(x) for x in idx if sel_bit[x]))
                assert len(R) == c
                groups.setdefault(R, 0)
                groups[R] += 1
        print(f"built groups: unique blocker sets c=2,3: {len(groups)}", flush=True)
        best = -10
        tested = 0
        for R in list(groups.keys()):
            Rlist = list(R)
            g, nf, nt, exact = try_move(core, Rlist, rng, exact_cap=42,
                                        node_limit=60000, greedy_trials=3,
                                        method=f"ball_exact_c{len(R)}")
            tested += 1
            if g > best:
                best = g
                print(f"new best gain={g} blockers={len(R)} F={nf} T={nt} exact={exact}", flush=True)
            if tested % 1000 == 0:
                print(f"  tested {tested}/{len(groups)} best={best} M={len(core.S)} t={time.time()-t0:.1f}s", flush=True)
        print(f"balls c=2,3 done groups={len(groups)} tested={tested} best_gain={best} M={len(core.S)} t={time.time()-t0:.2f}s", flush=True)

    elif section == "slices":
        t0 = time.time()
        best = -10
        for j in range(D):
            for a in range(7):
                P = np.array([unflatten(v, D) for v in core.S], dtype=np.int16)
                R = [int(core.S[i]) for i in np.flatnonzero(P[:, j] == a)]
                if not R:
                    continue
                k = len(R)
                # remove slice; inspect F size
                for v in R:
                    core.remove(v)
                F = core.free_vertices()
                nF = len(F)
                # 10 randomized greedy refills (no exact)
                Tbest = []
                for _ in range(10):
                    lcnt = np.zeros(core.N, dtype=np.int16)
                    T = []
                    for u in rng.permutation(F):
                        if lcnt[u] == 0:
                            T.append(int(u))
                            lcnt[core.nbr_indices(int(u))] += 1
                    if len(T) > len(Tbest):
                        Tbest = T
                g = len(Tbest) - k
                print(f"slice coord{j} val{a}: k={k} F={nF} greedy_T={len(Tbest)} gain={g}", flush=True)
                if g >= 0:
                    for u in Tbest:
                        core.add(unflatten(u, D))
                    # update P next loop from core.S
                else:
                    for v in R:
                        core.add(unflatten(v, D))
                if g > best:
                    best = g
        print(f"slices done best_gain={best} M={len(core.S)} t={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
