"""Quick exact stats and local-optimality probe for the M=1120 start witness."""
import itertools
import json
import time
from pathlib import Path

import numpy as np

from z7core import Core, unflatten, verify_direct, verify_bitmask
from lns_exact_probe import max_independent

HERE = Path(__file__).resolve().parent
START = HERE.parents[1] / "START_d6_M1120.json"
D = 6


def load_json_points(path):
    obj = json.loads(Path(path).read_text())
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    assert len(pts) == obj["claimed_M"]
    return pts


def curP(core):
    return np.array([unflatten(v, D) for v in core.S], dtype=np.int16)


def main():
    t0 = time.time()
    pts = load_json_points(START)
    print("start M", len(pts), flush=True)
    vd = verify_direct(pts, D)
    print("direct verify", vd, flush=True)
    vb = verify_bitmask(pts, D)
    print("bitmask verify", vb, flush=True)
    assert vd[0] and vb[0]

    core = Core(D)
    core.populate(pts)
    print(f"cnt min/max/sum {int(core.cnt.min())}/{int(core.cnt.max())}/{int(core.cnt.sum())} "
          f"M*K={len(pts)*core.K} free={len(core.free_vertices())}", flush=True)
    for j in range(D):
        h = [0] * 7
        for p in pts:
            h[p[j]] += 1
        print(f"slice coord {j}: {h}", flush=True)

    # 1-for-2 opportunities
    pool_sizes = []
    gains_12 = []
    for v in list(core.S):
        p = unflatten(v, D)
        idx = core.nbr_indices(p)
        core.cnt[idx] -= 1
        cand = idx[core.cnt[idx] == 0]
        core.cnt[idx] += 1
        pool_sizes.append(len(cand))
        if len(cand) >= 2:
            cps = [unflatten(int(u), D) for u in cand]
            found = None
            for i in range(len(cps)):
                for j in range(i + 1, len(cps)):
                    if any(2 <= ((a - b) % 7) <= 5 for a, b in zip(cps[i], cps[j])):
                        found = (int(cand[i]), int(cand[j]))
                        break
                if found:
                    break
            if found:
                gains_12.append((int(v), found))
    print(f"1-for-2: pool min/max/mean {min(pool_sizes)}/{max(pool_sizes)}/{np.mean(pool_sizes):.4f}; "
          f"improving pairs={len(gains_12)}", flush=True)
    for g in gains_12[:5]:
        print("  1-for-2", g, flush=True)

    rng = np.random.default_rng(20261221)

    def try_move(R, rnd=True, exact_cap=40, node_limit=100_000, greedy_trials=0):
        k = len(R)
        for v in R:
            core.remove(v)
        F = core.free_vertices()
        exact = True
        if len(F) <= exact_cap:
            T, exact = max_independent(F, D, randomize_rng=rng if rnd else None,
                                       node_limit=node_limit)
        else:
            # simple randomized greedy fallback
            lcnt = np.zeros(core.N, dtype=np.int16)
            T = []
            best = []
            for _ in range(max(3, greedy_trials)):
                lcnt[:] = 0
                T = []
                for u in rng.permutation(F):
                    if lcnt[u] == 0:
                        T.append(int(u))
                        lcnt[core.nbr_indices(int(u))] += 1
                if len(T) > len(best):
                    best = T
            T = best
        g = len(T) - k
        if g >= 0:
            for u in T:
                core.add(unflatten(u, D))
        else:
            for v in R:
                core.add(unflatten(v, D))
        return int(g), int(len(F)), int(len(T)), bool(exact)

    # Exact-MIS random k-for-(k+1) LNS probes.
    for k in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25]:
        t1 = time.time()
        gs = []
        fs = []
        for _ in range(40):
            R = [int(v) for v in rng.choice(core.S, size=k, replace=False)]
            g, nf, nt, exact = try_move(R)
            gs.append(g)
            fs.append(nf)
            if g > 0:
                print(f"IMPROVEMENT random k={k} gain={g} newM={len(core.S)} F={nf} T={nt}", flush=True)
                out = {
                    "witness_id": "lq-p1-w07-d6-M%d-v1" % len(core.S),
                    "kind": "discrete_z7", "d": D, "claimed_M": len(core.S),
                    "points": [list(p) for p in core.points()],
                    "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w07",
                               "method": "exact-MIS LNS from M1120 seed"},
                    "notes": "candidate improvement found during explore_start.py",
                }
                (HERE / ("candidate_M%d.json" % len(core.S))).write_text(json.dumps(out, indent=2) + "\n")
        print(f"random k={k}: gains={dict(zip(*np.unique(gs, return_counts=True)))} "
              f"maxF={max(fs)} t={time.time()-t1:.2f} M={len(core.S)}", flush=True)

    # Kick moves: remove selected neighbors of random vertex.
    t1 = time.time()
    kg = []
    for it in range(300):
        u = int(rng.integers(core.N))
        if core.cnt[u] == 0:
            core.add(unflatten(u, D))
            kg.append(1)
            continue
        idx = core.nbr_indices(u)
        R = [int(v) for v in idx if int(v) in core.Sset]
        if len(R) > 70:
            continue
        g, nf, nt, exact = try_move(R, greedy_trials=3)
        kg.append(g)
        if g > 0:
            print(f"IMPROVEMENT kick gain={g} newM={len(core.S)} k={len(R)} F={nf} T={nt}", flush=True)
            out = {
                "witness_id": "lq-p1-w07-d6-M%d-kick" % len(core.S),
                "kind": "discrete_z7", "d": D, "claimed_M": len(core.S),
                "points": [list(p) for p in core.points()],
                "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w07",
                           "method": "kick exact-MIS LNS from M1120 seed"},
                "notes": "candidate improvement found during explore_start.py kick moves",
            }
            (HERE / ("candidate_M%d.json" % len(core.S))).write_text(json.dumps(out, indent=2) + "\n")
    print("kicks gain hist", dict(zip(*np.unique(kg, return_counts=True))),
          "t", round(time.time() - t1, 2), "M", len(core.S), flush=True)

    print("final M", len(core.S), "elapsed", round(time.time() - t0, 2), flush=True)
    print("verify final direct", verify_direct(core.points(), D), flush=True)


if __name__ == "__main__":
    main()
