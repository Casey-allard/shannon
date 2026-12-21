#!/usr/bin/env python3
"""Step 4: exhaustive exact release of every coordinate 2D and 3D fiber.

For a choice F of free coordinates (|F|=k) and fixed values of the other 5-k
coordinates, define the fiber X_F = {v : v_j fixed for j not in F} (~7^k cells).
Delete all seed points inside X_F and solve the maximum independent set inside
X_F among vertices that have no conflict with the fixed seed outside X_F:
  allowed = {v in X_F : N_I(v) subseteq I cap X_F}.
Since the seed is independent, any such vertex conflicts only with removed
points.  Gain = alpha(allowed) - |I cap X_F|.  Exact alpha via max-clique
branch-and-bound on the complement graph with greedy-coloring bound.

Outputs: results_fiber_release.json
"""
import itertools
import json
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))


def encode(pt):
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def load_seed():
    pts = []
    for line in SEED.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in line.split()))
    return pts


def conflicts(p, q):
    for a, b in zip(p, q):
        d = abs(a - b) % 7
        if 2 <= d <= 5:
            return False
    return True


def max_indep_bnb(pts):
    """Exact alpha of conflict graph on list pts. Returns (alpha, chosen_pts)."""
    n = len(pts)
    if n == 0:
        return 0, []
    # complement adjacency = non-conflict partners
    adjc = [0] * n
    for i in range(n):
        pi = pts[i]
        m = 0
        for j in range(n):
            if i == j:
                continue
            ok = False
            for a, b in zip(pi, pts[j]):
                d = abs(a - b) % 7
                if 2 <= d <= 5:
                    ok = True
                    break
            if ok:
                m |= 1 << j
        adjc[i] = m

    best_size = 0
    best_mask = 0
    nodes = 0

    def expand(Rsize, Rmask, P):
        nonlocal best_size, best_mask, nodes
        nodes += 1
        if P == 0:
            if Rsize > best_size:
                best_size = Rsize
                best_mask = Rmask
            return
        # greedy coloring of complement graph Gc[P]
        order = []
        bounds = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored &= ~b
                avail &= ~b & ~adjc[v]
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best_size:
                return
            v = order[i]
            bv = 1 << v
            newP = P & adjc[v]
            if newP:
                expand(Rsize + 1, Rmask | bv, newP)
            else:
                if Rsize + 1 > best_size:
                    best_size = Rsize + 1
                    best_mask = Rmask | bv
            P &= ~bv

    expand(0, 0, (1 << n) - 1)
    chosen = [pts[i] for i in range(n) if (best_mask >> i) & 1]
    return best_size, chosen


def main():
    t0 = time.time()
    seed = load_seed()
    M = len(seed)
    seed_index = {encode(p): i for i, p in enumerate(seed)}

    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    results = {"d": D, "seed_M": M,
               "method": "exact MIS on allowed cells of each coordinate fiber",
               "by_k": {}}

    for k in (2, 3):
        tk = time.time()
        stats = {"k": k, "num_fibers": 0, "hist_removed": {}, "hist_alpha": {},
                 "max_gain": -10, "num_gain_gt0": 0, "examples": [],
                 "hist_allowed": {}, "elapsed_s": None}
        for F in itertools.combinations(range(D), k):
            Fset = set(F)
            fixed_coords = [j for j in range(D) if j not in Fset]
            for fixed_vals in itertools.product(range(7), repeat=len(fixed_coords)):
                fiber_idx = []
                for free_vals in itertools.product(range(7), repeat=k):
                    p = [0] * D
                    for c, val in zip(F, free_vals):
                        p[c] = val
                    for c, val in zip(fixed_coords, fixed_vals):
                        p[c] = val
                    fiber_idx.append(encode(tuple(p)))
                fiber_seedmask = 0
                removed_idx = []
                for ix in fiber_idx:
                    if ix in seed_index:
                        removed_idx.append(ix)
                        fiber_seedmask |= 1 << seed_index[ix]
                allowed_out = []
                for ix in fiber_idx:
                    if ix not in seed_index and (sig[ix] & ~fiber_seedmask) == 0:
                        allowed_out.append(ix)
                allowed_idx = removed_idx + allowed_out
                pts = [decode(ix) for ix in allowed_idx]
                al, chosen = max_indep_bnb(pts)
                gain = al - len(removed_idx)
                stats["num_fibers"] += 1
                stats["hist_removed"][str(len(removed_idx))] = stats["hist_removed"].get(str(len(removed_idx)), 0) + 1
                stats["hist_alpha"][str(al)] = stats["hist_alpha"].get(str(al), 0) + 1
                stats["hist_allowed"][str(len(allowed_idx))] = stats["hist_allowed"].get(str(len(allowed_idx)), 0) + 1
                if gain > stats["max_gain"]:
                    stats["max_gain"] = gain
                if gain > 0:
                    stats["num_gain_gt0"] += 1
                    if len(stats["examples"]) < 20:
                        stats["examples"].append({
                            "F": list(F), "fixed_coords": fixed_coords,
                            "fixed_vals": list(fixed_vals), "gain": gain,
                            "removed": [list(decode(ix)) for ix in removed_idx],
                            "chosen": [list(p) for p in chosen]})
                # periodic progress
                if stats["num_fibers"] % 500 == 0:
                    print(f"k={k} fibers={stats['num_fibers']} max_gain={stats['max_gain']} t={time.time()-tk:.1f}",
                          flush=True)
        stats["elapsed_s"] = round(time.time() - tk, 3)
        results["by_k"][str(k)] = stats
        print(f"k={k} done num={stats['num_fibers']} max_gain={stats['max_gain']} "
              f"num_gt0={stats['num_gain_gt0']} t={stats['elapsed_s']}", flush=True)
        # keep output bounded
        stats["hist_removed"] = dict(sorted(stats["hist_removed"].items(), key=lambda kv: int(kv[0])))
        stats["hist_alpha"] = dict(sorted(stats["hist_alpha"].items(), key=lambda kv: int(kv[0])))
        stats["hist_allowed"] = dict(sorted(stats["hist_allowed"].items(), key=lambda kv: int(kv[0])))

    results["elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "results_fiber_release.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps({"by_k": {k: {kk: vv for kk, vv in v.items() if kk not in ("examples",)} for k, v in results["by_k"].items()},
                      "elapsed_s": results["elapsed_s"]}, indent=2), flush=True)


if __name__ == "__main__":
    main()
