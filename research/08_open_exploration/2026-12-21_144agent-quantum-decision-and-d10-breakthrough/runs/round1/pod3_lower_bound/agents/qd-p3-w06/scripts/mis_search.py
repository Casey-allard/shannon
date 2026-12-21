"""Bounded heuristic MIS search on an induced subgraph of C7^5.
Exact integer arithmetic for all set operations (numpy int32 box sums).
Modes: randomized greedy restarts + bounded tabu 1-swap + perturbation.
"""
import json, sys, time, argparse
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from mis_heur import box_sum, pts_of_allowed, unique_neighbor

def greedy_from_mask(a, Sset, rng):
    """Fill addable cells randomly until maximal."""
    while True:
        c = box_sum(Sset)
        ids = np.flatnonzero(a & ~Sset & (c == 0))
        if len(ids) == 0:
            return
        Sset[ids[rng.integers(len(ids))]] = True

def search(a, time_budget, seed, initS=None, verbose=True):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    best = 0; bestS = None
    iters = 0
    best_sizes = []
    while time.time() - t0 < time_budget:
        if initS is not None and iters == 0:
            Sset = initS.copy()
        else:
            Sset = np.zeros(16807, dtype=bool)
            if initS is not None:
                # perturb current fiber: drop random subset then refill
                drop = rng.random(16807) < rng.uniform(0.05, 0.5)
                Sset[initS & ~drop] = True
                Sset &= a
        greedy_from_mask(a, Sset, rng)
        size = int(Sset.sum())
        # bounded tabu 1-swap: swap v (c==1) in, its unique neighbour u out
        tabu_until = {}
        step = 0
        stall = 0
        while step < 3000:
            step += 1
            c = box_sum(Sset)
            sw = np.flatnonzero(a & ~Sset & (c == 1))
            if len(sw) == 0:
                break
            # prefer swaps whose new vertex is not tabu
            cand = [int(v) for v in sw if tabu_until.get(int(v), 0) <= step]
            if not cand:
                break
            v = cand[rng.integers(len(cand))]
            u = unique_neighbor(v, Sset)
            Sset[u] = False; Sset[v] = True
            tabu_until[u] = step + 7
            # refill any addables (may increase size)
            before = int(Sset.sum())
            greedy_from_mask(a, Sset, rng)
            now = int(Sset.sum())
            if now != before:
                # growing; reset stall
                pass
            # track size
            if now > best:
                best = now; bestS = Sset.copy(); best_sizes.append((best, round(time.time()-t0, 2), iters))
                if verbose: print("  new best", best, "t", round(time.time()-t0, 1), flush=True)
            if best >= 400: break
        size = int(Sset.sum())
        if size > best:
            best = size; bestS = Sset.copy(); best_sizes.append((best, round(time.time()-t0, 2), iters))
            if verbose: print("  new best", best, "t", round(time.time()-t0, 1), flush=True)
        iters += 1
        if best >= 400: break
    return best, bestS, iters, best_sizes

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--layer", default="first5")
    ap.add_argument("--time", type=float, default=15.0)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    with open(f"outputs/fiber_struct_{args.layer}.json") as fh:
        S = json.load(fh)
    classes = S["classes"]; allowed_hex = S["allowed_hex"]
    import collections
    groups = collections.defaultdict(list)
    for k, v in allowed_hex.items(): groups[int(v, 16)].append(k)
    out = []
    for m, cs in sorted(groups.items(), key=lambda kv: -kv[0].bit_count())[:3]:
        a = pts_of_allowed(m)
        print("allowed", m.bit_count(), "cosets", len(cs), "fiber size", len(classes[S["cls"][cs[0]]]), flush=True)
        best, bestS, iters, hist = search(a, args.time, args.seed)
        print("best", best, "iters", iters, flush=True)
        out.append({"allowed_bits": m.bit_count(), "cosets": len(cs),
                    "fiber_size": len(classes[S["cls"][cs[0]]]),
                    "best": best, "independent_set": [int(i) for i in np.flatnonzero(bestS)], "hist": hist})
    Path(f"outputs/mis_search_{args.layer}_s{args.seed}.json").write_text(json.dumps(out, indent=1))
