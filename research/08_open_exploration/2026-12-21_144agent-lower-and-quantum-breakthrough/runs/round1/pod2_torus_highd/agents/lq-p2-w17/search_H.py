#!/usr/bin/env python3
"""Random/local search over small-support H bases for minimal |F| (k=4 and k=3)."""
import sys, time, random, json
import numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot

rng = random.Random(20261221)


def short_vec(max_support=3, rng=rng):
    while True:
        s = rng.choice([2, 2, 3, 3, 4])
        coords = rng.sample(range(10), s)
        v = [0] * 10
        for c in coords:
            v[c] = rng.choice([1, 6, 2, 5]) if rng.random() < 0.5 else rng.choice([1, 2])
        # require at least one +-1 and one +-2? not necessary
        # normalize first nonzero to 1
        for c in range(10):
            if v[c] != 0:
                inv = pow(int(v[c]), -1, 7)
                v = [(x * inv) % 7 for x in v]
                break
        if any(x in (2, 5) for x in v) and not all(x in (0, 1, 6) for x in v):
            return v


def eval_H(basis):
    rows, pivots = quot.rref(basis)
    if len(rows) != len(basis):
        return None
    if not quot.h_avoids_cube(rows):
        return None
    F, nonpiv, _ = quot.image_F(rows, pivots)
    return len(F), rows, pivots, F, nonpiv


def main():
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    rng.seed(seed + k * 1000)
    if k == 4:
        best_basis = [[1, 2, 0, 0, 0, 0, 0, 0, 0, 0],
                      [0, 0, 1, 2, 0, 0, 0, 0, 0, 0],
                      [0, 0, 0, 0, 1, 2, 0, 0, 0, 0],
                      [0, 0, 0, 0, 0, 0, 1, 2, 0, 0]]
    elif k == 3:
        best_basis = [[1, 2, 0, 0, 0, 0, 0, 0, 0, 0],
                      [0, 0, 1, 2, 0, 0, 0, 0, 0, 0],
                      [0, 0, 0, 0, 1, 2, 0, 0, 0, 0]]
    else:
        best_basis = [[1, 2] + [0] * 8, [0, 0, 1, 2] + [0] * 6][:k]
    cur = eval_H(best_basis)
    best = cur
    best_basis = [r[:] for r in best_basis]
    t0 = time.time()
    print(f"start k={k} |F|={best[0]} t={time.time()-t0:.1f}", flush=True)
    for it in range(iters):
        # mutate one row
        cand = [r[:] for r in best_basis]
        if rng.random() < 0.85:
            j = rng.randrange(k)
            cand[j] = short_vec(rng=rng)
        else:
            # completely random new small basis
            cand = [short_vec(rng=rng) for _ in range(k)]
        e = eval_H(cand)
        if e is not None and e[0] < best[0]:
            best = e
            best_basis = [r[:] for r in cand]
            print(f"it={it} NEW BEST |F|={best[0]} density={best[0]/7**(10-k):.4f} "
                  f"basis={best_basis} t={time.time()-t0:.1f}", flush=True)
        if (it + 1) % 100 == 0:
            print(f"it={it+1} best={best[0]} t={time.time()-t0:.1f}", flush=True)
    out = {"k": k, "seed": seed, "best_F": best[0], "basis": best_basis,
           "rows": [[int(x) for x in r] for r in best[1]],
           "pivots": [int(x) for x in best[2]], "F_size": best[0]}
    fn = f"best_H_k{k}_s{seed}.json"
    with open(fn, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", fn, "best F", best[0])


if __name__ == "__main__":
    main()
