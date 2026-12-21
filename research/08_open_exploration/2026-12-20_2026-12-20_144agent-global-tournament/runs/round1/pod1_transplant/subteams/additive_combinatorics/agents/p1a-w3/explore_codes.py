#!/usr/bin/env python3
"""Exploration: record-code statistics and greedy difference-avoiding sphere layers."""
from __future__ import annotations
import itertools, json, math, time
import numpy as np

from explore import sumsq_labels, sphere_stats   # importing while PYTHONDONTWRITEBYTECODE=1 leaves no pycache

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
SEEDS = {
    3: ROOT + "/research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    4: ROOT + "/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: ROOT + "/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: ROOT + "/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: ROOT + "/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}


def load_seed(d, path):
    pts = []
    with open(path) as f:
        for line in f:
            v = tuple(int(x) for x in line.split())
            if len(v) == d:
                pts.append(v)
    a = np.array(pts, dtype=np.int64)
    assert len(np.unique(a, axis=0)) == len(a)
    return a


def verify_independent(a, d):
    # neighbor offsets
    offs = [np.array(b, dtype=np.int64) for b in itertools.product((-1, 0, 1), repeat=d) if any(b)]
    base = np.ones(d, dtype=np.int64) * 7
    powers = 7 ** np.arange(d, dtype=np.int64)
    enc = (a * powers).sum(axis=1)
    S = set(int(x) for x in enc)
    # For each offset count ordered pairs x, x+b both in set
    cnt = 0
    for b in offs:
        nb = ((a + b) % 7)
        enc2 = (nb * powers).sum(axis=1)
        cnt += sum(1 for x in enc2 if int(x) in S)
    # cnt = M for b=0 absent; each edge gives 2 ordered contributions (b and -b)
    return cnt // 2


def code_stats(d, a):
    N = 7 ** d
    M = len(a)
    f = np.zeros((7,) * d, dtype=np.float64)
    idx = tuple(a.T)
    f[idx] = 1.0
    fh = np.fft.fftn(f)
    p2 = np.abs(fh) ** 2
    p4 = p2 ** 2
    parse = p2.sum()
    assert abs(parse - N * M) < 1e-4 * N * M, (parse, N * M)
    E_add_f = p4.sum() / N
    E_add = int(round(E_add_f))
    # sums
    r = np.fft.ifftn(fh ** 2).real
    ri = np.rint(r).astype(np.int64)
    assert np.max(np.abs(r - ri)) < 1e-4
    assert ri.min() >= 0
    assert int(ri.sum()) == M * M
    # difference
    g = np.fft.ifftn(p2).real
    gi = np.rint(g).astype(np.int64)
    assert np.max(np.abs(g - gi)) < 1e-4
    assert gi.min() >= 0
    assert int(gi.sum()) == M * M
    assert int((ri.astype(object) ** 2).sum()) == E_add
    assert int((gi.astype(object) ** 2).sum()) == E_add
    sumset = int((ri > 0).sum())
    diffset = int((gi > 0).sum())
    # 3AP: sum over y in I of r(2y) - M
    idx_arr = np.array(idx)
    twoy = tuple((2 * idx_arr) % 7)
    T = int(ri[twoy].sum()) - M
    assert T % 2 == 0 and T >= 0
    E_rand = M * (M - 1) * (M - 2) / (N - 2) if M >= 3 else 0.0
    ratio3 = T / E_rand if E_rand else None
    # uniform-sum energy ratio
    ratioE = N * E_add / (M ** 4)
    # non-DC L4 concentration ratio: E_add = M^4/N + (1/N) sum_{chi!=0}|fh|^4
    nonDC4 = E_add - M ** 4 / N
    return {
        "d": d, "M": M, "N": N,
        "parseval_ratio_ok": True,
        "E_add": E_add,
        "E_add_over_M3": E_add / M ** 3,
        "sumset_size": sumset, "sumset_over_N": sumset / N, "doubling_plus": sumset / M,
        "diffset_size": diffset, "diffset_over_N": diffset / N, "diffset_over_M": diffset / M,
        "max_pair_multiplicity": int(ri.max()), "max_diff_multiplicity": int(gi.max()),
        "T3AP_ordered_nontrivial": T,
        "T3AP_unordered": T // 2,
        "T3AP_over_M3": T / M ** 3,
        "T3AP_over_random_expectation": ratio3,
        "energy_ratio_uniform_sum_baseline": ratioE,
        "nonDC4_times_N_over_M4": nonDC4 * N / M ** 4,
    }


def greedy_layer(a, d, order=None):
    """Greedy independent subset inside set a (exact valid independent set)."""
    M = len(a)
    offsets = np.array([b for b in itertools.product((-1, 0, 1), repeat=d) if any(b)], dtype=np.int64)
    powers = 7 ** np.arange(d, dtype=np.int64)
    a_mod = a.astype(np.int64)
    enc = (a_mod * powers).sum(axis=1)
    # map code -> index
    code_to_i = {int(c): i for i, c in enumerate(enc)}
    # precompute neighbor index lists? M*3^d for M up to 11655, 3^7=2187 -> 25M ints too much
    # Instead when picking a vertex, mark its neighbors using vectorized calculation.
    chosen = np.zeros(M, dtype=bool)
    blocked = np.zeros(M, dtype=bool)
    if order is None:
        order = np.arange(M)
    # For each candidate, check if blocked; if not choose and block all neighbors
    for i in order:
        if blocked[i]:
            continue
        chosen[i] = True
        # block all vertices at forbidden difference from i
        # compute a + b mod 7 for all b; encode; look up
        nb = (a_mod + offsets[:, :]) % 7  # shape (3^d-1, d)? broadcasting wrong: a_mod (M,d), offsets (K,d) -> need (K,M,d)
        # do in chunks to save memory
        # compute only once per chosen vertex
        pass
    return chosen


def greedy_layer_fast(points, d, seed=0, order_kind="natural"):
    """Return indices of a valid independent subset greedily extracted from points."""
    rng = np.random.default_rng(seed)
    n = len(points)
    if n == 0:
        return np.array([], dtype=np.int64)
    if order_kind == "random":
        order = rng.permutation(n)
    elif order_kind == "reverse":
        order = np.arange(n - 1, -1, -1)
    else:
        order = np.arange(n)
    offsets = np.array([b for b in itertools.product((-1, 0, 1), repeat=d) if any(b)], dtype=np.int64)
    powers = 7 ** np.arange(d, dtype=np.int64)
    enc = (points * powers).sum(axis=1)
    code_to_i = {int(c): i for i, c in enumerate(enc)}
    blocked = np.zeros(n, dtype=bool)
    chosen_idx = []
    # precompute neighbor offsets as multiplication coefficients? encode addition mod7 not linear integer.
    # vectorized per chosen point (n up to ~12000, K up to 2186): 25M ops ~0.2s per point too slow if many points.
    # Better: block via checking candidates against chosen points using difference codes in B.
    # Represent difference code; precompute allowed difference encodings? B has size 3^d-1.
    # We'll use blocks: when choosing i, compute neighbors via broadcasting (K,d) + (d,) then encode -> K.
    for i in order:
        if blocked[i]:
            continue
        chosen_idx.append(int(i))
        nb = (points[i] + offsets) % 7
        codes = (nb * powers).sum(axis=1)
        for c in codes:
            j = code_to_i.get(int(c))
            if j is not None:
                blocked[j] = True
    return np.array(chosen_idx, dtype=np.int64)


def main():
    t0 = time.time()
    # verify and stats for seeds
    for d in sorted(SEEDS):
        a = load_seed(d, SEEDS[d])
        edges = verify_independent(a, d)
        print("SEED", d, len(a), "edges", edges)
        if edges == 0:
            print(json.dumps(code_stats(d, a)))
    print("elapsed", time.time() - t0)

    # greedy extraction within largest spheres
    for d in [4, 5, 6, 7]:
        labels = sumsq_labels(d)
        maxr = 36 * d
        sizes = np.bincount(labels.ravel(), minlength=maxr + 1)
        top = np.argsort(sizes)[::-1][:5]
        grid = np.indices((7,) * d).reshape(d, -1).T
        print("=== d", d, "3^d", 3 ** d)
        for r in top:
            if sizes[r] == 0:
                continue
            mask = labels.ravel() == r
            pts = grid[mask]
            t1 = time.time()
            g = greedy_layer_fast(pts, d, seed=0)
            # verify
            sub = pts[g]
            e = 0
            # quick pair check via set
            s = set(map(tuple, sub.tolist()))
            for v in sub:
                for b in itertools.product((-1, 0, 1), repeat=d):
                    if not any(b):
                        continue
                    w = tuple((v + b) % 7)
                    if w in s:
                        e += 1
            print("r", int(r), "size", int(sizes[r]), "greedy", len(g), "edges", e // 2, "sec", round(time.time() - t1, 2))
    print("total elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
