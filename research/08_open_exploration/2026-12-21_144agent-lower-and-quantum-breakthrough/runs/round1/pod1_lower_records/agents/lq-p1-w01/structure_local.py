#!/usr/bin/env python3
"""Structural inspection + 1/2/3-removal local-move analysis of the d=5 M=367 seed."""
import json
import math
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
SEED = CAMPAIGN / "seeds" / "d5_M367.txt"
D = 5
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


def parse(path):
    pts = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(v) for v in line.split()))
    return pts


def box_shifts():
    out = []
    for s in np.ndindex((3,) * D):
        out.append(tuple(v - 1 for v in s))
    return out


SHIFTS = box_shifts()
NONZERO = [s for s in SHIFTS if s != (0,) * D]


def main():
    pts = parse(SEED)
    ptset = set(pts)
    pt_index = {p: i for i, p in enumerate(pts)}
    M = len(pts)
    out = {}
    # 1D slice structure
    slices = {}
    for ax in range(D):
        cnt = Counter(p[ax] for p in pts)
        slices[str(ax)] = {str(k): cnt.get(k, 0) for k in range(7)}
    out["slice_counts_by_axis"] = slices
    # 2D slice counts (fix two axes)
    axpairs = {}
    for a, b in combinations(range(D), 2):
        cnt = Counter((p[a], p[b]) for p in pts)
        axpairs[f"{a},{b}"] = {"min": min(cnt.get((i, j), 0) for i in range(7) for j in range(7)),
                               "max": max(cnt.values()),
                               "histogram": {str(k): v for k, v in sorted(Counter(cnt.get((i, j), 0) for i in range(7) for j in range(7)).items())}}
    out["two_coord_slice_histograms"] = axpairs
    # box count array and neighbor lists S(x)
    B = np.zeros((7,) * D, dtype=np.int32)
    for p in pts:
        for s in SHIFTS:
            q = tuple((p[i] + s[i]) % 7 for i in range(D))
            B[q] += 1
    out["B_hist"] = {str(k): int(v) for k, v in sorted(Counter(B.ravel().tolist()).items())}
    # S(x): list of I indices in box(x), for all x with B(x)>=1
    S = {}
    for idx in np.flatnonzero(B.ravel()):
        x = tuple(int(v) for v in np.unravel_index(int(idx), (7,) * D))
        lst = []
        for s in SHIFTS:
            y = tuple((x[i] - s[i]) % 7 for i in range(D))
            if y in ptset:
                lst.append(pt_index[y])
        S[x] = tuple(sorted(lst))
        assert len(lst) == int(B[x])
    # single-neighbor external points
    ext1 = [(x, v) for x, v in S.items() if len(v) == 1 and x not in ptset]
    N1 = defaultdict(list)
    for x, v in ext1:
        N1[v[0]].append(x)
    out["external_B1"] = {"count": len(ext1), "points": [[list(x), pts[v[0]]] for x, v in ext1]}
    out["N1_per_point"] = {"max": max(len(v) for v in N1.values()),
                           "histogram": {str(k): sum(1 for v in N1.values() if len(v) == k) for k in range(0, 10)},
                           "points_with_N1_ge_1": [{"p": list(pts[i]), "N1": [list(x) for x in v]} for i, v in N1.items()]}
    # k-removal enumeration over structurally motivated R:
    #   R = S(x) for a void x (frees x), then union with S(y) of nearby voids, and
    #   R = random combos of points incident to a void.
    # Generic evaluator: given R (tuple of indices), candidates C = {x: S(x) subset R}.
    bucket = defaultdict(list)
    for x, v in S.items():
        bucket[tuple(sorted(v))].append(x)

    def candidates_for(R):
        R = tuple(sorted(set(R)))
        C = []
        for k in range(1, len(R) + 1):
            for T in combinations(R, k):
                C.extend(bucket.get(T, ()))
        return C

    def max_independent_in(C, return_set=False):
        """Exact max independent set in induced conflict graph on C (small sets)."""
        # adjacency via difference in {-1,0,1}^D
        n = len(C)
        if n == 0:
            return (0, []) if return_set else 0
        adj = [set() for _ in range(n)]
        for i in range(n):
            xi = C[i]
            for j in range(i + 1, n):
                xj = C[j]
                if all(min((xi[k] - xj[k]) % 7, (xj[k] - xi[k]) % 7) <= 1 for k in range(D)):
                    adj[i].add(j)
                    adj[j].add(i)
        best = [0, []]
        # branch and bound with greedy coloring
        def color_sort(verts):
            # greedy coloring upper bound over remaining vertices
            cols = []
            for v in verts:
                for col in cols:
                    if all(u not in adj[v] for u in col):
                        col.append(v)
                        break
                else:
                    cols.append([v])
            return cols
        def rec(rem, chosen):
            nonlocal best
            if not rem:
                if len(chosen) > best[0]:
                    best = [len(chosen), list(chosen)]
                return
            if len(chosen) + len(rem) <= best[0]:
                return
            cols = color_sort(rem)
            if len(chosen) + len(cols) <= best[0]:
                return
            # pick a vertex from first color class
            v = cols[0][0]
            # branch include v
            newrem = [u for u in rem if u != v and u not in adj[v]]
            rec(newrem, chosen + [v])
            # branch exclude v
            rec([u for u in rem if u != v], chosen)
        rec(list(range(n)), [])
        if return_set:
            return best[0], [C[i] for i in best[1]]
        return best[0]

    # Identify voids (L<0.7): reuse B but need weighted L
    L = np.zeros((7,) * D, dtype=np.float64)
    X = np.zeros((7,) * D, dtype=np.float64)
    for p in pts:
        X[p] = 1.0
    L = X.copy()
    for ax in range(D):
        L = C1 * np.roll(L, 1, ax) + L + C1 * np.roll(L, -1, ax)
    deep = [tuple(int(v) for v in np.unravel_index(int(i), (7,) * D))
            for i in np.flatnonzero((L < 0.7).ravel())]
    out["deep_count"] = len(deep)
    one_res = []
    for i in range(M):
        C = list(bucket.get((i,), ()))
        a = max_independent_in(C)
        one_res.append({"p": list(pts[i]), "C": [list(x) for x in C], "alpha_C": a,
                        "improvement": a - 1})
    out["one_removal_analysis"] = {
        "max_improvement": max(r["improvement"] for r in one_res),
        "best": sorted(one_res, key=lambda r: -r["improvement"])[:10],
    }
    # For each deep void x, R = S(x); check improvement
    results = []
    seen = set()
    for x in deep:
        R = tuple(S[x])
        if R in seen:
            continue
        seen.add(R)
        C = candidates_for(R)
        a = max_independent_in(C)
        results.append({"void": list(x), "R_size": len(R), "C_size": len(C), "alpha_C": a,
                        "improvement": a - len(R)})
    out["void_freeze_R_analysis"] = {
        "count": len(results),
        "max_improvement": max(r["improvement"] for r in results) if results else None,
        "improvement_hist": {str(k): sum(1 for r in results if r["improvement"] == k) for k in sorted(set(r["improvement"] for r in results))},
        "examples": sorted(results, key=lambda r: -r["improvement"])[:30],
    }
    # 2-removal enumeration over promising pairs: pairs of points both appearing in S(x) for some x with |S(x)|<=2,
    # or p plus its N1 point. Enumerate all pairs within S(x) for x in deep voids (size<=7) plus all pairs p,q with p in S(x).
    pair_res = []
    for i in range(M):
        for j in range(i + 1, M):
            C = list(bucket.get((i,), ())) + list(bucket.get((j,), ())) + list(bucket.get((i, j), ()))
            if len(C) <= 2:
                continue
            a = max_independent_in(C)
            pair_res.append({"R": [list(pts[i]), list(pts[j])], "C_size": len(C), "alpha_C": a,
                             "improvement": a - 2})
    out["pair_removal_analysis"] = {
        "num_pairs_tested": len(pair_res),
        "num_pairs_with_C_gt2": len(pair_res),
        "max_improvement": max([r["improvement"] for r in pair_res], default=None),
        "improvement_hist": {str(k): sum(1 for r in pair_res if r["improvement"] == k)
                             for k in sorted(set(r["improvement"] for r in pair_res))},
        "best": sorted(pair_res, key=lambda r: -r["improvement"])[:30],
    }
    # save
    with open(HERE / "output_structure_local.json", "w") as f:
        json.dump(out, f, indent=1)
    # text
    lines = []
    lines.append("d=5 M=367 seed structure and local-move analysis")
    lines.append("=" * 60)
    lines.append("1D slice counts by axis:")
    for ax, c in slices.items():
        lines.append(f"  axis {ax}: {c}")
    lines.append("2-coordinate slice (min,max,histogram):")
    for k, v in axpairs.items():
        lines.append(f"  axes {k}: min={v['min']} max={v['max']} hist={v['histogram']}")
    lines.append(f"B histogram: {out['B_hist']}")
    lines.append(f"external B=1 points: {len(ext1)}")
    for x, v in ext1:
        lines.append(f"  x={list(x)} unique neighbor p={list(pts[v[0]])} (idx={v[0]})")
    lines.append(f"N1 per point max={out['N1_per_point']['max']} hist={out['N1_per_point']['histogram']}")
    lines.append(f"one-removal analysis: max_improvement={out['one_removal_analysis']['max_improvement']} (1 would give immediate M=368)")
    for r in out["one_removal_analysis"]["best"][:5]:
        lines.append(f"  p={r['p']} |C|={len(r['C'])} alpha={r['alpha_C']} imp={r['improvement']}")
    lines.append(f"void-freeze R=S(void) analysis: {out['void_freeze_R_analysis']['count']} distinct R, "
                 f"max_improvement={out['void_freeze_R_analysis']['max_improvement']}, "
                 f"hist={out['void_freeze_R_analysis']['improvement_hist']}")
    for r in out["void_freeze_R_analysis"]["examples"][:10]:
        lines.append(f"  void={r['void']} |R|={r['R_size']} |C|={r['C_size']} alpha(C)={r['alpha_C']} improvement={r['improvement']}")
    lines.append(f"pair removal analysis: {out['pair_removal_analysis']['num_pairs_tested']} pairs, "
                 f"max_improvement={out['pair_removal_analysis']['max_improvement']}")
    for r in out["pair_removal_analysis"]["best"][:10]:
        lines.append(f"  R={r['R']} |C|={r['C_size']} alpha={r['alpha_C']} imp={r['improvement']}")
    text = "\n".join(lines) + "\n"
    (HERE / "output_structure_local.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
