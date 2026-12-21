#!/usr/bin/env python3
"""Phase-1 screening of gauge/orbit block systems at widths m=2,3.

Families:
  A. coset block systems: versions = cosets of an independent subgroup H<=Z7^m
     (partition of Z7^m); weights |H|; conflict graph Q_H.  Weighted theta is
     computed via the exact abelian-Cayley LP (theta(Q_H)); theta_w=|H|*theta(Q_H).
  B. signed-permutation orbit partitions (C2)^m rtimes S_m, m=2,3.
  C. sign-flip independent-orbit systems (all independent orbits as versions;
     m=2 also all nonempty subsets of the 9 independent orbits).
  D. coordinate-permutation independent-orbit systems (all independent orbits
     as versions), m=2,3.

Outputs: outputs/block_systems.json
"""
import itertools
import json
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theta_common import (THETA7, theta_weighted, alpha_weighted, is_independent,
                          block_system_from_versions)

CERT_B = 3.2588407547461085


def absclass(x):
    x = int(x) % 7
    return min(x, 7 - x)


def inS(v):
    return all(int(x) % 7 in (0, 1, 6) for x in v)


def rref_subspaces(n, r):
    for pivots in itertools.combinations(range(n), r):
        free = [[c for c in range(p + 1, n) if c not in pivots] for p in pivots]
        sizes = [7 ** len(fc) for fc in free]
        total = 1
        for s in sizes:
            total *= s
        for code in range(total):
            rem = code
            B = np.zeros((r, n), dtype=np.int64)
            for i, p in enumerate(pivots):
                B[i, p] = 1
                m = sizes[i]
                idx = rem % m
                rem //= m
                for c in free[i]:
                    B[i, c] = idx % 7
                    idx //= 7
            yield B, tuple(pivots)


def independent_subspace(B):
    r = B.shape[0]
    for coeff in itertools.product(range(7), repeat=r):
        if all(c == 0 for c in coeff):
            continue
        if inS((np.array(coeff) @ B) % 7):
            return False
    return True


def reduceH(x, B, piv):
    v = np.array(x, dtype=np.int64) % 7
    for i, p in enumerate(piv):
        c = int(v[p]) % 7
        if c:
            v = (v - c * B[i]) % 7
    return v


def quotient_connection(n, B, piv):
    nonp = [c for c in range(n) if c not in piv]
    S = set()
    for x in itertools.product((-1 % 7, 0, 1), repeat=n):
        if all(xi == 0 for xi in x):
            continue
        red = reduceH(x, B, piv)
        S.add(tuple(int(red[c]) for c in nonp))
    return len(nonp), sorted(S)


def theta_cayley_abelian(d, S):
    """Lovasz theta of Cay(Z7^d, S) via the exact abelian Cayley LP."""
    N = 7 ** d
    verts = list(itertools.product(range(7), repeat=d))
    S = set(tuple(int(x) % 7 for x in s) for s in S)
    free = []
    seen = set()
    for g in verts:
        if g == (0,) * d or g in S:
            continue
        ng = tuple((-x) % 7 for x in g)
        if ng in seen:
            continue
        seen.add(g)
        free.append(g)
    if not free:
        return 1.0
    twopi = 2 * math.pi / 7
    A = np.zeros((N, len(free)))
    b = np.ones(N)
    for ai, a in enumerate(verts):
        for j, g in enumerate(free):
            ng = tuple((-x) % 7 for x in g)
            coeff = math.cos(twopi * sum(a[k] * g[k] for k in range(d)))
            if g != ng:
                coeff *= 2
            A[ai, j] = -coeff
    cobj = np.zeros(len(free))
    for j, g in enumerate(free):
        ng = tuple((-x) % 7 for x in g)
        cobj[j] = -(1.0 if g == ng else 2.0)
    res = linprog(c=cobj, A_ub=A, b_ub=b, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return 1.0 - res.fun


def gl_edges(d, S):
    verts = list(itertools.product(range(7), repeat=d))
    idx = {v: i for i, v in enumerate(verts)}
    E = set()
    for i, v in enumerate(verts):
        for s in S:
            w = tuple((v[k] + s[k]) % 7 for k in range(d))
            j = idx[w]
            if i < j:
                E.add((i, j))
    return sorted(E)


def set_partitions(elements):
    if not elements:
        yield []
        return
    first = elements[0]
    for rest in set_partitions(elements[1:]):
        yield [[first]] + [b[:] for b in rest]
        for i in range(len(rest)):
            new = [b[:] for b in rest]
            new[i] = [first] + new[i]
            yield new


def screen(versions, n):
    info = block_system_from_versions(versions, n)
    if not info["valid"]:
        return None
    th, st = theta_weighted(info["edges"], info["weights"])
    if th is None:
        return None
    return {"weights": info["weights"], "edges": info["edges"],
            "theta_w": th, "root": th ** (1.0 / n),
            "total_words": info["total_words"]}


def main():
    t0 = time.time()
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {"theta": THETA7, "certified_lower": CERT_B, "m2": {}, "m3": {}}

    # ---------------- A. coset block systems ----------------
    for n in (2, 3):
        recs = []
        for r in range(1, n):
            for B, piv in rref_subspaces(n, r):
                if not independent_subspace(B):
                    continue
                d, S = quotient_connection(n, B, piv)
                tQ = theta_cayley_abelian(d, S)
                thW = (7 ** r) * tQ
                E = gl_edges(d, S)
                alQ, chosen, msg = alpha_weighted(7 ** d, E, [1] * (7 ** d),
                                                   time_limit=10)
                recs.append({
                    "B": B.tolist(), "pivots": list(piv), "r": r,
                    "quotient_size": 7 ** d, "S_size": len(S),
                    "theta_Q": tQ, "theta_w": thW,
                    "root_theta_w": thW ** (1.0 / n),
                    "alpha_Q": alQ, "lift_size": (7 ** r) * (alQ if alQ else 0),
                })
        tight = [x for x in recs if abs(x["root_theta_w"] - THETA7) < 1e-7]
        best = max(recs, key=lambda x: x["root_theta_w"]) if recs else None
        roots = {}
        for x in recs:
            k = round(x["root_theta_w"], 6)
            roots[k] = roots.get(k, 0) + 1
        report[f"m{n}"]["coset_systems"] = {
            "count": len(recs), "best": best,
            "root_histogram": {str(k): v for k, v in sorted(roots.items())},
            "theta_tight_candidates": tight,
        }
        print(f"m={n} coset systems: {len(recs)}, root hist {roots}, tight {len(tight)}",
              flush=True)

    # ---------------- B. signed-permutation orbit partitions ----------------
    for n in (2, 3):
        types = sorted(set(tuple([sum(1 for x in v if absclass(x) == c) for c in range(4)])
                           for v in itertools.product(range(7), repeat=n)))
        groups = {t: [] for t in types}
        for v in itertools.product(range(7), repeat=n):
            t = tuple(sum(1 for x in v if absclass(x) == c) for c in range(4))
            groups[t].append(v)
        indep_ts = [t for t in types if is_independent(groups[t], n)]
        recs = []
        for part in set_partitions(indep_ts):
            versions = []
            ok = True
            for blk in part:
                ws = []
                for t in blk:
                    ws += groups[t]
                if not is_independent(ws, n):
                    ok = False
                    break
                versions.append(ws)
            if not ok:
                continue
            sc = screen(versions, n)
            if sc is None:
                continue
            sc["partition"] = [[list(t) for t in blk] for blk in part]
            recs.append(sc)
        best = max(recs, key=lambda x: x["root"]) if recs else None
        report[f"m{n}"]["signed_perm_orbit_partitions"] = {
            "independent_orbit_types": [list(t) for t in indep_ts],
            "count": len(recs), "best": best,
            "roots": sorted(set(round(x["root"], 6) for x in recs)),
        }
        print(f"m={n} signed-perm partitions: {len(recs)}, best root "
              f"{best['root'] if best else None}", flush=True)

    # ---------------- C. sign-flip independent orbits ----------------
    for n in (2, 3):
        groups = {}
        for v in itertools.product(range(7), repeat=n):
            key = tuple(absclass(x) for x in v)
            groups.setdefault(key, []).append(v)
        indep_keys = [k for k in groups if is_independent(groups[k], n)]
        # all independent orbits as separate versions
        versions = [groups[k] for k in indep_keys]
        sc = screen(versions, n)  # may be invalid if union? each version is a single orbit (independent)
        rec = {"independent_orbit_count": len(indep_keys),
               "orbit_sizes": [len(groups[k]) for k in indep_keys],
               "all_as_versions_screen": sc}
        print(f"m={n} sign-flip: indep orbits {len(indep_keys)}, "
              f"all-as-versions root {sc['root'] if sc else None}", flush=True)
        if n == 2:
            # all nonempty subsets of the 9 independent orbits as version sets
            subs = []
            for mask in range(1, 1 << len(indep_keys)):
                vers = [groups[indep_keys[i]] for i in range(len(indep_keys))
                        if mask >> i & 1]
                s2 = screen(vers, n)
                if s2 is not None:
                    s2["mask"] = mask
                    s2["keys"] = [list(indep_keys[i]) for i in range(len(indep_keys))
                                  if mask >> i & 1]
                    subs.append(s2)
            best = max(subs, key=lambda x: x["root"]) if subs else None
            rec["subsets_count"] = len(subs)
            rec["subset_best"] = best
            rec["subset_roots"] = sorted(set(round(x["root"], 6) for x in subs))
            print(f"  m=2 sign-flip subsets {len(subs)} best root "
                  f"{best['root'] if best else None}", flush=True)
        report[f"m{n}"]["sign_flip_orbit_systems"] = rec

    # ---------------- D. coordinate-permutation independent orbits ----------------
    for n in (2, 3):
        groups = {}
        for v in itertools.product(range(7), repeat=n):
            key = tuple(sorted(int(x) for x in v))
            groups.setdefault(key, []).append(v)
        indep_keys = [k for k in groups if is_independent(groups[k], n)]
        versions = [groups[k] for k in indep_keys]
        sc = screen(versions, n)
        report[f"m{n}"]["perm_orbit_systems"] = {
            "independent_orbit_count": len(indep_keys),
            "orbit_sizes": [len(groups[k]) for k in indep_keys],
            "all_as_versions_screen": sc,
        }
        print(f"m={n} permutation orbits: indep {len(indep_keys)}, "
              f"all-as-versions root {sc['root'] if sc else None}", flush=True)

    report["elapsed_s"] = round(time.time() - t0, 1)
    with open(os.path.join(outdir, "block_systems.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote block_systems.json; elapsed", report["elapsed_s"], "s")


if __name__ == "__main__":
    main()
