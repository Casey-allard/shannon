#!/usr/bin/env python3
"""Gauge / quotient codes for C7^n (optimised).

(1) Translation-invariant codes = unions of cosets of a subgroup H <= Z7^n.
    Independent only if H itself is independent (H cap S = {0}).  Then codes
    lift from independent sets of the quotient Cayley graph
    Q_H = Cay(Z7^n/H, S mod H).
(2) Signed-permutation invariant codes (full linear symmetry of S): orbits are
    types (n0,n1,n2,n3); maximum weight independent set in the orbit graph.
(3) Sign-flip invariant codes for n<=4.
(4) Explicit [5,3] linear code and random-sample checks for n=5 quotients.

Run:  CUDA_VISIBLE_DEVICES="" python3 -B -W error scripts/quotient_codes.py
"""
import itertools
import json
import math
import os
import random
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

Sdiff = set(itertools.product((-1 % 7, 0, 1), repeat=1))  # placeholder


def s_diff(n):
    return set(itertools.product((-1 % 7, 0, 1), repeat=n)) - {(0,) * n}


def in_S(v):
    return all((int(x) % 7) in (0, 1, 6) for x in v)


# --------------------------------------------------------------------------
# RREF subspaces and quotient graphs
# --------------------------------------------------------------------------
def rref_subspaces(n, r):
    """Yield (B, pivots) for every r-subspace in RREF over F7."""
    for pivots in itertools.combinations(range(n), r):
        free_cols = []
        for i, p in enumerate(pivots):
            free_cols.append([c for c in range(p + 1, n) if c not in pivots])
        sizes = [7 ** len(fc) for fc in free_cols]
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
                for c in free_cols[i]:
                    B[i, c] = idx % 7
                    idx //= 7
            yield B, tuple(pivots)


def span_nonzero(B):
    r = B.shape[0]
    out = []
    for coeffs in itertools.product(range(7), repeat=r):
        if all(c == 0 for c in coeffs):
            continue
        out.append((np.array(coeffs, dtype=np.int64) @ B) % 7)
    return np.array(out, dtype=np.int64)


def is_independent_subspace(B):
    for v in span_nonzero(B):
        if in_S(v):
            return False
    return True


def reduce_mod_H(x, B, pivots):
    v = np.array(x, dtype=np.int64) % 7
    for i, p in enumerate(pivots):
        c = int(v[p]) % 7
        if c:
            v = (v - c * B[i]) % 7
    return v


def quotient_connection(n, B, pivots):
    """Return (d, S_H list of tuples in Z7^d)."""
    nonp = [c for c in range(n) if c not in pivots]
    S = set()
    for x in itertools.product((-1 % 7, 0, 1), repeat=n):
        if all(xi == 0 for xi in x):
            continue
        red = reduce_mod_H(x, B, pivots)
        S.add(tuple(int(red[c]) for c in nonp))
    return len(nonp), sorted(S)


def rref_mod7(B):
    """RREF of a matrix over F7; returns (R, pivots)."""
    M = np.array(B, dtype=np.int64) % 7
    rows, cols = M.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        p = None
        for i in range(r, rows):
            if M[i, c] % 7:
                p = i
                break
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        inv = pow(int(M[r, c]), -1, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(rows):
            if i != r and M[i, c]:
                M[i] = (M[i] - int(M[i, c]) * M[r]) % 7
        piv.append(c)
        r += 1
    return M[:r], tuple(piv)


def random_independent_subspace(n, r, rng):
    for _ in range(100):
        B = np.array([[rng.randrange(7) for _ in range(n)] for _ in range(r)], dtype=np.int64)
        if np.linalg.matrix_rank(B) < r:
            # still ok: fix via RREF
            pass
        R, piv = rref_mod7(B)
        if len(piv) < r:
            continue
        if is_independent_subspace(R):
            return R, piv
    return None


def hoffman_bound_cayley(d, Sset):
    """Hoffman ratio bound for Cayley graph on Z7^d with connection Sset."""
    arr = np.zeros(7 ** d, dtype=np.float64)
    idx = np.arange(7 ** d)
    # decode
    coords = np.zeros((7 ** d, d), dtype=np.int64)
    tmp = idx.copy()
    for k in range(d):
        coords[:, k] = tmp % 7
        tmp //= 7
    for s in Sset:
        code = sum(int(s[k]) * (7 ** k) for k in range(d))
        arr[code] = 1.0
    F = np.fft.fftn(arr.reshape([7] * d)).real
    deg = len(Sset)
    lam_min = float(F.min())
    if lam_min >= 0 or deg == 0:
        return 7 ** d, deg, lam_min
    return (7 ** d) * (-lam_min) / (deg - lam_min), deg, lam_min


def greedy_indep_cayley(d, Sset, trials=30, target=None, seed=1, max_vertices=None):
    """Randomised greedy independent set in Cayley graph on Z7^d."""
    n = 7 ** d
    verts = list(itertools.product(range(7), repeat=d))
    S = set(Sset)
    rng = random.Random(seed)
    best = []
    for _ in range(trials):
        order = list(range(n))
        rng.shuffle(order)
        chosen = []
        for vi in order:
            v = verts[vi]
            ok = True
            for u in chosen:
                w = tuple((v[k] - u[k]) % 7 for k in range(d))
                if w in S:
                    ok = False
                    break
            if ok:
                chosen.append(v)
                if target is not None and len(chosen) >= target:
                    return chosen
        if len(chosen) > len(best):
            best = chosen
    return best


def max_independent_set(N, edges, time_limit=None):
    if not edges:
        return N, list(range(N)), "trivial"
    A = lil_matrix((len(edges), N))
    for k, (i, j) in enumerate(edges):
        A[k, i] = 1
        A[k, j] = 1
    opts = {"disp": False}
    if time_limit:
        opts["time_limit"] = time_limit
        opts["mip_rel_gap"] = 0.0
    res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), -np.inf * np.ones(len(edges)),
                                            np.ones(len(edges))), options=opts)
    if res.x is None:
        return None, None, res.message
    return int(round(-res.fun)), [i for i in range(N) if res.x[i] > 0.5], res.message


def cayley_edges(d, Sset):
    verts = list(itertools.product(range(7), repeat=d))
    idx = {v: i for i, v in enumerate(verts)}
    edges = set()
    for i, v in enumerate(verts):
        for s in Sset:
            w = tuple((v[k] + s[k]) % 7 for k in range(d))
            j = idx[w]
            if i < j:
                edges.add((i, j))
    return verts, sorted(edges)


# --------------------------------------------------------------------------
# Shell codes (signed permutations / sign flips)
# --------------------------------------------------------------------------
def type_of(v):
    n = len(v)
    n0 = sum(1 for x in v if int(x) % 7 == 0)
    n1 = sum(1 for x in v if int(x) % 7 in (1, 6))
    n2 = sum(1 for x in v if int(x) % 7 in (2, 5))
    return (n0, n1, n2, n - n0 - n1 - n2)


def signed_perm_orbit_graph(n):
    ts = []
    for n0 in range(n + 1):
        for n1 in range(n + 1 - n0):
            for n2 in range(n + 1 - n0 - n1):
                ts.append((n0, n1, n2, n - n0 - n1 - n2))
    ts = sorted(ts, reverse=True)
    tidx = {t: i for i, t in enumerate(ts)}
    Sd = s_diff(n)
    adj = [set() for _ in ts]
    for i, t in enumerate(ts):
        n0, n1, n2, n3 = t
        z = tuple([0] * n0 + [1] * n1 + [2] * n2 + [3] * n3)
        for s in Sd:
            w = tuple((z[k] + s[k]) % 7 for k in range(n))
            j = tidx[type_of(w)]
            adj[i].add(j)
            adj[j].add(i)
    return ts, tidx, adj


def max_weight_indep(ts, adj, weights):
    N = len(ts)
    ub = np.ones(N)
    for i in range(N):
        if i in adj[i]:
            ub[i] = 0.0
    edges = []
    for i in range(N):
        for j in adj[i]:
            if j > i and ub[i] > 0 and ub[j] > 0:
                edges.append((i, j))
    rows = len(edges)
    cons = None
    if rows:
        A = lil_matrix((rows, N))
        for k, (i, j) in enumerate(edges):
            A[k, i] = 1
            A[k, j] = 1
        cons = LinearConstraint(A.tocsr(), -np.inf * np.ones(rows), np.ones(rows))
    res = milp(c=-weights, integrality=np.ones(N), bounds=Bounds(np.zeros(N), ub),
               constraints=cons, options={"disp": False})
    if res.x is None:
        return None, None
    chosen = [i for i in range(N) if res.x[i] > 0.5]
    return int(round(-res.fun)), chosen


def orbit_weight_signed_perm(t):
    n = sum(t)
    n0, n1, n2, n3 = t
    return (math.factorial(n) // (math.factorial(n0) * math.factorial(n1)
                                  * math.factorial(n2) * math.factorial(n3))
            * 2 ** (n1 + n2 + n3))


def verify_signed_perm_code(n, ts_chosen):
    chosen = set(ts_chosen)
    code = []
    weights = {}
    for t in ts_chosen:
        weights[t] = orbit_weight_signed_perm(t)
    Sd = s_diff(n)
    for v in itertools.product(range(7), repeat=n):
        if type_of(v) in chosen:
            code.append(v)
    cs = set(code)
    for v in code:
        for s in Sd:
            w = tuple((v[k] + s[k]) % 7 for k in range(n))
            if w in cs:
                return False, len(code)
    return True, len(code)


def sign_flip_orbits(n):
    """Orbits of sign flips on Z7^n indexed by |coord| in {0,1,2,3}^n."""
    orbits = list(itertools.product(range(4), repeat=n))
    oidx = {o: i for i, o in enumerate(orbits)}
    Sd = s_diff(n)
    adj = [set() for _ in orbits]
    for i, o in enumerate(orbits):
        z = o
        for s in Sd:
            w = tuple((z[k] + s[k]) % 7 for k in range(n))
            wabs = tuple(min(int(x), 7 - int(x)) for x in w)
            j = oidx[wabs]
            adj[i].add(j)
            adj[j].add(i)
    weights = np.array([2 ** sum(1 for x in o if x != 0) for o in orbits], dtype=np.float64)
    return orbits, oidx, adj, weights


# --------------------------------------------------------------------------
def main():
    t0 = time.time()
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    report = {}

    # ---- special explicit linear [5,3] code ----
    words = []
    for x2, x3, x4 in itertools.product(range(7), repeat=3):
        x0 = (-x2 - x3 - 3 * x4) % 7
        x1 = (-2 * x2 - 4 * x3 - x4) % 7
        words.append((x0, x1, x2, x3, x4))
    ws = set(words)
    conf = False
    for v in words:
        for s in s_diff(5):
            w = tuple((v[k] + s[k]) % 7 for k in range(5))
            if w in ws:
                conf = True
                break
        if conf:
            break
    report["linear_5_3"] = {"size": len(words), "independent": not conf,
                            "parity_check_rows": [[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]]}
    print("linear [5,3] code size 343 independent:", not conf, flush=True)

    # ---- n=2,3 full quotient enumeration ----
    report["quotients_small"] = []
    for n in (2, 3):
        total = 0
        indep = 0
        best = {"lift_size": 0}
        for r in range(1, n):
            for B, piv in rref_subspaces(n, r):
                total += 1
                if not is_independent_subspace(B):
                    continue
                indep += 1
                d, SH = quotient_connection(n, B, piv)
                verts, edges = cayley_edges(d, SH)
                val, chosen, msg = max_independent_set(7 ** d, edges)
                rec = {"n": n, "r": r, "pivots": list(piv), "B": B.tolist(),
                       "d": d, "quotient_size": 7 ** d, "|S_H|": len(SH),
                       "alpha_Q": val, "lift_size": (7 ** r) * int(val)}
                if rec["lift_size"] > best["lift_size"]:
                    best = rec
        rec = {"n": n, "subspaces_total": total, "independent_subspaces": indep,
               "best": best}
        report["quotients_small"].append(rec)
        print(f"n={n} quotients: total={total} independent={indep} best={best['lift_size']}",
              flush=True)

    # ---- n=4 full enumeration ----
    n = 4
    counts = {}
    best_r2 = {"lift_size": 0, "examples": []}
    r2_alpha2 = 0
    r2_total_indep = 0
    r1_records = []
    r1_indep = 0
    for r in (1, 2, 3):
        cnt = 0
        for B, piv in rref_subspaces(n, r):
            if not is_independent_subspace(B):
                continue
            cnt += 1
            if r == 2:
                r2_total_indep += 1
                d, SH = quotient_connection(n, B, piv)
                # quotient Q on Z7^2 (49 vertices); alpha<=2 by alpha(C7^4)=108
                # alpha=2 iff S_H != all nonzero (has a non-edge)
                if len(SH) < 48:
                    r2_alpha2 += 1
                    if best_r2["lift_size"] < 98:
                        best_r2 = {"lift_size": 98, "pivots": list(piv),
                                   "B": B.tolist(), "|S_H|": len(SH)}
            elif r == 1:
                r1_indep += 1
                d, SH = quotient_connection(n, B, piv)
                hoff, deg, lmin = hoffman_bound_cayley(d, SH)
                # greedy lower bound
                g = greedy_indep_cayley(d, SH, trials=8, seed=17)
                r1_records.append({"B": B.tolist(), "pivots": list(piv),
                                   "|S_H|": len(SH), "hoffman": hoff,
                                   "greedy": len(g), "deg": deg, "lmin": lmin})
        counts[r] = cnt
        print(f"n=4 r={r}: independent subspaces = {cnt}", flush=True)
    r1_hoff_max = max((x["hoffman"] for x in r1_records), default=None)
    r1_greedy_max = max((x["greedy"] for x in r1_records), default=None)
    r1_best = max(r1_records, key=lambda x: x["greedy"]) if r1_records else None
    report["quotients_n4"] = {
        "independent_counts": counts,
        "r2_independent": r2_total_indep, "r2_alpha2_count": r2_alpha2,
        "r2_best_lift": best_r2,
        "r1_independent": r1_indep, "r1_hoffman_max": r1_hoff_max,
        "r1_greedy_max": r1_greedy_max, "r1_best": r1_best,
    }
    print(f"n=4 r=2: indep={r2_total_indep}, alpha>=2 count={r2_alpha2}, max lift 98",
          flush=True)
    print(f"n=4 r=1: indep={r1_indep} hoffman_max={r1_hoff_max:.4f} "
          f"greedy_max={r1_greedy_max}", flush=True)

    # ---- n=5 random samples r=2 and r=1 ----
    rng = random.Random(20261221)
    # r=2 sample
    samp_r2 = 300
    r2_stats = {"samples": 0, "max_hoffman": 0, "max_greedy": 0,
                "best": None, "hist_greedy": {}}
    for it in range(samp_r2):
        res = random_independent_subspace(5, 2, rng)
        if res is None:
            continue
        R, piv = res
        d, SH = quotient_connection(5, R, piv)
        r2_stats["samples"] += 1
        hoff, deg, lmin = hoffman_bound_cayley(d, SH)
        g = greedy_indep_cayley(d, SH, trials=4, seed=it, target=8)
        gl = len(g)
        r2_stats["max_hoffman"] = max(r2_stats["max_hoffman"], hoff)
        r2_stats["max_greedy"] = max(r2_stats["max_greedy"], gl)
        r2_stats["hist_greedy"][gl] = r2_stats["hist_greedy"].get(gl, 0) + 1
        if gl >= r2_stats["max_greedy"] and r2_stats["best"] is None or gl > (r2_stats["best"]["greedy"] if r2_stats["best"] else 0):
            r2_stats["best"] = {"B": R.tolist(), "pivots": list(piv),
                                "|S_H|": len(SH), "hoffman": hoff, "greedy": gl,
                                "sample_index": it}
        if it % 50 == 0:
            print(f"n=5 r=2 sample {it}: max_greedy={r2_stats['max_greedy']} "
                  f"max_hoffman={r2_stats['max_hoffman']:.3f}", flush=True)
    report["n5_r2_sample"] = r2_stats
    print("n=5 r=2 result:", {k: v for k, v in r2_stats.items() if k != "best"}, flush=True)

    # r=1 sample (quotient Z7^4 = 2401 vertices)
    samp_r1 = 40
    r1_stats = {"samples": 0, "max_hoffman": 0, "hoffman_list": [],
                "greedy_max": 0, "best": None}
    for it in range(samp_r1):
        res = random_independent_subspace(5, 1, rng)
        if res is None:
            continue
        R, piv = res
        d, SH = quotient_connection(5, R, piv)
        r1_stats["samples"] += 1
        hoff, deg, lmin = hoffman_bound_cayley(d, SH)
        r1_stats["max_hoffman"] = max(r1_stats["max_hoffman"], hoff)
        if len(r1_stats["hoffman_list"]) < 10:
            r1_stats["hoffman_list"].append(round(hoff, 3))
        # greedy only if Hoffman > 50
        if hoff > 45:
            g = greedy_indep_cayley(d, SH, trials=2, seed=it)
            if len(g) > r1_stats["greedy_max"]:
                r1_stats["greedy_max"] = len(g)
                r1_stats["best"] = {"B": R.tolist(), "pivots": list(piv),
                                    "|S_H|": len(SH), "hoffman": hoff,
                                    "greedy": len(g)}
        if it % 10 == 0:
            print(f"n=5 r=1 sample {it}: max_hoffman={r1_stats['max_hoffman']:.3f}",
                  flush=True)
    report["n5_r1_sample"] = r1_stats
    print("n=5 r=1 sample:", {k: v for k, v in r1_stats.items() if k != "best"}, flush=True)

    # n=5 r=3: explicit [5,3] quotient check
    H = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int64)
    # nullspace basis: free coords 2,3,4 -> rows
    B5 = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=np.int64) % 7
    R, piv = rref_mod7(B5)
    assert len(piv) == 3
    d, SH = quotient_connection(5, R, piv)
    report["n5_r3_explicit"] = {"B": R.tolist(), "pivots": list(piv), "d": d,
                                "quotient_size": 7 ** d, "|S_H|": len(SH)}
    print("n=5 r=3 explicit quotient |S_H| out of", 7 ** d - 1, ":", len(SH), flush=True)

    # ---- shell (signed permutation invariant) codes n=2..5 ----
    report["shell_codes"] = []
    for n in (2, 3, 4, 5):
        ts, tidx, adj = signed_perm_orbit_graph(n)
        weights = np.array([orbit_weight_signed_perm(t) for t in ts], dtype=np.float64)
        val, chosen = max_weight_indep(ts, adj, weights)
        chosen_types = [ts[i] for i in chosen]
        ok, sz = verify_signed_perm_code(n, chosen_types)
        rec = {"n": n, "size": sz, "independent_verified": ok,
               "chosen_types": chosen_types}
        report["shell_codes"].append(rec)
        print(f"signed-perm shell n={n}: size={sz} verified={ok} "
              f"rate={sz ** (1.0 / n):.9f}", flush=True)

    # sign-flip invariant codes n=2..4
    report["sign_flip_codes"] = []
    for n in (2, 3, 4):
        orbits, oidx, adj, w = sign_flip_orbits(n)
        val, chosen = max_weight_indep(orbits, adj, w)
        chosen_orbits = [orbits[i] for i in chosen]
        code = []
        for v in itertools.product(range(7), repeat=n):
            av = tuple(min(int(x), 7 - int(x)) for x in v)
            if av in set(chosen_orbits):
                code.append(v)
        cs = set(code)
        ok = True
        Sd = s_diff(n)
        for v in code:
            for s in Sd:
                if tuple((v[k] + s[k]) % 7 for k in range(n)) in cs:
                    ok = False
                    break
            if not ok:
                break
        rec = {"n": n, "size": len(code), "verified": ok,
               "chosen_orbits": chosen_orbits}
        report["sign_flip_codes"].append(rec)
        print(f"sign-flip invariant n={n}: size={len(code)} verified={ok} "
              f"rate={len(code) ** (1.0 / n):.9f}", flush=True)

    with open(os.path.join(outdir, "quotient_codes.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote quotient_codes.json; elapsed", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
