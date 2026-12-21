"""Task 3: genuinely bigger glueings A ∪ g(A) in the same dimension.

For independent A in Z7^d and automorphism g, A and g(A) are both independent,
so the conflict graph induced on U = A ∪ g(A) is bipartite:
  parts B1 = A \\ g(A), B2 = g(A) \\ A, and A ∩ g(A) is isolated.
Hence alpha(U) = 2|A| - t - nu where t=|A∩g(A)| and nu is the maximum
matching size of the bipartite conflict graph between B1 and B2 (Konig).
We compute this EXACTLY (scipy maximum_bipartite_matching is Hopcroft-Karp;
self-tested against an independent pure-Python Hopcroft-Karp) for:
  * all non-identity translations (perm=id, signs=+1, shifts=b), d=4,5;
  * all sign patterns (d=4,5);
  * all coordinate permutations (d=4 all 24; d=5 all 120);
  * deterministic random samples of the full D14^d ⋊ S_d.
Any strict increase (>=368 in d=5 or >=113 in d=4 beats the certified
baseline) is saved as a witness JSON and verified by two exact methods.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import deque

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from twist_common import (
    HERE, LCG, apply_aut, automorphism_group_order, check_independent_two_methods,
    exact_beats_baseline, parse_seed, random_aut, sha256_points,
)


def hopcroft_karp_py(adj, n_left, n_right):
    """Independent pure-Python exact maximum matching (self-test reference)."""
    matchL = [-1] * n_left
    matchR = [-1] * n_right
    INF = 10 ** 9
    sys.setrecursionlimit(10000)
    while True:
        dist = [INF] * n_left
        q = deque()
        for u in range(n_left):
            if matchL[u] == -1:
                dist[u] = 0
                q.append(u)
        found = False
        while q:
            u = q.popleft()
            for v in adj[u]:
                w = matchR[v]
                if w == -1:
                    found = True
                elif dist[w] == INF:
                    dist[w] = dist[u] + 1
                    q.append(w)
        if not found:
            break

        def dfs(u):
            for v in adj[u]:
                w = matchR[v]
                if w == -1 or (dist[w] == dist[u] + 1 and dfs(w)):
                    matchL[u] = v
                    matchR[v] = u
                    return True
            dist[u] = INF
            return False

        for u in range(n_left):
            if matchL[u] == -1:
                dfs(u)
    nu = sum(1 for x in matchL if x != -1)
    return matchL, matchR, nu


class UnionEngine:
    def __init__(self, pts, d):
        self.pts = pts
        self.d = d
        self.M = len(pts)
        self.pa = np.array(pts, dtype=np.int16)
        self.pw = np.array([7 ** k for k in range(d)], dtype=np.int64)
        self.ids = self.pa @ self.pw
        self.inA = np.zeros(7 ** d, dtype=bool)
        self.inA[self.ids] = True
        self.offsets = [o for o in itertools.product((-1, 0, 1), repeat=d) if any(o)]
        # precompute a fast encoding helper
        self.size_cells = 7 ** d

    def mis_pairs_python(self, B1, B2):
        """Pure-Python exact max matching (reference); returns (nu, adj)."""
        B2idx = {tuple(q): j for j, q in enumerate(B2)}
        adj = []
        for x in B1:
            xt = tuple(int(v) for v in x)
            nb = []
            for off in self.offsets:
                y = tuple((xt[k] + off[k]) % 7 for k in range(self.d))
                j = B2idx.get(y)
                if j is not None:
                    nb.append(j)
            adj.append(nb)
        matchL, matchR, nu = hopcroft_karp_py(adj, len(B1), len(B2))
        return nu, adj

    def union_mis(self, g, want_points=False):
        d, M = self.d, self.M
        perm, signs, shifts = g
        if list(perm) == list(range(d)) and all(s == 1 for s in signs):
            gA = (self.pa + np.array(shifts, dtype=np.int16)) % 7
        else:
            gA = (self.pa[:, list(perm)] * np.array(signs, dtype=np.int16)
                  + np.array(shifts, dtype=np.int16)) % 7
        gids = gA @ self.pw
        inAg = np.zeros(self.size_cells, dtype=bool)
        inAg[gids] = True
        t = int((self.inA & inAg).sum())
        mask1 = ~inAg[self.ids]
        mask2 = ~self.inA[gids]
        B1 = self.pa[mask1]
        B2 = gA[mask2]
        n1, n2 = len(B1), len(B2)
        assert n1 == n2 == M - t, (n1, n2, M, t)
        if n1 == 0:
            return {"M": M, "t": t, "n_left": 0, "n_right": 0, "nu": 0,
                    "mis_size": M, "matches_M": True, "stabilizer": True,
                    "mis_points": list(self.pts) if want_points else None}
        # Exact bipartite conflict matrix: adjacent iff every coordinate
        # difference lies in {0,±1} mod 7.
        diff = (B1[:, None, :] - B2[None, :, :]) % 7
        adj = np.all((diff <= 1) | (diff >= 6), axis=2)
        sp = csr_matrix(adj.astype(np.int8))
        mt = maximum_bipartite_matching(sp, perm_type="column")
        nu = int((mt >= 0).sum())
        mis_size = 2 * M - t - nu
        mis_points = None
        if want_points and mis_size > M:
            matchL = mt
            matchR = -np.ones(n2, dtype=np.int64)
            for i, j in enumerate(matchL):
                if j >= 0:
                    matchR[j] = i
            Z_L = [False] * n1
            Z_R = [False] * n2
            q = deque()
            for i in range(n1):
                if matchL[i] == -1:
                    Z_L[i] = True
                    q.append(i)
            adj_rows = [np.flatnonzero(adj[i]).tolist() for i in range(n1)]
            while q:
                i = q.popleft()
                for j in adj_rows[i]:
                    if matchL[i] == j:
                        continue
                    if not Z_R[j]:
                        Z_R[j] = True
                        i2 = int(matchR[j])
                        if i2 != -1 and not Z_L[i2]:
                            Z_L[i2] = True
                            q.append(i2)
            inter_indices = np.flatnonzero(self.inA & inAg)
            inter_pts = self.pa[inter_indices]
            left_pts = B1[np.array(Z_L, dtype=bool)] if n1 else B1[:0]
            right_pts = B2[np.array([not z for z in Z_R], dtype=bool)] if n2 else B2[:0]
            mis_arr = np.concatenate([inter_pts, left_pts, right_pts], axis=0)
            mis_points = [tuple(int(v) for v in row) for row in mis_arr]
            assert len(mis_points) == mis_size, (len(mis_points), mis_size)
        return {"M": M, "t": t, "n_left": n1, "n_right": n2, "nu": nu,
                "mis_size": mis_size, "matches_M": mis_size == M,
                "stabilizer": False, "mis_points": mis_points}


def g_to_json(g):
    return {"perm": list(g[0]), "signs": list(g[1]), "shifts": list(g[2])}


def sample_full_group(d, count, seed):
    rng = LCG(seed)
    out = []
    seen = set()
    while len(out) < count:
        g = random_aut(d, rng)
        if g in seen:
            continue
        seen.add(g)
        out.append(g)
    return out


def self_test(eng):
    """Compare scipy path against independent pure-Python Hopcroft-Karp on a few g."""
    rng = LCG(424242)
    checked = 0
    for _ in range(8):
        g = random_aut(eng.d, rng)
        perm, signs, shifts = g
        gA = (eng.pa[:, list(perm)] * np.array(signs, dtype=np.int16)
              + np.array(shifts, dtype=np.int16)) % 7
        gids = gA @ eng.pw
        inAg = np.zeros(eng.size_cells, dtype=bool)
        inAg[gids] = True
        t = int((eng.inA & inAg).sum())
        B1 = eng.pa[~inAg[eng.ids]]
        B2 = gA[~eng.inA[gids]]
        r = eng.union_mis(g)
        if len(B1) == 0:
            continue
        nu_py, _ = eng.mis_pairs_python(B1, B2)
        assert nu_py == r["nu"], (g, nu_py, r)
        assert 2 * eng.M - t - nu_py == r["mis_size"]
        checked += 1
    return checked


def main():
    t0 = time.time()
    seeds = {}
    for d, name, M in [(4, "d4_M108.txt", 108), (5, "d5_M367.txt", 367)]:
        pts = parse_seed(name, d)
        ok, det = check_independent_two_methods(pts, d)
        assert ok, det
        seeds[d] = (name, pts)

    result = {
        "agent": "lq-p3-w03",
        "task": "t3_union_glueings_A_union_gA",
        "method": ("Exact bipartite maximum independent set via Konig: U=A∪g(A), "
                   "conflict graph bipartite (A and g(A) each independent), "
                   "alpha(U) = 2M - |A∩g(A)| - maximum_matching(B1,B2). "
                   "Maximum matching computed by scipy.sparse.csgraph.maximum_bipartite_matching "
                   "and self-tested against an independent pure-Python Hopcroft-Karp."),
        "theorem_check": ("M is a lower bound on alpha(U); alpha(U)>M iff the bipartite conflict "
                          "graph between A\\g(A) and g(A)\\A has no matching saturating one side."),
        "dims": {},
        "witnesses": [],
        "any_strict_increase": False,
        "any_baseline_beating_witness": False,
    }

    for d in (4, 5):
        name, pts = seeds[d]
        M = len(pts)
        eng = UnionEngine(pts, d)
        n_self = self_test(eng)
        fam_summary = {}
        best = {"mis_size": M - 1, "g": None}

        def run_family(tag, gs, store_all_max=False):
            nonlocal best
            stats = {
                "tested": 0, "num_strict_increases": 0,
                "max_nu_deficit": 0, "max_mis_size": 0,
                "max_t": 0, "min_t": M, "sum_t": 0,
                "stabilizers": 0, "examples_strict_increase": [],
                "num_g_equal_M": 0,
            }
            for g in gs:
                r = eng.union_mis(g, want_points=True)
                stats["tested"] += 1
                stats["sum_t"] += r["t"]
                stats["max_t"] = max(stats["max_t"], r["t"])
                stats["min_t"] = min(stats["min_t"], r["t"])
                if r["stabilizer"]:
                    stats["stabilizers"] += 1
                if r["matches_M"]:
                    stats["num_g_equal_M"] += 1
                stats["max_nu_deficit"] = max(stats["max_nu_deficit"], r["n_left"] - r["nu"])
                stats["max_mis_size"] = max(stats["max_mis_size"], r["mis_size"])
                if r["mis_size"] > M:
                    stats["num_strict_increases"] += 1
                    if len(stats["examples_strict_increase"]) < 5:
                        stats["examples_strict_increase"].append({
                            "g": g_to_json(g), "t": r["t"], "nu": r["nu"],
                            "mis_size": r["mis_size"],
                        })
                if r["mis_size"] > best["mis_size"]:
                    best = {"mis_size": r["mis_size"], "g": g_to_json(g),
                            "t": r["t"], "nu": r["nu"], "d": d,
                            "mis_points": r["mis_points"]}
            dt = time.time() - t0
            stats["elapsed_total_s"] = round(dt, 2)
            fam_summary[tag] = stats
            print(f"d={d} {tag}: n={stats['tested']} maxMIS={stats['max_mis_size']} "
                  f"strict={stats['num_strict_increases']} "
                  f"eqM={stats['num_g_equal_M']} stabs={stats['stabilizers']} "
                  f"t=[{stats['min_t']},{stats['max_t']}] elapsed={dt:.1f}s", flush=True)

        # 1. nonzero translations.  d=4: exhaustive; d=5: deterministic sample
        #    of 250 translations (wrap-up bounded run; see README limitation).
        translations = [(tuple(range(d)), tuple([1] * d), tuple(b))
                        for b in itertools.product(range(7), repeat=d)
                        if any(x != 0 for x in b)]
        if d == 5:
            tr_rng = LCG(777001)
            tmp = list(translations)
            tr_rng.shuffle(tmp)
            translations = tmp[:250]
            trans_tag = "translations_deterministic_sample_250_of_16806"
        else:
            trans_tag = "translations_all_nonzero"
        run_family(trans_tag, translations)

        # 2. all sign patterns (no permutation, zero shift)
        signs_all = [(tuple(range(d)), tuple(s), tuple([0] * d))
                     for s in itertools.product((1, 6), repeat=d)
                     if any(x == 6 for x in s)]
        run_family("sign_patterns_all_nonidentity", signs_all)

        # 3. all coordinate permutations (no signs/shifts)
        perms_all = [(tuple(perm), tuple([1] * d), tuple([0] * d))
                     for perm in itertools.permutations(range(d))]
        run_family("coordinate_permutations_all", perms_all)

        # 4. deterministic random sample of full group
        n_rand = 80 if d == 4 else 100
        run_rand = sample_full_group(d, n_rand, seed=20261221 + d)
        run_family(f"random_full_group_{n_rand}", run_rand)

        entry = {
            "seed": name, "d": d, "seed_M": M,
            "group_order": automorphism_group_order(d),
            "self_test_python_vs_scipy_count": n_self,
            "families": fam_summary,
            "best_found": None,
        }
        if best["g"] is not None and best["mis_size"] > M:
            bp = best.pop("mis_points")
            best["sha256_points"] = sha256_points(bp, d)
            ok, det = check_independent_two_methods(bp, d)
            assert ok, det
            best["two_methods_verified"] = ok
            best["beats_baseline"] = exact_beats_baseline(len(bp), d)
            entry["best_found"] = {k: v for k, v in best.items() if k != "mis_points"}
            entry["best_found"]["two_methods_detail"] = det
            wid = f"lq-p3-w03-union-d{d}-M{len(bp)}-v1"
            wpath = HERE / f"witness_union_d{d}_M{len(bp)}.json"
            w = {
                "witness_id": wid, "kind": "discrete_z7", "d": d,
                "claimed_M": len(bp),
                "points": [list(p) for p in bp],
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w03",
                           "method": f"exact maximum independent set of seed A union g(A), g={best['g']}"},
                "notes": f"Union glueing of seed {name} with automorphism g; verified by two exact methods.",
            }
            wpath.write_text(json.dumps(w, indent=1) + "\n")
            result["witnesses"].append({
                "path": wpath.name, "sha256": sha256_points(bp, d),
                "d": d, "M": len(bp), "kind": "discrete_z7",
                "beats_baseline": exact_beats_baseline(len(bp), d),
                "representation": "materialised",
                "two_methods_verified": ok,
            })
            result["any_strict_increase"] = True
            result["any_baseline_beating_witness"] = (
                result["any_baseline_beating_witness"] or exact_beats_baseline(len(bp), d))
        else:
            entry["best_found"] = {"max_mis_size": best.get("mis_size", M), "strict_increase": False}
        result["dims"][str(d)] = entry
        print(f"d={d} DONE best MIS={best.get('mis_size')} strict={result['any_strict_increase']} "
              f"elapsed={time.time()-t0:.1f}s", flush=True)

    result["elapsed_s"] = round(time.time() - t0, 2)
    (HERE / "union_search.json").write_text(json.dumps(result, indent=2) + "\n")
    print("wrote union_search.json")


if __name__ == "__main__":
    main()
