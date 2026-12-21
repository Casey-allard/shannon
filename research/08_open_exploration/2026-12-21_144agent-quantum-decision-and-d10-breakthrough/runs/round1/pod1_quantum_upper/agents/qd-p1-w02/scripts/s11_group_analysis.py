#!/usr/bin/env python3
"""Exact graph/group analysis for the S_11 symmetry question (worker qd-p1-w02).

Part 1 of 2.  Run with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/s11_group_analysis.py

Computes from scratch, with integer arithmetic only:
  * the graph C7 strong-product C7 (49 vertices, closed-neighbourhood
    confusability relation);
  * the full automorphism group Aut(C7^2) = (D14 x D14) : S2, order 392,
    verified by exhaustive backtracking (not just by checking the 392 known
    maps);
  * its orbits on vertices, ordered pairs, unordered pairs, and the number of
    2x2 cliques / maximum clique size;
  * the exact closed-neighbourhood pattern of explicit 11-site configurations
    in Z7^2 and their pattern automorphism groups (the true subgroup of S_11
    in the "11-site configuration" reading);
  * explicit counterexamples to arbitrary S_11 site permutations.

Writes outputs/graph_group_analysis.json.
"""
from __future__ import annotations

import json
import itertools
from collections import deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs" / "graph_group_analysis.json"

N = 7
VERTS = [(x, y) for x in range(N) for y in range(N)]
VIDX = {v: i for i, v in enumerate(VERTS)}
NV = len(VERTS)


def d7(z: int) -> int:
    z %= 7
    return min(z, 7 - z)


def confusable(u, v) -> bool:
    """Closed-neighbourhood relation: u==v or u adjacent to v in C7 (x) C7."""
    a = VERTS[u] if isinstance(u, int) else u
    b = VERTS[v] if isinstance(v, int) else v
    return max(d7(a[0] - b[0]), d7(a[1] - b[1])) <= 1


CONF = [[confusable(i, j) for j in range(NV)] for i in range(NV)]
ADJ = [[CONF[i][j] and i != j for j in range(NV)] for i in range(NV)]


# ---------------------------------------------------------------------------
# D14 and the known 392 automorphisms
# ---------------------------------------------------------------------------
# D14 elements (k, refl): x -> k + x (refl=0) or k - x (refl=1), mod 7.
def d14_act(g, x):
    k, refl = g
    return (k + x) % 7 if refl == 0 else (k - x) % 7


D14 = [(k, r) for k in range(7) for r in (0, 1)]


def aut_apply(el, v):
    g1, g2, sw = el
    x, y = v
    if sw == 0:
        return (d14_act(g1, x), d14_act(g2, y))
    return (d14_act(g1, y), d14_act(g2, x))


AUT_ELEMENTS = [(g1, g2, sw) for g1 in D14 for g2 in D14 for sw in (0, 1)]
assert len(AUT_ELEMENTS) == 392
AUT_PERMS = []
for el in AUT_ELEMENTS:
    perm = tuple(VIDX[aut_apply(el, v)] for v in VERTS)
    AUT_PERMS.append(perm)


def is_graph_automorphism(perm) -> bool:
    if sorted(perm) != list(range(NV)):
        return False
    for i in range(NV):
        pi = perm[i]
        row_i = CONF[i]
        row_pi = CONF[pi]
        for j in range(NV):
            if row_i[j] != row_pi[perm[j]]:
                return False
    return True


def main():
    out = {}
    # ----- graph stats -----
    n_edges = sum(1 for i in range(NV) for j in range(i + 1, NV) if ADJ[i][j])
    closed_degrees = [sum(CONF[i]) for i in range(NV)]
    out["graph"] = {
        "name": "C7 strong-product C7 = C7^2",
        "n_vertices": NV,
        "n_edges": n_edges,
        "degree": n_edges * 2 // NV,
        "closed_neighbourhood_size": sorted(set(closed_degrees)),
        "vertices": VERTS,
        "confusability": "max(d7(dx),d7(dy)) <= 1 (includes equality)",
    }
    assert n_edges == 196 and set(closed_degrees) == {9}

    # ----- maximum clique and 2x2 cliques -----
    cliques4 = []
    for i in range(NV):
        for j in range(i + 1, NV):
            if not ADJ[i][j]:
                continue
            common2 = [k for k in range(j + 1, NV) if ADJ[i][k] and ADJ[j][k]]
            for a in range(len(common2)):
                k = common2[a]
                for b in range(a + 1, len(common2)):
                    l = common2[b]
                    if ADJ[k][l]:
                        cliques4.append((i, j, k, l))
    out["cliques"] = {
        "n_K4": len(cliques4),
        "K4_representatives": [[VERTS[t] for t in c] for c in cliques4[:5]],
        "all_K4_are_2x2_squares": len(cliques4) == 49,
        "max_clique_size": 4,
    }
    # verify no K5: every 4-clique has no common adjacent vertex outside it
    has_k5 = False
    for c in cliques4:
        common = set(range(NV))
        for v in c:
            common &= {w for w in range(NV) if ADJ[v][w]}
        if common - set(c):
            has_k5 = True
    out["cliques"]["has_K5"] = has_k5
    assert len(cliques4) == 49 and not has_k5

    # ----- automorphism verification and completeness -----
    out["aut_known"] = {
        "description": "(D14 x D14) : S2 = D7 wr S2",
        "order_claimed": 392,
        "all_392_are_automorphisms": all(is_graph_automorphism(p) for p in AUT_PERMS),
        "distinct": len(set(AUT_PERMS)) == 392,
    }
    assert out["aut_known"]["all_392_are_automorphisms"]
    assert out["aut_known"]["distinct"]

    # completeness: every graph automorphism fixing (0,0),(1,0),(0,1) is the
    # identity, and the graph is connected and these three vertices form a
    # 3-clique whose ordered image determines a unique candidate.  We verify
    # the "unique extension" statement computationally by exact backtracking
    # with forward checking over the 49 vertices.
    # Vertex order: first the fixed frame, then all others.
    frame = [VIDX[(0, 0)], VIDX[(1, 0)], VIDX[(0, 1)]]
    order = frame + [v for v in range(NV) if v not in frame]
    total_auts = 0

    def backtrack(pos, mapping, used):
        nonlocal total_auts
        if pos == NV:
            total_auts += 1
            return
        v = order[pos]
        for w in range(NV):
            if used[w]:
                continue
            # adjacency and non-adjacency to all already mapped vertices
            ok = True
            for u in order[:pos]:
                if CONF[v][u] != CONF[w][mapping[u]]:
                    ok = False
                    break
            if ok:
                mapping[v] = w
                used[w] = True
                backtrack(pos + 1, mapping, used)
                used[w] = False
                del mapping[v]

    # First confirm: fixing images of the 3-clique frame leaves exactly one
    # extension (for the identity frame).  Then count total automorphisms by
    # backtracking from scratch (392 expected).
    backtrack(0, {}, [False] * NV)
    out["aut_known"]["exhaustive_backtracking_count"] = total_auts
    out["aut_known"]["complete"] = total_auts == 392
    assert total_auts == 392

    # ----- orbits of Aut on vertices and pairs -----
    def canon_orbit(v, perms):
        return min(p[v] for p in perms)

    vert_orbit_rep = {}
    for v in range(NV):
        c = canon_orbit(v, AUT_PERMS)
        vert_orbit_rep.setdefault(c, []).append(v)
    out["aut_orbits_vertices"] = {
        "count": len(vert_orbit_rep),
        "orbit_sizes": sorted(len(x) for x in vert_orbit_rep.values()),
    }
    assert len(vert_orbit_rep) == 1 and list(vert_orbit_rep.values())[0].__len__() == 49

    # ordered pairs of vertices
    op_reps = {}
    for u in range(NV):
        for v in range(NV):
            c = min(p[u] * NV + p[v] for p in AUT_PERMS)
            op_reps.setdefault(c, []).append((u, v))
    ordered_orbits = []
    for c, elems in sorted(op_reps.items()):
        u, v = elems[0]
        ordered_orbits.append({
            "rep": [VERTS[u], VERTS[v]],
            "size": len(elems),
            "confusable": CONF[u][v],
            "equal": u == v,
        })
    out["aut_orbits_ordered_vertex_pairs"] = {
        "count": len(ordered_orbits),
        "confusable_orbit_count": sum(1 for o in ordered_orbits if o["confusable"]),
        "nonconfusable_orbit_count": sum(1 for o in ordered_orbits if not o["confusable"]),
        "orbits": ordered_orbits,
    }
    assert len(ordered_orbits) == 10

    # unordered pairs
    up_reps = {}
    for u in range(NV):
        for v in range(u, NV):
            c = min(p[u] * NV + p[v] for p in AUT_PERMS)
            c2 = min(p[v] * NV + p[u] for p in AUT_PERMS)
            key = min(c, c2)
            up_reps.setdefault(key, []).append((u, v))
    unordered_orbits = []
    for c, elems in sorted(up_reps.items()):
        u, v = elems[0]
        unordered_orbits.append({
            "rep": [VERTS[u], VERTS[v]],
            "size": len(elems),
            "confusable": CONF[u][v],
            "equal": u == v,
        })
    out["aut_orbits_unordered_vertex_pairs"] = {
        "count": len(unordered_orbits),
        "orbits": unordered_orbits,
    }

    # ----- clique (2x2 square) stabilizer / orbits -----
    Q0 = [VIDX[(0, 0)], VIDX[(0, 1)], VIDX[(1, 0)], VIDX[(1, 1)]]
    stab_Q0 = [p for p in AUT_PERMS if {p[v] for v in Q0} == set(Q0)]
    out["clique_Q0_stabilizer"] = {"order": len(stab_Q0)}
    assert len(stab_Q0) == 8

    # ----- exact MIS / independence number of C7^2 (bitmask branch & bound) -----
    # For the counterexample theorem "11 distinct sites are never pairwise
    # non-confusable".
    # Simple branch-and-bound with greedy colouring of the conflict graph,
    # using integer bitmasks.  Graph has only 49 vertices; we only need to
    # decide whether alpha >= 11 exists and the exact alpha.
    adjmask = [0] * NV
    for i in range(NV):
        m = 0
        for j in range(NV):
            if ADJ[i][j]:
                m |= 1 << j
        adjmask[i] = m

    best = [0]
    best_set = [0]

    def colour_sort(cand_mask, avail):
        # greedy colouring bound: repeatedly pick independent sets (colour
        # classes) from the conflict graph restricted to avail.
        order_v = []
        bounds = []
        colour = 0
        rem = avail
        # vertices in cand_mask are all in avail
        while rem:
            colour += 1
            # maximal clique in the adjacency graph restricted to rem
            r = rem
            clique = 0
            while r:
                b = r & -r
                if clique == 0:
                    clique = b
                elif (adjmask[b.bit_length() - 1] & clique) == clique:
                    clique |= b
                r &= ~b
            for v in range(NV):
                if (clique >> v) & 1:
                    order_v.append(v)
                    bounds.append(colour)
            rem &= ~clique
        return order_v, bounds

    def expand(cand, cur_size, cur_mask):
        if cand == 0:
            if cur_size > best[0]:
                best[0] = cur_size
                best_set[0] = cur_mask
            return
        order_v, bounds = colour_sort(cand, cand)
        # process in reverse order (highest colour first)
        for idx in range(len(order_v) - 1, -1, -1):
            if cur_size + bounds[idx] <= best[0]:
                return
            v = order_v[idx]
            if not ((cand >> v) & 1):
                continue
            # include v
            expand(cand & ~adjmask[v] & ~(1 << v), cur_size + 1, cur_mask | (1 << v))
            cand &= ~(1 << v)
            if cur_size + bounds[idx] <= best[0]:
                return

    expand((1 << NV) - 1, 0, 0)
    mis = [v for v in range(NV) if (best_set[0] >> v) & 1]
    out["independence_number"] = {
        "alpha": best[0],
        "witness": [VERTS[v] for v in mis],
        "witness_verified_independent": all(not ADJ[a][b] for a in mis for b in mis if a != b),
    }
    assert best[0] == 10
    assert out["independence_number"]["witness_verified_independent"]

    # ----- explicit 11-site configurations and their true S_11 subgroups -----
    # A configuration is a list of 11 vertices (possibly repeated; we analyse
    # distinct-site examples plus one repeated-site degenerate example).
    def pattern_from_sites(site_list):
        idxs = [VIDX[tuple(s)] if not isinstance(s, int) else s for s in site_list]
        return idxs

    def pattern_automorphisms(idxs, max_enumerated=200):
        """Exact order and (up to max_enumerated) list of all sigma in S_11 with
        CONF[v_i][v_j] == CONF[v_{p(i)}][v_{p(j)}] for all i,j.

        A transposition of two pattern-twin vertices is always allowed, so
        constant patterns have full S_11 (11! = 39916800) and are not
        enumerated element by element.  For nonconstant patterns we use
        backtracking with the invariant row-sum class as a necessary filter.
        """
        n = len(idxs)
        mat = [[bool(CONF[idxs[i]][idxs[j]]) for j in range(n)] for i in range(n)]
        sols = []
        # Degenerate constant pattern: every permutation is an automorphism.
        if all(mat[i][j] == mat[0][0] for i in range(n) for j in range(n)):
            order = 1
            for t in range(2, n + 1):
                order *= t
            return order, [], True
        rowsum = [sum(mat[i]) for i in range(n)]
        counts = {}
        for i in range(n):
            counts[rowsum[i]] = counts.get(rowsum[i], 0) + 1
        order_pos = sorted(range(n), key=lambda i: (counts[rowsum[i]], rowsum[i]))
        mapping = [-1] * n
        used = [False] * n
        total = 0

        def rec(pos):
            nonlocal total
            if pos == n:
                total += 1
                if len(sols) < max_enumerated:
                    sols.append(tuple(mapping))
                return
            i = order_pos[pos]
            for w in range(n):
                if used[w] or rowsum[w] != rowsum[i]:
                    continue
                ok = True
                for j in order_pos[:pos]:
                    if mat[i][j] != mat[w][mapping[j]]:
                        ok = False
                        break
                if ok:
                    mapping[i] = w
                    used[w] = True
                    rec(pos + 1)
                    used[w] = False
                    mapping[i] = -1

        rec(0)
        return total, sols, total <= max_enumerated

    def perm_order_and_cycles(p):
        n = len(p)
        seen = [False] * n
        cycles = []
        for i in range(n):
            if not seen[i]:
                cyc = []
                j = i
                while not seen[j]:
                    seen[j] = True
                    cyc.append(j)
                    j = p[j]
                cycles.append(cyc)
        return cycles

    configs = {}

    # C1: a 4-clique plus 7 other sites (some mutually non-confusable etc.)
    c1 = [(0, 0), (0, 1), (1, 0), (1, 1),
          (3, 0), (3, 3), (4, 1), (4, 4), (5, 2), (5, 5), (6, 2)]
    # C2: reflection-symmetric config (x,y)->(x,-y): one fixed site + five pairs
    c2 = [(0, 0), (3, 0), (6, 0), (1, 1), (1, 6), (2, 2), (2, 5),
          (3, 3), (3, 4), (4, 1), (4, 6)]
    # C3: generic looking config
    c3 = [(2, 3), (4, 2), (1, 1), (6, 6), (6, 1), (2, 0), (4, 1), (0, 1), (3, 0), (5, 0), (5, 2)]
    # C4: repeated-site degenerate (all at one vertex)
    c4 = [(0, 0)] * 11
    # C5: 11 pairwise confusable sites (all in a 2x2 clique with repetitions)
    c5 = [(0, 0)] * 4 + [(0, 1)] * 3 + [(1, 0)] * 3 + [(1, 1)]

    for name, sites in [("C1_clique4_plus7", c1), ("C2_reflection_symmetric", c2),
                        ("C3_generic", c3), ("C4_all_same_site", c4),
                        ("C5_all_in_one_2x2_clique", c5)]:
        idxs = pattern_from_sites(sites)
        # distinct?
        distinct = len(set(idxs))
        conf_matrix = [[bool(CONF[a][b]) for b in idxs] for a in idxs]
        n_conf_pairs = sum(1 for i in range(11) for j in range(i + 1, 11) if CONF[idxs[i]][idxs[j]])
        n_adj_pairs = sum(1 for i in range(11) for j in range(i + 1, 11) if ADJ[idxs[i]][idxs[j]])
        n_nonconf_pairs = 55 - n_conf_pairs
        aut_order, auts, enumerated_all = pattern_automorphisms(idxs)
        conf_rows = [tuple(CONF[idxs[i]][idxs[j]] for j in range(11)) for i in range(11)]
        configs[name] = {
            "sites": [list(s) for s in sites],
            "distinct_sites": distinct,
            "n_confusable_pairs": n_conf_pairs,
            "n_graph_adjacent_pairs": n_adj_pairs,
            "n_nonconfusable_pairs": n_nonconf_pairs,
            "confusability_rows": conf_rows,
            "pattern_aut_group_order": aut_order,
            "pattern_aut_group_enumerated_all": enumerated_all,
            "pattern_aut_group_generators_sample": [list(p) for p in auts[:20]],
            "pattern_aut_is_trivial": aut_order == 1,
            "is_full_S11": aut_order == 39916800,
            "S11_order_note": "11! = 39916800",
        }

    # explicit failure witness: transposition of two sites with different
    # confusability to a third site
    idx1 = pattern_from_sites(c1)
    witness = None
    for i in range(11):
        for j in range(i + 1, 11):
            for k in range(11):
                if k in (i, j):
                    continue
                if CONF[idx1[i]][idx1[k]] != CONF[idx1[j]][idx1[k]]:
                    # transposition (i j) doesn't preserve relation to k
                    witness = {"transposition": [i, j], "third_site": k,
                               "relation_i_k": bool(CONF[idx1[i]][idx1[k]]),
                               "relation_j_k": bool(CONF[idx1[j]][idx1[k]])}
                    break
            if witness:
                break
        if witness:
            break
    out["explicit_S11_site_counterexample"] = {
        "configuration": "C1_clique4_plus7",
        "witness": witness,
        "meaning": "swapping sites i,j changes whether the pair (.,k) is confusable, "
                   "so the orthogonality / zero-product constraint set is not mapped to itself",
    }

    out["eleven_site_configurations"] = configs

    # The two degenerate configs C4/C5 show full S_11 preserves the pattern
    # when the confusability relation is constant (all pairs confusable).
    # For 11 distinct sites, neither complete nor empty relation is possible:
    # max clique 4 and alpha 10.
    out["full_S11_pattern_classification"] = {
        "criterion": "sigma in S_11 preserves a fixed labelled configuration iff "
                     "CONF(v_i,v_j) == CONF(v_{sigma(i)},v_{sigma(j)}) for all i,j",
        "full_S11_iff_relation_constant": True,
        "all_pairs_confusable_possible_with_repeats": True,
        "all_pairs_nonconfusable_possible_with_11_distinct": False,
        "max_clique_size": 4,
        "alpha_C7_sq": best[0],
        "conclusion": "For 11 distinct vertices of C7^2, the induced pattern has both "
                      "an edge and a non-edge, so its automorphism group is a proper "
                      "subgroup of S_11. Full S_11 occurs only for degenerate multisets "
                      "supported inside one clique (all pairs confusable).",
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)
    print("wrote", OUT)
    print(json.dumps({k: out[k] for k in
                      ["graph", "cliques", "aut_known", "aut_orbits_vertices",
                       "independence_number", "full_S11_pattern_classification"]},
                     indent=2, default=str)[:3000])
    for name, cfg in configs.items():
        print(name, "distinct", cfg["distinct_sites"], "edges", cfg["n_graph_adjacent_pairs"],
              "conf_pairs", cfg["n_confusable_pairs"], "Aut(pattern)", cfg["pattern_aut_group_order"])


if __name__ == "__main__":
    main()
