#!/usr/bin/env python3
"""W08 / lq-p4l-w08 -- classical structure of alpha(C7 strong-square)=10.

Deterministic CPU-only.  Reconstructs a maximum independent set by HiGHS MILP,
enumerates ALL maximum independent sets by exact bitset branch-and-bound,
classifies them under Aut(C7^2) = (D14 x D14) : S2 (order 392), and records
confusability / clique-defect / difference-multiset structure.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/01_classical_mis_structure.py
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)

N = 7
NV = N * N
VERT = [(i, j) for i in range(N) for j in range(N)]
VID = {v: k for k, v in enumerate(VERT)}


def conf(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


ADJ = [[conf(VERT[u], VERT[v]) and u != v for v in range(NV)] for u in range(NV)]
CLOSED = [[conf(VERT[u], VERT[v]) for v in range(NV)] for u in range(NV)]
# bitsets
NB = [0] * NV      # open neighbourhood
CL = [0] * NV      # closed neighbourhood
for u in range(NV):
    for v in range(NV):
        if ADJ[u][v]:
            NB[u] |= 1 << v
        if CLOSED[u][v]:
            CL[u] |= 1 << v
assert all(CL[u].bit_count() == 9 for u in range(NV))
assert sum(1 for u in range(NV) for v in range(u + 1, NV) if ADJ[u][v]) == 196

# the 49 maximal 2x2 cliques Q_(x,y) = {(x,y),(x+1,y),(x,y+1),(x+1,y+1)}
CLIQUES = []
for x in range(N):
    for y in range(N):
        Q = [VID[(x, y)], VID[((x + 1) % N, y)], VID[(x, (y + 1) % N)],
             VID[((x + 1) % N, (y + 1) % N)]]
        CLIQUES.append(Q)


# ---------------------------------------------------------------- MILP one MIS
def milp_one():
    edges = [(u, v) for u in range(NV) for v in range(u + 1, NV) if ADJ[u][v]]
    A = np.zeros((len(edges), NV))
    for k, (u, v) in enumerate(edges):
        A[k, u] = A[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError("MILP failed: %s" % res.message)
    sol = tuple(int(i) for i in np.where(np.round(res.x) > 0)[0])
    return int(round(-res.fun)), sol


# ---------------------------------------------------- enumerate all size-10 IS
def enum_max_indep(target=10):
    """Exact enumeration of all independent sets of size `target` by bitset
    branch-and-bound over vertex order 0..48 with the trivial bound
    |S| + |candidate| >= target."""
    allmask = (1 << NV) - 1
    found = []
    nodes = 0

    def rec(chosen, cand):
        nonlocal nodes
        nodes += 1
        k = chosen.bit_count()
        if k == target:
            found.append(chosen)
            return
        if k + cand.bit_count() < target:
            return
        # stronger bound: vertices in cand that are "isolated in cand" can all
        # be taken; simple greedy clique-cover upper bound on cand.
        # We use the standard greedy-colouring bound on the complement? Here:
        # colour the induced subgraph G[cand] greedily -> each colour class is
        # independent so NOT useful.  Instead greedy clique cover of G[cand]:
        # each clique can contribute <=1 vertex to an independent set.
        m = cand
        cover = 0
        while m:
            cover += 1
            # take a maximal clique in G induced by m greedily
            v = (m & -m).bit_length() - 1
            clique = 1 << v
            mm = m & ~(1 << v)
            # add vertices adjacent to everything already in clique
            while True:
                cand2 = mm
                for w in range(NV):
                    if clique >> w & 1:
                        cand2 &= CL[w]
                if not cand2:
                    break
                b = cand2 & -cand2
                clique |= b
                mm &= ~b
            m &= ~clique
        if k + cover < target:
            return
        # branch on lowest candidate vertex
        b = cand & -cand
        v = b.bit_length() - 1
        c2 = cand & ~b
        # include v
        rec(chosen | b, c2 & ~NB[v])
        # exclude v
        rec(chosen, c2)

    rec(0, allmask)
    return found, nodes


# ------------------------------------------------------------ automorphism group
def build_aut():
    """Aut(C7^2) = (D14 x D14) : S2.  Vertex images as tuples of ids."""
    perms = []

    def d14(x, s, c):
        return (s * x + c) % N

    for s1 in (1, -1):
        for c1 in range(N):
            for s2 in (1, -1):
                for c2 in range(N):
                    for swap in (False, True):
                        img = []
                        for (x, y) in VERT:
                            a = d14(x, s1, c1)
                            b = d14(y, s2, c2)
                            if swap:
                                a, b = b, a
                            img.append(VID[(a, b)])
                        perms.append(tuple(img))
    # dedupe and verify group
    perms = sorted(set(perms))
    assert len(perms) == 392, len(perms)
    # spot check closure under composition on generators? verify group
    pset = set(perms)
    for p in perms[:20]:
        for q in perms[:20]:
            r = tuple(p[q[i]] for i in range(NV))
            assert r in pset
    return perms


def apply_perm(mask, p):
    out = 0
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        out |= 1 << p[v]
        m &= ~b
    return out


def grid_of(mask):
    g = []
    for x in range(N):
        row = "".join("#" if (mask >> VID[(x, y)]) & 1 else "." for y in range(N))
        g.append(row)
    return g


def diff_profile(mask):
    pts = [VERT[v] for v in range(NV) if (mask >> v) & 1]
    prof = {}
    for a, b in itertools.combinations(pts, 2):
        dx = (b[0] - a[0]) % N
        dy = (b[1] - a[1]) % N
        # canonical representative under sign
        d = min((dx, dy), ((-dx) % N, (-dy) % N))
        prof[d] = prof.get(d, 0) + 1
    return {f"{k[0]},{k[1]}": v for k, v in sorted(prof.items())}


def main():
    t0 = time.time()
    out = {"agent": "lq-p4l-w08", "graph": "C7 strong C7", "n": NV,
           "edges": 196, "alpha_claimed": 10}
    alpha, one = milp_one()
    out["milp"] = {"alpha": alpha, "independent_set": [list(VERT[v]) for v in one],
                   "method": "scipy.optimize.milp (HiGHS), exact integer optimum"}
    assert alpha == 10

    print("enumerating all independent sets of size 10 ...", flush=True)
    t1 = time.time()
    found, nodes = enum_max_indep(10)
    assert len(set(found)) == len(found)
    print(f"  found {len(found)} sets, {nodes} search nodes, {time.time()-t1:.2f}s",
          flush=True)
    out["enumeration"] = {"count_size10": len(found), "search_nodes": nodes,
                          "matches_prior_i10_980": len(found) == 980}

    # sanity: all independent and maximal? (maximality automatic if alpha=10)
    for mask in found:
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            assert mask & NB[v] == 0
            m &= ~b

    perms = build_aut()
    out["aut_order"] = len(perms)

    remaining = set(found)
    orbits = []
    while remaining:
        seed = min(remaining)
        orb = {apply_perm(seed, p) for p in perms}
        assert orb <= set(found)
        remaining -= orb
        # stabilizer
        stab = [p for p in perms if apply_perm(seed, p) == seed]
        orbits.append((seed, orb, stab))
    orbits.sort(key=lambda t: (-len(t[1]), t[0]))
    out["num_orbits"] = len(orbits)
    out["orbit_sizes"] = [len(o[1]) for o in orbits]
    out["orbit_size_sum"] = sum(out["orbit_sizes"])
    assert out["orbit_size_sum"] == len(found)
    # orbit sizes must divide 392
    assert all(392 % s == 0 for s in out["orbit_sizes"])

    # per-orbit structure
    orbit_records = []
    for oi, (seed, orb, stab) in enumerate(orbits):
        rec = {
            "orbit_index": oi,
            "size": len(orb),
            "stabilizer_order": len(stab),
            "representative_vertices": [list(VERT[v]) for v in range(NV) if (seed >> v) & 1],
            "representative_grid": grid_of(seed),
            "diff_profile": diff_profile(seed),
            "all_diffs_forbidden_ok": all(
                not (abs(dx) <= 1 and abs(dy) <= 1) or (dx == 0 and dy == 0)
                for dx in range(-1, 2) for dy in range(-1, 2)
                for (px, py) in [(0, 0)]),
        }
        # clique structure: number of 2x2 cliques hit / empty and multiplicity profile
        hits = []
        for Q in CLIQUES:
            k = sum((seed >> v) & 1 for v in Q)
            hits.append(k)
        rec["clique_hits_profile"] = {str(k): hits.count(k) for k in range(5)}
        # cover slack: for each vertex outside I, |N_closed(v) cap I|
        cov = {}
        for v in range(NV):
            if (seed >> v) & 1:
                continue
            k = (CL[v] & seed).bit_count()
            cov[str(k)] = cov.get(str(k), 0) + 1
        rec["outside_vertex_closed_neighborhood_counts"] = dict(sorted(cov.items()))
        # 3x3 neighborhood occupancy profile over all centres
        occ = {}
        for v in range(NV):
            k = (CL[v] & seed).bit_count()
            occ[str(k)] = occ.get(str(k), 0) + 1
        rec["all_center_3x3_occupancy"] = dict(sorted(occ.items()))
        # empty 2x2 block positions (for classical defect D=9)
        empty = []
        for qi, Q in enumerate(CLIQUES):
            if sum((seed >> v) & 1 for v in Q) == 0:
                empty.append([qi // N, qi % N])
        rec["empty_2x2_blocks"] = empty
        rec["empty_block_count"] = len(empty)
        # stabilizer generators description (affine maps): collect images of a few pts
        stab_desc = []
        for p in stab:
            # description via where (0,0) and (1,0),(0,1) go is ambiguous under swap;
            # just record permutation hash as tuple of first 7 images
            stab_desc.append([list(VERT[p[v]]) for v in (VID[(0, 0)], VID[(1, 0)], VID[(0, 1)])])
        rec["stabilizer_action_on_origin_and_axes"] = stab_desc
        orbit_records.append(rec)

    out["orbits"] = orbit_records
    # aggregate signatures
    out["num_orbits_with_diff_signature"] = len({json.dumps(r["diff_profile"], sort_keys=True)
                                                 for r in orbit_records})
    out["clique_hit_profiles"] = sorted({json.dumps(r["clique_hits_profile"], sort_keys=True)
                                         for r in orbit_records})

    # Is every MIS a translate of a canonical one after D4 stabilizer? record
    # whether any orbit rep is "linear-shear" (graph of a function y=f(x)):
    for oi, rec in enumerate(orbit_records):
        vv = rec["representative_vertices"]
        byx = {}
        ok = True
        for (x, y) in vv:
            if x in byx:
                ok = False
                break
            byx[x] = y
        rec["is_graph_of_function_y_of_x"] = ok
        byy = {}
        ok2 = True
        for (x, y) in vv:
            if y in byy:
                ok2 = False
                break
            byy[y] = x
        rec["is_graph_of_function_x_of_y"] = ok2

    out["runtime_sec"] = round(time.time() - t0, 2)

    path = os.path.join(OUT, "classical_mis_structure.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("orbits:", out["num_orbits"], "sizes:", out["orbit_sizes"], flush=True)
    print("orbit count with distinct diff signature:", out["num_orbits_with_diff_signature"])
    for r in orbit_records:
        print(f"\n=== orbit {r['orbit_index']} size={r['size']} stab={r['stabilizer_order']} "
              f"hits={r['clique_hits_profile']} empty={r['empty_block_count']} "
              f"diff_sig={r['diff_profile']}")
        for row in r["representative_grid"]:
            print("   " + row)
        print("   outside cov:", r["outside_vertex_closed_neighborhood_counts"],
              " graph_y(x):", r["is_graph_of_function_y_of_x"],
              " graph_x(y):", r["is_graph_of_function_x_of_y"])
    print("wrote", path, "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
