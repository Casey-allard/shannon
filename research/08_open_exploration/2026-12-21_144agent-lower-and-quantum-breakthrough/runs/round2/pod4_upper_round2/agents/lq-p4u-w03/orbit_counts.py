#!/usr/bin/env python3
"""Independent group-action orbit counter for tracial moments of alpha*(C7^2).

Counts cyclic words of sites a=(message i, vertex u) of length k=1..4 modulo
  S_m (message relabeling) x Aut(C7^2) x C_k (trace cyclicity),
dropping words that vanish because of the zero-product relations
  A_i^u A_j^v = 0  whenever i != j and u ~= v (equal or Chebyshev-adjacent).

This is written from scratch for seat lq-p4u-w03 and shares no code with
w01/w02 or with the old campaign scripts.  It is used to cross-check the
orbit / parameter counts reported by the degree-4 formulation workers.
"""
from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

# ----------------------------------------------------------------------------
# Vertex geometry: V = Z_7^2, closed neighbourhood = Chebyshev distance <= 1
# ----------------------------------------------------------------------------
VERTICES = [(x, y) for x in range(7) for y in range(7)]
VERT_INDEX = {v: i for i, v in enumerate(VERTICES)}
NV = len(VERTICES)


def n7(z):
    z %= 7
    return min(z, 7 - z)


# D4 stabilizer of (0,0) inside Aut(C7^2): signed coordinate permutations.
# Each element is a pair of output coordinate selectors (swap, s1, s2):
#   swap=0: (x,y) -> (s1*x, s2*y);   swap=1: (x,y) -> (s1*y, s2*x)
D4 = [(sw, s1, s2) for sw in (0, 1) for s1 in (1, -1) for s2 in (1, -1)]
assert len(D4) == 8


def d4_apply(g, v):
    sw, s1, s2 = g
    x, y = v
    if sw:
        return ((s1 * y) % 7, (s2 * x) % 7)
    return ((s1 * x) % 7, (s2 * y) % 7)


def is_confusable(u, v):
    """u ~= v in C7 strong-square: equal or Chebyshev distance <= 1."""
    return max(n7(u[0] - v[0]), n7(u[1] - v[1])) <= 1


# Precompute D4 canonical forms of tuples of vertices with first vertex (0,0).
# Tuple entries are encoded as integers 0..48.
_D4_ACTION = []
for g in D4:
    perm = []
    for v in VERTICES:
        perm.append(VERT_INDEX[d4_apply(g, v)])
    _D4_ACTION.append(perm)


def canon_vertex_tuple(vs):
    """D4-canonical form of a tuple of vertex indices with first entry at 0."""
    best = None
    for perm in _D4_ACTION:
        cand = tuple(perm[v] for v in vs)
        if best is None or cand < best:
            best = cand
    return best


# Difference vectors: for canonical word under Aut x C_k, translate so the first
# position of a chosen rotation is at vertex 0.  We work with tuples where the
# first vertex is 0 and remaining entries are VERT_INDEX of absolute vertices.
def _translate_tuple(verts_idx, origin_idx):
    ox, oy = VERTICES[origin_idx]
    out = []
    for vi in verts_idx:
        x, y = VERTICES[vi]
        out.append(VERT_INDEX[((x - ox) % 7, (y - oy) % 7)])
    return tuple(out)


def canon_message_pattern(msgs):
    """Restricted-growth canonical form of a tuple of message labels."""
    remap = {}
    out = []
    for x in msgs:
        if x not in remap:
            remap[x] = len(remap)
        out.append(remap[x])
    return tuple(out)


def word_canonical(msgs, verts_idx):
    """Canonical form of a cyclic word under S_m x Aut x C_k (and no reversal)."""
    k = len(msgs)
    best = None
    for r in range(k):
        mroll = msgs[r:] + msgs[:r]
        vroll = verts_idx[r:] + verts_idx[:r]
        pat = canon_message_pattern(mroll)
        vtr = _translate_tuple(vroll, vroll[0])
        vcan = canon_vertex_tuple(vtr)
        cand = (pat, vcan)
        if best is None or cand < best:
            best = cand
    return best


def word_is_zero(msgs, verts_idx):
    k = len(msgs)
    for t in range(k):
        s = (t + 1) % k
        if msgs[t] != msgs[s] and is_confusable(VERTICES[verts_idx[t]], VERTICES[verts_idx[s]]):
            return True
    return False


def count_orbits(k, m):
    """Count nonzero cyclic-word orbits of length k for given m.

    Returns (total, by_pattern_shape, by_canonical_pattern, n_zero_orbits).
    """
    # Enumerate set partitions of positions as restricted-growth patterns, then
    # keep those using <= m distinct messages (S_m acts transitively on labels;
    # the actual labels 0..m-1 only matter through the equality pattern).
    patterns = []
    for tup in itertools.product(range(k), repeat=k):
        if tup[0] != 0:
            continue
        ok = True
        mx = 0
        for z in tup:
            if z > mx + 1:
                ok = False
                break
            mx = max(mx, z)
        if ok and mx + 1 <= m:
            patterns.append(tup)
    # Vertex tuples with first vertex at 0: 49**(k-1) for k>=2; for k=1 only (0,)
    if k == 1:
        vert_tuples = [(0,)]
    else:
        vert_tuples = [(0,) + tail for tail in itertools.product(range(NV), repeat=k - 1)]
    seen = set()
    zero_seen = set()
    for pat in patterns:
        for vt in vert_tuples:
            if word_is_zero(pat, vt):
                # zero words: count orbits too (zero condition invariant)
                zero_seen.add(word_canonical(pat, vt))
                continue
            seen.add(word_canonical(pat, vt))
    # classify shapes: sorted multiset of block sizes and canonical pattern
    shapes = {}
    for pat, _ in seen:
        sizes = tuple(sorted(_block_sizes(pat), reverse=True))
        shapes[sizes] = shapes.get(sizes, 0) + 1
    return {
        "k": k,
        "m": m,
        "nonzero_cyclic_orbits": len(seen),
        "zero_cyclic_orbits": len(zero_seen),
        "by_block_sizes": {str(kk): int(v) for kk, v in sorted(shapes.items())},
    }


def _block_sizes(pat):
    d = {}
    for x in pat:
        d[x] = d.get(x, 0) + 1
    return list(d.values())


# ----------------------------------------------------------------------------
# Reversal (Hermiticity) structure on the nonzero cyclic orbits
# ----------------------------------------------------------------------------
def reversal_structure(k, m):
    """Count nonzero cyclic orbits, fixed points of reversal, and real params.

    Reversal maps a word (a_0,...,a_{k-1}) to (a_{k-1},...,a_0); up to cyclic
    rotation this is the dihedral reflection.  A fixed cyclic orbit carries a
    real moment; a non-fixed pair contributes 2 real parameters.
    """
    if k == 1:
        vert_tuples = [(0,)]
    else:
        vert_tuples = [(0,) + tail for tail in itertools.product(range(NV), repeat=k - 1)]
    patterns = []
    for tup in itertools.product(range(k), repeat=k):
        if tup[0] != 0:
            continue
        ok = True
        mx = 0
        for z in tup:
            if z > mx + 1:
                ok = False
                break
            mx = max(mx, z)
        if ok and mx + 1 <= m:
            patterns.append(tup)
    seen = {}
    for pat in patterns:
        for vt in vert_tuples:
            if word_is_zero(pat, vt):
                continue
            c = word_canonical(pat, vt)
            seen[c] = (pat, vt)
    # Build reversal of each canonical word: reverse all positions.
    rev_of = {}
    for c, (pat, vt) in seen.items():
        rpat = tuple(reversed(pat))
        rvt = tuple(reversed(vt))
        # canonicalize reversal (the representative itself is a word with
        # first vertex possibly not 0; word_canonical handles translation)
        rc = word_canonical(rpat, rvt)
        assert rc in seen, (c, rc)
        rev_of[c] = rc
    fixed = sum(1 for c in seen if rev_of[c] == c)
    nonfixed = len(seen) - fixed
    assert nonfixed % 2 == 0
    return {
        "k": k,
        "m": m,
        "nonzero_cyclic_orbits": len(seen),
        "fixed_by_reversal": fixed,
        "nonfixed_pairs": nonfixed // 2,
        "real_parameters": fixed + 2 * (nonfixed // 2),
    }


def main():
    out = {"by_k": {}}
    for k in (1, 2, 3, 4):
        out["by_k"][str(k)] = {str(m): count_orbits(k, m) for m in (2, 3, 10, 11)}
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
