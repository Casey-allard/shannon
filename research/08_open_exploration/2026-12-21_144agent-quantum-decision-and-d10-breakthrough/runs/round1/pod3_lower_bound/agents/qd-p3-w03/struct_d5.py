#!/usr/bin/env python3
"""Structural census of the d=5 seed I (367) as an alphabet of inner packs.

Outputs (struct_d5.json):
  - exact independence / size of I, neighbourhood size
  - translation autocorrelation h(t)=|I cap (I+t)| (FFT-verified integer)
  - conflict-pair count c(delta)=#{(a,b) in I^2 : a-b in delta+BOX} for every
    shift delta (so I perp I+delta iff c(delta)=0); min over nonzero shifts
  - maximum matching (= minimum vertex-cover size) of the conflict bipartite
    graph between I and I+delta for the most promising shifts and for the Gao
    shift (0,0,0,6,0)
  - the pairwise compatibility table among the Gao-gadget inner sets

Run pinned:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error struct_d5.py
"""
import json
import itertools
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
import z7lib as Z

HERE = Path(__file__).resolve().parent
QROOT = HERE.parents[4]
SEED = QROOT / "seeds" / "d5_M367.txt"
GADGET = (HERE.parents[5] / "2026-12-21_144agent-lower-and-quantum-breakthrough" /
          "runs" / "round1" / "pod3_blowup" / "agents" / "lq-p3-w07" / "gadget.json")


def load_seed():
    pts = []
    with open(SEED) as fh:
        for line in fh:
            line = line.strip()
            if line:
                pts.append(tuple(int(x) for x in line.split()))
    return pts


def conflict_bipartite(I, J):
    """Return (row,col) arrays for edges a-b in BOX between I (rows) and J (cols)."""
    encJ = {}
    for k, p in enumerate(J):
        encJ[tuple(int(v) for v in p)] = k
    rows = []
    cols = []
    for ai, a in enumerate(I):
        for off in Z.BOX_OFFS:
            b = tuple((int(a[k]) - int(off[k])) % 7 for k in range(5))
            k = encJ.get(b)
            if k is not None:
                rows.append(ai)
                cols.append(k)
    return rows, cols


def max_matching_csr(I, J):
    rows, cols = conflict_bipartite(I, J)
    n = len(I)
    m = len(J)
    if rows:
        A = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, m))
    else:
        A = csr_matrix((n, m), dtype=np.int8)
    match = maximum_bipartite_matching(A, perm_type="column")
    return int((match >= 0).sum()), len(rows)


def main():
    I = load_seed()
    out = {}
    out["seed_file"] = str(SEED)
    out["seed_size"] = len(I)
    out["seed_coord_min"] = int(min(min(p) for p in I))
    out["seed_coord_max"] = int(max(max(p) for p in I))
    out["I_independent"] = Z.independent(I)
    gI = Z.as_grid(I)
    dI = Z.dilate(gI)
    out["I_neighbourhood_size"] = int(dI.sum())

    # ---- translation conflict counts c(delta) for all 16807 shifts via FFT
    F = np.fft.rfftn(gI.astype(float))
    h = np.fft.irfftn(F * np.conj(F), s=(7,) * 5, axes=tuple(range(5)))
    h = np.rint(h).astype(np.int64)
    assert int(h[(0,) * 5]) == len(I)
    # sanity: h(t)=|I cap (I+t)| for a couple of shifts
    for t in [(0, 0, 0, 0, 0), (1, 0, 0, 0, 0), (6, 0, 5, 1, 0)]:
        J = set(Z.shift_points(I, t))
        assert h[t] == len(set(I) & J), t
    out["autocorr_nonzero_hist"] = {int(k): int(v) for k, v in enumerate(np.bincount(h.ravel())) if v}
    c = np.zeros((7,) * 5, dtype=np.int64)
    for off in Z.BOX_OFFS:
        c += np.roll(h, shift=tuple(-int(o) for o in off), axis=tuple(range(5)))
    # sanity: c(delta) = #conflict pairs between I and I+delta
    for t in [(0, 0, 0, 0, 0), (6, 0, 5, 1, 0), (0, 0, 0, 6, 0)]:
        J = Z.shift_points(I, t)
        assert int(c[t]) == Z.cross_pairs(I, J), t
    out["conflict_count_at_zero"] = int(c[(0,) * 5])
    out["conflict_count_min_nonzero"] = int(min(c[t] for t in itertools.product(range(7), repeat=5)
                                               if t != (0, 0, 0, 0, 0)))
    out["conflict_count_hist_small"] = {int(k): int((c.ravel() == k).sum())
                                       for k in range(0, 1200) if (c.ravel() == k).sum()}
    order = np.argsort(c.ravel())
    top = []
    for idx in order[:60]:
        idx = int(idx)
        top.append({"delta": list(Z.dec(idx)), "conflict_pairs": int(c.ravel()[idx])})
    out["best_shifts_by_conflict_count"] = top
    # Good set: shifts with c=0
    good = [list(Z.dec(int(idx))) for idx in np.flatnonzero(c.ravel() == 0)]
    out["translation_cross_compatible_shifts"] = good
    out["n_translation_cross_compatible_shifts"] = len(good)

    # ---- maximum matching tau for the 20 best nonzero shifts + all shifts with c<=900
    cand = [tuple(s["delta"]) for s in top[:20]]
    cand.append((0, 0, 0, 6, 0))
    seen = set()
    taus = []
    for delta in cand:
        if delta in seen or delta == (0, 0, 0, 0, 0):
            continue
        seen.add(delta)
        J = Z.shift_points(I, delta)
        tau, edges = max_matching_csr(I, J)
        taus.append({"delta": list(delta), "conflict_pairs": edges,
                     "min_vertex_cover_tau": tau,
                     "max_compatible_total_1plus1": 2 * len(I) - tau})
    taus.sort(key=lambda s: s["min_vertex_cover_tau"])
    out["translation_matching_stats"] = taus

    # ---- Gao gadget sets and pairwise compatibility
    g = json.loads(GADGET.read_text())
    keys = ["I", "R", "Q", "P_H", "P_V", "X", "X0", "XH", "XV"]
    gsets = {k: [tuple(int(v) for v in p) for p in g[k]] for k in keys}
    gsets["B"] = [p for p in gsets["I"] if p not in set(gsets["R"])]
    gsets["X0_XH"] = sorted(set(gsets["X0"]) | set(gsets["XH"]))
    gsets["X0_XV"] = sorted(set(gsets["X0"]) | set(gsets["XV"]))
    names = ["I", "B", "R", "Q", "X", "X0", "XH", "XV", "X0_XH", "X0_XV"]
    grids = {n: Z.as_grid(gsets[n]) for n in names}
    cdil = {n: Z.dilate(grids[n]) for n in names}
    sizes = {n: len(gsets[n]) for n in names}
    indep = {n: Z.independent(gsets[n]) for n in names}
    table = {}
    for a in names:
        table[a] = {}
        for b in names:
            # cross-independent only meaningful for a != b; for a==b report
            # whether S is independent (self-cross-independence is impossible
            # for nonempty S because a=a is a conflict)
            table[a][b] = bool(not np.any(cdil[a] & grids[b]))
    out["gadget_sizes"] = sizes
    out["gadget_independent"] = indep
    out["gadget_pair_compat"] = table
    out["gadget_compatible_pairs"] = [[a, b] for i, a in enumerate(names) for b in names[i + 1:]
                                     if table[a][b]]
    out["gadget_incompatible_pairs"] = [[a, b] for i, a in enumerate(names) for b in names[i + 1:]
                                       if not table[a][b]]
    out["gadget_X_shift_equals_00060"] = bool(set(gsets["X"]) == set(Z.shift_points(I, (0, 0, 0, 6, 0))))
    # explicit counts: conflicts between I and X, I and X0 etc
    out["conflict_counts"] = {
        "I_vs_X": Z.cross_pairs(gsets["I"], gsets["X"]),
        "B_vs_X": Z.cross_pairs(gsets["B"], gsets["X"]),
        "R_vs_X": Z.cross_pairs(gsets["R"], gsets["X"]),
        "Q_vs_X": Z.cross_pairs(gsets["Q"], gsets["X"]),
        "R_vs_X0": Z.cross_pairs(gsets["R"], gsets["X0"]),
        "Q_vs_X0": Z.cross_pairs(gsets["Q"], gsets["X0"]),
    }
    (HERE / "struct_d5.json").write_text(json.dumps(out, indent=1) + "\n")
    print("I independent:", out["I_independent"], "size", len(I),
          "neighbourhood", out["I_neighbourhood_size"])
    print("Good translation shifts:", len(good))
    print("min nonzero conflict count:", out["conflict_count_min_nonzero"])
    print("gadget sizes:", sizes)
    print("gadget independent:", indep)
    print("gadget compatible pairs:", out["gadget_compatible_pairs"])
    print("gadget incompatible pairs:", out["gadget_incompatible_pairs"])
    print("Gao shift matching stats:")
    for s in taus:
        if s["delta"] == [0, 0, 0, 6, 0] or s["delta"] == [0, 0, 0, 1, 0]:
            print("  ", s)
    print("best 12 shifts by tau:")
    for s in taus[:12]:
        print("  ", s)
    print("conflict counts:", out["conflict_counts"])


if __name__ == "__main__":
    main()
