#!/usr/bin/env python3
"""Coset/translate augmentation test around the exact-optimal q=7 outer code.

The optimal length-2 outer code over the public seven-family alphabet is
C0 = {(B,B),(N,H),(A,V),(D,H),(H,N),(H,A),(V,D)} of weight 134753.

Here we ask whether adding ONE block (F_g + delta) x F_h (a coset/translate of
an inner family in the first coordinate) can increase the total while remaining
independent.  A block (G,H) is addable to C0 iff for every (u,v) in C0:
    G perp F_u   OR   H perp F_v.
For every ordered pair of families (g,u) we compute the exact integer conflict
count between F_g+delta and F_u for all delta in Z7^5 via group FFT correlation
(rounded integer counts, cross-checked on random shifts by direct grid code).
The same is done with the translate in the second coordinate.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error translate_augment.py
"""
import json
import itertools
from pathlib import Path

import numpy as np
import z7lib as Z
from bpz_alphabet import BASE

HERE = Path(__file__).resolve().parent
C0 = [("B", "B"), ("N", "H"), ("A", "V"), ("D", "H"),
      ("H", "N"), ("H", "A"), ("V", "D")]
LAB = ["B", "N", "A", "D", "O", "H", "V"]


def main():
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    sizes = {k: len(fam[k]) for k in LAB}
    grids = {k: Z.as_grid(fam[k]) for k in LAB}
    # exact pair compatibility at delta=0
    dil = {k: Z.dilate(grids[k]) for k in LAB}
    comp0 = {(a, b): a != b and bool(not np.any(dil[a] & grids[b])) for a in LAB for b in LAB}

    # bad[g][u][delta] = (F_g + delta) conflicts with F_u
    # conflict iff exists f in F_g, u' in F_u, e in BOX: (f+delta)-u' = e
    #        iff delta = u' - f + e, so bad set = (F_u + BOX) - F_g.
    # count(delta) = |(F_g+delta) cap D_u| where D_u = F_u + BOX (closed dilate).
    # Correlation corr(delta) = sum_x 1_{F_g}(x) 1_{D_u}(x+delta).
    bad = {}
    counts_ok = True
    for gg in LAB:
        Fg = grids[gg].astype(float)
        FF = np.fft.rfftn(Fg)
        for uu in LAB:
            D = Z.dilate(grids[uu]).astype(float)
            FD = np.fft.rfftn(D)
            # corr(delta)=sum_x Fg(x) D(x+delta) = IFFT(conj(FF)*FD) at delta?
            # with numpy convention IFFT(A*B)[t]=sum_x a(x)b(t-x). Use
            # corr(delta)=sum_x Fg(x) D(x+delta): FFT of D at -freq.
            corr = np.fft.irfftn(np.conj(FF) * FD, s=(7,) * 5, axes=tuple(range(5)))
            ci = np.rint(corr).astype(np.int64)
            assert abs(corr - ci).max() < 1e-4, (gg, uu, np.abs(corr - ci).max())
            bad[(gg, uu)] = ci > 0
    # exact cross-check on random deltas
    rng = np.random.default_rng(7)
    for _ in range(120):
        gg = LAB[int(rng.integers(0, 7))]
        uu = LAB[int(rng.integers(0, 7))]
        delta = tuple(int(v) for v in rng.integers(0, 7, size=5))
        G = Z.shift_points(fam[gg], delta)
        exact_conflict = Z.cross_pairs(G, fam[uu]) > 0
        assert exact_conflict == bool(bad[(gg, uu)][delta]), (gg, uu, delta)
    print("FFT conflict masks computed and cross-checked (120 random shifts)")

    # C0 blocks weights
    weights0 = [sizes[u] * sizes[v] for u, v in C0]

    def addable_first(gname, delta, hname):
        """Is (F_g+delta, F_h) addable to C0?"""
        for (u, v) in C0:
            ok1 = not bool(bad[(gname, u)][delta])
            ok2 = (hname != v) and comp0[(hname, v)]
            if not (ok1 or ok2):
                return False
        return True

    def addable_second(gname, hname, delta):
        """Is (F_g, F_h+delta) addable to C0?"""
        for (u, v) in C0:
            ok1 = (gname != u) and comp0[(gname, u)]
            ok2 = not bool(bad[(hname, v)][delta])
            if not (ok1 or ok2):
                return False
        return True

    best_first = None
    best_second = None
    count_first = 0
    count_second = 0
    for gname in LAB:
        for hname in LAB:
            # For second-coordinate translate, delta varies; recompute addable
            # for all delta by vectorising over the mask arrays is not trivial,
            # so loop over delta only when the non-translate preconditions fail
            for delta in itertools.product(range(7), repeat=5):
                if addable_first(gname, delta, hname):
                    count_first += 1
                    w = sizes[gname] * sizes[hname]
                    if best_first is None or w > best_first[0]:
                        best_first = (w, gname, hname, delta)
                if addable_second(gname, hname, delta):
                    count_second += 1
                    w = sizes[gname] * sizes[hname]
                    if best_second is None or w > best_second[0]:
                        best_second = (w, gname, hname, delta)
        print("done g=", gname, "counts so far", count_first, count_second, flush=True)

    out = {
        "C0_blocks": [list(b) for b in C0],
        "C0_M": sum(weights0),
        "addable_first_blocks_count": count_first,
        "addable_second_blocks_count": count_second,
        "best_addable_first_block": (None if best_first is None else
                                     {"weight": best_first[0], "g": best_first[1],
                                      "h": best_first[2], "delta": list(best_first[3])}),
        "best_addable_second_block": (None if best_second is None else
                                      {"weight": best_second[0], "g": best_second[1],
                                       "h": best_second[2], "delta": list(best_second[3])}),
        "new_M_if_best_first_added": (None if best_first is None else
                                      sum(weights0) + best_first[0]),
        "new_M_if_best_second_added": (None if best_second is None else
                                       sum(weights0) + best_second[0]),
    }
    (HERE / "translate_augment.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k != "C0_blocks"}, indent=1))


if __name__ == "__main__":
    main()
