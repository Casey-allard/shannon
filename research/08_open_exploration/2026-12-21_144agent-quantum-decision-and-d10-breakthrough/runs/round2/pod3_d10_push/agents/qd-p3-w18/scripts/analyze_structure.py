#!/usr/bin/env python3
"""Structural analysis of the d=10 canonical-PS witness M=134753 for exact repair.

Outputs:
 - fibre histogram, exact validity check
 - for each large fibre: forbidden mask F, interior R (cells with N[b] subset F),
   greedy independent subset size r inside R, s+r (should be 367), allowed size
 - first-layer adjacency list among used cosets
 - single-coset exchange: for every unused coset x, exclusive cells released by
   dropping one active neighbour c (cells covered only by dil(F_c) among x's
   active neighbours); greedy MIS inside released mask and max net gain
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d10lib as L  # noqa: E402

FULL = (1 << L.N) - 1


def interior_of(forbidden: int) -> int:
    """Cells b whose closed neighbourhood is contained in forbidden."""
    out = 0
    mm = forbidden
    while mm:
        low = mm & -mm
        b = low.bit_length() - 1
        mm ^= low
        if (L.nbmask(b) & forbidden) == L.nbmask(b):  # N[b] subset forbidden
            out |= low
    return out


def main():
    t0 = time.time()
    doc, pts = L.load_witness(L.R2 / "input" / "witness_d10_M134753_canonicalPS.json")
    fib = L.fibres_from_points(pts)
    M = sum(m.bit_count() for m in fib.values())
    rep = L.check_fibres_exact(fib)
    print("M", M, "hist", L.fibre_histogram(fib), "exact check", rep, flush=True)
    assert rep["ok"] and M == 134753
    dil = {c: L.dilation(m) for c, m in fib.items()}
    used = sorted(fib)
    sizes = {c: fib[c].bit_count() for c in used}
    out = {"M": M, "histogram": L.fibre_histogram(fib), "exact_check": rep}

    # --- first-layer adjacency among used cosets
    used_arr = np.array(used, dtype=np.int64)
    adj = {c: [] for c in used}
    for o in L.OFFS_NONZERO:
        nb = L.shift_index(L.DIGITS[used_arr], o)
        for c, c2 in zip(used, nb.tolist()):
            if c2 in fib:
                adj[c].append(int(c2))
    deg = {c: len(v) for c, v in adj.items()}
    out["adjacency"] = {"edges": sum(deg.values()) // 2,
                        "deg_hist": {int(k): int(v) for k, v in
                                     zip(*np.unique(list(deg.values()), return_counts=True))}}
    print("adjacency", out["adjacency"], flush=True)

    # --- interior analysis for all cosets with fibre >= 100
    large = [c for c in used if sizes[c] >= 100]
    interior_info = {}
    by_allowed = {}
    for c in large:
        a = L.allowed_mask(c, dil, exclude_self=True)
        forb = FULL ^ a
        R = interior_of(forb)
        # greedy independent subset of R
        rmask = L.greedy_mis(R)
        r = rmask.bit_count()
        # try randomized restarts to grow r
        import random
        rng = random.Random(c + 7)
        for _ in range(10):
            s = L.greedy_mis(R, rng=rng, order="random")
            if s.bit_count() > r:
                rmask, r = s, s.bit_count()
        assert (rmask & fib[c]) == 0
        interior_info[c] = {"s": int(sizes[c]), "allowed": int(a.bit_count()),
                            "forb": int(forb.bit_count()), "interior": int(R.bit_count()),
                            "r_greedy": int(r), "s_plus_r": int(sizes[c] + r)}
        by_allowed.setdefault(a.bit_count(), []).append((c, sizes[c], R.bit_count(), r))
        if c in large[:0]:
            pass
    out["interior_scan"] = interior_info
    # summarize by (s, allowed)
    summ = {}
    for c, info in interior_info.items():
        key = f"s{info['s']}_allowed{info['allowed']}"
        summ.setdefault(key, []).append(info)
    out["interior_summary"] = {k: {"n": len(v),
                                   "interior_sizes": sorted({x["interior"] for x in v}),
                                   "r_greedy": sorted({x["r_greedy"] for x in v}),
                                   "s_plus_r": sorted({x["s_plus_r"] for x in v})}
                               for k, v in sorted(summ.items())}
    print("interior summary:", json.dumps(out["interior_summary"]), flush=True)

    # --- single-coset exchange: unused x, exclusive cells released per neighbour
    # neighbour lists for all x in Z7^5
    nb_lists = [[] for _ in range(L.N)]
    nb_lists = [[] for _ in range(L.N)]
    for c in used:
        cd = L.DIGITS[c]
        for o in L.OFFS:
            x = int(L.encode((cd + o) % 7))
            nb_lists[x].append(c)
    used_set = set(used)
    unused = [x for x in range(L.N) if x not in used_set]
    assert len(unused) == 16097
    # verify every unused x has full coverage (total single-addable = 0)
    cover_fail = 0
    best_gain = 0
    best_records = []
    exch_hist = {}
    nonzero_excl = 0
    total_excl_masks = 0
    t1 = time.time()
    for x in unused:
        ls = nb_lists[x]
        k = len(ls)
        if k == 0:
            # should not happen: would allow full 367 fibre
            cover_fail += 1
            continue
        ds = [dil[c] for c in ls]
        prefix = [0] * (k + 1)
        for i in range(k):
            prefix[i + 1] = prefix[i] | ds[i]
        if prefix[k] != FULL:
            cover_fail += 1
        suffix = 0
        excls = []
        for i in range(k - 1, -1, -1):
            others = prefix[i] | suffix
            ex = ds[i] & ~others
            if ex:
                excls.append((ls[i], ex))
                nonzero_excl += 1
                # evaluate released mask: exact for small, greedy random for large
                n = ex.bit_count()
                if n <= 60:
                    al, opt, nodes = L.exact_mis_small(ex)
                    method = "exact_small"
                else:
                    import random
                    rng = random.Random(x * 131 + ls[i])
                    al = L.greedy_mis(ex).bit_count()
                    for _ in range(5):
                        s = L.greedy_mis(ex, rng=rng, order="random")
                        al = max(al, s.bit_count())
                    method = "greedy"
                gain = al - sizes[ls[i]]
                total_excl_masks += 1
                histk = f"excl_{n}_gain_{gain}"
                exch_hist[histk] = exch_hist.get(histk, 0) + 1
                if gain > best_gain:
                    best_gain = gain
                    best_records = [{"unused_coset": int(x), "drop_coset": int(ls[i]),
                                     "old_size": int(sizes[ls[i]]), "excl_size": int(n),
                                     "alpha_lb": int(al), "gain_lb": int(gain),
                                     "method": method}]
                elif gain == best_gain and gain > 0:
                    if len(best_records) < 50:
                        best_records.append({"unused_coset": int(x), "drop_coset": int(ls[i]),
                                             "old_size": int(sizes[ls[i]]), "excl_size": int(n),
                                             "alpha_lb": int(al), "gain_lb": int(gain),
                                             "method": method})
            suffix |= ds[i]
    out["coset_exchange"] = {
        "unused_cosets": len(unused), "cover_fail": cover_fail,
        "nonzero_exclusive_pairs": nonzero_excl,
        "evaluated_excl_masks": total_excl_masks,
        "best_gain_lb": int(best_gain),
        "best_records": best_records,
        "excl_gain_hist_top": dict(sorted(exch_hist.items(), key=lambda kv: -kv[1])[:20]),
        "elapsed_s": round(time.time() - t1, 2),
    }
    print("coset exchange:", json.dumps(out["coset_exchange"])[:2000], flush=True)
    out["elapsed_s"] = round(time.time() - t0, 2)
    outp = L.R2 / "outputs" / "structure_analysis.json"
    with open(outp, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote", outp, "elapsed", out["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
