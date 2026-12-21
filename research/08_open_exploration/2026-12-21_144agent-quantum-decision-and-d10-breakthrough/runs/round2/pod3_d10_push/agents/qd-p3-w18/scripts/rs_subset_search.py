#!/usr/bin/env python3
r"""Exact large-neighbourhood search around every size-359 fibre.

For each 359-coset c with neighbour list N(c) (all size-8 fibres):
  forbidden = OR_{c' in N(c)} dilation(F_c')
  interior = {b : N[b] subset forbidden}
  take independent subsets R of interior of size 8 (greedy + random restarts);
  for each subset D of N(c), allow R' = {r in R : every c' covering r is in D},
  new fibre at c: S = F_c union R'; drop D; refill each c' in D with exact/greedy
  MIS inside allowed_D(c') intersect complement dilation(S) and compatible with
  other refilled neighbours; compute exact gain.
Outputs best gain, per-c summary, histogram of (t,|D|,gain).
"""
from __future__ import annotations

import itertools
import json
import random
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d10lib as L  # noqa: E402

FULL = (1 << L.N) - 1


def interior_of_allowed(allowed: int, forbidden: int) -> int:
    """Cells whose closed box contains no allowed cell (= interior of forbidden)."""
    if allowed.bit_count() <= forbidden.bit_count():
        return FULL ^ L.dilation(allowed)
    out = 0
    mm = forbidden
    while mm:
        low = mm & -mm
        b = low.bit_length() - 1
        mm ^= low
        if (L.nbmask(b) & forbidden) == L.nbmask(b):
            out |= low
    return out


def exact_or_greedy(allowed: int, seed: int = 0):
    """Return (size, mask, upper_or_exact_label)."""
    if allowed == 0:
        return 0, 0, "exact_empty"
    n = allowed.bit_count()
    if n <= 42:
        try:
            al, opt, nodes = L.exact_mis_small(allowed, node_limit=120_000)
            if opt:
                mask = L.greedy_mis(allowed)
                if mask.bit_count() < al:
                    rng = random.Random(seed)
                    for _ in range(10):
                        t = L.greedy_mis(allowed, rng=rng, order="random")
                        if t.bit_count() > mask.bit_count():
                            mask = t
                return int(al), mask, "exact_small"
        except Exception:
            pass
    mask = L.greedy_mis(allowed)
    if n <= 400:
        rng = random.Random(seed)
        t = L.greedy_mis(allowed, rng=rng, order="random")
        if t.bit_count() > mask.bit_count():
            mask = t
    return mask.bit_count(), mask, "greedy_lb"


def main():
    t0 = time.time()
    doc, pts = L.load_witness(L.R2 / "input" / "witness_d10_M134753_canonicalPS.json")
    fib = L.fibres_from_points(pts)
    dil = {c: L.dilation(m) for c, m in fib.items()}
    sizes = {c: m.bit_count() for c, m in fib.items()}
    used = sorted(fib)
    used_arr = np.array(used, dtype=np.int64)
    adj = {c: [] for c in used}
    for o in L.OFFS_NONZERO:
        nb = L.shift_index(L.DIGITS[used_arr], o)
        for c, c2 in zip(used, nb.tolist()):
            if c2 in fib:
                adj[c].append(int(c2))
    fibs359 = [c for c in used if sizes[c] == 359]
    # original single-coset allowed masks for 8-fibres (cached)
    allowed_cache = {}

    def allowed_orig(c):
        if c not in allowed_cache:
            allowed_cache[c] = L.allowed_mask(c, dil, exclude_self=True)
        return allowed_cache[c]

    summary = {"n_359": len(fibs359), "candidates_tested": 0, "positive": [],
               "best_gain": -10**9, "best": None}
    gain_hist = {}
    covers_hist = {}
    tstart = time.time()
    for idx, c in enumerate(fibs359):
        a = L.allowed_mask(c, dil, exclude_self=True)
        forb = FULL ^ a
        Rint = interior_of_allowed(a, forb)
        nbrs = adj[c]
        base = fib[c]
        # collect distinct independent R masks of size >=8 from interior
        Rset = {}
        rng = random.Random(c * 7919 + 3)
        for trial in range(12):
            s = L.greedy_mis(Rint) if trial == 0 else L.greedy_mis(Rint, rng=rng, order="random")
            if s.bit_count() >= 8:
                Rset[s] = s.bit_count()
        # also random size-8 subsets of larger greedy masks? keep greedy results
        for R in list(Rset)[:8]:
            # choose size-8 subset: if >8 take first 8 bits + a few random
            bits = list(L.iter_bits(R))
            Rlist = []
            if len(bits) == 8:
                Rlist = [R]
            else:
                for kj in range(min(4, len(bits))):
                    sub = bits[:8] if kj == 0 else rng.sample(bits, 8)
                    R8 = 0
                    for v in sub:
                        R8 |= 1 << v
                    Rlist.append(R8)
            for R8 in Rlist:
                if R8.bit_count() != 8:
                    continue
                # cover masks over local neighbour indices
                covers = []
                for r in L.iter_bits(R8):
                    cov = tuple(i for i, c2 in enumerate(nbrs) if ((1 << r) & dil[c2]) != 0)
                    covers.append((r, cov))
                # histogram of cover sizes
                key = tuple(sorted(len(cov) for _, cov in covers))
                covers_hist[str(key)] = covers_hist.get(str(key), 0) + 1
                # distinct D: only subsets containing at least one cover
                m = len(nbrs)
                if m == 0:
                    continue
                candD = set()
                for r, cov in covers:
                    covset = set(cov)
                    if not covset:
                        continue
                    rest = [i for i in range(m) if i not in covset]
                    # supersets of covset (up to 2^(m-|cov|) <= 256)
                    for mask in range(1 << len(rest)):
                        D = maskD = 0
                        for i in covset:
                            D |= 1 << i
                        for j, i in enumerate(rest):
                            if mask >> j & 1:
                                D |= 1 << i
                        candD.add(D)
                for Dmask in candD:
                    D = [nbrs[i] for i in range(m) if Dmask >> i & 1]
                    Rallow = 0
                    for r, cov in covers:
                        if cov and all((Dmask >> i) & 1 for i in cov):
                            Rallow |= 1 << r
                    if Rallow == 0:
                        continue
                    S = base | Rallow
                    # verify S independent and allowed w.r.t. remaining neighbours
                    forb_rem = 0
                    for i, c2 in enumerate(nbrs):
                        if not (Dmask >> i & 1):
                            forb_rem |= dil[c2]
                    if S & forb_rem:
                        continue
                    # check S independent
                    okS = True
                    mm = S
                    while mm:
                        low = mm & -mm
                        b = low.bit_length() - 1
                        mm ^= low
                        if (S & L.nbmask(b)) != low:
                            okS = False
                            break
                    if not okS:
                        continue
                    # refill D sequentially
                    Dset = set(D)
                    new = {c: S}
                    total_refill = 0
                    ok = True
                    for c2 in sorted(D, key=lambda z: len(adj[z])):
                        forb2 = L.dilation(S)
                        for d in adj[c2]:
                            if d in Dset:
                                continue
                            forb2 |= dil[d]
                        for c3, m3 in new.items():
                            if c3 == c2:
                                continue
                            diff = (L.DIGITS[c3] - L.DIGITS[c2]) % 7
                            if np.all((diff <= 1) | (diff >= 6)):
                                forb2 |= L.dilation(m3)
                        a2 = FULL & ~forb2
                        if a2 == 0:
                            al, mask2, lab = 0, 0, "empty"
                        else:
                            al, mask2, lab = exact_or_greedy(a2, seed=c2 * 13 + len(D))
                        new[c2] = mask2
                        total_refill += mask2.bit_count()
                    # validity check cross among new and with active rest
                    merged = {k: v for k, v in fib.items() if k not in Dset}
                    merged.update(new)
                    valid = True
                    for c3, m3 in new.items():
                        mm = m3
                        while mm:
                            low = mm & -mm
                            b = low.bit_length() - 1
                            mm ^= low
                            if (m3 & L.nbmask(b)) != low:
                                valid = False
                                break
                        if not valid:
                            break
                        cd = L.DIGITS[c3]
                        for o in L.OFFS_NONZERO:
                            c4 = int(L.encode((cd + o) % 7))
                            if c4 in merged and c4 != c3:
                                if m3 & L.dilation(merged[c4]):
                                    valid = False
                                    break
                        if not valid:
                            break
                    if not valid:
                        continue
                    old_total = base.bit_count() + 8 * len(D)
                    new_total = S.bit_count() + total_refill
                    gain = new_total - old_total
                    summary["candidates_tested"] += 1
                    gain_hist[str(gain)] = gain_hist.get(str(gain), 0) + 1
                    rec = {"c": int(c), "t": int(Rallow.bit_count()), "D": [int(x) for x in D],
                           "m": len(D), "gain": int(gain), "old_total": int(old_total),
                           "new_total": int(new_total)}
                    if gain > summary["best_gain"]:
                        summary["best_gain"] = gain
                        summary["best"] = rec
                    if gain > 0:
                        summary["positive"].append(rec)
                        print("POSITIVE", rec, flush=True)
        if (idx + 1) % 30 == 0:
            print(f"processed {idx+1}/{len(fibs359)} cand {summary['candidates_tested']} "
                  f"best_gain {summary['best_gain']} elapsed {time.time()-tstart:.1f}s", flush=True)
            with open(L.R2 / 'outputs' / 'rs_subset_search.partial.json', 'w', encoding='utf-8') as f:
                json.dump({'partial': True, 'processed': idx + 1, 'summary': summary}, f, indent=1)
    summary["gain_hist"] = dict(sorted(gain_hist.items(), key=lambda kv: int(kv[0])))
    summary["cover_size_hist"] = covers_hist
    summary["elapsed_s"] = round(time.time() - tstart, 2)
    out = {"summary": summary}
    with open(L.R2 / "outputs" / "rs_subset_search.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("SUMMARY", json.dumps(summary)[:2500], flush=True)


if __name__ == "__main__":
    main()
