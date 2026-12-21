#!/usr/bin/env python3
r"""Large-neighbourhood repair: extend size-359 fibres to 367-code by adding an
independent interior R, dropping only the conflicting 8-neighbours, refilling
them with exact/greedy MIS.

For each 359-coset c:
  allowed(c) = complement of OR_{c' in adj(c)} dilation(F_c')
  forbidden = FULL ^ allowed(c) = union_{c' in adj(c)} N[F_c']  (N = closed box)
  interior = {b : N[b] subset forbidden}   (cells unusable in a valid c-fibre)
  R = independent subset of interior of size 8 (so S = F_c union R is an
      independent 367-code in Z7^5)
  D8 = {c' in adj(c) : R intersects dilation(F_c')}  (must drop these)
  Drop D = {c} union D8.
  New fibre at c: S (size 367).
  For each c' in D8: allowed' = FULL ^ (OR_{d in adj(c')\D} dilation(F_d)
                                       | dilation(S))
      refill with greedy/exact MIS inside allowed'.
  Check cross-independence among new fibres (c' adjacent pairs), exact.
Gain = (|S| + sum refill) - (|F_c| + 8|D8|).
"""
from __future__ import annotations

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


def interior_of(forbidden: int) -> int:
    out = 0
    mm = forbidden
    while mm:
        low = mm & -mm
        b = low.bit_length() - 1
        mm ^= low
        if (L.nbmask(b) & forbidden) == L.nbmask(b):
            out |= low
    return out


def greedy_random_restarts(mask: int, restarts: int, seed: int):
    best = L.greedy_mis(mask)
    rng = random.Random(seed)
    for _ in range(restarts):
        s = L.greedy_mis(mask, rng=rng, order="random")
        if s.bit_count() > best.bit_count():
            best = s
    return best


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
    print(f"359 fibres: {len(fibs359)}, adjacency degs:",
          sorted({len(adj[c]) for c in fibs359}), flush=True)
    results = []
    best = None
    n_with_gain = 0
    tstart = time.time()
    for idx, c in enumerate(fibs359):
        a = L.allowed_mask(c, dil, exclude_self=True)
        forb = FULL ^ a
        Rint = interior_of(forb)
        # candidate independent subsets R of interior (try deterministic + random restarts)
        # collect distinct maximal independent sets of size 8 from interior
        cand_R = {}
        masks = [Rint]
        rng = random.Random(c * 1009 + 17)
        for _ in range(30):
            s = L.greedy_mis(Rint, rng=rng, order="random")
            if s.bit_count() >= 8:
                cand_R[s] = s.bit_count()
        s0 = L.greedy_mis(Rint)
        if s0.bit_count() >= 8:
            cand_R[s0] = s0.bit_count()
        base = fib[c]
        local_best = None
        for R in list(cand_R):
            # choose exactly 8 bits subset of R if larger (keep size-8 R for S=367)
            if R.bit_count() > 8:
                # try all/limited subsets of size 8: random subsets
                bits = list(L.iter_bits(R))
                for _ in range(min(8, 30)):
                    sub = rng.sample(bits, 8)
                    R8 = 0
                    for v in sub:
                        R8 |= 1 << v
                    cand_R[R8] = 8
            else:
                cand_R[R] = R.bit_count()
        for R in list(cand_R):
            if R.bit_count() != 8:
                continue
            # S = base | R must be independent
            if (base & R) or (L.dilation(R) & base):
                continue
            S = base | R
            # verify S independent inside C7^5
            Scheck = True
            mm = S
            while mm:
                low = mm & -mm
                b = low.bit_length() - 1
                mm ^= low
                if (S & L.nbmask(b)) != low:
                    Scheck = False
                    break
            if not Scheck:
                continue
            # conflicting 8-neighbours
            D8 = [c2 for c2 in adj[c] if (R & dil[c2]) != 0]
            D = set(D8) | {c}
            # refill each c' in D8 sequentially; must also be cross-independent
            new_fib = {c: S}
            refill_sizes = []
            ok = True
            dilS = L.dilation(S)
            for c2 in sorted(D8, key=lambda z: len(adj[z])):
                # allowed = FULL ^ (OR dil[d], d in adj[c2]\D  | dilS | OR dil[new_fib[c3]] for adjacent c3 in D)
                forb2 = dilS
                for d in adj[c2]:
                    if d in D:
                        continue
                    forb2 |= dil[d]
                for c3, m3 in new_fib.items():
                    if c3 == c2:
                        continue
                    # first-layer adjacency?
                    diff = (L.DIGITS[c3] - L.DIGITS[c2]) % 7
                    if np.all((diff <= 1) | (diff >= 6)):
                        forb2 |= L.dilation(m3)
                allowed2 = FULL & ~forb2
                if allowed2 == 0:
                    ok = False
                    break
                # refill: exact if small, else greedy random restarts + local improvement
                n2 = allowed2.bit_count()
                if n2 <= 80:
                    s2, opt, nodes = L.exact_mis_small(allowed2)
                    m2 = None
                    # recover a mask by greedy (need mask, not just size): greedy gives >=
                    # use greedy; if greedy < exact optimum, we only claim greedy size safely
                    mask2 = L.greedy_mis(allowed2)
                    # local rand restarts to match exact
                    if mask2.bit_count() < s2:
                        for _ in range(20):
                            t = L.greedy_mis(allowed2, rng=rng, order="random")
                            if t.bit_count() > mask2.bit_count():
                                mask2 = t
                else:
                    mask2 = greedy_random_restarts(allowed2, 5, c2 * 31 + 5)
                new_fib[c2] = mask2
                refill_sizes.append(mask2.bit_count())
            if not ok:
                continue
            # exact verify new_fib validity (fibre independence + cross-indep within D and with active rest)
            # build active map for verification: replace D with new_fib
            merged = {k: v for k, v in fib.items() if k not in D}
            merged.update(new_fib)
            # local check: new fibre independence and cross with all active neighbours
            valid = True
            for c3, m3 in new_fib.items():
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
                # all adjacent active cosets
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
            old_total = sizes[c] + sum(sizes[x] for x in D8)
            new_total = S.bit_count() + sum(refill_sizes)
            gain = new_total - old_total
            rec = {"c": int(c), "R_size": 8, "D8": [int(x) for x in D8],
                   "m": len(D8), "old_total": int(old_total), "new_total": int(new_total),
                   "gain": int(gain), "refill_sizes": [int(x) for x in refill_sizes]}
            if local_best is None or gain > local_best["gain"]:
                local_best = rec
            if gain > 0:
                n_with_gain += 1
                results.append(rec)
                if best is None or gain > best["gain"]:
                    best = rec
                    print("POSITIVE", rec, flush=True)
        if local_best is not None:
            results.append({**local_best, "best_for_c": True})
        if (idx + 1) % 40 == 0:
            print(f"processed {idx+1}/{len(fibs359)} elapsed {time.time()-tstart:.1f}s "
                  f"best_gain {best['gain'] if best else None} positive_count {n_with_gain}", flush=True)
    summary = {"n_fibs359": len(fibs359), "n_positive": n_with_gain,
               "best_gain": None if best is None else best["gain"],
               "best": best, "elapsed_s": round(time.time() - tstart, 2),
               "results_count": len(results)}
    out = {"summary": summary, "results": results[:2000]}
    with open(L.R2 / "outputs" / "r_extension_search.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("SUMMARY", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
