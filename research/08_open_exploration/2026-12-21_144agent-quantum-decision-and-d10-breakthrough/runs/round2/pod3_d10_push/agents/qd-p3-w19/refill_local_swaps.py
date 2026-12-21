#!/usr/bin/env python3
r"""Exact 1-for-2 local refill check for every large coset of the canonical-PS
d10 M=134753 witness.

For coset c with fibre J and allowed mask A:
  for p in J, C_p = A ∩ N(p) \ N(J\{p})  (points that become addable if p is
  dropped).  Because the witness is maximal, every point of A\J conflicts with
  at least one J point; C_p is the set of points blocked *only* by p.
  If C_p contains two mutually non-confusable points u,v (other than p), then
  (J\{p}) ∪ {u,v} is an independent set of size |J|+1 inside allowed(c) and
  replacing the fibre improves the d10 witness by +1.

All neighbourhoods are exact 16807-bit integer masks; the final pair check is
exact cyclic coordinate arithmetic.  Output: refill_1for2.json
"""
import json
import time

import numpy as np

import an_lib as A

N = A.N


def point_nb_int(p, SHIFT):
    nb = 0
    for oi in range(len(A.OFF5)):
        nb |= (1 << int(SHIFT[oi][p]))
    return nb


def confusable_pts(c1, c2):
    return all(min((c1[k] - c2[k]) % 7, (c2[k] - c1[k]) % 7) <= 1 for k in range(5))


def main():
    t0 = time.time()
    _, pts = A.load_witness_arrays("input_witness_d10_M134753_canonicalPS.json")
    an = A.build_anatomy(pts)
    SHIFT = A._SHIFT
    fib = an["fib"]
    used = an["used"]
    al_int = an["allowed_int"]
    al_size = an["allowed_size"]
    large = sorted([c for c in used if len(fib[c]) >= 300 and len(fib[c]) < 367])
    print("large non-isolated cosets", len(large), "elapsed", round(time.time() - t0, 2), flush=True)
    results = []
    improvements = []
    cache = {}
    for idx_c, c in enumerate(large):
        J = list(fib[c])
        al = al_int[c]
        pm = []
        for p in J:
            if p not in cache:
                cache[p] = point_nb_int(p, SHIFT)
            pm.append(cache[p])
        n = len(J)
        prefix = [0] * (n + 1)
        for i in range(n):
            prefix[i + 1] = prefix[i] | pm[i]
        suffix = [0] * (n + 1)
        for i in range(n - 1, -1, -1):
            suffix[i] = suffix[i + 1] | pm[i]
        cand_sizes = []
        rec_imp = []
        for i, p in enumerate(J):
            u_without = prefix[i] | suffix[i + 1]
            cbits = al & pm[i] & ~u_without
            # drop p itself (it is always in cbits)
            cbits &= ~(1 << p)
            m = cbits.bit_count()
            cand_sizes.append(m)
            if m >= 2:
                ids = A.bits_to_indices(cbits)
                coords = [A.dec(int(x)) for x in ids]
                found = None
                for a in range(len(ids)):
                    for b in range(a + 1, len(ids)):
                        if not confusable_pts(coords[a], coords[b]):
                            found = (int(ids[a]), int(ids[b]))
                            break
                    if found:
                        break
                if found:
                    rec_imp.append({"p": int(p), "u": found[0], "v": found[1],
                                    "u_coord": list(A.dec(found[0])), "v_coord": list(A.dec(found[1])),
                                    "p_coord": list(A.dec(int(p)))})
                    improvements.append({"coset_index": int(c), "coset": list(A.dec(c)),
                                         "old_size": len(J), "new_size": len(J) + 1,
                                         "p": int(p), "u": found[0], "v": found[1]})
        results.append({"coset_index": int(c), "coset": list(A.dec(c)), "fibre_size": len(J),
                        "allowed_size": al_size[c], "cand_size_min": (min(cand_sizes) if cand_sizes else 0),
                        "cand_size_max": (max(cand_sizes) if cand_sizes else 0),
                        "cand_size_sum": int(sum(cand_sizes)),
                        "n_one_for_two_improvements": len(rec_imp),
                        "improvements": rec_imp})
        if (idx_c + 1) % 50 == 0:
            print("processed", idx_c + 1, "/", len(large), "elapsed", round(time.time() - t0, 1),
                  "cache", len(cache), flush=True)
    print("1-for-2 improvements:", len(improvements), "elapsed", round(time.time() - t0, 2))
    if improvements:
        print(improvements[:10])
    out = {
        "witness": "input_witness_d10_M134753_canonicalPS.json",
        "n_large_nonisolated_cosets": len(large),
        "n_cosets_with_1for2": sum(1 for r in results if r["n_one_for_two_improvements"] > 0),
        "improvements_found": improvements,
        "results": results,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open("refill_1for2.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote refill_1for2.json elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
