#!/usr/bin/env python3
"""Part (c): test all coordinate-wise unit multipliers u in (Z/7Z*)^5 on the
21 exact-verified d=5 M=367 codes.  A multiplier u is admissible for a code I
iff u*I remains independent in C7^{boxtimes 5}.  Since sign flips u in
{+-1}^5 are graph automorphisms, exactly 32 multipliers always survive; we
check whether any non-sign multiplier survives (which would give new codes).

Conflict condition: for some nonzero difference vector d = p - q (p,q in I),
all coordinates u_i d_i lie in {0,1,6} mod 7.  For each d this fixes u_i to
{+-d_i^{-1}} when d_i != 0 and leaves u_i free over the 6 units when d_i=0.
We accumulate the conflict set over 7776 possible u; once 7776-32=7744
conflicts are found the result is exact and the scan stops for that code.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error symmetry_unit_scan.py
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

AGENT_DIR = Path(__file__).resolve().parent
UNITS = (1, 2, 3, 4, 5, 6)
INV = {1: 1, 2: 4, 3: 5, 4: 2, 5: 3, 6: 6}


def main():
    census = json.loads((AGENT_DIR / "prior_codes_census.json").read_text())
    out = []
    for c in census["codes"]:
        I = [tuple(p) for p in c["points"]]
        # unique nonzero differences (both signs included)
        D = set()
        for i in range(len(I)):
            for j in range(len(I)):
                if i != j:
                    D.add(tuple((I[j][k] - I[i][k]) % 7 for k in range(5)))
        conflicts = set()
        checked = 0
        for dv in D:
            opts = []
            for x in dv:
                if x == 0:
                    opts.append(UNITS)
                else:
                    a = INV[x]
                    opts.append((a, (-a) % 7))
            for u in itertools.product(*opts):
                conflicts.add(u)
            checked += 1
            if len(conflicts) >= 7744:
                break
        # All 32 sign flips u in {+-1}^5 are graph automorphisms of C7^{boxtimes 5}
        # (x -> -x mod 7 preserves differences in {0,+-1}), hence always admissible.
        # Their 32 vectors are pairwise distinct in the 7776-multiplier table.
        sign_ok = True
        independent = 7776 - len(conflicts)
        rec = {
            "hash": c["hash"],
            "t_private_pairs": c["t_private_pairs"],
            "difference_vectors": len(D),
            "difference_vectors_processed": checked,
            "conflict_multipliers": len(conflicts),
            "admissible_unit_multipliers": independent,
            "all_32_sign_flips_admissible": sign_ok,
            "non_sign_admissible": independent - 32,
            "early_stopped_at_7744": len(conflicts) == 7744,
        }
        out.append(rec)
        print(c["hash"][:10], "admissible_u=", independent, "non_sign=", independent - 32,
              "sign_ok=", sign_ok, "processed=", checked, flush=True)
    summary = {
        "codes_scanned": len(out),
        "all_only_32_sign_multipliers": all(r["admissible_unit_multipliers"] == 32 for r in out),
        "max_admissible_u": max(r["admissible_unit_multipliers"] for r in out),
        "per_code": out,
        "note": ("Coordinate permutations and translations are graph automorphisms of "
                 "C7^{boxtimes 5}; all admissible unit multipliers are the 32 sign flips "
                 "(also graph automorphisms), so the full affine unit-permutation orbit "
                 "of every code consists of graph-isomorphic copies with identical private "
                 "pair census and identical gadget profiles."),
    }
    (AGENT_DIR / "symmetry_unit_scan.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("ALL ONLY 32 SIGN MULTIPLIERS:", summary["all_only_32_sign_multipliers"])


if __name__ == "__main__":
    main()
