#!/usr/bin/env python3
"""Exact test: can ANY single new inner symbol W improve the 7-symbol outer code?

For the fixed base alphabet A7 = {F_B,...,F_V}, the optimum of the length-2
outer-code MWC over A7 union {W} depends on W only through
    ( |W| , pattern(W) ),   pattern(W)[b] = 1 iff W perp F_b.
We enumerate this (size, pattern) signature for:
  (1) all 7*16807 = 117,649 coset translates F_a + delta of the base families
      (compatibility via exact FFT-conflict masks, cross-checked);
  (2) all Part-B variant symbols of variant_symbols.py;
  (3) all 108 maximum 8-sets compatible with B (explore_ub_variants.json).
Then, for every distinct (size, pattern) key, we solve the exact 8-symbol MWC
(q=8 -> 64 ordered-pair vertices, HiGHS MILP, status 0 required) once and take
the maximum over all keys.  If the maximum equals 134753, no single additional
inner set from these large collections can improve the base outer code.

Run pinned from this directory:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error single_symbol_pattern.py
Env: SSP_MILP_SECONDS (default 20).
"""
import json
import os
import time
from pathlib import Path

import numpy as np
import w03lib as Z
from extended_alphabet import solve_alphabet, LAB, BASE

HERE = Path(__file__).resolve().parent
TL = float(os.environ.get("SSP_MILP_SECONDS", "20"))


def main():
    t0 = time.time()
    g = json.loads(BASE.read_text())
    fam = {k: [tuple(int(x) for x in p) for p in v] for k, v in g["families"].items()}
    base_syms = [(k, fam[k]) for k in LAB]
    grids = {k: Z.as_grid(fam[k]) for k in LAB}
    dil = {k: Z.dilate(grids[k]) for k in LAB}
    sizes = {k: len(fam[k]) for k in LAB}
    keys = {}  # (size, pattern_int) -> example descriptor

    # (1) translated base families via FFT conflict masks
    ok = np.zeros((7, 7, 7, 7, 7, 7, 7), dtype=bool)
    for i, a in enumerate(LAB):
        FF = np.fft.rfftn(grids[a].astype(float))
        for j, b in enumerate(LAB):
            FD = np.fft.rfftn(dil[b].astype(float))
            corr = np.fft.irfftn(np.conj(FF) * FD, s=(7,) * 5, axes=tuple(range(5)))
            ci = np.rint(corr).astype(np.int64)
            assert np.abs(corr - ci).max() < 1e-4
            ok[i, j] = ci == 0
    # cross-check a few
    rng = np.random.default_rng(99)
    for _ in range(50):
        i = int(rng.integers(0, 7)); j = int(rng.integers(0, 7))
        delta = tuple(int(v) for v in rng.integers(0, 7, size=5))
        assert (Z.cross_pairs(Z.shift_points(fam[LAB[i]], delta), fam[LAB[j]]) == 0) == bool(ok[i, j][delta])
    # vectorised over delta grid
    for i, a in enumerate(LAB):
        pats = np.zeros((7,) * 5, dtype=np.int64)
        for j in range(7):
            pats |= ok[i, j].astype(np.int64) << j
        uniq = np.unique(pats)
        for p in uniq.tolist():
            # find an example delta
            pos = np.argwhere(pats == p)[0]
            delta = tuple(int(v) for v in pos)
            keys.setdefault((sizes[a], int(p)),
                            {"class": "translate", "family": a, "delta": list(delta),
                             "n_translates_with_key": int((pats == p).sum())})
    print("after translates: distinct keys", len(keys), round(time.time() - t0, 1), "s", flush=True)

    def pattern_of(points):
        if not points:
            return 0
        gW = Z.as_grid(points)
        dW = Z.dilate(gW)
        p = 0
        for j, b in enumerate(LAB):
            if not np.any(dW & grids[b]):
                p |= 1 << j
        return p

    # (2) Part-B variants
    vs = json.loads((HERE / "variant_symbols.json").read_text())
    for rec in vs["partB_UN"]:
        if rec["alpha"] <= 0:
            continue
        W = [tuple(p) for p in rec["W"]]
        p = pattern_of(W)
        keys.setdefault((len(W), p), {"class": "variant", "T": rec["T"]})
    # (3) all 108 U_B max 8-sets
    ubv = json.loads((HERE / "explore_ub_variants.json").read_text())
    for v in ubv["variants"]:
        W = [tuple(p) for p in v["points"]]
        p = pattern_of(W)
        keys.setdefault((len(W), p), {"class": "UB_variant", "idx": v["idx"]})
    print("total distinct (size,pattern) keys", len(keys), flush=True)

    results = []
    bestM = 0
    worst = None
    for k, (key, desc) in enumerate(sorted(keys.items(), key=lambda kv: (kv[0][1], kv[0][0]))):
        s, p = key
        # dummy W symbol of the right size and pattern: use the real family translate representative
        if desc["class"] == "translate":
            W = Z.shift_points(fam[desc["family"]], desc["delta"])
        elif desc["class"] == "variant":
            W = [tuple(x) for x in next(r["W"] for r in vs["partB_UN"] if r["T"] == desc["T"] and r["alpha"] > 0)]
        else:
            W = [tuple(x) for x in ubv["variants"][desc["idx"]]["points"]]
        assert len(W) == s and pattern_of(W) == p, (key, desc)
        r = solve_alphabet(base_syms + [("W", W)], TL)
        rec = {"size": s, "pattern_int": p,
               "pattern_bits": "".join("1" if (p >> j) & 1 else "0" for j in range(7)),
               "desc": desc, "M": r["M"], "status": r["status"],
               "optimal": bool(r["status"] == 0),
               "blocks": r["blocks"] if r["M"] > 134753 else None}
        results.append(rec)
        if r["M"] > bestM:
            bestM = r["M"]
            best = rec
        if r["M"] > 134753:
            print("  !!! key size %d pattern %s desc %s M=%d status=%d blocks=%s" %
                  (s, rec["pattern_bits"], desc, r["M"], r["status"], r["blocks"]), flush=True)
        if (k + 1) % 10 == 0:
            print("  solved", k + 1, "/", len(keys), "current max", bestM,
                  round(time.time() - t0, 1), "s", flush=True)
    out = {"base_M": 134753, "n_keys": len(keys), "best_M": bestM,
           "improves_base": bool(bestM > 134753),
           "all_status_optimal": all(r["optimal"] for r in results),
           "results": results, "seconds": round(time.time() - t0, 1)}
    (HERE / "single_symbol_pattern.json").write_text(json.dumps(out, indent=1) + "\n")
    print("BEST single-symbol M", bestM, "improves", out["improves_base"],
          "all optimal", out["all_status_optimal"], "seconds", out["seconds"])


if __name__ == "__main__":
    main()
