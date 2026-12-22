#!/usr/bin/env python3
"""Phase 87 c7-e-w3: quick exploration of n9 K9 D41 baseline (pins for later scripts)."""
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)

K9 = np.array([
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
], dtype=np.int64)


def main():
    t0 = time.time()
    K = K9 % 7
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    print("is_rref", isr, "pivots", piv, "rank", len(piv))
    hit = H.scan_hitting(K, chunk=200000, collect=True)
    hb = L.hitting_brute(K)
    hp = L.hitting_projective(K)
    print("bad", hit["bad"], "nonzero", hit["nonzero"], "hist", [int(x) for x in hit["hit_hist"]])
    print("hits_by_coord", [int(x) for x in hit["hits_by_coord"]])
    print("hitsum", hit["hit_exact_sum"], "hmin/hmax", hit["hit_min"], hit["hit_max"])
    print("crit n", len(hit["crit_col"]), "by col", np.bincount(hit["crit_col"], minlength=9).tolist())
    print("projective lines", hp["n_lines"], "missing", hp["lines_missing_a_class"],
          "formula_matches", hp["formula_matches_brute_per_line"])
    print("ownlib hist", hb["hit_hist"], "proj extra", {k: hp[k] for k in hp if k != "lines"})
    D, wt = L.mitm_D(K, split=(4, 5), return_weights=True)
    Df, wtf = M.mitm_D_fast(K, split=(4, 5))
    Dfs = L.full_scan_D(K)
    print("D size", D.shape, "fast equal", L.set_equal_rows(D, Df),
          "full equal", L.set_equal_rows(D, Dfs))
    print("D weight hist", L.weight_hist(wt, 9))
    print("D sha", __import__("hashlib").sha256(
        "\n".join(" ".join(str(int(x)) for x in row)
                  for row in D[np.argsort(L.row_keys_int(D), kind="stable")]).encode()).hexdigest())
    tf = L.trie_float(D, want_levels=True)
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
        print("float", k, repr(float(tf[k])))
    print("nodes", [int(x) for x in tf["nodes"]])
    print("C by level", [[round(float(x), 8) for x in arr] for arr in tf["C_values_by_level"]])
    for prec in [80, 120, 160]:
        getcontext().prec = prec
        td = L.trie_decimal(D, prec=prec)
        print("prec", prec, "Rphi", format(td["R_phi"], ".80g"))
        if prec == 160:
            for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"]:
                print("dec160", k, format(td[k], ".175g"))
    print("secs", time.time() - t0)


if __name__ == "__main__":
    main()
