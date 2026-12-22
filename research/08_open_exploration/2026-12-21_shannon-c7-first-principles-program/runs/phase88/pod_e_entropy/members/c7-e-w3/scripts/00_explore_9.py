#!/usr/bin/env python3
"""Phase 88 c7-e-w3: quick exploration of the CURRENT n9 record (key
4d73b4b942934bd8, rank3, pivots [0,1,2], D41)."""
import hashlib
import json
import os
import sys
import time
from decimal import getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm_lib as M  # noqa: E402
import baseline_data_9 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
os.makedirs(OUT, exist_ok=True)


def main():
    t0 = time.time()
    K = np.array(A.K9, dtype=np.int64)
    R, piv = L.rref_gf7(K)
    isr, piv2 = L.is_rref(K)
    print("is_rref", isr, "pivots", piv, "rank", len(piv))
    hit = H.scan_hitting(K, chunk=200000, collect=True)
    hb = L.hitting_brute(K)
    hp = L.hitting_projective(K)
    print("bad", hit["bad"], "nonzero", hit["nonzero"],
          "hist", [int(x) for x in hit["hit_hist"]])
    print("hits_by_coord", [int(x) for x in hit["hits_by_coord"]],
          "hitsum", hit["hit_exact_sum"])
    print("crit n", len(hit["crit_col"]),
          "by col", np.bincount(hit["crit_col"], minlength=9).tolist())
    print("projective", {k: hp[k] for k in hp if k != "lines"})
    print("ownlib hist", hb["hit_hist"])
    D, wt = L.mitm_D(K, split=(4, 5), return_weights=True)
    Df, wtf = M.mitm_D_fast(K, split=(4, 5))
    Dfs = L.full_scan_D(K)
    print("D", D.shape, "fast equal", L.set_equal_rows(D, Df),
          "full equal", L.set_equal_rows(D, Dfs))
    print("D weight hist", L.weight_hist(wt, 9), "weight sum", int(wt.sum()))
    print("D sha repr_sorted", hashlib.sha256(
        repr(sorted(map(tuple, D.tolist()))).encode()).hexdigest())
    print("K sha", hashlib.sha256(json.dumps(K.tolist()).encode()).hexdigest())
    tf = L.trie_float(D, want_levels=True)
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target",
              "Z", "C_full"]:
        print("float", k, repr(float(tf[k])))
    print("nodes", [int(x) for x in tf["nodes"]])
    print("Ephi", [float(x) for x in tf["Ephi_levels"]])
    print("EL", [float(x) for x in tf["EL_levels"]])
    print("EC", [float(x) for x in tf["EC"]])
    res = {"phase": 88, "member": "c7-e-w3", "script": "00_explore_9.py",
           "K": K.tolist(), "seconds": None}
    for prec in [80, 120, 160, 180]:
        getcontext().prec = prec
        td = L.trie_decimal(D, prec=prec)
        print("prec", prec, "Rphi", format(td["R_phi"], "." + str(prec) + "g"))
        res["prec%d" % prec] = {k: format(td[k], "." + str(prec) + "g")
                                for k in ["R_phi", "R2", "R_J", "R_full",
                                          "HminusL", "Ea", "target", "Z",
                                          "C_full"]}
    res["seconds"] = round(time.time() - t0, 3)
    with open(os.path.join(OUT, "00_explore.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("secs", res["seconds"])


if __name__ == "__main__":
    main()
