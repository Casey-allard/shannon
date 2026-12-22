#!/usr/bin/env python3
"""05_feasibility_check.py -- validate rank9 column-replacement feasibility theory.

Theorem: for RREF R (rank r=9) that is hitting, replacing column j by
R[:,j]+v (v in F7^9) keeps hitting iff for every coefficient row a in E[j]
(rows whose unique {3,4}-hit is at column j with value cj=aR[:,j] in {3,4})
one has a.v in {0, 1} if cj=3, or {0, 6} if cj=4.  (Rank9 must be re-checked.)
"""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n27lib as L
import n27fast as F
import p83lib as P

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    R, piv = L.rref_mod7(L.K27)
    bad, E, meta = L.hit_tables_restricted(R, piv)
    res = {"baseline_bad_python": bad, "theorem": __doc__}
    j_test = 12
    stj = L.feasible_column_structure(E[j_test], 9)
    res["col"] = j_test
    res["E_size"] = int(len(E[j_test]["A"]))
    res["feasible_total"] = int(stj["total"])
    # enumerate all feasible v, verify all keep hitting (when rank9)
    feas = []
    for v, y in L.enum_feasible_columns(stj, 9):
        if np.any(v):
            feas.append(v.copy())
    res["feasible_nonzero"] = len(feas)
    assert len(feas) == stj["total"] - 1
    t = time.time()
    rank_fail = 0
    hit_fail = 0
    bad_list = []
    for v in feas:
        K2 = R.copy(); K2[:, j_test] = (K2[:, j_test] + v) % 7
        rr = L.rref_mod7(K2)
        if rr is None:
            rank_fail += 1
            continue
        R2, piv2 = rr
        b = F.hit_bad(R2, piv2)
        if b != 0:
            hit_fail += 1
            bad_list.append(int(b))
    res["all_feasible_col12"] = {"checked": len(feas), "rank_fail": rank_fail,
                                 "hit_fail": hit_fail,
                                 "hit_bad_list": bad_list[:10],
                                 "seconds": round(time.time() - t, 1)}
    # single-entry edits v = delta e_i: membership in feasible set vs hit_bad
    t = time.time()
    single = []
    for i in range(9):
        for delta in range(1, 7):
            v = np.zeros(9, dtype=np.int64); v[i] = delta
            vals = (E[j_test]["A"].astype(np.int64) @ v) % 7
            bval = np.where(E[j_test]["cj"] == 3, 1, 6).astype(np.int64)
            in_feas = bool(np.all((vals == 0) | (vals == bval)))
            K2 = R.copy(); K2[:, j_test] = (K2[:, j_test] + v) % 7
            rr = L.rref_mod7(K2)
            if rr is None:
                single.append({"i": i, "delta": delta, "feas": in_feas, "rank": 8, "bad": None})
                continue
            R2, piv2 = rr
            b = F.hit_bad(R2, piv2)
            single.append({"i": i, "delta": delta, "feas": in_feas, "rank": 9, "bad": int(b)})
    mism = [s for s in single if s["rank"] == 9 and ((s["bad"] == 0) != s["feas"])]
    res["single_entry"] = {"tested": len(single), "mismatches": mism,
                           "feasible_hits": sum(1 for s in single if s["feas"] and s["bad"] == 0),
                           "seconds": round(time.time() - t, 1)}
    # random outside vectors: on rank9, hitting should fail
    rng = np.random.default_rng(830500)
    t = time.time()
    out_tested = 0; out_rank9 = 0; out_hit_zero = 0
    A = E[j_test]["A"].astype(np.int64); cj = E[j_test]["cj"].astype(np.int64)
    bval = np.where(cj == 3, 1, 6).astype(np.int64)
    tries = 0
    while out_tested < 60 and tries < 100000:
        tries += 1
        v = rng.integers(0, 7, size=9, dtype=np.int64)
        vals = (A @ v) % 7
        if np.all((vals == 0) | (vals == bval)):
            continue  # feasible, skip
        K2 = R.copy(); K2[:, j_test] = (K2[:, j_test] + v) % 7
        rr = L.rref_mod7(K2)
        if rr is None:
            continue
        out_tested += 1
        R2, piv2 = rr
        b = F.hit_bad(R2, piv2)
        out_rank9 += 1
        if b == 0:
            out_hit_zero += 1
    res["random_outside"] = {"tested_rank9": out_tested, "hit_zero": out_hit_zero,
                             "seconds": round(time.time() - t, 1)}
    res["all_checks_pass"] = bool(hit_fail == 0 and not mism and out_hit_zero == 0)
    res["elapsed_seconds"] = round(time.time() - t0, 1)
    L.save_json(OUT / "05_feasibility_check.json", res)
    print(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
