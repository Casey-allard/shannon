#!/usr/bin/env python3
"""p90-w2: exhaustive single-column and two-column replacement sweeps around
the Phase90 n9 K_ORDER baseline (rank3, piv [0,2,4], D47, bad0/342).

State = 9-tuple of sign-quotiented canonical projective column codes.
- single-column sweep: all 9 cols x 343 vectors (raw), 171 canonical reps /
  sign class; every hitting rank-3 result evaluated exactly (float trie).
- two-column sweep: all 36 unordered column pairs x 171^2 canonical rep pairs;
  every hitting rank-3 result evaluated exactly.  This is the complete
  2-neighbourhood of the record in the column-replacement graph.
Any candidate within 1e-9 of baseline R_phi, or strictly below, is checked
with converged Decimal 100.
"""
from __future__ import annotations
import json, sys, time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    K = L.K9
    base_cols = L.mat_to_cols(K)
    base = list(L.canon_state(base_cols))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    Rb_key = rb["key"]
    rraw = L.eval_cols(base_cols)
    assert rraw["key"] == tuple(tuple(r) for r in K)
    assert abs(rraw["R_phi"] - Rb) < 1e-15
    reps = L.REPS
    M = L.MASKS
    ALL = L.ALL
    N = L.N

    dec_base = L.trie_decimal(*L.D_from_rref(rb["key"]), prec=100)

    def dec_check(key, r):
        D, wt = L.D_from_rref(key)
        dd = L.trie_decimal(D, wt, prec=100)
        return {"R_phi_decimal100": L.dec_str(dd["R_phi"], 80),
                "R2_decimal100": L.dec_str(dd["R2"], 80),
                "R_J_decimal100": L.dec_str(dd["R_J"], 80),
                "delta_vs_baseline": str(dd["R_phi"] - dec_base["R_phi"])}

    # ---------------- single-column exhaustive sweep ----------------------
    t1 = time.time()
    seen_states = set()
    seen_keys = {rb["key"]}
    recs = []
    raw_props = 0
    feas_hit = 0
    n_rankdrop = 0
    per_col = {}
    for j in range(N):
        o = 0
        for k in range(N):
            if k != j:
                o |= M[base[k]]
        U = ALL & ~o
        # raw 343 vectors: 0 (rank drop) + 342 nonzero vectors (171 sign classes)
        raw_props += L.NVEC
        feas_j = 0
        newk_j = 0
        for v in range(1, L.NVEC):
            c = int(L.CANON[v])
            if (M[c] & U) != U:
                continue
            feas_hit += 1
            feas_j += 1
            st = list(base)
            st[j] = c
            st = tuple(st)
            if st in seen_states:
                continue
            seen_states.add(st)
            key, piv = L.rref_key_from_cols(st)
            if key is None or len(piv) < 3:
                n_rankdrop += 1
                continue
            if key in seen_keys:
                continue
            seen_keys.add(key)
            D, wt = L.D_from_rref(key)
            r = L.trie_stats(D, wt)
            recs.append({"R_phi": r["R_phi"], "D": int(r["D_size"]),
                         "R2": r["R2"], "R_J": r["R_J"],
                         "R_full": r["R_full"], "key": key,
                         "state": st, "col": j, "vec": v})
            newk_j += 1
        per_col[str(j)] = {"raw_vectors": L.NVEC,
                           "raw_feasible_hitting_nonzero": feas_j,
                           "zero_vector_rankdrop": 1,
                           "new_unique_keys": newk_j}
    recs.sort(key=lambda r: r["R_phi"])
    under = [r for r in recs if r["R_phi"] < Rb - 1e-11]
    ties = [r for r in recs if abs(r["R_phi"] - Rb) <= 1e-12]
    near = [r for r in recs if r["R_phi"] <= Rb + 1e-9][:20]
    near_out = []
    for r in near:
        d = dec_check(r["key"], r)
        near_out.append({"R_phi_float": r["R_phi"], "D": r["D"],
                         "key": [list(x) for x in r["key"]],
                         "strictly_below": bool(Decimal(d["delta_vs_baseline"]) < 0),
                         **d})
    single = {
        "seconds": round(time.time() - t1, 2),
        "columns": N, "raw_proposals_9x343": raw_props,
        "raw_feasible_hitting": feas_hit,
        "unique_canonical_states_feasible": len(seen_states),
        "rank_drops": n_rankdrop,
        "unique_new_keys": len(recs),
        "unique_new_keys_including_baseline": len(seen_keys),
        "float_below_baseline_1e-11": len(under),
        "float_ties_within_1e-12": len(ties),
        "best_R_phi": float(recs[0]["R_phi"]) if recs else None,
        "best_D": int(recs[0]["D"]) if recs else None,
        "best_nontrivial": {k: (list(v) if isinstance(v, tuple) else v)
                            for k, v in (recs[0] if recs else {}).items()},
        "per_col": per_col,
        "near_band_decimal": near_out,
        "new_best_found": len(under) > 0,
    }
    print("single:", {k: single[k] for k in
                      ("seconds", "raw_proposals_9x343", "raw_feasible_hitting",
                       "unique_new_keys", "float_below_baseline_1e-11",
                       "float_ties_within_1e-12", "best_R_phi", "best_D")})

    # ---------------- two-column exhaustive sweep -------------------------
    t2 = time.time()
    seen_states2 = set()
    seen_keys2 = {rb["key"]}
    recs2 = []
    raw_pairs = 0
    feas_pairs = 0
    n_rankdrop2 = 0
    per_pair = {}
    for j in range(N):
        for k in range(j + 1, N):
            o = 0
            for x in range(N):
                if x != j and x != k:
                    o |= M[base[x]]
            U = ALL & ~o
            raw_pairs += len(reps) * len(reps)
            fp = 0
            nk = 0
            for v in reps:
                mv = M[v]
                for w in reps:
                    if ((mv | M[w]) & U) != U:
                        continue
                    feas_pairs += 1
                    fp += 1
                    st = list(base)
                    st[j] = v
                    st[k] = w
                    st = tuple(st)
                    if st in seen_states2:
                        continue
                    seen_states2.add(st)
                    key, piv = L.rref_key_from_cols(st)
                    if key is None or len(piv) < 3:
                        n_rankdrop2 += 1
                        continue
                    if key in seen_keys2:
                        continue
                    seen_keys2.add(key)
                    D, wt = L.D_from_rref(key)
                    r = L.trie_stats(D, wt)
                    recs2.append({"R_phi": r["R_phi"], "D": int(r["D_size"]),
                                  "R2": r["R2"], "R_J": r["R_J"],
                                  "R_full": r["R_full"], "key": key,
                                  "state": st, "pair": [j, k]})
                    nk += 1
            per_pair[f"{j},{k}"] = {"raw_feasible_pairs": fp,
                                    "new_unique_keys": nk}
    recs2.sort(key=lambda r: r["R_phi"])
    under2 = [r for r in recs2 if r["R_phi"] < Rb - 1e-11]
    ties2 = [r for r in recs2 if abs(r["R_phi"] - Rb) <= 1e-12]
    near2 = [r for r in recs2 if r["R_phi"] <= Rb + 1e-9][:20]
    near2_out = []
    for r in near2:
        d = dec_check(r["key"], r)
        near2_out.append({"R_phi_float": r["R_phi"], "D": r["D"],
                          "pair": r["pair"],
                          "key": [list(x) for x in r["key"]],
                          "strictly_below": bool(Decimal(d["delta_vs_baseline"]) < 0),
                          **d})
    # write compact full top lists for inspection
    top2 = [{"R_phi": r["R_phi"], "D": r["D"], "pair": r["pair"],
             "key": [list(x) for x in r["key"]],
             "state": [int(x) for x in r["state"]]} for r in recs2[:40]]
    pair = {
        "seconds": round(time.time() - t2, 2),
        "pairs": 36, "reps_per_col": len(reps),
        "raw_rep_pairs_36x171^2": raw_pairs,
        "raw_feasible_pairs": feas_pairs,
        "unique_canonical_states_feasible": len(seen_states2),
        "rank_drops": n_rankdrop2,
        "unique_new_keys": len(recs2),
        "unique_new_keys_including_baseline": len(seen_keys2),
        "float_below_baseline_1e-11": len(under2),
        "float_ties_within_1e-12": len(ties2),
        "best_R_phi": float(recs2[0]["R_phi"]) if recs2 else None,
        "best_D": int(recs2[0]["D"]) if recs2 else None,
        "best_nontrivial": {k: (list(v) if isinstance(v, tuple) else v)
                            for k, v in (recs2[0] if recs2 else {}).items()},
        "per_pair": per_pair,
        "near_band_decimal": near2_out,
        "top40": top2,
        "new_best_found": len(under2) > 0,
    }
    print("pair:", {k: pair[k] for k in
                    ("seconds", "raw_rep_pairs_36x171^2", "raw_feasible_pairs",
                     "unique_new_keys", "float_below_baseline_1e-11",
                     "float_ties_within_1e-12", "best_R_phi", "best_D")})

    out = {
        "label": "p90-w2 exhaustive single/pair column replacement around K_ORDER n9 record",
        "baseline": {
            "K": K, "canonical_state": [int(x) for x in base],
            "R_phi_float": Rb, "D": int(rb["D_size"]),
            "key": [list(x) for x in rb["key"]],
            "R_phi_decimal100": L.dec_str(dec_base["R_phi"], 80),
            "R2_decimal100": L.dec_str(dec_base["R2"], 80)},
        "single_column": single,
        "two_column": pair,
        "new_best_found": bool(single["new_best_found"] or pair["new_best_found"]),
        "seconds": round(time.time() - t0, 2),
    }
    p = OUT / "02_exhaustive_colrepl.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1))
    tmp.replace(p)
    print("new_best_found:", out["new_best_found"], "seconds:", out["seconds"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
