#!/usr/bin/env python3
"""p87-w2: exhaustive TWO-column replacement sweep on n9 K9 (canonical state).

For every unordered column pair (j,k) of the canonical sign-quotiented K9
state, replace both columns by every pair of projective reps (171^2) that
keeps hitting all 342 nonzero words (exact 342-bit masks), canonicalise RREF
and evaluate each unique hitting state exactly.  This covers every local
two-column edit (including all two-entry edits already checked) and gives
the complete 2-neighbourhood of K9 in the column-replacement graph.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib as L
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    t0 = time.time()
    base = list(L.canon_state(L.baseline_cols()))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    reps = L.REPS; M = L.MASKS; ALL = L.ALL
    seen_keys = set([rb["key"]])
    recs = []
    raw_feas = 0; unique_eval = 0
    per_pair = {}
    for j in range(L.N):
        for k in range(j + 1, L.N):
            o = 0
            for x in range(L.N):
                if x != j and x != k:
                    o |= M[base[x]]
            U = ALL & ~o
            feas = 0
            newk = 0
            t1 = time.time()
            for v in reps:
                mv = M[v]
                for w in reps:
                    if ((mv | M[w]) & U) != U:
                        continue
                    feas += 1
                    cols = list(base)
                    cols[j] = v; cols[k] = w
                    key, piv = L.rref_key_from_cols(cols)
                    if key is None or key in seen_keys:
                        continue
                    seen_keys.add(key)
                    # evaluate directly from key: D from RREF + trie at this order
                    D, wt = L.D_from_rref(key)
                    r = L.trie_stats(D, wt)
                    r["key"] = key
                    r["cols"] = cols
                    r["R_phi"] = r["R_phi"]
                    recs.append(r)
                    newk += 1
                    unique_eval += 1
            raw_feas += feas
            per_pair[f"{j},{k}"] = {
                "raw_feasible_pairs": feas, "new_unique_states": newk,
                "seconds": round(time.time() - t1, 2)}
    recs.sort(key=lambda r: r["R_phi"])
    under = [r for r in recs if r["R_phi"] < Rb - 1e-12]
    ties = [r for r in recs if abs(r["R_phi"] - Rb) <= 1e-12]
    out = {
        "baseline": {"R_phi_float": Rb, "D": rb["D_size"],
                     "key": [list(x) for x in rb["key"]],
                     "canonical_state": [int(x) for x in base]},
        "sweep": {"pairs": 36, "reps_per_col": len(reps),
                  "raw_feasible_pairs": raw_feas,
                  "unique_new_states": unique_eval,
                  "float_below_baseline_1e-12": len(under),
                  "exact_ties_within_1e-12": len(ties),
                  "best_R_phi": float(recs[0]["R_phi"]) if recs else None,
                  "best_D": int(recs[0]["D_size"]) if recs else None,
                  "per_pair": per_pair},
        "top_30": [{"R_phi": r["R_phi"], "D": int(r["D_size"]),
                    "R2": r["R2"], "R_J": r["R_J"], "R_full": r["R_full"],
                    "key": [list(row) for row in r["key"]],
                    "cols": [int(c) for c in r["cols"]]} for r in recs[:30]],
        "seconds": round(time.time() - t0, 2),
        "new_best_found": bool(under),
    }
    if under:
        # exact Decimal validation of any float-lower candidate
        from decimal import Decimal
        Db, wtb = L.D_from_rref(rb["key"])
        db = L.trie_decimal(Db, wtb, prec=100)
        cand = under[0]
        Dn, wtn = L.D_from_rref(cand["key"])
        dn = L.trie_decimal(Dn, wtn, prec=100)
        out["candidate_decimal"] = {
            "R_phi": L.dec_str(dn["R_phi"], 100),
            "delta_vs_baseline": str(dn["R_phi"] - db["R_phi"]),
            "strictly_below_baseline": bool(dn["R_phi"] < db["R_phi"]),
            "key": [list(row) for row in cand["key"]],
            "D": int(cand["D_size"])}
    (OUT / "02b_pairrepl_sweep.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({"sweep": {k: v for k, v in out["sweep"].items() if k != "per_pair"},
                      "top": out["top_30"][:5],
                      "candidate_decimal": out.get("candidate_decimal"),
                      "seconds": out["seconds"]}, indent=1))


if __name__ == "__main__":
    main()
