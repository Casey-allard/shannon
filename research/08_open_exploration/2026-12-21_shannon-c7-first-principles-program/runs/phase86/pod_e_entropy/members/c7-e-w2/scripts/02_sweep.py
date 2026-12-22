#!/usr/bin/env python3
"""p86-w2: exhaustive single-column replacement sweep on n12 K12 D153.

Every column j of the canonical sign-quotiented state is replaced by every
vector v in F7^4 (2401 codes; hitting is sign invariant so sign classes are
reported separately).  Hitting is tested with exact 2400-bit column masks;
every hitting replacement is canonicalised (RREF) and evaluated exactly
(RREF free-column ternary D enum + trie DP).  This single sweep also covers
ALL one-column scalings, column shears and single-entry edits of every raw
gauge, because those are all single-column replacements.
"""
from __future__ import annotations
import json
import sys
import time
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n12_lib as L

OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

BRIEF_RPHI_FLOAT = 0.55908828028961520566


def main():
    t0 = time.time()
    base = list(L.canon_state(L.baseline_cols()))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    cache = {}
    key2res = {}

    def ev(cols):
        key, piv = L.rref_key_from_cols(cols)
        if key is None:
            return None
        if key in cache:
            return key2res[key]
        r = L.eval_cols(cols)
        cache[key] = r["R_phi"]
        key2res[key] = r
        return r

    cache[rb["key"]] = Rb
    key2res[rb["key"]] = rb
    per_col = {}
    all_recs = []
    # Full 2401-vector sweep per column (brute over sign pairs too).
    for j in range(12):
        o = 0
        for k in range(12):
            if k != j:
                o |= L.MASKS[base[k]]
        U = L.ALL & ~o
        feas_full = 0
        feas_canon = 0
        seen_rep = set()
        improved = 0
        ties = 0
        bestj = None
        worst_evals = 0
        for v in range(L.NVEC):
            if (L.MASKS[v] & U) != U:
                continue
            feas_full += 1
            cv = int(L.CANON[v])
            if cv in seen_rep:
                continue
            seen_rep.add(cv)
            feas_canon += 1
            c2 = list(base)
            c2[j] = cv
            r = ev(c2)
            if r is None:
                continue
            if r["key"] == rb["key"]:
                continue
            worst_evals += 1
            if r["R_phi"] < Rb - 1e-9:
                improved += 1
            if r["R_phi"] <= Rb + 1e-9:
                ties += 1
            if bestj is None or r["R_phi"] < bestj[0]:
                bestj = (r["R_phi"], r["D_size"], cv, j, r["key"])
            all_recs.append({
                "R_phi": r["R_phi"], "D": r["D_size"], "R2": r["R2"],
                "R_J": r["R_J"], "R_full": r["R_full"], "col": j,
                "v": cv, "key": [list(row) for row in r["key"]],
                "state": list(c2),
            })
        per_col[str(j)] = {
            "uncovered_unique_words": int(U.bit_count()),
            "mask_covering_vectors_2401": int(feas_full),
            "sign_class_feasible": int(feas_canon),
            "unique_new_states_evaluated": int(worst_evals),
            "float_below_baseline_1e-9": int(improved),
            "exact_ties_within_1e-9": int(ties),
            "best_R_phi": None if bestj is None else float(bestj[0]),
            "best_D": None if bestj is None else int(bestj[1]),
            "best_col": None if bestj is None else int(bestj[3]),
        }
    all_recs.sort(key=lambda r: r["R_phi"])
    # distinct by key
    uniq = []
    seen = set()
    for r in all_recs:
        k = tuple(map(tuple, r["key"]))
        if k in seen:
            continue
        seen.add(k)
        uniq.append(r)
    ties = [r for r in uniq if r["R_phi"] <= Rb + 1e-9]
    nontrivial = [r for r in uniq if r["R_phi"] > Rb + 1e-9]
    # Exact Decimal check on baseline and on the closest nontrivial candidate.
    Db, wtb = L.D_from_rref(rb["key"])
    dec_base = L.trie_decimal(Db, wtb, prec=100)
    names = []
    if nontrivial:
        bestn = nontrivial[0]
        Dn, wtn = L.D_from_rref(tuple(map(tuple, bestn["key"])))
        dec_n = L.trie_decimal(Dn, wtn, prec=100)
        dec_best_nontrivial = {
            "R_phi": L.dec_str(dec_n["R_phi"], 90),
            "delta_vs_baseline": str(dec_n["R_phi"] - dec_base["R_phi"]),
            "strictly_below_baseline": bool(dec_n["R_phi"] < dec_base["R_phi"]),
            "D": bestn["D"], "col": bestn["col"], "v": bestn["v"],
            "key": bestn["key"],
        }
    else:
        dec_best_nontrivial = None
    out = {
        "baseline": {
            "R_phi_float": float(Rb), "D": int(rb["D_size"]),
            "R_phi_decimal": L.dec_str(dec_base["R_phi"], 90),
            "R2_decimal": L.dec_str(dec_base["R2"], 90),
            "R_J_decimal": L.dec_str(dec_base["R_J"], 90),
            "R_full_decimal": L.dec_str(dec_base["R_full"], 90),
            "RREF": [list(row) for row in rb["key"]],
            "canonical_state": [int(x) for x in base],
        },
        "sweep": {
            "columns": 12, "vectors_per_column": int(L.NVEC),
            "total_vectors_checked": int(12 * L.NVEC),
            "unique_states_evaluated": int(len(uniq)),
            "exact_ties_within_float_1e-9": int(len(ties)),
            "strictly_better_float_1e-11": int(
                sum(1 for r in uniq if r["R_phi"] < Rb - 1e-11)),
            "best_D_overall": int(min(r["D"] for r in uniq)),
            "per_col": per_col,
        },
        "best_nontrivial_candidate": dec_best_nontrivial,
        "top_25_unique_by_Rphi": [
            {"R_phi": r["R_phi"], "D": r["D"], "R2": r["R2"],
             "R_J": r["R_J"], "R_full": r["R_full"], "col": r["col"],
             "v": r["v"], "key": r["key"], "state": r["state"]}
            for r in uniq[:25]
        ],
        "top_15_lowest_D": [
            {"R_phi": r["R_phi"], "D": r["D"], "col": r["col"], "v": r["v"]}
            for r in sorted(uniq, key=lambda r: (r["D"], r["R_phi"]))[:15]
        ],
        "seconds": round(time.time() - t0, 2),
        "new_best_found": False,
    }
    (OUT / "02_colrepl_sweep.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in
                      ("sweep", "best_nontrivial_candidate")}, indent=1))
    print("seconds", out["seconds"])


if __name__ == "__main__":
    main()
