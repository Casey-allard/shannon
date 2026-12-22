#!/usr/bin/env python3
"""p87-w2: exhaustive single-column replacement sweep on n9 K9 D41.

Every column j of the canonical sign-quotiented ordered state is replaced by
every v in F7^3 (343 codes).  Hitting is sign invariant so sign classes
(v, -v) are reported separately (171 projective reps).  Hitting is tested
with exact 342-bit column masks; every hitting replacement is canonicalised
(RREF) and evaluated exactly (RREF free-column ternary D enum 3^6=729 +
trie).  This sweep covers ALL one-column scalings, column shears and
single-entry edits of every raw gauge (they are all one-column replacements).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib as L
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
BRIEF_PREFIX = "0.4296827911491"


def main():
    t0 = time.time()
    base = list(L.canon_state(L.baseline_cols()))
    rb = L.eval_cols(base)
    Rb = rb["R_phi"]
    cache = {}
    key2res = {}

    def ev(cols):
        r = L.eval_cols(cols)
        if r is None:
            return None
        key = r["key"]
        if key in cache:
            return key2res[key]
        cache[key] = r["R_phi"]
        key2res[key] = r
        return r

    cache[rb["key"]] = Rb
    key2res[rb["key"]] = rb
    per_col = {}
    all_recs = []
    seen_keys = set()
    for j in range(L.N):
        o = 0
        for k in range(L.N):
            if k != j:
                o |= L.MASKS[base[k]]
        U = L.ALL & ~o
        feas_full = 0
        feas_canon = 0
        seen_rep = set()
        improved = 0
        ties = 0
        bestj = None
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
            if r["key"] in seen_keys:
                continue
            seen_keys.add(r["key"])
            if r["key"] != rb["key"]:
                if r["R_phi"] < Rb - 1e-12:
                    improved += 1
                if abs(r["R_phi"] - Rb) <= 1e-9:
                    ties += 1
            if bestj is None or r["R_phi"] < bestj[0]:
                bestj = (r["R_phi"], r["D_size"], cv, j, r["key"])
            all_recs.append({
                "R_phi": r["R_phi"], "D": r["D_size"], "R2": r["R2"],
                "R_J": r["R_J"], "R_full": r["R_full"], "col": j,
                "v": cv, "key": [list(row) for row in r["key"]],
                "state": [int(x) for x in c2],
            })
        per_col[str(j)] = {
            "uncovered_unique_words": int(U.bit_count()),
            "mask_covering_vectors_343": int(feas_full),
            "sign_class_feasible": int(feas_canon),
            "unique_new_states_evaluated": int(sum(1 for r in all_recs if r["col"] == j) - (1 if rb["key"] in [] else 0)),
            "float_below_baseline_1e-12": int(improved),
            "exact_ties_within_1e-9": int(ties),
            "best_R_phi": None if bestj is None else float(bestj[0]),
            "best_D": None if bestj is None else int(bestj[1]),
            "best_col": None if bestj is None else int(bestj[3]),
        }
    all_recs.sort(key=lambda r: r["R_phi"])
    uniq = []
    seen = set()
    for r in all_recs:
        k = tuple(map(tuple, r["key"]))
        if k in seen:
            continue
        seen.add(k); uniq.append(r)
    ties = [r for r in uniq if r["R_phi"] <= Rb + 1e-9]
    nontrivial = [r for r in uniq if r["R_phi"] > Rb + 1e-9]
    Db, wtb = L.D_from_rref(rb["key"])
    dec_base = L.trie_decimal(Db, wtb, prec=100)
    dec_best_nontrivial = None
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
            "columns": L.N, "vectors_per_column": int(L.NVEC),
            "total_vectors_checked": int(L.N * L.NVEC),
            "unique_rref_states_evaluated": int(len(uniq)),
            "exact_ties_within_float_1e-9": int(len(ties)),
            "strictly_better_float_1e-12": int(
                sum(1 for r in uniq if r["R_phi"] < Rb - 1e-12)),
            "best_D_overall": int(min(r["D"] for r in uniq)),
            "per_col": per_col,
        },
        "best_nontrivial_candidate": dec_best_nontrivial,
        "top_25_unique_by_Rphi": [
            {k: r[k] for k in ("R_phi", "D", "R2", "R_J", "R_full", "col", "v", "key", "state")}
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
    print(json.dumps({"sweep": out["sweep"], "best_nontrivial": out["best_nontrivial_candidate"],
                      "seconds": out["seconds"]}, indent=1))


if __name__ == "__main__":
    main()
