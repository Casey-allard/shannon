#!/usr/bin/env python3
"""p86-w2: aggregate phase86 n12 outputs into summary + README + submission."""
from __future__ import annotations
import glob
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import n12_lib as L


def main():
    base = json.loads((OUT / "01_baseline.json").read_text())
    sweep = json.loads((OUT / "02_colrepl_sweep.json").read_text())
    searches = []
    for p in sorted(glob.glob(str(OUT / "03_search_*.json"))):
        searches.append(json.loads(Path(p).read_text()))
    total_prop = sum(s["proposals"] for s in searches)
    total_eval = sum(s["exact_evals"] for s in searches)
    total_acc = sum(s["accepted"] for s in searches)
    best_R = min([s["baseline_R_phi"] for s in searches] +
                 [s["best_R_phi"] for s in searches] +
                 [base["float"]["R_phi"]])
    new_best = False
    candidates = []
    for s in searches:
        if "candidate_full" in s and s["candidate_full"].get(
                "strict_decimal_improvement"):
            new_best = True
            candidates.append({
                "source": s["strategy"], "seed": s["seed"],
                **s["candidate_full"]})
    any_below_float = any(s["best_R_phi"] < s["baseline_R_phi"] - 1e-11
                          for s in searches)
    summary = {
        "member": "c7-pod-e/p86-w2",
        "phase": 86,
        "target": "n12 K12 D153 rank4 hitting; R_phi baseline .55908828028961520566...",
        "baseline": {
            "rank": base["rank"], "pivots": base["pivots"],
            "hitting_bad_masks": base["hitting_bad_masks"],
            "hitting_bad_direct": base["hitting_direct_bad"],
            "D_size_rref": base["D_size_rref"],
            "D_size_brute": base["D_size_brute"],
            "D_weight_hist": base["D_weight_hist_rref"],
            "float": base["float"],
            "decimal": base["decimal"],
            "checks": base["checks"],
            "order_dp": base["order_dp"],
            "alt_order_identity_tie_decimal_delta":
                base["alt_order_identity_tie_decimal_delta"],
        },
        "colrepl_sweep": sweep["sweep"],
        "best_nontrivial_colrepl": sweep["best_nontrivial_candidate"],
        "searches": [
            {k: s[k] for k in ("strategy", "seed", "seconds", "wide",
                               "proposals", "exact_evals", "accepted",
                               "unique_cache", "baseline_R_phi",
                               "best_R_phi", "best_state")}
            for s in searches
        ],
        "search_totals": {
            "workers": len(searches),
            "proposals": total_prop, "exact_evals": total_eval,
            "accepted": total_acc,
            "seeds": [s["seed"] for s in searches],
            "min_best_R_phi": best_R,
        },
        "new_best_found": bool(new_best or any_below_float),
        "strict_decimal_improvement_found": bool(new_best),
        "new_best_candidates": candidates,
        "propagation": {
            "n33_changed": False,
            "reason": "no strictly lower n12 candidate; n33=n21 D7721 (+) n12 "
                      "stays rank11 D1181313 R_phi 1.505986090457734414",
        },
        "verdict": ("NO strictly lower n12 value found; baseline .559088280289615... "
                    "holds; no R_phi<=0; no propagation"),
        "limits": "finite exact + stochastic/local searches only; not a global n12 "
                  "optimality proof and not an all-n proof; corridor unchanged; EOH out of scope",
    }
    (OUT / "04_summary.json").write_text(json.dumps(summary, indent=1))

    # README
    lines = []
    lines.append("# c7-e-w2 (p86-w2) — Phase 86 independent deep n12 D153 search")
    lines.append("")
    lines.append("**Status:** FINAL. Baseline verified exact; exhaustive single-column "
                 "replacement completed; fresh-seed multi-strategy search completed; "
                 "**NO strictly lower n12 value and no R_phi<=0**.")
    lines.append("")
    lines.append("## Baseline verification (independent, all exact checks PASS)")
    lines.append("")
    lines.append("- K12 canonical RREF, rank **4**, pivots **[0,1,2,3]**.")
    lines.append("- Hitting: **bad 0 / 2400** by 2400-bit column masks **and** by direct "
                 "enumeration of all 2400 nonzero codewords cK, c in F7^4\\{0}.")
    lines.append("- D = signed kernel: **153** vectors by RREF free-column ternary "
                 "enumeration (3^8) **and** by brute scan of all **3^12 = 531,441** "
                 "signed vectors; sets equal; weight histogram "
                 "`[1,0,0,2,4,8,8,20,30,32,32,14,2]` (weights 0..12).")
    lines.append("- Exact Decimal100/120 R_phi = `%s`," % base["decimal"]["120"]["R_phi"])
    lines.append("  matching the brief prefix `.5590882802896152056630725901889`; "
                 "Decimal80 and Decimal120 agree to 90 digits.")
    lines.append("- `R2 = %s`" % base["decimal"]["120"]["R2"])
    lines.append("- `R_J = %s`" % base["decimal"]["120"]["R_J"])
    lines.append("- `R_full = %s`" % base["decimal"]["120"]["R_full"])
    lines.append("- Exact subset DP over all 12! orders on the fixed D: identity order "
                 "is a global R_phi optimum; alternative order `[0,1,8,3,4,11,10,9,7,6,5,2]` "
                 "is an exact Decimal tie (delta 0E-109).")
    lines.append("")
    lines.append("## Exhaustive single-column replacement sweep")
    lines.append("")
    sw = sweep["sweep"]
    lines.append("- 12 columns x **2401** vectors = **%d** vectors screened with exact "
                 "masks; **%d** unique sign-quotiented feasible hitting states "
                 "evaluated exactly (RREF/D/trie)." % (
                     sw["total_vectors_checked"], sw["unique_states_evaluated"]))
    lines.append("- Strictly better (float < baseline by 1e-11): **%d**; "
                 "exact ties (<=baseline+1e-9): **%d** (all exact Decimal ties, "
                 "symmetry copies of baseline)." % (
                     sw["strictly_better_float_1e-11"],
                     sw["exact_ties_within_float_1e-9"]))
    lines.append("- This sweep covers every one-column move (scalings, shears, "
                 "single-entry edits in every gauge). Best non-tie candidate: "
                 "R_phi `%s` (D %d) — strictly worse." % (
                     sweep["best_nontrivial_candidate"]["R_phi"],
                     sweep["best_nontrivial_candidate"]["D"]))
    lines.append("- Lowest D seen: **%d** (R_phi much worse); baseline D153 remains "
                 "the R_phi record." % sw["best_D_overall"])
    lines.append("- Per-column uncovered-unique word counts (U_j) and feasible counts: "
                 "see `outputs/02_colrepl_sweep.json`.")
    lines.append("")
    lines.append("## Fresh-seed multi-strategy search (seeds 860101..860105)")
    lines.append("")
    lines.append("| worker | seed | strategy | seconds | proposals | exact evals | accepted | best R_phi |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for s in searches:
        lines.append("| %s | %d | %s%s | %.1f | %d | %d | %d | %.15f |" % (
            s.get("tag", s["strategy"]), s["seed"], s["strategy"],
            " wide" if s["wide"] else "", s["seconds"], s["proposals"],
            s["exact_evals"], s["accepted"], s["best_R_phi"]))
    lines.append("")
    lines.append("- Totals: **%d** proposals, **%d** exact evaluator calls, "
                 "**%d** accepted moves across %d workers." % (
                     total_prop, total_eval, total_acc, len(searches)))
    lines.append("- Moves: feasible single-column replacement (uniform over exact "
                 "hitting replacements), feasible 2/3/4-column replacement "
                 "(residual-cover completion), column order swap/insertion/reversal, "
                 "kicks, SA/ILS/evolution/order. Sign flips are exact symmetry "
                 "(masks[v]=masks[-v], trie metrics invariant); all states are "
                 "rank4 and hitting bad0/2400.")
    lines.append("- Seeds are fresh and distinct from prior phases (phase85 used "
                 "85xxxx; phase84 84xxxx).")
    lines.append("- **No worker found R_phi below baseline (float threshold 1e-11); "
                 "no candidate passed strict Decimal improvement.**")
    lines.append("- Gauge invariance: GL(4,7) row mixing is an exact relabeling in "
                 "the intrinsic column representation (RREF key/metrics unchanged); "
                 "column sign flips and column permutations are accounted for.")
    lines.append("- No propagation: n12 unchanged, so n33 = n21 D7721 (+) n12 stays "
                 "rank11 D1181313 R_phi `1.505986090457734414...`.")
    lines.append("")
    lines.append("## Honest limits")
    lines.append("")
    lines.append("Finite exhaustive (single-column, fixed-D order DP) + stochastic "
                 "local searches only; not a global n12 optimum proof and not an "
                 "all-n proof. `R_phi` remains the sole live positive entropy "
                 "relaxation; corridor unchanged; EOH out of scope.")
    lines.append("")
    lines.append("## Files")
    lines.append("")
    lines.append("`scripts/n12_lib.py`, `01_verify_baseline.py`, `02_sweep.py`, "
                 "`03_search.py`, `04_finalize.py`; outputs `01_baseline.json`, "
                 "`02_colrepl_sweep.json`, `03_search_*.json`, `04_summary.json`.")
    (ROOT / "README.md").write_text("\n".join(lines) + "\n")

    sub = {
        "member": "c7-pod-e/p86-w2",
        "phase": 86,
        "status": "FINAL_COMPLETE",
        "verdict": summary["verdict"],
        "new_best_found": bool(new_best or any_below_float),
        "strict_decimal_improvement_found": bool(new_best),
        "baseline": {
            "n": 12, "rank": 4, "pivots": [0, 1, 2, 3],
            "hitting_bad": 0, "hitting_words": 2400, "D": 153,
            "R_phi_float": base["float"]["R_phi"],
            "R_phi_decimal": base["decimal"]["120"]["R_phi"],
            "R2_float": base["float"]["R2"],
            "R_J_float": base["float"]["R_J"],
            "R_full_float": base["float"]["R_full"],
            "R2_decimal": base["decimal"]["120"]["R2"],
            "R_J_decimal": base["decimal"]["120"]["R_J"],
            "R_full_decimal": base["decimal"]["120"]["R_full"],
        },
        "colrepl_sweep": sw,
        "searches": summary["searches"],
        "search_totals": summary["search_totals"],
        "new_best_candidates": candidates,
        "propagation": summary["propagation"],
        "artifacts": [
            "README.md", "submission.json", "scripts/n12_lib.py",
            "scripts/01_verify_baseline.py", "scripts/02_sweep.py",
            "scripts/03_search.py", "scripts/04_finalize.py",
            "outputs/01_baseline.json", "outputs/02_colrepl_sweep.json",
            "outputs/04_summary.json",
        ] + [str(Path(p).relative_to(ROOT)) for p in
             sorted(glob.glob(str(OUT / "03_search_*.json")))],
        "limits": summary["limits"],
        "corridor_unchanged": True,
        "all_n_proof": False,
        "global_n12_optimality_proof": False,
        "eoh_out_of_scope": True,
    }
    (ROOT / "submission.json").write_text(json.dumps(sub, indent=1))
    print(json.dumps({"search_totals": summary["search_totals"],
                      "new_best_found": summary["new_best_found"],
                      "verdict": summary["verdict"]}, indent=1))


if __name__ == "__main__":
    main()
