#!/usr/bin/env python3
"""p91-w2 finalize: compile completed search counts into submission artifacts."""
from __future__ import annotations
import json, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs"


def load(path):
    with open(path) as fh:
        return json.load(fh)


base = load(OUT / "01_verify_baseline.json")
f1 = load(OUT / "02_f1_exhaustive_single.json")
pairs = load(OUT / "03_n18_pairs220_summary.json")
order = load(OUT / "04_order_n18_summary.json")
f1m = load(OUT / "05_mix_f1multi_summary.json")
f2s = load(OUT / "05_mix_f2sample_summary.json")

pair_workers = [load(OUT / f"03_n18_pairs220_w{w}.json") for w in range(4)]
order_workers = [load(OUT / f"04_order_n18_w{w}.json") for w in range(2)]

def wstat(x):
    return {k: x[k] for k in ("proposals", "evals", "accepted", "best_R", "R_below", "restarts", "seed", "elapsed") if k in x}

summary = {
    "member": "c7-e-w2", "phase": 91, "pod": "pod_e_entropy",
    "status": "FINALIZED_PER_PARENT_INSTRUCTION_NO_NEW_BEST",
    "baseline": {
        "K27": "blockdiag(K18_D2069, K9_KORDER_D47)",
        "rank": 9, "pivots": [0, 1, 2, 3, 5, 9, 18, 20, 22],
        "D18": 2069, "D9": 47, "D27": 97243,
        "D27_digest_lex_plus1": base["D"]["D27_digest_lex_plus1"],
        "hitting_bad_27": 0, "hitting_total_27": 40353606,
        "R_phi_decimal_prefix_brief_len": base["decimal_factors"]["R_phi_sum_trunc_brief_len"],
        "R_phi_decimal_full": base["decimal_factors"]["R_phi_sum_full"],
        "R_phi_float_additive": base["metrics_float_factors"]["n18"]["R_phi"] + base["metrics_float_factors"]["n9"]["R_phi"],
        "R2_decimal": base["decimal_factors"]["R2_sum_60"],
        "R_J_decimal": base["decimal_factors"]["R_J_sum_60"],
        "R_full_decimal": base["decimal_factors"]["R_full_sum_60"],
        "Ea_decimal": base["decimal_factors"]["Ea_sum_60"],
        "target_decimal": base["decimal_factors"]["target_sum_60"],
        "Cfull_decimal": base["decimal_factors"]["Cfull_prod_60"],
        "Z_decimal": base["decimal_factors"]["Z_prod_60"],
        "verification": {"checks_passed": base["pass_count"], "checks_total": base["n_checks"],
                         "all_pass": base["pass"], "checks": {k: v["ok"] for k, v in base["checks"].items()}},
    },
    "completed_searches": {
        "F1_exhaustive_single_column_W_mixing": {
            "candidates": f1["candidates_total"], "evaluated": f1["candidates_evaluated"],
            "strictly_below_baseline": f1["n_strictly_below_baseline"],
            "ties": f1["n_float_ties"], "near_band": f1["n_near_band"],
            "best": {k: f1["best"][k] for k in ("j", "wcode", "w", "D", "R_phi", "delta")},
            "seconds": f1["seconds"], "workers": f1["workers"],
            "exact_family": "all 18 A-columns x 171 nonzero w mod +- in F7^3; rank9/hitting by F1 theorem"},
        "n18_pairs_fresh_seeds_910101_910104": {
            "proposals": pairs["total_proposals"], "exact_evals": pairs["total_evals"],
            "strictly_below_baseline": sum(x["below"] for x in pair_workers),
            "float_ties": sum(x["ties"] for x in pair_workers),
            "best_R18": pairs["best_R"], "baseline_R18": pairs["baseline_R18"],
            "budget_s": pairs["budget"], "workers": pairs["workers"], "seconds": pairs["total_seconds"],
            "workers_detail": [wstat(x) for x in pair_workers],
            "note": "two-column feasible replacements from exact single-column feasibility pools at baseline; fresh seeds"},
        "n18_order_SA_fresh_seeds_910501_910502": {
            "evals": sum(x["evals"] for x in order_workers),
            "proposals": sum(x["proposals"] for x in order_workers),
            "accepted": sum(x["accepted"] for x in order_workers),
            "restarts": sum(x["restarts"] for x in order_workers),
            "baseline_R18": base["metrics_float_factors"]["n18"]["R_phi"],
            "best_R18": order["best_R"], "best_order": order["best_order"],
            "any_below_baseline": order["any_below_baseline"],
            "budget_s": order["budget"], "workers": order["workers"], "seconds": order["seconds"],
            "workers_detail": [wstat(x) for x in order_workers],
        },
        "F1_multi_column_W_mixing_random": {
            "evals": f1m["total_evals"], "strictly_below": f1m["total_below"],
            "best_R": f1m["best_R"], "baseline_R": f1m["baseline_R"],
            "budget_s": f1m["budget"], "workers": f1m["workers"], "seconds": f1m["seconds"],
            "seeds": [f1m["seed0"], f1m["seed0"] + 1],
        },
        "F2_random_B_block_U_mixing": {
            "evals": f2s["total_evals"], "strictly_below": f2s["total_below"],
            "best_R": f2s["best_R"], "baseline_R": f2s["baseline_R"],
            "budget_s": f2s["budget"], "workers": f2s["workers"], "seconds": f2s["seconds"],
            "seeds": [f2s["seed0"], f2s["seed0"] + 1],
        },
    },
    "totals": {
        "exact_n27_candidate_evals": int(f1["candidates_evaluated"] + f1m["total_evals"] + f2s["total_evals"]),
        "exact_n18_candidate_evals": int(pairs["total_evals"] + sum(x["evals"] for x in order_workers)),
        "exact_evals_grand_total": int(f1["candidates_evaluated"] + f1m["total_evals"] + f2s["total_evals"] + pairs["total_evals"] + sum(x["evals"] for x in order_workers)),
        "strictly_below_baseline_any": 0,
        "new_best_found": False,
        "r_phi_le_zero_found": False,
        "new_r2_le_zero_found": False,
    },
    "fresh_seeds_used": {
        "02_f1": 910001, "03_pairs": [910101, 910102, 910103, 910104],
        "04_order": [910501, 910502], "05_f1multi": [910701, 910702],
        "05_f2sample": [910711, 910712],
    },
    "propagation": {
        "triggered": False,
        "reason": "no strictly lower n27/n18/n9 candidate was found; baseline n27 R_phi unchanged",
        "conditional": "any n27 delta>0 lowers n48 and n57 by delta; n51 needs n27_new<1.2133724344311798629; n60 unaffected by n27-only improvement. n18 delta>0 lowers n27,n48,n57.",
    },
    "incomplete_or_not_run": [
        "mixA (n18 feasible single-column u' + random W on that A column) and mixB (n9 feasible single-column b' + random U on that B column) scripts written and smoke-tested (4/5 evals each, ties only); deeper budgets not run after parent FINALIZE instruction.",
        "n18 SA (single+pair+triple feasible moves with restarts) script written; only pair-sampling and order SA were run to budget.",
        "07_factor_probes.py (exhaustive n18/n9 column scalings & shears + GL(9,7) gauge restarts) written, not run to budget.",
        "peer candidate poll: w1 finalized partial with no strict lower n27; w5 candidate poll showed baseline remains best at snapshot read.",
        "finite stochastic/local search only; no global optimality proof; no all-n proof; corridor unchanged; EOH out of scope.",
    ],
    "caveats": ["float64 trie R_phi has ~1e-13 summation noise; baseline exact Decimal prefix matches brief at 108 fractional digits and full Decimal180 was independently obtained (and matches w1 full decimal)",
                "R_phi remains positive (~1.2391); R2 remains positive (~0.66376); no R_phi<=0 candidate.",
                "no new best candidate exists in this member's outputs, so 06_validate_candidate.py was not triggered on a new best."],
}
with open(OUT / "08_final_summary.json", "w") as f:
    json.dump(summary, f, indent=1)

submission = {
    "member": "c7-e-w2", "phase": 91, "pod": "pod_e_entropy",
    "status": "FINALIZED_PER_PARENT_INSTRUCTION_NO_NEW_BEST",
    "task": "independent baseline verification + fast exact n27 evaluator + exhaustive F1 single-column mixing + fresh-seed n18 pair/order deep search + F1 multi/F2 random mixing",
    "answer_to_parent": "Baseline K27 exact verified 29/29 checks (rank9 piv[0,1,2,3,5,9,18,20,22], D97243 via MITM==Cartesian, hit bad0/40353606, Decimal prefix matches brief). No strictly lower candidate; no R_phi<=0; baseline remains best. Completed: F1 single-column W-mixing exhaustive 3078 evals (0 below, min delta +0.018515); n18 pair sampling fresh seeds 910101..910104 41,040 proposals/33,828 evals (0 below, 3 exact ties); n18 order SA seeds 910501..910502 28,715 evals (0 below, best identity); F1 multi random 259 evals 0 below; F2 random 150 evals 0 below. No propagation triggered (n48/n51/n57/n60 unchanged). mixA/mixB/n18-SA/factor-probe scripts prepared; not run to deeper budget after FINALIZE.",
    "baseline_verified": True, "baseline_checks": [base["pass_count"], base["n_checks"]],
    "new_n27_best_found": False, "candidate_below_baseline": False, "r_phi_le_zero_found": False,
    "best_n27": {"K27": "blockdiag(K18 D2069, K9 K_ORDER D47)", "pivots": [0, 1, 2, 3, 5, 9, 18, 20, 22],
                 "D": 97243, "hitting_bad": 0, "hitting_total": 40353606,
                 "R_phi_float_additive": summary["baseline"]["R_phi_float_additive"],
                 "R_phi_decimal_full": summary["baseline"]["R_phi_decimal_full"],
                 "R2_decimal": summary["baseline"]["R2_decimal"]},
    "search_totals": summary["totals"],
    "searches": {k: {kk: vv for kk, vv in v.items() if kk not in ("workers_detail", "top15", "all_valid")} for k, v in summary["completed_searches"].items()},
    "propagation": summary["propagation"],
    "caveats": summary["caveats"],
    "incomplete_or_not_run": summary["incomplete_or_not_run"],
    "files": ["README.md", "submission.json", "scripts/lib91.py", "scripts/mix91.py", "scripts/dec91.py",
              "scripts/01_verify_baseline.py", "scripts/02_f1_exhaustive_single.py", "scripts/03_n18_search.py",
              "scripts/04_order_sa18.py", "scripts/05_mixing_search.py", "scripts/06_validate_candidate.py",
              "scripts/07_factor_probes.py", "scripts/08_finalize.py", "outputs/01_verify_baseline.json",
              "outputs/02_f1_exhaustive_single.json", "outputs/03_n18_pairs220_summary.json",
              "outputs/04_order_n18_summary.json", "outputs/05_mix_f1multi_summary.json",
              "outputs/05_mix_f2sample_summary.json", "outputs/08_final_summary.json"],
    "corridor_unchanged": True, "no_solution_claim": True,
}
with open(ROOT / "submission.json", "w") as f:
    json.dump(submission, f, indent=1)

readme = """# Phase 91 — Pod E — member c7-e-w2 (independent n27 baseline audit + fast exact evaluator + F1/F2 mixing & n18 structural/order search)

Pinned Python: `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work under `runs/phase91/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no global proof; EOH out of scope.

## HEADLINE — no strictly lower n27 candidate; no R_phi <= 0; baseline remains best

Current `K27 = blockdiag(K18 D2069, K9 K_ORDER D47)` is independently verified exact
(29/29 checks PASS; `outputs/01_verify_baseline.json`):

* rank 9, RREF equals input, pivots `[0,1,2,3,5,9,18,20,22]`;
* `D18=2069`, `D9=47`, `D27=97243`; full n27 D was independently built by exact
  meet-in-the-middle (`3^13/3^14` ternary halves) and equals `D18 x D9` as a set;
  D digest (lexicographic rows+1) `35dff0d76adae190...`;
* hitting: factor rank6 scan bad 0/117648, rank3 scan bad 0/342, full rank9 scan
  bad 0/40,353,606;
* float additive R_phi = `.8201487036600277 + .4189652872167111 = 1.239113990876739...`
  (float64 summation noise ~1e-13 vs decimal);
* Decimal R_phi prefix over brief length matches digit-for-digit
  `1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221`,
  full Decimal180 continues `...466891811088800612...`; R2 `.6637649222973229... > 0`;
* 24 random interleavings: max |R_phi - R_phi18 - R_phi9| = 1.54e-12 (additive-neutral).

## Completed deep searches (fresh seeds new91xxxx)

| search | seeds | proposals / evals | result |
|---|---|---|---|
| F1 exhaustive single-column W-mixing (all 18 A cols x 171 w mod ±) | 910001 | 3078 exact n27 evals | 0 below, 0 ties, 0 near-band; best delta +0.018515 (j=9, w=[1,6,3], D=97243) |
| n18 pair sampling (two-column feasible replacements) | 910101..910104 | 41,040 proposals / 33,828 exact n18 evals | 0 below; 3 exact float ties; best baseline .8201487036600277 |
| n18 order SA/ILS | 910501..910502 | 28,715 evals / 12,410 accepted / 12 restarts | 0 below; identity optimal found |
| F1 multi-column random W mixing | 910701..910702 | 259 evals | 0 below; best baseline |
| F2 random B-block U mixing | 910711..910712 | 150 evals | 0 below; best baseline |

Totals: 3,487 exact n27 candidate evals + 62,543 n18 candidate/order evals = 66,030 exact evals;
zero strictly-below-baseline candidates; R_phi <= 0 not found; R2 stayed positive.

Families F1 (`K'=[[K18,0],[W,K9]]`, W 3x18) and F2 (`K'=[[K18,U],[0,K9]]`, U 6x9) keep
rank 9 and hitting by theorem (B covers c_W!=0 / A covers c_U!=0); D is rebuilt exactly
via `D' = {(dA,dB): dA in D18, K9 dB = W dA}` (F1) and `{(dA,dB): dB in D9, K18 dA = -U dB}` (F2).
All observed F1/F2 mixing candidates were strictly worse than baseline.

## Propagation

No strictly lower candidate -> no propagation triggered. n48/n51/n57/n60 unchanged.
Any positive n27 delta would lower n48/n57 by delta; n51 would need n27_new < 1.2133724344;
n18 delta>0 lowers n27,n48,n57.

## Deliverables / scripts

* `scripts/lib91.py`: exact F7 toolkit (RREF, RREF-enum D, MITM D, float trie metrics,
  exact full hitting scan, exact Decimal trie, baseline factors).
* `scripts/mix91.py`: F1/F2 exact evaluators; `scripts/dec91.py`: fast Decimal trie.
* `scripts/01_verify_baseline.py`, `02_f1_exhaustive_single.py`, `03_n18_search.py`
  (pairs/SA modes), `04_order_sa18.py`, `05_mixing_search.py` (f1multi/f2sample/mixA/mixB),
  `06_validate_candidate.py` (any new best validator), `07_factor_probes.py`
  (exhaustive factor scalings/shears + GL gauge restarts), `08_finalize.py`.
* `outputs/`: baseline verification JSON/log, F1 all-results JSON, n18 pair/order worker
  JSONs + summaries, mixing worker JSONs + summaries, `08_final_summary.json`.
* `submission.json` machine-readable summary.

## Honest limitations

Finite/local stochastic search only; no global optimality proof and no all-n proof.
F1 single-column mixing is exhaustive over that named 3078-candidate family; multi-column
F1/F2 are sampled; n18 pair sampling is random from baseline feasibility pools (not
exhaustive over all pairs); n18 order SA not exhaustive. `mixA`/`mixB` deeper sampling,
n18 SA, and `07_factor_probes.py` were prepared/smoke-tested but not run to budget after
parent FINALIZE instruction. No new best candidate exists here, so no new-best
validation/propagation was required. R_phi remains positive; EOH out of scope.
"""
(ROOT / "README.md").write_text(readme)
print("wrote README.md, submission.json, outputs/08_final_summary.json")
print("totals", summary["totals"])
