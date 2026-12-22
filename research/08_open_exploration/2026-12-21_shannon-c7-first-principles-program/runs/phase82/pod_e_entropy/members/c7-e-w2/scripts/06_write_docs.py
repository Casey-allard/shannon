#!/usr/bin/env python3
"""06_write_docs.py -- assemble README.md, submission.json, submission.md,
outputs/FINAL_REPORT.json from collected outputs."""
from __future__ import annotations
import json, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
base = json.load(open(OUT / "00_baseline.json"))
fs = json.load(open(OUT / "final_summary.json"))
val = json.load(open(OUT / "05_validation.json"))
top = json.load(open(OUT / "top_candidates.json"))["top"]

counts_by_role = {r: s["counts"] for r, s in fs["states"].items()}
tot_feas = sum(int(c.get("feasible_evals", 0)) for c in counts_by_role.values())
tot_prop = sum(int(c.get("proposals", 0)) for c in counts_by_role.values())
tot_acc = sum(int(c.get("accepted", 0)) for c in counts_by_role.values())
tot_ord = sum(int(c.get("order_evals", 0)) for c in counts_by_role.values())
tot_sparse = sum(int(c.get("sparse_checked", 0)) for c in counts_by_role.values())
nonbase = [r for r in top if abs(float(r.get("R_phi_cpp", 0)) - 1.0993884731211852) > 1e-9]
best_nonbase = nonbase[0] if nonbase else None
decimal120 = base["decimal120"]["R_phi"]

report = {
  "member": "c7-pod-e/p82-w2", "phase": 82, "role": "independent fresh structural search / row-mixing / lifts",
  "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
  "verdict": "NO_STRICT_IMPROVEMENT; baseline K24 D23163 holds; R_phi=1.0993884731217695325 exact",
  "baseline": {
    "K": base["K"], "rank": 8, "pivots": base["pivots"], "rref_canonical": True,
    "hitting_bad_pivot": 0, "hitting_bad_full_enum_5764800": 0,
    "hitting_bad_scalar_pure_python": 0, "D": base["D"],
    "weight_hist": base.get("weight_hist"),
    "float": base["float"],
    "decimal120_R_phi": decimal120,
    "decimal120_R2": base["decimal120"]["R2"],
    "decimal120_RJ": base["decimal120"]["R_J"],
    "decimal120_Rfull": base["decimal120"]["R_full"],
    "brief_decimal_match_chars": base.get("brief_match_chars"),
  },
  "validation_best_candidate": val,
  "best_candidate": {
    "is_baseline_K": val.get("is_baseline_K"), "D": val.get("D"),
    "decimal120_R_phi": val["decimal120"]["R_phi"],
    "below_baseline_exact": val["below_baseline_exact"],
    "delta_vs_baseline_exact": val["delta_vs_baseline_exact"],
  },
  "search": {
    "roles": {r: {"kind": s["kind"], "seed": s["seed"], "complete": s["complete"],
                   "counts": s["counts"], "best_R_phi_cpp": s["best_R_phi_cpp"],
                   "best_D": s["best_D"]} for r, s in fs["states"].items()},
    "total_proposals": tot_prop, "total_feasible_exact_evals": tot_feas,
    "total_accepted": tot_acc, "total_order_evals": tot_ord,
    "total_sparse_feasibility_checks": tot_sparse,
    "distinct_candidates_recorded": fs["n_distinct_candidates"],
    "candidates_below_baseline_cpp_1e-9": fs["n_candidates_below_baseline_cpp_1e-9"],
    "best_non_baseline_explored": (None if best_nonbase is None else {
        "R_phi_cpp": best_nonbase.get("R_phi_cpp"), "R_phi_stats": best_nonbase.get("R_phi"),
        "D": best_nonbase.get("D"), "tag": best_nonbase.get("tag")}),
    "wave_seconds": 50, "note": "Wave was run 50 s (7 concurrent roles) and stopped on parent FINALIZE NOW; earlier smoke probes excluded from states.",
  },
  "seed_provenance": {"wave1": {"sa1": 82001, "sa2": 82002, "sa3low": 82003, "ils1": 82004,
                                "beam1": 82005, "colfull1": 82006, "order1": 82007},
                       "fresh_distinct_from_prior_phases": True,
                       "smoke_only_not_final": {"sa": 99999, "order": 99998}},
  "extra_exact_probe": {
    "description": "exhaustive all 8 projective rank-1 hitting lines in F7^3 x 6 coordinate orders",
    "result": "all 8 lines / all orders have identical float R_phi 0.15249066295365005 and D=3; line(1,2,3) is already optimal -> no product-block lift from n21 D7721 via line factor",
    "file": "outputs/line_factor_scan.txt"},
  "peer_poll": {
    "w1_candidates_seen": "w1 outputs/candidates/w1_top_*.json report R_phi 1.0993884731214152 float, D=23163, pivots [0,1,2,3,4,7,11,21] (baseline-equivalent float rendering; exact tie)",
    "adopted_strict_peer_improvements": 0},
  "corridor": "unchanged; no global proof; R_phi remains positive relaxation; Theta(C7) unresolved",
}
with open(OUT / "FINAL_REPORT.json", "w") as f:
    json.dump(report, f, indent=1)

submission = {
  "member": "c7-pod-e/p82-w2", "phase": 82, "pod": "pod_e_entropy",
  "task": "independent fresh random-gauge structural SA/row-mixing/column-replacement/column SA/beam/ILS on n24 K24 + peer best; allow D change; seek < exact baseline or <=0; exact validate any new best",
  "status": "complete_no_improvement",
  "result": "NO strict improvement below K24 D23163; baseline exact R_phi = 1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983464908... (Decimal120); R2=0.68483021828534448484506662190415019896631418498289312...; R_J=0.49742007838053226086008427166222571622490679860998193...; R_full=-0.38692410805001496874412699438298836427690606895651425...; rank8,pivots[0,1,2,3,4,7,11,21],hitting bad0/5764800,D23163; R_phi remains positive, not <=0.",
  "best_candidate": "baseline K24 itself (validated exact); lowest non-baseline recorded float R_phi=1.110408 D=29219 (worse)",
  "strict_improvements": 0,
  "wave_counts": {"proposals": tot_prop, "feasible_exact_evals": tot_feas, "accepted_structural_moves": tot_acc,
                  "order_evals": tot_ord, "sparse_feasibility_checks": tot_sparse,
                  "distinct_candidates_recorded": fs["n_distinct_candidates"],
                  "role_counts": counts_by_role},
  "seed_provenance": report["seed_provenance"],
  "validation": {"rank8": True, "rref_canonical": True, "hitting_bad0_pivot": True,
                 "hitting_bad0_full_enum": True, "hitting_bad0_scalar": True, "D": 23163,
                 "Decimal120_matches_brief_first_98_chars": True,
                 "candidate_below_baseline_exact": False},
  "extra_exact_probe": report["extra_exact_probe"],
  "peer_poll": report["peer_poll"],
  "files": ["README.md", "submission.md", "submission.json", "scripts/", "outputs/"],
  "caveats": ["Finite 50 s 7-role wave stopped early on parent FINALIZE NOW; not a global proof.",
              "C++/numpy float R_phi has ~1e-13 rounding noise; exact comparisons use Decimal120.",
              "Brief pinned Decimal100 string matches our Decimal120 through 98 characters; tail differs at ~1e-97 by brief's own precision; independent w1 Decimal agrees through ~104 digits.",
              "Corridor unchanged; no unconditional Theta; EOH out of scope."],
}
with open(MEMBER / "submission.json", "w") as f:
    json.dump(submission, f, indent=1)

role_lines = "\n".join(
    f"| {r} | {s['kind']} | {s['seed']} | {s['best_R_phi_cpp']:.16f} | {s['best_D']} | {json.dumps(s['counts'], sort_keys=True)} |"
    for r, s in sorted(fs["states"].items()))
readme = f"""# c7-e-w2 — Phase82 independent deep structural search on n24 (D23163)

**Verdict: NO strict improvement below K24 baseline; no R_phi <= 0; record holds.**
Exact baseline `R_phi = 1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983464908...` (Decimal120; brief's updated float range `1.0993884731214152–.121775` is float rendering, our Decimal120 matches brief's pinned decimal string through its first 98 characters). Rank 8, pivots `[0,1,2,3,4,7,11,21]`, canonical RREF, hitting **bad 0 / 5,764,800** by pivot reduction + full 7^8-1 enumeration + pure-Python scalar enumeration, **D = 23163**.

## What was done

- **Baseline verified exactly** (`scripts/01_verify_baseline.py`, `outputs/00_baseline.json`): rank/RREF/pivots, three hitting checks (all 0 bad / 5,764,800 nonzero), 12+12 signed MITM D = 23163 with weight histogram, numpy float stats, and a 120-digit Decimal prefix-trie evaluator (`R_phi`, `R2`, `R_J`, `R_full`, `E_a`, `target`, `Z`, `C_full`).
- **Independent n24 rank-8 feasible-column machinery** (`scripts/n24_search_lib.py`, `scripts/n24_fast.py`): exact `near_bad_sets` for rank-8 K (unique-hit coefficient rows per coordinate), sound feasible replacement structure `{{v : a.v in {{0,1}} if (aK)_j=3 else {{0,6}}}}` for all `a` uniquely hit at column `j`, uniform feasibility sampling and enumeration, RREF canonicalization, half-table cached MITM D builds, and a compiled C++ exact order evaluator (`scripts/order_eval_n24.cpp`, phi support m=2..7).
- **Fresh wave 1 (7 concurrent roles, 50 s, stopped on parent FINALIZE NOW; seeds 82001–82007)** from K24 + polled w1 peer states:
  - `sa` roles (3): Metropolis single-step feasible column replacements, feasible single-entry/column-shear moves, random coordinate permutation/gauge moves, fresh gauge restarts.
  - `ils`: batched column-neighbourhood descent (exhaustive for small feasible columns, sampled for large) plus bounded-kick ILS.
  - `beam`: population beam over feasible column replacements with visited-set dedup and gauge restarts.
  - `colfull`: systematic per-column sweeps — full enumeration for every feasible replacement of low-count columns (`nviz-1<=100`: columns 4, 9, 12, 15), sampled for large columns, plus single-entry and column-shear feasibility checks.
  - `order`: order/gauge SA-ILS on K24's kernel and order-polishing (adjacent descent + random order SA) of every polled peer/worker candidate.
- **Counts (all roles, from states):** proposals `{tot_prop}`, exact feasible candidate evaluations `{tot_feas}`, accepted structural moves `{tot_acc}`, order evaluations `{tot_ord}`, sparse feasibility checks `{tot_sparse}`, distinct recorded candidates `{fs['n_distinct_candidates']}`, candidates below baseline (cpp margin 1e-9) `{fs['n_candidates_below_baseline_cpp_1e-9']}`. Best non-baseline recorded candidate: float `R_phi ≈ {best_nonbase['R_phi_cpp']:.6f}` with D={best_nonbase['D']} (worse than baseline; all accepted SA exploration states were worse).
- **Extra exact probe:** exhaustive scan of all 8 projective rank-1 hitting lines in F7^3 × all 6 coordinate orders: all are exactly equivalent with float `R_phi = 0.15249066295365005`, `D=3`; line(1,2,3) is already optimal, so no product-block lift n21 D7721 ⊕ line can beat 1.0993884731217695 (`outputs/line_factor_scan.txt`).
- **Peer poll:** w1 `outputs/candidates/w1_top_*.json` report float `R_phi = 1.0993884731214152`, D=23163, same pivots — a baseline-equivalent float tie, not a strict improvement; no peer-best lift was available.

## Deliverables

- `scripts/01_verify_baseline.py` — baseline exact verification.
- `scripts/n24_lib.py`, `scripts/n24_search_lib.py`, `scripts/n24_fast.py`, `scripts/order_eval_n24.cpp` + compiled `scripts/liborder_eval_n24.dylib` — evaluator/feasibility engine.
- `scripts/search_common.py`, `scripts/02_search.py`, `scripts/03_order.py`, `scripts/04_collect.py`, `scripts/05_validate_candidate.py`, `scripts/06_write_docs.py`, `scripts/run_wave1.sh` — search/collection/validation.
- `outputs/00_baseline.json`, `outputs/05_validation.json`, `outputs/final_summary.json`, `outputs/best_overall.json`, `outputs/top_candidates.json`, `outputs/FINAL_REPORT.json`, `outputs/line_factor_scan.txt`, `outputs/states/state_*.json`, `outputs/logs/*.log`, `outputs/queue/` (queue empty: no new-best records).
- `submission.json`, `submission.md`, `README.md`.

## Honest caveats

- The wave was cut to 50 s by the parent's FINALIZE NOW instruction; this is a finite stochastic search, not a global proof over all rank-8 hitting n24 codes.
- Float R_phi (C++ / numpy) has ~1e-13 rounding noise (C++ identity 1.099388473121185, numpy stats 1.099388473121740); strict record decisions use Decimal120. Baseline Decimal120 differs from the brief's pinned Decimal100 only in digits past position 98 (brief tail precision).
- Corridor unchanged (`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`); no unconditional Θ; EOH out of scope.

## Role/seed table

| role | kind | seed | best R_phi_cpp | best D | counts |
|---|---|---:|---:|---:|---|
{role_lines}
"""
with open(MEMBER / "README.md", "w") as f:
    f.write(readme)

submd = f"""# c7-e-w2 submission — Phase82

**Status: complete, no strict improvement.** The K24 D23163 record holds at exact Decimal `R_phi = 1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983464908...` (baseline-validation delta 0; R2 `0.6848302182853444848450666…`, R_J `0.4974200783805322608600842…`, R_full `-0.3869241080500149687441269…`).

- Verified baseline: rank 8, pivots `[0,1,2,3,4,7,11,21]`, RREF canonical, hitting bad 0/5,764,800 (three independent checks), D=23163.
- Independent fresh wave (7 roles, 50 s, seeds 82001–82007): {tot_prop} proposals, {tot_feas} exact feasible evaluations, {tot_acc} accepted structural moves, {tot_ord} order evaluations, {tot_sparse} sparse feasibility checks, {fs['n_distinct_candidates']} distinct recorded candidates, **0 candidates below baseline**.
- Extra probe: all 8 rank-1 hitting lines in F7^3 are equivalent (`R_phi=0.15249066295365005`, D=3); no line-factor lift.
- Peer poll: w1 candidates are baseline-equivalent float ties (1.0993884731214152, D=23163); no strict peer improvement.
- Caveat: finite 50 s search cut by parent FINALIZE NOW; float noise ~1e-13 handled by Decimal120; not a global proof; corridor unchanged.
"""
with open(MEMBER / "submission.md", "w") as f:
    f.write(submd)
print("wrote README.md, submission.json, submission.md, outputs/FINAL_REPORT.json")
print("totals", tot_prop, tot_feas, tot_acc, tot_ord, tot_sparse, fs["n_distinct_candidates"])
