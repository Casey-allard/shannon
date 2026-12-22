# c7-e-w2 — Phase82 independent deep structural search on n24 (D23163)

**Verdict: NO strict improvement below K24 baseline; no R_phi <= 0; record holds.**
Exact baseline `R_phi = 1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983464908...` (Decimal120; brief's updated float range `1.0993884731214152–.121775` is float rendering, our Decimal120 matches brief's pinned decimal string through its first 98 characters). Rank 8, pivots `[0,1,2,3,4,7,11,21]`, canonical RREF, hitting **bad 0 / 5,764,800** by pivot reduction + full 7^8-1 enumeration + pure-Python scalar enumeration, **D = 23163**.

## What was done

- **Baseline verified exactly** (`scripts/01_verify_baseline.py`, `outputs/00_baseline.json`): rank/RREF/pivots, three hitting checks (all 0 bad / 5,764,800 nonzero), 12+12 signed MITM D = 23163 with weight histogram, numpy float stats, and a 120-digit Decimal prefix-trie evaluator (`R_phi`, `R2`, `R_J`, `R_full`, `E_a`, `target`, `Z`, `C_full`).
- **Independent n24 rank-8 feasible-column machinery** (`scripts/n24_search_lib.py`, `scripts/n24_fast.py`): exact `near_bad_sets` for rank-8 K (unique-hit coefficient rows per coordinate), sound feasible replacement structure `{v : a.v in {0,1} if (aK)_j=3 else {0,6}}` for all `a` uniquely hit at column `j`, uniform feasibility sampling and enumeration, RREF canonicalization, half-table cached MITM D builds, and a compiled C++ exact order evaluator (`scripts/order_eval_n24.cpp`, phi support m=2..7).
- **Fresh wave 1 (7 concurrent roles, 50 s, stopped on parent FINALIZE NOW; seeds 82001–82007)** from K24 + polled w1 peer states:
  - `sa` roles (3): Metropolis single-step feasible column replacements, feasible single-entry/column-shear moves, random coordinate permutation/gauge moves, fresh gauge restarts.
  - `ils`: batched column-neighbourhood descent (exhaustive for small feasible columns, sampled for large) plus bounded-kick ILS.
  - `beam`: population beam over feasible column replacements with visited-set dedup and gauge restarts.
  - `colfull`: systematic per-column sweeps — full enumeration for every feasible replacement of low-count columns (`nviz-1<=100`: columns 4, 9, 12, 15), sampled for large columns, plus single-entry and column-shear feasibility checks.
  - `order`: order/gauge SA-ILS on K24's kernel and order-polishing (adjacent descent + random order SA) of every polled peer/worker candidate.
- **Counts (all roles, from states):** proposals `732`, exact feasible candidate evaluations `730`, accepted structural moves `65`, order evaluations `2984`, sparse feasibility checks `1135`, distinct recorded candidates `27`, candidates below baseline (cpp margin 1e-9) `0`. Best non-baseline recorded candidate: float `R_phi ≈ 1.110408` with D=29219 (worse than baseline; all accepted SA exploration states were worse).
- **Extra exact probe:** exhaustive scan of all 8 projective rank-1 hitting lines in F7^3 × all 6 coordinate orders: all are exactly equivalent with float `R_phi = 0.15249066295365005`, `D=3`; line(1,2,3) is already optimal, so no product-block lift n21 D7721 ⊕ line can beat 1.0993884731217695 (`outputs/line_factor_scan.txt`).
- **Peer poll:** w1 `outputs/candidates/w1_top_*.json` report float `R_phi = 1.0993884731214152`, D=23163, same pivots — a baseline-equivalent float tie, not a strict improvement; no peer-best lift was available.

- **Float-tie check (parent question):** the earlier smoke order state reported as `state_smoke_order2` (seed 99998, removed from final states after it finished) was the order worker's initial baseline record: `K` equal to baseline K24, D=23163, C++ `R_phi` 1.0993884731211852 identical to baseline, numpy stats 1.099388473121742 vs baseline 1.0993884731217403 (difference 1.7e-15 from summation grouping of the same D multiset). Exact Decimal value is the baseline value; it is a float tie, **not** a genuine candidate below baseline.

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
| beam1 | beam | 82005 | 1.0993884731211852 | 23163 | {"feasible_evals": 178, "proposals": 178, "structs_builds": 5} |
| colfull1 | colfull | 82006 | 1.0993884731211852 | 23163 | {"feasible_evals": 192, "proposals": 192, "restarts": 1, "sparse_checked": 1135} |
| ils1 | ils | 82004 | 1.0993884731211852 | 23163 | {"feasible_evals": 160, "kicks": 4, "poll_evals": 1, "proposals": 160, "structs_builds": 5} |
| order1 | order | 82007 | 1.0993884731211852 | 23163 | {"order_evals": 2984, "order_improvements": 60, "order_restarts": 4} |
| sa1 | sa | 82001 | 1.0993884731211852 | 23163 | {"accepted": 28, "col_proposals": 35, "feasible_evals": 40, "perm_proposals": 2, "poll_evals": 1, "proposals": 40, "restarts": 1, "shear_proposals": 3, "structs_builds": 28} |
| sa2 | sa | 82002 | 1.0993884731211852 | 23163 | {"accepted": 21, "col_proposals": 61, "feasible_evals": 69, "perm_proposals": 6, "poll_evals": 1, "proposals": 69, "restarts": 1, "shear_proposals": 2, "structs_builds": 21} |
| sa3low | sa | 82003 | 1.0993884731211852 | 23163 | {"accepted": 16, "col_proposals": 84, "feasible_evals": 91, "perm_proposals": 5, "poll_evals": 1, "proposals": 93, "restarts": 1, "shear_infeasible": 2, "shear_proposals": 2, "structs_builds": 16} |
