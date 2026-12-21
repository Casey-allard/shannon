# qd-p3-w06 — Round 2: allowed-mask MIS on the d10 134705 and 134753 witnesses (with a solver-interpretation correction)

- Agent `qd-p3-w06`, Pod 3 `pod3_d10_push`, seat d10. Round 2.
- Write scope: this directory only (`runs/round2/pod3_d10_push/agents/qd-p3-w06/`); round-1 directory read-only, not modified.
- Environment: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/agents/protected paths.
- Witnesses: seed `seeds/d10_M134705.json` (sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`), canonical-PS
  `runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json` (sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`).
- Target 135093; best valid remains **M=134753** (340 short). **No new witness; no single-coset refill improvement found.**

## IMPORTANT CORRECTION (read `outputs/CORRECTION_NOTE.md`)

HiGHS 1.16.1 with a partial MIP start first solves a **feasibility-completion sub-MIP for the user-supplied variables** and prints a full report
`Presolve: Optimal, Status Optimal, Primal = Dual = -K` where K = number of supplied variables. That first report is for the fixed-fiber
completion sub-problem: it only says the supplied fiber is maximal in allowed(c) — NOT the optimum of the full MIS. The actual full MIP then starts
(`Presolving model <rows> <cols> ...`) and did not finish within our 45-55 s timeouts.

Evidence (`outputs/soundness_*.log`):
- C7^2 calibration: maximal **non-maximum** 9-point independent set as partial warm start -> first report `Optimal -9`, then the actual MIP printed `Optimal -10` (= true alpha(C7^2)=10). With a non-maximal 4-point warm start the first report was `Optimal -10`.
- PS mask 14981: a maximal **235-point** independent set warm start gave first report `Optimal -235`, although the 359-point fiber is a feasible independent set.

Consequences (honest status):
1. **Large-mask exact MIS values are OPEN** on both witnesses; the earlier round-2 "exact alpha = fiber" claims are corrected/retracted.
2. **The round-1 claim "mask 15867 exact alpha=363 via HiGHS Optimal" was the same artifact and is RETRACTED** (round-1 directory untouched).
3. The "full C7^5 Optimal -367" log line is NOT a proof that alpha(C7^5)=367.
4. Valid exact results remain: all censuses, cross-independence checks, maximality, allowed masks, 32 size-367 cosets allowed=16807, small-mask MIS.

## Valid exact results

### 134705 seed, first-5 partition (re-derived with Python-int bitmasks)
- 738 occupied cosets; 5 distinct fiber classes sizes 363(x363), 4(x358), 9(x4), 4(x9), 358(x4); 1352 confusable pairs; cross-independence bad = 0; unoccupied cosets with allowed>0 = 0 (maximality).
- Distinct allowed masks 7. Large open masks: 15867 (336 cosets, fiber 363), 15401 (27, 363), 14566 (4, 358). Small exact masks equal fiber (0 gain).

### 134753 canonical-PS witness, first-5 partition (corrected masks)
- 710 occupied cosets; 9 distinct fiber classes; fiber histogram `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`; 2014 confusable pairs.
- Exact within-fiber independence (9 classes) and cross-independence of all 2014 confusable pairs: **0 bad pairs** (`outputs/crosscheck_M134753_first5.json`).
- Maximality with corrected masks: **0 unoccupied cosets with any addable point** (0 single-addable points).
- **32 size-367 cosets confirmed `allowed(c)=16807` (full C7^5)** independently with corrected masks.
- Allowed-mask census: 16807x32 (fibers 367); 14981x198, 14636x56, 14414x29, 14123x44 (fibers 359); 12531x3 (fibers 348); 11619x5 (fibers 341); 43x5 (fibers 26); 28x3 (fibers 19); 16x290, 8x26, 8x19 (fibers 8).
- Small-mask exact branch-and-bound MIS = fiber size: 8->8 (26 cosets), 8->8 (19), 16->8 (290), 28->19 (3), 43->26 (5); 0 gain (`outputs/exact_small_M134753_first5.json`).

### Large-mask bounds (exact value OPEN)
Current fiber = valid lower bound. Structural upper bound: if S is an independent set with closed neighborhood N[S] inside blocked = complement of allowed, then any independent Y in allowed has Y∪S independent in C7^5, so |Y| <= alpha(C7^5)-|S| <= theta(C7)^5-|S| (theta(C7)^5 ≈ 401.94 -> <=401; using <=401 integer gives bounds below; round-1/2 blocker sizes from greedy search, which may not maximise |S|):

| witness/mask bits | cosets | fiber (lower) | greedy independent blocker | upper (using alpha(C7^5)<=401) |
|---|---:|---:|---:|---:|
| 134705 / 15867 | 336 | 363 | 4 | <=397 |
| 134705 / 15401 | 27 | 363 | 4 | <=397 |
| 134705 / 14566 | 4 | 358 | 9 (round1 N9) | <=392 |
| 134753 / 14981 | 198 | 359 | 8 (covers blocked) | <=393 |
| 134753 / 14636 | 56 | 359 | 8 | <=393 |
| 134753 / 14414 | 29 | 359 | 8 | <=393 |
| 134753 / 14123 | 44 | 359 | 8 | <=393 |
| 134753 / 12531 | 3 | 348 | 15 | <=386 |
| 134753 / 11619 | 5 | 341 | 26 | <=375 |
| 134753 / 16807 | 32 | 367 | 0 | <=401 (=alpha(C7^5), open) |

Heuristic searches in round 1 (random greedy, LNS, exhaustive 1-for-2) and small-mask exact values found no refill improving any fiber. **No single-coset refill improvement was found, but exact optimality of the large masks is not proven.**

## Commands

```text
cd runs/round2/pod3_d10_push/agents/qd-p3-w06
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/census_r2.py --witness <campaign>/seeds/d10_M134705.json --tag M134705_first5 --layer first5
W=<campaign>/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/census_r2.py --witness "$W" --tag M134753_first5 --layer first5 --skip-crosscheck --skip-blocker
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/crosscheck_r2.py --witness "$W" --tag M134753_first5
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exact_small_r2.py --witness "$W" --tag M134753_first5
# HiGHS runs (partial-warm logs; see correction note — first report is completion sub-MIP)
CUDA_VISIBLE_DEVICES="" timeout 55 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_highs_r2.py --witness "$W" --tag M134753_bits14981 --bits 14981 --time 45 --mode partial --out outputs/milp_M134753_bits14981_partial.json
# soundness calibration with maximal 235-point warm start on mask 14981:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_highs_r2.py --witness "$W" --tag M134753_bits14981_warm235 --bits 14981 --time 50 --mode partial --warm-json outputs/soundness_heuristic_set_14981.json --out outputs/soundness_bits14981_warm235.json
```

## Files
- `submission.json`, `README.md`, `outputs/final_summary_r2.json`, `outputs/CORRECTION_NOTE.md`.
- `scripts/`: `r2_common.py`, `census_r2.py`, `crosscheck_r2.py`, `exact_small_r2.py`, `local_highs_r2.py`, `parse_milp_logs.py`, `run_milps_ps*.sh`.
- `outputs/`: `census_M134705_first5.json/.log`, `census_M134753_first5.json/.log`, `crosscheck_M134753_first5.json/.log`, `exact_small_M134753_first5.json/.log`, `milp_*_partial.log`, `milp_log_summary.json`, `soundness_*`, `final_summary_r2.json`, `CORRECTION_NOTE.md`.
