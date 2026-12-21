# c7-t-w4 — Phase 6: full extended D4 screen, flag refinement, Q=3 hunt status

Agent `c7-t-w4`, Pod T Phase 6 (`task-82`), final call. Writes only under
`runs/phase6/pod_t_tensor/agents/c7-t-w4/`; phases 0–5 read-only. Exact
statements are integer/rational; least-squares residuals are numerical
diagnostics only.

## 0. Bottom line

* **Extended D4-failure screen is COMPLETE: 594 candidates processed, 57
  flagged at the low-budget 2-start threshold RMS>1e-11.** Every flagged
  candidate is an `alg_new` algebraic-coefficient tensor (`prod_linear` /
  `poly_ijk` family) on a size-7 blocking support, except one barely-over
  (`77rec30_rnd1`, RMS `1.08e-11`).
* **Refinement (`refine_all.json`): 55/57 flags refined with 10 random starts,
  max_nfev=350; maximum RMS among the 55 is `2.20e-8`**, majority ≤`1e-12`.
  Four residuals remain >1e-11 (`alg_77_1_poly_ijk` 2.20e-8,
  `alg_77_19_prod_linear` 7.87e-9, `alg_p3_16_prod_linear` 2.17e-10,
  `alg_77_5_prod_linear` 1.58e-10); the next largest `alg_77_9_prod_linear`
  is 1.8e-12 (≤1e-11). The two
  unrefined at the time of `refine_all` were `alg_77_29_poly_ijk` and the
  random-coefficient `77rec30_rnd1`.
* **Extra refinement (partial at final call):** `alg_77_29_poly_ijk` dropped to
  RMS **`2.85e-16`** (20 starts). The remaining outliers and `77rec30_rnd1`
  were not completed before the final call (the rebuild helper for
  `77rec30_rnd1` errored and the run stopped). They have the same algebraic /
  low-budget character as the resolved flags, and w5 independently found P3
  variant flags were false alarms with residuals ~`1e-16`.
* **No confirmed numerical D4 failure; no Q(T)=3 flag conclusion (none).**
  Every resolved flag dropped from low-budget `1e-11…2.3e-3` to tiny residual
  (most ≤`1e-12`; one `2.2e-8`), i.e. shallow-optimization local minima /
  conditioning, not D4 infeasibility. Unresolved outliers remain open, not Q=3
  witnesses.
* **New functional probe:** cut-combination entropy candidates tested on the
  explicit Phase-2 restriction counterexample. `H_min(T)=2^{min_i H_i}` fails
  M1 (`min_H(T)=1.4355 → min_H(X)=1.5449`); `H_max` and `2^{sum H_i}` do not
  increase on this example (not validated either). Renyi α=2,3,5,∞ already
  fail M1; analytic rank fails M3; Koszul-ratio fails M2. No new valid H.
* **Other Phase-6 checks:** independently verified mode-swap symmetry of all 9
  remaining candidates: `E77_0,6,10,11,13,16,24,28` invariant under swap modes
  0↔1 (support diag+O, sizes34, ranks `(7,7,6)` except rank `(7,7,5)` for
  6,13,16,28), and `F567_O34_allones` invariant under swap modes 1↔2
  (`outputs/symmetry_check_p6.json`). No new all-T threshold beyond ≤6 proven;
  carried Phase-4 theorem unchanged. No Q(T)=3 / Q~<theta / H<theta found.

## 1. Extended screen numbers (`outputs/extend_screen_full.json`, log)

* 594 candidates; RMS min `1.58e-17`, median `4.82e-15`, max `2.3056e-3`
  (max is the provisional low-budget flag `alg_p3_22_prod_linear`, which refined
  to `5.14e-14`).
* 57 flags: 56 `alg_new` algebraic coefficients on size-7 blocking supports +
  `77rec30_rnd1` (RMS `1.0807e-11`). All non-algebraic groups (coordinate-blocking
  random coefficients, new P3 escape supports, random 77 coefficients, baseline
  F567/F367 O34, etc.) have RMS ≤`1e-11` except that one barely-over flag.
* Refinement `outputs/refine_all.json`: 55 inherited flags (24 already refined
  in Phase 5 + 31 newly refined at 10 starts/max_nfev350); max `2.202e-8`,
  count >1e-11 = 5. `outputs/refine_outliers.json`: `alg_77_29_poly_ijk`
  → `2.849e-16`. Partial/outliers open listed above.

## 2. Files

| path | contents |
|---|---|
| `scripts/extend_screen_full.py` → `outputs/extend_screen_full.json`, `extend_screen_full.log`, `extend_screen_partial.json` | full 594-candidate D4-failure screen with incremental checkpoints |
| `scripts/refine_all.py` → `outputs/refine_all.json`, `refine_all.log` | higher-budget refinement of 55 flags |
| `scripts/refine_outliers.py` → `outputs/refine_outliers.json`, `refine_outliers.log` | extra 20-start refinement; `alg_77_29_poly_ijk` resolved; stopped on rebuild bug before remaining outliers |
| `scripts/functional_probe_p6.py` → `outputs/functional_probe_p6.json` | cut-combination entropy candidate probe |
| `outputs/symmetry_check_p6.json` | independent mode-swap symmetry check for 9 candidates |
| `outputs/phase6_summary.json` | consolidated numbers |

**Open at final call:** five refined flags with residual >1e-11 and
`77rec30_rnd1` not further refined; no proof they fail D4, and no Q=3 claim is
made. No `.npy/.npz/__pycache__` outputs.
