# Phase 82 Pod E w1 — exhaustive feasible-column replacement on n24 D23163 (no strict improvement)

Member: `c7-pod-e/p82-w1`; pod `pod_e_entropy`; Phase 82 (goal round 81); timeline tree `tree-6be26c8968d658d3`; parent `c7-pod-e`. Generated 2026-12-22 04:12:38.

## Result first

- **No new record. No candidate strictly below baseline; no R_phi ≤ 0; no negative R2.** Best exact object remains canonical n24 `D23163`, RREF pivots `[0,1,2,3,4,7,11,21]`, rank 8, hitting `bad 0 / 5,764,800`, `D=23163=7721×3`.
- **Baseline verified exact** (`outputs/00_baseline_verification.json`, `outputs/validate_D23163_baseline.json`):
  - rank 8, RREF=input, pivots `[0,1,2,3,4,7,11,21]`.
  - hitting bad **0** both by pivot-coordinate exact enumeration (0.175 s) and independent direct brute over all `7^8−1=5,764,800` nonzero coefficient vectors (0.725 s).
  - `D=23163` by MITM split 12+12 (0.164 s) and independent split 13+11 (1.465 s), equal sets; `D=D21(7721)×D_line(1,2,3)(3)` exact Cartesian-product equality.
  - Decimal120 `R_phi = 1.09938847312176953251820008484937054879264618057259351325549083436736793535198965194763266199834649084803807224798836814`. Brief Decimal100 prefix agrees to first 94 decimals; brief's last digits (`...3465607`) are a precision-tail artifact (ours at prec120 `...346490848...`; confirmed by prec100 run and w3/w5-style evaluation).
  - Decimal120 `R2 = 0.68483021828534448484506662190415019896631418498289312067176975284710353845487789544009207612800227700873643183341023297`, `R_J = 0.49742007838053226086008427166222571622490679860998193580721116112956586613770166996081931002702390484264028093435688518`, `R_full = -0.38692410805001496874412699438298836427690606895651425327315544367987208866735937525628925992788786392253798616537960429`, `E_a = 8.25949846996231371439542173012019008611171136100495348693678587233444436152355955342170375649788242393053387073513774591`, `target = 4.86370979130661488536903963343922509645587023149615992917305289753767221455670832497938526854317080178761388923385638275`, `C_full = 0.0113699009445718492180444976585935578990772403068262359744913141499065743182691307572106506860290480644112541443194468862`, `Z = 10.5094734419566001830530413686876890753584346006773760437612644583438892344757932755626052284054290293730843030058457933`, `H−L = 2.35227708296361752853051375497112790266777175635323285905955611023267338512084777878014814826041373107275777846091562776`.
  - min conditional collision probability over all trie levels `C_min = 0.34830470702032224 > 1/3`, so `phi_m3` clamp is valid on this D; max `C = 1`.
- **Lowest candidate audit:** 12 distinct RREF candidates from exhaustive wave1 tie baseline float exactly (all `D=23163`). Representative `outputs/candidates/w1_top_00.json` (single feasible column change `j=9, v=[0,0,0,0,4,0,0,0]`): rank 8, hitting bad 0 both checks, `D=23163`, **different kernel digest** (`22a88ddbfb3812af…` vs baseline `416e4f32fd7c46de…`), but Decimal120 `R_phi − baseline = 0E-119` (R2/RJ/Rfull also identical at prec120) → **genuine exact tie, not below** (`outputs/validate_w1_top_00_tie.json`).
- **Best non-tied candidate:** wave1 record `j=4, v=[0,0,0,0,0,0,0,2]` (candidate `w1_top_12`), `D=27301`, pivots `[0,1,2,3,4,7,9,11]`, Decimal120 `R_phi = 1.10769586709777756426577784958888679171398816317753180637531320349674766731529093321223161397604210218766804839382913223`, delta `+0.00830739397600803174757776473951624292134198260493829311982236912937973196330128126459895197769561133962997614584076409` above baseline (`outputs/validate_w1_top_12_D27301.json`). Still far above baseline.

## Fast exact n24 evaluator (`scripts/n24lib.py`)

- **Hitting check (exact, ~0.17 s):** for RREF `R`, a bad nonzero coefficient row `c` must satisfy `cR` avoids `{3,4}`. On pivot columns `cR = c`, hence `c_piv ∈ A^8` with `A={0,1,2,5,6}`; only `5^8=390,625` rows are enumerated, then the 16 free-column values are checked. Zero row excluded. Cross-checked against direct enumeration of all `7^8−1` rows.
- **D MITM (~0.16 s):** enumerate `{0,±1}^12` on each half (531,441 rows); float32-BLAS signatures `mod 7`; base-7 encode; join positive vs negative signatures by sort/searchsorted; gather pairs. `13+11` split gives identical set.
- **Stats (~0.07 s):** contiguous-remapped prefix trie (no int64 base-7 overflow at n=24), exact collision probabilities and `phi_m3`.
- **Decimal:** fast Decimal trie (prec 100/120; adapted from Phase81 w5) reproduces brief Decimal100 to 94 digits; ~8.6 s per candidate at prec120.

## Search performed

### Wave1 — exhaustive feasible single-column replacements (completed)

For a hitting K, let `E[j]` = coefficient vectors `a` whose only `{3,4}`-hits are at column `j`, value `cj=(aK)_j∈{3,4}`. Replacing column `j` by `K[:,j]+v` preserves hitting iff `a·v ∈ {0,1}` when `cj=3`, or `{0,6}` when `cj=4`, for every `a∈E[j]` (rank8 still checked). The solution set is an affine-subspace union; `feasible_column_structure` enumerates all of it exactly. All nonzero feasible `v` evaluated for 8 columns (6 parallel workers, ~256 s wall each, 1539 s CPU total; deterministic, no RNG):

| col j | nonzero feasible v evaluated | total feasible incl v=0 | min R_phi | D range |
|---|---:|---:|---:|---:|
| 4 | 27 | 28 | 1.099388473121415 | 23163–28509 |
| 9 | 27 | 28 | 1.099388473121415 | 19527–28815 |
| 12 | 13 | 14 | 1.099388473121415 | 23163–28815 |
| 15 | 97 | 98 | 1.099388473121415 | 18621–29219 |
| 8 | 195 | 196 | 1.099388473121415 | 21045–29171 |
| 13 | 195 | 196 | 1.099388473121416 | 19197–30431 |
| 7 | 685 | 686 | 1.099388473121415 | 18315–30839 |
| 10 | 2743 | 2744 | 1.099388473121415 | 18237–32063 |

- **Totals: 3,982 / 3,982 nonzero feasible candidates for these 8 columns evaluated; 0 rank failures, 0 duplicates, 0 improvements (flag), 12 float-tied candidates (all D=23163), 3,970 worse.** Across all records `D` ranged **18,237–32,063** (138 distinct D values), so D was free to change and did change; none lowered R_phi. `rank_fail=0`.
- Feasible-set sizes for all 24 columns were computed and saved in `outputs/40_wave1_aggregate.json`; remaining columns not swept (e.g. col2=4,116; col18=4,802; cols 0/20=14,406; mid cols 1/3/5/6/14/19 ≈ 235k–470k; cols 11/16/17/21/22/23 = 1,647,086 each) — disclosed, not claimed.

### Wave2 — fresh-seed stochastic search (launched, terminated early)

- Fresh seeds **821001–821006** (821xxx namespace unused in prior phases; prior documented seeds 801xxx/811xxx) launched 6 workers at 04:10 with modes colsa ×2, gauge_sa ×2, sample_cols ×2, 240 s requested, env pinned + single-thread BLAS.
- **Parent sent FINALIZE NOW; all workers SIGTERM'ed after ~15 s.** Only two random-gauge starts persisted (seed 821003 R_phi 1.6856219655383988, seed 821004 R_phi 1.7598873369521923; both D=23163); no candidate evaluation records were persisted (queues empty), so wave2 is explicitly **not** a completed budget. Smoke run seed 821001 did 5 sparse feasible proposals (1.1535688–1.4054523), all worse. Status/logs saved in `outputs/WAVE2_TERMINATED_EARLY.json`, `outputs/logs/search_w2_*.log`.

### Additive n3 lift classification (completed)

- All 57 projective lines in F7^3 checked: only **8** are hitting, all rank 1, `D=3`, `R_phi=0.1524906629536505` for every coordinate order (order variation 0).
- All 57 rank-2 planes: **0** hitting; rank-3 impossible (`(1,1,1)` has no coordinate in `{3,4}`).
- All 8 hitting lines lifted as blockdiag `n21 D7721 ⊕ line` directly evaluated: all tie baseline n24 `R_phi≈1.0993884731214` within float rounding, all D=23163. No additive n3 lift improves. (`outputs/30_n3_lift_check.json`).

## Interpretation / caveats

- Exhaustive **within the feasible single-column-replacement neighborhood** of columns {4,7,8,9,10,12,13,15} (3,982 exact candidates): no strict improvement. Full single-column neighborhood of the other 16 columns was not exhausted (sizes above); stochastic deeper SA/column-SA over multiple simultaneous D changes did not get a completed budget in this phase due to FINALIZE NOW.
- All float-lower/tie events were exact Decimal ties; no genuine below-baseline candidate.
- Finite local search only: **no global proof over rank-8 hitting n24 codes, no all-n proof, no unconditional Theta**. Corridor unchanged: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. EOH out of scope.

## Files

- `README.md`, `submission.json`, `submission.md`
- `scripts/`: `n24lib.py` (evaluator), `00_verify_baseline.py`, `10_enum_columns.py`, `11_search.py` (colsa/gauge_sa/sample_cols/order_polish/random_sa), `20_exact_validate.py`, `30_n3_lift_check.py`, `40_aggregate_w1.py`, `50_finalize.py`, `20_run_wave1.sh`, `21_run_wave2.sh`.
- `outputs/`: `00_baseline_verification.json`, `validate_D23163_baseline.json`, `validate_w1_top_00_tie.json`, `validate_w1_top_12_D27301.json`, `40_wave1_aggregate.json`, `30_n3_lift_check.json`, `COUNT_SUMMARY.json`, `BEST_ROWS.json`, `WAVE2_TERMINATED_EARLY.json`, `enum/` (states, records, summaries per shard), `candidates/w1_top_00..39.json`, `search/`, `smoke/`, `logs/`.

## Reproduce (pinned)

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase82/pod_e_entropy/members/c7-e-w1
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
$PY -B -W error scripts/00_verify_baseline.py
$PY -B -W error scripts/30_n3_lift_check.py
bash scripts/20_run_wave1.sh 330
$PY -B -W error scripts/40_aggregate_w1.py
$PY -B -W error scripts/20_exact_validate.py --candidate outputs/candidates/w1_top_00.json --out outputs/validate_tie.json --label tie
bash scripts/21_run_wave2.sh 240   # fresh seeds 821001-821006
$PY -B -W error scripts/50_finalize.py
```

No strict improvement; n24 D23163 holds; R_phi `1.099388473121769532518...`; no R_phi ≤ 0; no global proof; corridor unchanged.
