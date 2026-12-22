# Phase 78 / Pod E / `c7-e-w3` (p78-w3) — independent D7721 baseline verification, local order/structural landscape, Hamming-1 and column-shear neighbourhood guidance

**Write scope:** only `runs/phase78/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed; all **75** script checks pass (42+17+8+5+3). **No new best found**; baseline verified exact; local guidance only. Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline.** Current n21 **D7721** (`K` rows pinned in `PHASE78_BRIEF.md`) is independently verified: rank **7**, pivots **[0,1,2,3,4,7,11]**, canonical RREF, nullspace dim 14, hitting **bad 0 / 823,542**, **D = 7721**, and exact Decimal-80 metrics
> `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208893`,
> `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976464063894`,
> `R_J = 0.4161688672918792786209726800968356986267467011147059835250123607050599740894038`,
> `R_full = -0.4681753191386679509832385859483783818750661664517902055553542441043779807158119`.
> The brief Decimal80 token (70 digits) matches our converged Decimal-80 prefix **all 70 digits**; our computation extends the value to 80 digits. All four metrics are far above n9 `.429682791149`; `R_phi>0`, `R2>0`, no `R_phi<=0`, no negative R2. R2 is below the original baseline `.6110491316828526` and below D7633 `.6098371161027787` but above D7015 `.5607088239707654`; Rfull `-0.4681753191` regresses vs D7633 `-0.4941434901` but improves vs D7015 `-0.3622493459` (as in the brief).

## 0. Reproduction

```bash
cd runs/phase78/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh
```
- `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` — w3's own from-scratch GF(7)/RREF/nullspace/MITM/syndrome-DP/trie/Decimal/phi library carried from phase77 w3 (no w1/w2/w5 evaluator imported).
- `scripts/baseline_data.py` — hard-coded D7721 rows and pinned brief constants (each script re-parses the brief and checks equality).
- `scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json` (42 checks).
- `scripts/02_guidance.py` -> `outputs/02_guidance.json` (17 checks).
- `scripts/03_shear.py` -> `outputs/03_shear.json` (8 checks).
- `scripts/04_order_search.py` -> `outputs/04_order_search.json` (5 checks).
- `scripts/06_exact_tie_check.py` -> `outputs/06_exact_tie_check.json` (3 checks; Decimal-80 check of representative float-level ties; optional after 02/03).
- `scripts/05_finalize.py` -> `outputs/00_summary.json`, `submission.json`, this README.

## 1. Verified baseline (own from-scratch library)

| property | value |
|---|---|
| matrix | 7x21 canonical RREF rows parsed from `PHASE78_BRIEF.md` == hard-coded copy |
| rank / pivots | **7** / **[0,1,2,3,4,7,11]** |
| nullspace | dim 14, basis in kernel, rank 14 |
| hitting (own brute + `hit_lib` staged scan) | **bad 0 / 823,542**; hit min/max 1/14; sum 4,941,258; per-coordinate hits all `235,298` |
| single-hit (critical) words | **974**; values 3/4 counts `{'3': 487, '4': 487}`; per-coordinate `[22, 6, 24, 4, 116, 4, 4, 46, 48, 180, 44, 2, 202, 92, 6, 94, 2, 2, 48, 6, 22]` |
| two-hit words | 10584 |
| projective lines | 137257; formula matches brute, 0 bad multiples |
| D = K^perp cap {0,+-1}^21 | **7721**; kernel-exact; zero present; negation-closed; no duplicates |
| D weight histogram | `{"0": 1, "3": 2, "4": 6, "5": 12, "6": 20, "7": 44, "8": 64, "9": 140, "10": 258, "11": 372, "12": 546, "13": 698, "14": 958, "15": 1374, "16": 1472, "17": 1058, "18": 510, "19": 156, "20": 28, "21": 2}` |
| D cross-checks | second MITM splits (10,11),(11,10),(9,12) equal; exact syndrome-DP weight histogram equal |

**Exact Decimal-80 metrics (Decimal-100 reproduces all 80 digits; max abs diff `1.99389641868e-76`):**

| quantity | value |
|---|---|
| R_phi | `0.9468978101681192084840799038566473868923996867782800273216202237524624055208893` |
| R2 | `0.6035790071966915026059550303387601813681540874876171683895709524225976464063894` |
| R_J | `0.4161688672918792786209726800968356986267467011147059835250123607050599740894038` |
| R_full | `-0.4681753191386679509832385859483783818750661664517902055553542441043779807158119` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807156` |
| Ea | `7.4952505068511132193278407445929412012870306678104782982762496136000361890369307` |
| target | `4.4136727443008972735691548753065710412389189818239163405533330743762742692805192` |
| Z | `7.8321922181610704917367472792121015118711990762991682449564678554771099401463834` |
| C_full | `0.019341592981391743665931655521080918329207989001741042961690556151271040266062911` |

- Brief Decimal80 token `.9468978101681192084840799038566473868923996867782800273216202237524624`: **all 70 digits agree** with our computed Decimal-80 prefix (`R_phi` converged to `0.9468978101681192084840799038566473868923996867782800273216202237524624055208893`). Float trie values differ from the brief floats only at ~1e-14..1e-13 (summation order).

## 2. Order landscape and trie structure

- **Trie node counts (after k+1 coordinates):** `[3, 9, 27, 81, 243, 729, 1053, 1521, 4563, 7137, 7527, 7721, 7721, 7721, 7721, 7721, 7721, 7721, 7721, 7721, 7721]`. **First injective level index 11 (after 12 coordinates)**: positions **0..11** are the active prefix (length 12); positions **12..20** are an exact zero-split tail (9 positions). Permutations confined to 12..20 are exact ties for R_phi/R2/R_J/R_full. (Important off-by-one correction vs earlier prose: coordinate 11 is the last splitting coordinate, not a plateau coordinate.)
- **Exhaustive one-move families** (962 unique orders evaluated including 200 random permutations; float trie screen, baseline `R_phi = 0.9468978101681422`):

| family | moves | unique | Rphi improving | Rphi equal | R2 improving | R2 best delta | R_J improving | R_J best delta |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| adjacent_swaps | 20 | 20 | 0 | 11 | 6 | -0.114321446 | 5 | -0.082478888 |
| transpositions | 210 | 210 | 0 | 57 | 68 | -0.258997606 | 48 | -0.224539826 |
| insertions | 420 | 400 | 0 | 117 | 118 | -0.147739265 | 82 | -0.121868122 |
| reversals | 210 | 210 | 0 | 57 | 36 | -0.135033736 | 28 | -0.100988285 |

- **All families have 0 R_phi-improving moves**; best R_phi delta is 0.0 (ties only). R_full is invariant under every permutation (all moves equal). 200 random permutations: min `1.114756718379`, none below baseline.
- **R_phi ties are 57 transpositions**: 36 inside the zero-split tail (12..20) plus 21 active-prefix ties; 47 of the 57 also preserve R2 (10 R_phi-only ties). R_phi-only ties: `[(9, 11), (10, 11), (10, 12), (10, 13), (10, 14), (10, 15), (10, 16), (10, 17), (10, 18), (10, 19)]`. All tail transpositions tie all four metrics.
- **R2 and R_J are order-sensitive even though R_phi is locally optimal**: 6/68/118/36 improving moves for adjacent/transposition/insertion/reversal; best transposition R2 order `[0, 1, 2, 3, 4, 12, 6, 7, 8, 9, 10, 11, 5, 13, 14, 15, 16, 17, 18, 19, 20]` gives R2 delta `-0.258997606`. R2 ties outside tail: `[[9, 10], [10, 20], [11, 12], [11, 13], [11, 14], [11, 15], [11, 16], [11, 17], [11, 18], [11, 19], [11, 20]]`. So R_phi local optimality does **not** imply R2/R_J local optimality; use R_phi as record criterion, R2/R_J for Pareto/secondary order diagnostics.

## 3. Exact gauges, hitting fragility, Hamming-1 and column-shear neighbourhoods

**Gauges & fragility.**
- 3 random `GL(7,7)` row operations preserve RREF/D/R_phi (all pass).
- All 21 single-coordinate sign flips satisfy exact kernel gauge `D' = diag(s) D` (3 direct MITM trials equal signed D and keep R_phi/R2/R_J invariant); sign flips preserve trie metrics because only labels swap, not group sizes.
- Non-sign single-column scalings `s in {2,3,4,5}`: **0 / 84 survive hitting**; bad min/max `2`/`202`; bad count equals the single-hit count at that coordinate (True).
- Hitting fragility: **974 single-hit words**; most critical coordinates (by single-hit count) `[12, 9, 4, 15, 13, 18, 8, 7, 10, 2]`.

**Fixed-order Hamming-1 RREF single-entry neighbourhood:** all **882** edits `(i,j,v)`, exact critical-word predictor validated against direct brute on 8 samples; **406 hitting survivors**, all rank 7; exact D via syndrome cosets validated against own MITM on 4 samples; float trie metrics for every survivor.
- **Improving below baseline (1e-10): 0**; equal within 1e-10: **16**; worse: 390. R_phi range `[0.946897810168, 1.281477618233]`, mean `1.061080593`; nontrivial range `[0.956581484469, 1.281477618233]`; D range `[6191, 9493]`, mean `7937.621`, corr(D,R_phi) `0.3980`.
- 16 equal neighbours: 12 are singleton-column sign flips (exact gauge). **4 are non-sign-gauge float-level R_phi ties** (`[{'edit': [0, 20, 5], 'D': 7721, 'D_set_equals_baseline': False, 'R_phi': 0.9468978101681396, 'R2': 0.6035790071966902, 'R_J': 0.4161688672918018, 'R_full': -0.46817531913866706}, {'edit': [2, 7, 1], 'D': 7721, 'D_set_equals_baseline': False, 'R_phi': 0.9468978101681493, 'R2': 0.6035790071966982, 'R_J': 0.4161688672918169, 'R_full': -0.46817531913865995}, {'edit': [2, 20, 2], 'D': 7721, 'D_set_equals_baseline': False, 'R_phi': 0.9468978101681387, 'R2': 0.6035790071966929, 'R_J': 0.41616886729180624, 'R_full': -0.46817531913866617}, {'edit': [4, 15, 2], 'D': 7721, 'D_set_equals_baseline': False, 'R_phi': 0.9468978101681502, 'R2': 0.6035790071966982, 'R_J': 0.4161688672918009, 'R_full': -0.4681753191386564}]`): each has D size 7721, identical trie node counts and weight histogram, metrics equal only to ~1e-14 float rounding; their D sets differ from baseline as sets (not proven exactly equal beyond float).
- Best nontrivial R_phi neighbour: edit `[0, 1, 3]`, D=7721, R_phi `0.956581484469` (worse). Best R2 neighbour: `[3, 11, 2]`, D=6273, R2 `0.480284246` (R_phi `1.004023327` worse). Best R_full neighbour: `[5, 19, 5]`, D=8621, R_full `-0.711934715`. Caveat: fixed-order single-entry RREF edits only; gauge/representation dependent.

**Fixed-order column-shear neighbourhood** (`K'[:,j] = K[:,j] + a*K[:,k]`, j!=k, a in 1..6, 2520 proposals):
- Hitting-feasible: **1251**; infeasible 1269 (exact single-hit predictor validated against direct brute on 9 samples). Rank 7 for all feasible (E invertible); kernel membership checked for every assembled D'.
- D' computed exactly from extended kernel vectors `Y_k = {y in ker K: y_l in {0,+-1} for l!=k, y_k in F7}` via `x = E^{-1} y`, `x_k = (y_k - a y_j) mod 7 in {0,1,6}`; validated against own MITM on samples.
- **Improving R_phi below baseline (1e-10): 0**; equal within 1e-10: **29** (all D=7721, float-level ties; 29 shears; list `[0, 18, 3], [2, 10, 1], [3, 5, 6], [4, 9, 1], [4, 12, 3], [5, 3, 3], [6, 19, 4], [7, 2, 1], [7, 8, 3], [7, 10, 3], [7, 13, 5], [8, 13, 6], [9, 4, 4], [9, 12, 1], [10, 2, 4], [12, 4, 6], [12, 9, 4], [13, 8, 3], [15, 4, 4], [15, 8, 6], [15, 9, 5], [15, 12, 1], [15, 13, 3], [18, 0, 6], [19, 6, 1], [20, 0, 3], [20, 2, 4], [20, 10, 5], [20, 18, 6]`); R_phi range `[0.946897810168, 1.303101454418]`, nontrivial min `0.947464146935`; mean `1.049785185`; D range `[6105, 10569]`, mean `7914.196`, corr `0.4355`. **R2-improving shears: 57**; best R2 shear `[11, 5, 1]`, D=6273, R2 `0.480284246`, R_phi `1.004023327` (worse). Best R_phi shear `[3, 5, 6]` is a float tie (D=7721, R_phi `0.946897810168`). Best R_full shear `[3, 16, 3]`, D=10569, R_full `-0.816416740`.
- Row shears (left multiplication by `I + a e_i e_l^T`) are exact gauge ties: RREF returns K, D and R_phi/R2 unchanged (3 trials pass).
- **Exact Decimal-80 check of representative float-level ties (06):** hamming1 {'edit': [2, 20, 2]}: D=7721, nodes/weights equal=True, dRphi=1.1E-78; hamming1 {'edit': [0, 20, 5]}: D=7721, nodes/weights equal=True, dRphi=1.1E-78; hamming1 {'edit': [2, 7, 1]}: D=7721, nodes/weights equal=True, dRphi=-4E-79; hamming1 {'edit': [4, 15, 2]}: D=7721, nodes/weights equal=True, dRphi=-4E-79; shear {'shear': [3, 5, 6]}: D=7721, nodes/weights equal=True, dRphi=-2E-79; shear {'shear': [9, 4, 4]}: D=7721, nodes/weights equal=True, dRphi=-1E-79; shear {'shear': [20, 0, 3]}: D=7721, nodes/weights equal=True, dRphi=1.1E-78; shear {'shear': [0, 18, 3]}: D=7721, nodes/weights equal=True, dRphi=0E-79. All R_phi deltas are within 1.1e-78 (Decimal-80 precision rounding; within 1e-65 tolerance); no representative is strictly below baseline beyond tolerance in any metric. Not a proof for untested ties.

## 4. Bounded order search (beyond one-move)

- Exhaustive **440 3-cycles** inside the active prefix (12 coords): **0 improving R_phi**, best delta `0.0`.
- **3 seeded prefix-aware SA chains x 200 evaluations** (R_phi objective): chain best values `[0.946897810168, 1.023218903934, 0.962166955857]`; no improvement.
- **R2 greedy steepest descent (transpositions, 3 steps):** R2 `0.603579007197` -> `0.344581400831` -> ... -> `0.267587108153` (R_phi rises to `1.123991620`, R_J `0.133369038`, R_full `-0.468175319`). R2-only tradeoff; not an R_phi improvement. Final order `[0, 1, 2, 18, 4, 12, 6, 7, 8, 9, 10, 5, 11, 13, 14, 15, 16, 17, 3, 19, 20]`.
- Unique orders evaluated: 1637; **new_best_found = False**; best Decimal-80 R_phi = baseline `0.9468978101681192084840799038566473868923996867782800273216202237524624055208893`. Heuristic/exhaustive finite sets only; no global S_21 claim.

## 5. Theory notes (used by the exact screens)

1. **Perturbation lemma.** Any generator modification touching only columns in set S leaves every baseline codeword whose hit set meets S^c still hitting. With baseline bad=0, new bad words are a subset of baseline single-hit words whose unique hit lies in S. For single-entry edits and single-column shears S={j}, so exact feasibility is decided by the 974 baseline single-hit words at j.
2. **Single-entry edit.** `K' = K + delta e_i e_j^T`: `K' d = 0` iff `d_j=0, Kd=0`; `d_j=+1, Kd=-delta e_i`; or `d_j=-1, Kd=+delta e_i`. Exact D assembly from syndrome cosets.
3. **Column shear.** `K'=K E`, `E=I+a e_k e_j^T`: `ker K' = E^{-1} ker K`. Enumerating `Y_k` (extended kernel vectors with coordinate k free in F7) gives an exact D' without per-shear MITM; validated on samples.
4. **Gauges.** Left GL(7,7) row ops/row shears are exact row-space/kernel/D/hitting invariances; coordinate sign flips map D to diag(s)D preserving all trie metrics; coordinate permutations map D to D[:,order] and metrics to the trie at that order.
5. **R_phi vs R2.** R_phi is a one-move local optimum here, while R2 and R_J are sums of log/expectation terms that can change under active-prefix order swaps; R_full depends only on the weight histogram and is permutation-invariant.

## 6. Honest limits / no overclaim

- **No new best**, no new generator/D, no `R_phi<=0`, no negative R2. R_phi `0.9468978101681192084840799038566473868923996867782800273216202237524624055208893`, R2 `0.6035790071966915026059550303387601813681540874876171683895709524225976464063894`, R_J `0.4161688672918792786209726800968356986267467011147059835250123607050599740894038` remain strictly positive; R_full `-0.4681753191386679509832385859483783818750661664517902055553542441043779807158119` negative. No all-n proof, no Theta bound changed; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged; EOH out of scope.
- Exact results only over the explicitly listed finite move sets: 882 single-entry RREF edits, 2520 column shears (all 2520 hitting-screened, 1251 feasible evaluated), exhaustive one-move order families, 440 active-prefix 3-cycles. Hamming-1/shear neighbourhoods are at fixed identity coordinate order and are representation/gauge dependent; they do not cover multi-entry edits, column replacements, lifts, crossovers, restarts, or order changes. Order search is heuristic beyond the exhaustive sets.
- 16 equal Hamming-1 neighbours and 29 equal shears are float-level R_phi ties (~1e-14 rounding) with same D size/nodes/weights; only singleton-column sign flips are proven exact gauges. Non-sign-gauge ties are reported as float-level, not exact identities.
- Baseline verification and guidance only; finite n21 witness; EOH out of scope.
