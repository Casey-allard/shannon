# Phase 89 — Pod E — member c7-e-w2 (independent baseline audit + exhaustive/local probes + fresh deep search)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work is under `runs/phase89/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no global proof; EOH out of scope.

## HEADLINE — no n9 candidate below K_ORDER `.4189652872167109784…`; no R_phi≤0

Baseline `K_ORDER` is independently verified exact (34/34 checks PASS), and
no strictly lower n9 state was found by:
exhaustive single-column replacement, exhaustive two-column replacement,
all entry/shear/scaling/swap edits, 30,000 fresh GL(3,7) random-gauge probes,
and a 7-worker fresh multi-strategy wave (seeds 891101..891107, ~100 s each,
~700 worker-seconds, 874,146 proposals, 366,209 exact feasible evals,
194,705 unique-key evals). **Any new-best validation was therefore not needed;
no lower n9 candidate exists in this member's outputs.** All workers' best
R_phi equals the baseline `0.4189652872167111` (float64). The record remains
`K_ORDER` D47 rank3 bad0/342 `R_phi=.4189652872167109784…`.

Peer poll: w1 (`c7-pod-e/p89-w1`) final report confirms **no strictly lower
n9 R_phi found** around K_ORDER; baseline PASS rank3 piv[0,2,4] bad0/342 D47,
Decimal180 matches, R2/RJ>0, identity order-DP optimum 120 orders. w1 final:
exhaustive local + 70,640 hitting 2-col replacements (68,560 keys) + 12,636
two-entry edits + 25k/25k constructive 3/4-col: 0 below; fresh 7 workers
seeds 890101..890707: 1,018,399 proposals / 736,900 evals / 171 chains /
8,953 accepted, all best=baseline, stopped at FINALIZE NOW (~240 s); archive
order-DP 942 keys: 0 lower; n30 unchanged. No peer file polled contained a
lower candidate.

## 1. Independent exact baseline verification

`scripts/01_verify_baseline.py` -> `outputs/01_verify_baseline.json` (**PASS,
34/34 checks, 0.37 s**). `scripts/n9_lib89.py` is the independent w2
rank-3 evaluator (D free-column enumeration, direct `3^9` brute D, sorted
Decimal trie, Boolean-lattice order DP), adapted from Phase88 w2 to K_ORDER.

* `K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`
  is canonical RREF over F7, rank 3, pivots `[0,2,4]`, sha16 `f6cf1b9ffa37d333`.
* Hitting: direct enumeration of all 342 nonzero words in F7^3 gives
  **bad 0/342**, hit-count histogram `{1:66,2:106,3:98,4:54,5:14,6:4}`;
  342-bit mask check also bad 0.
* `D`: 47 rows; RREF free-column enumeration set == direct all-`3^9`
  signed-vector brute set; weight histogram
  `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`; w5-convention D digest
  `e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc`
  reproduced exactly (`sha256(sorted int8 D rows bytes || str(shape))`).
* Float metrics: `D_size 47`, `Z 2.4159773526158603`, `Ea 3.0431395869292004`,
  `target 1.7919911068556502`, `C_full 0.18872433680952677`,
  `R_phi 0.4189652872167111`, `R2 0.14275656579235152`,
  `R_J 0.08720945371309563`, `R_full -0.12452324283567817`,
  `HminusL 0.8821039061113567`.
* Exact Decimal180 (prec 180; from `outputs/01_verify_baseline.json`):
  * **R_phi = 0.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720**
  * R2/R_J/R_full/HminusL match the brief tokens; `R_phi>0`, `R2>0`,
    `R_J>0`, `R_full<0`. A converged prec-220 Decimal copy is also stored.
* Order DP over all `9!` coordinate orders (exact 2^9 Boolean-lattice DP):
  minimum R_phi equals the identity order; **120 optimal orders** (float DP
  tie tolerance 1e-10); identity optimal true. The identity materialisation is
  the exact Decimal180 value audited above; Phase88 w2 additionally checked
  two distinct optimal-order materialisations gave exactly equal Decimal180.
* n30 baseline additive check: `R_phi(n21 D7721) + R_phi(K_ORDER)` equals the
  recorded n30 `1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191038206041790440646010846906483481821452148647024279866121456878961727278524993027741131454`
  with absolute difference `<1e-180`.
* `scripts/04_validate_candidate.py` is a reusable independent validator
  (rank/RREF/pivots, hitting 342 direct+mask, D enum vs `3^9` brute, Decimal180
  R_phi/R2/RJ/Rfull/HminusL, order DP, delta vs baseline, n30 propagation and
  n18/n27/n24 thresholds). Self-checked on K_ORDER:
  `outputs/04_validate_baseline.json`; `strictly_below_baseline_Rphi=false`,
  `strictly_better_n30=false`, `n30_matches_record_within_1e-150=true`.

## 2. Exhaustive single- and two-column replacements around K_ORDER

`scripts/02_exhaustive_colrepl.py` -> `outputs/02_exhaustive_colrepl.json`
(independently reproduces the Phase88 w2 counts around the order-optimal K):

* **Single-column:** 9×343 = 3,087 raw proposals → **286 feasible hitting** →
  **134 unique new keys** (plus baseline = 135) → **0 float below baseline**,
  0 ties within 1e-12; best nontrivial `.4372242859421427` (D47).
* **Two-column:** 36 pairs ×171² = **1,052,676** raw canonical rep pairs →
  **17,660 feasible hitting pairs** → **16,643 unique new keys** →
  **0 below baseline by >1e-11**, 11 float ties within 1e-12; best = baseline
  `.4189652872167109` (float). Near-band candidates Decimal100-checked.

## 3. Exhaustive local edits + fresh random-gauge probes

`scripts/03_local_probes.py` -> `outputs/03_local_probes.json` (fresh seed
**890301**; all best nontrivial ties verified exact Decimal100, delta
`0E-129`, or higher):

| probe | proposals | feasible unique states | below baseline | ties | best nontrivial |
|---|---:|---:|---:|---:|---|
| single-entry edits (RREF and canonical state) | 162 each | 41 | 0 | 1 | .4372242859421427 |
| two-entry edits | 12,636 | 767 | 0 | 2 | .4189652872167109 (exact tie) |
| column shears | 432 | 49 | 0 | 1 | .4372242859421427 |
| column scalings | 45 | 1 (=baseline) | 0 | 1 | baseline |
| coordinate swaps | 36 | 36 | 0 | 10 | exact tie |
| random-gauge GL(3,7) structural probes | 30,000 | 1,226 | 0 | 67 | exact tie |

Random-gauge breakdown: 7,401 single-entry, 7,501 two-entry, 7,557 sparse
row lifts, 7,541 row replacements (all after fresh random GL(3,7) gauge),
1,276 hitting rank-3; 1,226 unique feasible keys; best exact tie.

## 4. Fresh deep multi-strategy search wave

`scripts/05_search89.py` (adapted Phase88 w2 engine; new moves: column scaling
`m_scale`, individually-feasible multi-column `m_multi_feasible`, plus
GL-gauge row perturbations, exact-cover multi-column (2..6), shears, swaps,
crossover/row-crossover + re-RREF, order moves, ILS/SA/colSA/beam/evolution;
state = canonical sign-quotiented columns; hitting via 342-bit masks; exact
RREF -> D -> trie with key cache; checkpoint every 20 s; Decimal near-band
checks). Launched by `scripts/06_run_search_wave.sh` with fresh seeds
**891101..891107** (disjoint from w1's 890xxx block and prior phases).
Stopped at ~100.1 s per worker on the lead's FINALIZE NOW (planned 300 s);
latest checkpoints persist all counts (logs were buffered and empty at kill).

| worker | strategy | seed | elapsed s | proposals | exact feasible evals | unique-key evals | best R_phi |
|---|---|---:|---:|---:|---:|---:|---:|
| p89_w2_sa_wide_891101 | SA wide | 891101 | 100.1 | 72,913 | 31,699 | 29,099 | .4189652872167109 |
| p89_w2_struct_891102 | SA struct | 891102 | 100.1 | 131,324 | 30,627 | 27,684 | .4189652872167109 |
| p89_w2_colsa_891103 | column-SA q6 | 891103 | 100.1 | 40,987 | 40,029 | 30,568 | .4189652872167109 |
| p89_w2_ils_wide_891104 | ILS wide | 891104 | 100.3 | 95,282 | 36,315 | 28,697 | .4189652872167109 |
| p89_w2_beam_wide_891105 | beam wide (20×6) | 891105 | 100.1 | 298,268 | 116,439 | 22,264 | .4189652872167109 |
| p89_w2_evo_891106 | evolution (pop 16) | 891106 | 100.1 | 196,307 | 72,697 | 25,618 | .4189652872167109 |
| p89_w2_colsa_q10_891107 | column-SA q10 | 891107 | 100.2 | 39,065 | 38,403 | 30,775 | .4189652872167109 |
| **TOTAL** | | | ~700.9 | **874,146** | **366,209** | **194,705** | baseline |

All seven workers' best float R_phi equals K_ORDER `.4189652872167111`
(best key is an order-equivalent RREF with the same exact value); no worker
found a strict lower state (`new_best_found=false` on every checkpoint);
D was allowed to change on every move (the independent search cache tracks D histograms; archives include D41 and D47 states); best remained baseline. Accepted moves counted
for SA/colSA/ILS/struct = 24,182; beam/evolution do not track acceptance.
Fresh `--tag p89_w2_smoke` 6 s smoke (seed 890999): 9,333 proposals, 3,892
evals, best baseline. Aggregated checkpoint counts:
`outputs/05_deep_wave_checkpoint_summary.json`.

## 5. Exhaustive 3-column neighbourhood — feasibility counts only (not evaluated)

`scripts/07_exhaustive_triples.py --count-only` ->
`outputs/07_triple_counts.json` (12.4 s). All 84 triples of coordinates were
enumerated with exact 171-bit coverage bitsets over the fixed-6-column
uncovered words: **2,321,040 feasible ordered replacement triples** (per
triple min 66, median 5,004, max 150,234). **Evaluation of these states was
not run** because FINALIZE NOW arrived; this is a feasibility count only and
is NOT evidence of no lower state. The full evaluator is in the same script
(`--procs 7`) for a later phase.

## 6. What was NOT found / thresholds

* No candidate below `.4189652872167109784…`; no `R_phi≤0`; R_phi record
  unchanged. Best found = K_ORDER baseline (independent audit).
* n30 record unchanged: `1.365863097384830…` (n21 D7721 + K_ORDER D47 = D
  362887, rank 10), verified additive in `01` and `04`.
* To improve other additive products a new n9 would need
  `R_phi < .41007435185` (n18 = 2·n9), `< .41458173817` (n27 = 3·n9),
  `< .41190351395` (n24 = n15+n9); none approached (best baseline).

## Files

| path | purpose |
|---|---|
| `scripts/n9_lib89.py` | independent n9 evaluator (K_ORDER; D enum/brute, Decimal trie, order DP) |
| `scripts/01_verify_baseline.py` | baseline exact audit 34/34 PASS |
| `scripts/02_exhaustive_colrepl.py` | exhaustive single-/two-column replacements |
| `scripts/03_local_probes.py` | exhaustive edits/shears/scalings/swaps + 30k gauge probes |
| `scripts/04_validate_candidate.py` | reusable new-best validator + n30/product propagation |
| `scripts/05_search89.py` | fresh multi-strategy search engine (SA/colSA/ILS/beam/evo/order/struct) |
| `scripts/06_run_search_wave.sh` | 7-worker fresh-seed wave launcher (seeds 891101..891107) |
| `scripts/07_exhaustive_triples.py` | exhaustive 3-column replacement enumerator (count run only) |
| `outputs/01_verify_baseline.json`, `.log` | baseline evidence |
| `outputs/02_exhaustive_colrepl.json`, `.log` | exhaustive column sweep evidence |
| `outputs/03_local_probes.json`, `.log` | local/random-gauge probe evidence |
| `outputs/04_validate_baseline.json` | validator self-check on K_ORDER |
| `outputs/04_p89_w2_*_state.json`, `outputs/05_*.log` | live per-worker checkpoints (final logs empty at kill) |
| `outputs/05_deep_wave_checkpoint_summary.json` | aggregated wave counts |
| `outputs/07_triple_counts.json` | exhaustive triple feasibility counts |
| `outputs/04_search_p89_w2_smoke.json` | 6 s smoke evidence |
| `submission.json` | machine-readable summary |
