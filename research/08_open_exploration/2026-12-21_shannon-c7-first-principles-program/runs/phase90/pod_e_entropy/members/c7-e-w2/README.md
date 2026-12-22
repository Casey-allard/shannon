# Phase 90 — Pod E — member c7-e-w2 (independent baseline audit + exhaustive/local probes + full-budget fresh deep search + constructive multi-column/structural moves)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work is under `runs/phase90/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no global proof; EOH out of scope.

## HEADLINE — no n9 candidate below K_ORDER `.4189652872167109784…`; no R_phi≤0; record unchanged

Baseline `K_ORDER` is independently verified exact (34/34 checks PASS; Decimal180 matches the brief; D47 via RREF enum == direct `3^9` brute; bad 0/342; rank3 piv[0,2,4]; order-DP identity optimum 120 orders). No strictly lower n9 state (and no R_phi≤0) was found by:

* exhaustive single-column (3,087 raw → 286 feasible hitting → 134 new keys) and
  exhaustive **two-column** (1,052,676 rep pairs → 17,660 feasible hitting → 16,643 new keys) sweeps — **0 below**;
* exhaustive local probes: single-entry 162, two-entry 12,636, shears 432, scalings 45,
  swaps 36, and 30,000 fresh-seed random-gauge GL(3,7) perturbations — **0 below**;
* an **8-worker full-budget (420 s each; 3,360 worker-seconds, none cut short)
  fresh-seed deep wave** seeds **900101..900108**: SA, struct/random-gauge SA,
  column-SA, ILS, beam, evolution, polish, order — **4,312,648 proposals,
  1,980,920 exact feasible-rank3-hitting evals, 834,270 unique-key evals**,
  all workers' best = baseline `.4189652872167109` (float64), new_best false;
* constructive **3/4/5-column** replacements (fresh seed 900601; 10,000 hitting
  states each, 32,836 total evals incl. deeper structural) — **0 below**,
  242 near-band exact Decimal80 checks all ties;
* exhaustive **3-column** evaluation of the 66/84 triples whose feasibility is
  ≤50,000 (320,664 ordered feasible → 320,598 new exact evals) — **0 below**, 41 float ties;
* independent peer poll (49 peer JSON files, 2,373 unique candidate RREFs, all rank3/bad0/342) — **0 strictly lower**; peer best = baseline.

**Any new-best validation was therefore not needed; no lower n9 candidate exists in this member's outputs.** The record remains `K_ORDER` D47 rank3 bad0/342 `R_phi=.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720`. Since no lower n9 exists, n30/n48/n51 additivity/propagation checks all keep the current records unchanged (validator confirms deltas exactly zero at Decimal180 precision).

## 1. Independent exact baseline verification

`scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (**PASS, 34/34 checks, 0.46 s**).

* `K_ORDER = [[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`
  canonical RREF over F7, rank 3, pivots `[0,2,4]`, sha16 `f6cf1b9ffa37d333`.
* Hitting: direct all-342-nonzero-word enumeration gives **bad 0/342**, hit histogram
  `{1:66,2:106,3:98,4:54,5:14,6:4}`; 342-bit mask union also bad 0.
* D: 47 rows; RREF free-column enumeration set == direct all-`3^9` signed-vector brute set;
  weight histogram `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`; digest
  `e2ca55b357aa68ffcf76bd24ddf4fb5a8477e285f610807021c26c27114661bc` reproduced.
* Decimal180 R_phi equals the brief token digit-for-digit; `R2=.14275656579235101056…>0`,
  `R_J=.08720945371309407824…>0`, `R_full=-.12452324283567854874…<0`, `Hminus-L=.88210390611135657…`.
* Order DP over all 9! coordinate orders: minimum R_phi = identity order; **120 optimal orders**.

`scripts/04_validate_candidate.py` baseline self-check → `outputs/04_validate_baseline.json`:
`is_rref_rank3=true, pivots=[0,2,4], hitting_bad_direct=0, hitting_bad_mask=0, D=47, D_brute=47,
D_set_equal_brute=true, D_digest=e2ca55…, strictly_below_baseline_Rphi=false, R_phi_positive=true,
R2_positive=true`; n30 current record matches within 1e-150; n48/n51 record deltas are exactly `0E-100`
(baseline == record); other additive product thresholds not approached. The validator is reused for exact
candidate validation and now reports n30/n48/n51 propagation with authoritative full-precision additive records.

## 2. Exhaustive single- and two-column replacements

`scripts/02_exhaustive_colrepl.py` → `outputs/02_exhaustive_colrepl.json` (56.32 s):

* **Single-column:** 9×343 = 3,087 raw vectors → **286** raw feasible hitting → 135 unique canonical
  states feasible (incl. baseline) → **134 new keys** → **0 float below baseline**, 0 ties; best nontrivial
  `.4372242859421427` (D47).
* **Two-column:** 36 pairs × 171² = **1,052,676** canonical rep pairs → **17,660** feasible hitting pairs →
  16,687 unique states feasible → **16,643 new RREF keys** → **0 below baseline by >1e-11**,
  11 float ties within 1e-12; near-band entries Decimal100-checked; best = baseline `.4189652872167109` (D47).

## 3. Exhaustive local edits + fresh random-gauge probes

`scripts/03_local_probes.py` → `outputs/03_local_probes.json` (fresh seed **900301**, 12.95 s). All best
nontrivial ties Decimal100-checked (`delta_R_phi` = `0E-129` or higher):

| probe | proposals | hitting rank3 | unique feasible states | below baseline | ties | best nontrivial |
|---|---:|---:|---:|---:|---:|---|
| single-entry edits (RREF) | 162 | 46 | 41 | 0 | 1 | .4372242859421427 |
| single-entry edits (canon state) | 162 | 46 | 41 | 0 | 1 | .4372242859421427 |
| two-entry edits | 12,636 | 1,045 | 767 | 0 | 2 | .4189652872167109 (exact tie) |
| column shears | 432 | 130 | 49 | 0 | 1 | .4372242859421427 |
| column scalings | 45 | 9 | 1 (=baseline) | 0 | 1 | baseline |
| coordinate swaps | 36 | 36 | 36 | 0 | 10 | exact tie |
| random-gauge GL(3,7) probes | 30,000 | 1,330 | 1,285 | 0 | 65 | exact tie |

Random-gauge breakdown (seed 900301): 7,468 single-entry, 7,459 two-entry, 7,531 sparse row-lift,
7,542 row-replace; all after fresh GL(3,7) gauge; best nontrivial exact Decimal tie `delta=0E-129`.

## 4. Full-budget fresh deep multi-strategy search wave (8 × 420 s)

`scripts/05_search90.py` (adapted Phase89 w2 engine; new Phase90 `polish` strategy = exhaustive
single-column steepest-descent sweeps to a 1-column local optimum followed by kicks/multi-column/
random-gauge perturbations; `order` = order-SA interleaved 30% wide structural/column moves; wide/struct
include random GL(3,7)-gauge row perturbations, shears, scalings, multi-column exact-cover, crossover,
random-gauge restarts). State = canonical sign-quotiented columns; hitting via 342-bit masks; rank3 via
RREF; every move allows D to change freely (observed D 27..55 in every worker). Checkpoint every 20 s.
Launched by `scripts/06_run_search_wave.sh 420` with fresh seeds **900101..900108**. All 8 workers ran
the full 420 s to completion.

| worker | strategy | seed | elapsed s | proposals | exact evals | accepted | unique evals | D seen | best R_phi |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| p90_w2_sa_wide_900101 | SA wide | 900101 | 420.01 | 276,996 | 126,163 | 22,388 | 110,415 | 27–55 | .4189652872167109 |
| p90_w2_struct_900102 | struct SA | 900102 | 420.05 | 490,281 | 119,370 | 24,034 | 105,034 | 27–55 | .4189652872167109 |
| p90_w2_colsa_900103 | column-SA q8 | 900103 | 420.00 | 186,259 | 182,985 | 7,916 | 115,568 | 27–55 | .4189652872167109 |
| p90_w2_ils_wide_900104 | ILS wide | 900104 | 420.05 | 374,557 | 142,203 | 7,883 | 108,450 | 27–55 | .4189652872167109 |
| p90_w2_beam_wide_900105 | beam 24×6 | 900105 | 420.00 | 1,538,299 | 598,543 | — | 73,563 | 27–55 | .4189652872167109 |
| p90_w2_evo_900106 | evolution pop20 | 900106 | 420.00 | 925,996 | 329,615 | — | 91,279 | 27–55 | .4189652872167109 |
| p90_w2_polish_900107 | polish (1-col descent+kick) | 900107 | 420.04 | 307,932 | 307,932 | 3,105 | 113,388 | 27–55 | .4189652872167109 |
| p90_w2_order_900108 | order+wide hybrid | 900108 | 420.00 | 212,328 | 174,109 | 54,854 | 116,573 | 27–55 | .4189652872167109 |
| **TOTAL** | | | **3,360.2** | **4,312,648** | **1,980,920** | **120,180** | **834,270** | 27–55 | baseline |

All 8 workers' best key is the baseline RREF key and best float R_phi = baseline
`.4189652872167109` (the canonical-state sign-quotient evaluator rounds the exact value one ulp
below the raw-RREF float `.4189652872167111`; both Decimal-converge to the same 180-digit value);
`new_best_found=false` on every worker. Decimal near-band archive checks: 25 each for beam/evo/ils/polish/struct,
8 for order, 0 for sa/colsa; all strict_lower_count 0 (checked = exact_tie_count, near_higher 0).
D_hist_top for all workers spans D 27–55 (13 distinct D values).

## 5. Constructive multi-column + deeper structural moves

`scripts/08_constructive_multi90.py` → `outputs/08_constructive_multi90.json` (fresh seed **900601**,
230.85 s; 26,698 combined unique keys). k-column constructive: pick k columns, random/feasible first
k−1, last exactly from residual covering reps; deeper structural: fresh GL(3,7) gauge then 3-entry /
2-row sparse rewrites / row-replace+entry / two row replacements. Every state evaluated exact RREF→D→trie;
all near-band (float ≤ baseline+1e-9) states Decimal80-checked.

| stage | attempts | hitting evals | unique new evals | below baseline | decimal near-band checked | decimal strict lower | D range |
|---|---:|---:|---:|---:|---:|---:|---|
| constructive 3-column | 24,170 | 10,000 | 6,868 | 0 | 205 (all exact ties) | 0 | 27–55 |
| constructive 4-column | 35,864 | 10,000 | 8,986 | 0 | 30 (all exact ties) | 0 | 27–55 |
| constructive 5-column | 51,413 | 10,000 | 9,797 | 0 | 7 (all exact ties) | 0 | 27–55 |
| deeper structural gauge | 600,000 | 2,836 | 2,826 | 0 | 37 (all exact ties) | 0 | 27–53 |

Overall best = baseline `.4189652872167109`; `overall_new_best_found=false`, `overall_decimal_lower=false`.

## 6. Exhaustive 3-column feasibility + exhaustive evaluation band

`scripts/07_exhaustive_triples.py` → `outputs/07_triple_counts.json` (16.04 s, count-only):
all 84 coordinate triples enumerated with exact 171-bit coverage bitsets → **2,321,040** feasible
ordered replacement triples (per-triple min 66, median 5,004, max 150,234).

Phase90 adds exact evaluation of a feasibility band:
* `outputs/07_exhaustive_triples_lowfeas.json`: all 26 triples with ≤2,000 feasible ordered triples —
  17,886 raw feasible → **17,860 new exact evals**, **0 below**, 7 float ties (6.43 s).
* `outputs/07_exhaustive_triples_le50000.json`: all 66 triples with ≤50,000 feasible ordered triples —
  320,664 raw feasible → **320,598 new exact evals**, **0 below**, 41 float ties, best nontrivial
  `.4189652872167109` D47 (105.29 s). This covers 320,664 / 2,321,040 = 13.8% of the ordered feasible
  triple space; the remaining 18 triples (>50k feasible each, up to 150,234) were count-enumerated
  and randomly sampled by the constructive stage above, **not** exhaustively evaluated.

## 7. Peer poll (K_ORDER + peer best)

`scripts/09_poll_peers90.py` → `outputs/09_peer_poll.json`: recursively scans all peer JSON outputs under
`phase90/pod_e_entropy/members/` and independently evaluates every extracted 3×9 RREF / 9-column state.
Final poll (1.91 s): **49 peer files, 4,285 raw keys seen, 2,373 unique candidate RREFs, all 2,373 rank3,
all hitting bad0/342, 0 strictly lower**; top = baseline `.4189652872167109` D47. Numeric R_phi claim
scan: 12,727 claims, min `.4189652872167109`, 0 below baseline. Earlier polls during the wave (17→20→40→49
files) likewise found 0 lower. Hence peer best = baseline; no lower peer candidate existed to seed around.

## 8. What was NOT found / propagation thresholds

* No candidate below `.4189652872167109784…`; no `R_phi≤0`; R_phi record unchanged.
* n30 unchanged: `1.3658630973848301868890…` (n21 D7721 ⊕ K_ORDER D47 = D362887, rank10); validator baseline
  reproduces the record (|delta|<1e-150).
* n48 unchanged: `2.1860118010448583527…` (D=750,813,203, rank16; baseline validator delta `0E-100`).
* n51 unchanged: `2.3127609075529493954…` (D=2,801,850,527, rank17; baseline validator delta `0E-100`).
* Additive improvement thresholds for a new n9: `R_phi < .41007435185` (n18=2·n9),
  `< .41458173817` (n27=3·n9), `< .41190351395` (n24=n15+n9); none approached (best baseline).
* Caveats: (i) the exhaustive 3-column evaluation covers only the ≤50k-feasible 66/84 triples; (ii) the
  search is randomized and not a proof that no lower n9 state exists anywhere; (iii) all outputs are
  members/c7-e-w2 only.

## Files

| path | purpose |
|---|---|
| `scripts/n9_lib89.py` | independent n9 evaluator (reused from Phase89 w2; K_ORDER; D enum/brute, Decimal trie, order DP) |
| `scripts/01_verify_baseline.py` | baseline exact audit 34/34 PASS |
| `scripts/02_exhaustive_colrepl.py` | exhaustive single-/two-column replacements |
| `scripts/03_local_probes.py` | exhaustive edits/shears/scalings/swaps + 30k fresh-gauge probes (seed 900301) |
| `scripts/04_validate_candidate.py` | reusable new-best validator + n30/n48/n51/product propagation |
| `scripts/05_search90.py` | fresh multi-strategy search engine (SA/colSA/ILS/beam/evo/polish/order/struct) |
| `scripts/06_run_search_wave.sh` | 8-worker fresh-seed full-420s wave launcher (seeds 900101..900108) |
| `scripts/07_exhaustive_triples.py` | exhaustive 3-column feasibility counter + feasibility-band evaluator |
| `scripts/08_constructive_multi90.py` | constructive 3/4/5-column + deeper structural gauge probes (seed 900601) |
| `scripts/09_poll_peers90.py` | independent peer candidate poll/evaluator |
| `scripts/10_finalize90.py` | aggregation → `outputs/10_summary.json` |
| `outputs/01_verify_baseline.json`, `.log` | baseline evidence |
| `outputs/02_exhaustive_colrepl.json`, `.log` | exhaustive column sweep evidence |
| `outputs/03_local_probes.json`, `.log` | local/random-gauge probe evidence |
| `outputs/04_validate_baseline.json`, `.log` | validator self-check on K_ORDER |
| `outputs/04_p90_w2_*_state.json`, `outputs/04_search_p90_w2_*.json`, `outputs/05_*.log` | live checkpoints + final per-worker results (8 workers) |
| `outputs/07_triple_counts.json`, `.log` | exhaustive triple feasibility counts |
| `outputs/07_exhaustive_triples_lowfeas.json`, `07_exhaustive_triples_le50000.json`, logs | exhaustive 3-column evaluations |
| `outputs/08_constructive_multi90.json`, `.log` | constructive/structural evidence |
| `outputs/09_peer_poll.json`, `.log` | peer poll evidence |
| `outputs/10_summary.json` | machine-readable aggregate summary |
| `submission.json` | machine-readable member submission |
