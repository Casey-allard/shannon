# Phase 80 Pod E w1 — D7721 fresh random-gauge structural / column / wide-order search (no strict improvement)

Member: `c7-pod-e/p80-w1`; pod `pod_e_entropy`; Phase 80 (goal round 79); timeline tree `tree-6be26c8968d658d3`; parent `c7-pod-e` (session `81372b86-6149-46dd-814f-1647af38ce10`); plan owner `session-3b6fb96d-2f6f-4999-950e-e571dcf31be5`; no separate task id supplied. Generated 2026-12-22 03:36.

## Result first

- **Baseline verified exact: 31/31 PASS** (`outputs/final/baseline_validation.json`). Canonical n21 D7721 RREF: rank 7, pivots `[0,1,2,3,4,7,11]`, hitting `bad 0 / 823542`, `D=7721`.
  - float `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`.
  - Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`; `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
  - Independent zero-shared crosscheck (`scripts/04b_independent_crosscheck_p76.py`, `audit/own_lib.py`): **9/9 PASS** (`outputs/final/baseline_independent_crosscheck.json`); own MITM D = 7721 equals n21 MITM set; own Decimal80 R_phi/R2 identical.
- **No strict improvement found. No `R_phi <= 0`. No negative R2.** Best exact n21 object remains D7721 baseline; corridor unchanged; no global proof; EOH out of scope.
- **Fresh seeds executed:** `801001-801012` (wave1, 12 workers) and `801901-801908`, `801950-801952` (gauge-orbit check). All are new in Phase80 and disjoint from Phase77 (`76xxxx/77xxxx`) and Phase78 (`781xxx/782xxx`). Seeds `802001-802012` were prepared for wave2 but **not launched**: parent sent FINALIZE NOW after wave1 completed; per instruction search stopped and results persisted.
- **Wave2 not run:** no claim of a second wave.

## Exact tie / hidden-candidate audit

- **Archived structural/column candidates:** top 80 archived rows re-evaluated exactly; every row within `1e-8` of the best archived float (`4` distinct K) was checked with the zero-shared **Decimal110** independent trie (`scripts/62_exact_top_p80.py`): `n_strictly_below_baseline = 0`, all equal baseline to `< 1e-100` (range of `delta R_phi` `[-2e-109, +2e-109]`, `delta R2` `[-3e-109, 0]` at precision 110; these are Decimal rounding residuals, not improvements).
- **New-best check:** none of the 4 noise-level K is strictly below baseline. Representative non-baseline tie `outputs/final/tie_candidate.json` (float `.94689781016812`, `D=7721`, pivots `[0,1,2,3,4,7,11]`) was exact-validated **31/31 PASS** (`tie_validation.json`) and zero-shared crosschecked **9/9 PASS** (`tie_independent_crosscheck.json`); its exact Decimal R_phi/R2 equal baseline (float delta `-8.88e-16` is summation noise).
- **Order-mix hidden candidates:** `02_order_mix.py` states store only the best coordinate order, not K. `scripts/63_order_state_exact.py` reconstructed K for the final best order plus the top 8 archived orders of each of the 3 order states = **27 K**, all feasible, all re-evaluated exactly and at Decimal110 where relevant: **0 strictly below baseline**, all equal baseline to Decimal110 rounding (`max |delta| ~5e-109`). No hidden lower order candidate was found.
- **Next distinct objective:** `R_phi = 0.9497163868949281`, `D=7569`, pivots `[0,1,2,3,4,7,11]` (+0.0028185767 over D7721; found by Phase80 anneal/colsa archives; improves on Phase78's reported next distinct objective `.95009754896…` D7577 but is not a record). Following: `.9512211882` (D7609), `.9513058275` (D7609), `.9520804349` (D7537), `.9525336422` (D7561).

## Search performed (wave1 only: 300 s wall, 12 workers, all exit 0)

Fresh seeds `801001-801012`; pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; single-threaded BLAS per worker.

| Worker (role) | Moves / space | Seed | Counts (exact) |
| :--- | :--- | ---: | :--- |
| `o_evo` (`02_order_mix.py evo`) | wide-order evolution | 801001 | 58,673 order evals; final best order identity; archive min `.9468978101682399` |
| `o_sa` (`02_order_mix.py sa`) | wide-order SA | 801002 | 56,730 evals; final best identity; 0 improvements |
| `o_ils` (`02_order_mix.py ils`) | wide-order ILS | 801003 | 56,852 evals; final best identity |
| `deep_wide` (`13_deep_order.py wide`) | exhaustive 23,367-neighbour wide audit + ILS | 801004 | 57,130 evals; audit 23,367 neighbours, 0 improving (159.59 s) |
| `deep_lahc` (`13_deep_order.py lahc`) | late-acceptance hill climbing | 801005 | 55,301 evals |
| `annealf1` (`03_search_p76.py --gauge --fullgauge --widepolish`) | structural SA: single/double edits, sparse row adds, rank-1 lifts, feasible column replacements, shears, wide kicks, crossover+re-RREF, peer lifts; GL(7,7)×sign×column-perm restarts | 801006 | proposals 1,301; feasible 493; rejected 784; order evals 964; chains 8; peer imports 42; crossover 7 |
| `annealfr1` (same + `--bigkick`) | big-kick structural SA | 801007 | proposals 1,232; feasible 407; rejected 810; order evals 3,467; chains 7; peer imports 49; crossover 6 |
| `colorderf1` (`03_search_p76.py --gauge --fullgauge`) | column-replacement SA + order polish + gauge | 801008 | proposals 1,261; feasible 855; rejected 406; chains 6; peer imports 59 |
| `colsaf1` (`03_search_p76.py --gauge --fullgauge`) | dense column-SA (no order polish) + gauge | 801009 | proposals 1,410; feasible 844; rejected 566; chains 5; peer imports 31 |
| `cfo18` (`43_colfull_offset.py --cols 18,1 --skip-map 18:368`) | exhaustive corrected-feasible column replacement; finishes col18 then samples col1 from 0 | — (deterministic) | 1,149 feasible candidates (317 col18 + 832 col1); 0 improvements |
| `cfo1a` (`--cols 1 --skip-map 1:3000`) | corrected-feasible column replacement, fresh offset | — | 1,228 feasible; 0 improvements |
| `cfo14` (`--cols 14 --skip-map 14:6000`) | corrected-feasible column replacement, fresh offset | — | 1,120 feasible; 0 improvements |

Totals (from `outputs/final/COUNT_SUMMARY.json`):

- **Order evaluations: 289,117** = pure order workers 284,686 (order-mix 172,255 + deep 112,431) + structural order polish 4,431 + colfull polish 0.
- **Structural proposals: 5,204** (anneal/colsa) with **2,599 feasible exact evaluations**, 2,566 rejected; plus **3,497** phase80 single-column replacement candidates, all feasible (`D=7721`-type rank7, hitting checked by construction/overlay; exact R_phi/R2 evaluated).
- **Column replacement coverage incl. Phase78:** Phase80 adds col18 completion (317 + prior 368 = **685/685**) and samples col1 2,060 (of 33,613) and col14 1,120 (of 33,613). Complete columns now `[0,2,4,7,8,9,10,12,13,15,18,20]` = **5,948 feasible candidates** exhausted (0 strict improving); overall tested 9,128 (incl. Phase78's 5,631).
- **Wide order super-neighbourhood audit on D7721:** 23,367 neighbours (210 swap, 420 insertion, 190 reversal, 1,932 block, 2,660 3-cycle, 17,955 double transposition), **0 improving**, completed true.
- **Archive:** `6,096` queue records, `6,040` unique K across states/queues/histories, 12 state files checkpointed under `outputs/states/`, queues `outputs/queue/`, logs `outputs/logs/`.
- Worker `improvements` fields (e.g. 1,797 / 2,319 in order-mix states) are float-noise acceptance triggers near exact ties; exact Decimal110 checks show 0 strict improvements.

## Gauge-orbit verification (`scripts/60_gauge_orbit_check.py`)

Executed with fresh seeds `801901-801908` and `801950-801952`; applied random invertible GL(7,7) row matrices, random sign flips `s_j ∈ {+1,-1}`, and random column permutations to D7721. All 11 transforms: rank 7, staged hitting `bad=0`, signed kernel covariantly equal to transformed baseline D, `|D|=7721`. Max stat difference vs transformed baseline `4.44e-15` (float); pure GL+sign (no perm) identity exact to `<1e-13`; `all_pass=True`. This verifies the fresh-gauge machinery used by `annealf1/fr1/colorderf1/colsaf1` and recorded in `outputs/gauge_orbit_check.json`.

## Interpretation / caveats

- D7721 remains extraordinarily stable under 300 s of fresh-seed search: 289,117 order evaluations (including a full 23,367-neighbour wide audit and fresh ILS/SA/LAHC/evolution basins), 2,599 feasible structural-SA exact evaluations, and 3,497 phase80 corrected-feasible column replacements produced no strict improvement. All float-lower events were exact Decimal110 ties.
- The structural SA with full random gauge explores coordinate-permuted representatives whose starting R_phi is often >1; its value is as a diversified generator-basis/order restart, not isolated proof of neighbourhood completeness.
- This is finite stochastic/local search evidence only. It does not prove D7721 globally optimal for n21 nor anything about Θ(C7); corridor unchanged; EOH out of scope.

## Files

- `README.md`, `submission.json`
- `scripts/`: reused Phase77/78 evaluator stack (`n21_lib.py`, `p73_lib.py`, `p74_lib.py`, `p76_lib.py`, `p74_order.py`, `p74_search_util.py`, `search_util.py`, `tensor_lib.py`, `order_eval.cpp` + `liborder_eval.dylib`, `audit/` zero-shared libs) plus Phase80 additions: `03_search_p76.py` (`--fullgauge` random GL(7,7)×sign×column-perm gauge), `50_run_wave1_p80.sh`, `54_run_wave2_p80.sh` (prepared, not run), `60_gauge_orbit_check.py`, `62_exact_top_p80.py`, `63_order_state_exact.py`, `66_finalize_p80.py`; validators `06_validate_candidate.py`, `04b_independent_crosscheck_p76.py`, `41_collect_p78.py`, `43_colfull_offset.py`, `09_colfull.py`, etc.
- `outputs/final/`: `SUMMARY.md`, `COUNT_SUMMARY.json`, `BEST_ROWS.json`, `FINAL_REPORT.json`, `baseline_validation.json`, `baseline_independent_crosscheck.json`, `tie_candidate.json`, `tie_validation.json`, `tie_independent_crosscheck.json`, `exact_top_final.json`, `exact_top_rows.json`, `order_state_exact.json`.
- `outputs/`: `archive_summary_final.json`, `best_overall.json`, `gauge_orbit_check.json`, `prior_phase78_coverage.json`, `colfeasible_counts_D7721.json`, `colfull_p80w1_*.json`, `wide_audit_wide.json`, `states/`, `queue/`, `logs/`.
- `outputs/logs/_exits_wave1.txt`: all 12 workers exit 0; wave1 `ALL DONE 03:34:01`.

## Reproduce (pinned environment)

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_e_entropy/members/c7-e-w1
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_baseline_candidate.json \
  --out outputs/final/baseline_validation.json --label D7721_baseline --allow-baseline --expected-D 7721
$PY -B -W error scripts/04b_independent_crosscheck_p76.py --candidate outputs/00_baseline_candidate.json \
  --out outputs/final/baseline_independent_crosscheck.json
$PY -B -W error scripts/60_gauge_orbit_check.py
bash scripts/50_run_wave1_p80.sh 300
$PY -B -W error scripts/41_collect_p78.py --tag final
$PY -B -W error scripts/62_exact_top_p80.py
$PY -B -W error scripts/63_order_state_exact.py
$PY -B -W error scripts/66_finalize_p80.py
```

No strict improvement; best exact n21 candidate remains D7721 baseline. No `R_phi <= 0`. No global proof. Corridor unchanged.
