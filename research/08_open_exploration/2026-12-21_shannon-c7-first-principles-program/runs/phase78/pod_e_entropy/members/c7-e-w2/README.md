# c7-pod-e/p78-w2 -- Phase 78 independent deep structural/order/gauge search from D7721

**Member:** `c7-pod-e/p78-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase78/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed finite multi-wave structural column-SAX/colfull/single-entry+shear exact sweep/random-gauge lifts/anneal/evolution/order search and independent exact validation. NOT a global-optimality/all-n proof; corridor unchanged.

## Headline

- **D7721 baseline independently verified exactly:** `01_baseline_verification.json` **38/38 PASS** and `01_validation_baseline_D7721.json` **31/31 PASS**: rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542**, `D = 7721`, `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
- **NO strict improvement over D7721 `R_phi = 0.9468978101681209` was found. Record holds. No `R_phi <= 0`.**
- **Exact Decimal160 audit** of all near-baseline records (`outputs/exact_audit.json`): 37 distinct kernel D sets (all `|D|=7721`, same weight histogram) across 240 near-baseline records. Classification: **strict R_phi lower = 0**, **exact R_phi+R2 ties = 33**, **R_phi tie + R2 lower = 4**, R_phi tie + R2 higher = 0, worse = 0. The float `.9468978101681191` appearing as "best" in queues is **summation-order noise** (baseline `.9468978101681209`); Decimal160 shows exact equality to all 155 printed digits for the tie codes.
- **Own wave1 structural tie code K9** (`outputs/00_tie_best_overall.json`; found by `anneal1`/also by peer colfull; one-entry change row4 col9 5->2): independently validated **31/31 PASS** (`02_validation_own_tie_K9.json`). Different D set from baseline (2069 common, 11304 symmetric difference), same `|D|=7721`, same weight histogram, **exact Decimal160 tie in R_phi and R2** — not an R_phi record.
- **Peer alternate-order candidate (pod_s_spectral w2) independently validated 31/31 PASS** (`02_validation_peer_R2better.json`; `outputs/00_peer_order_candidate_R2.json`, pivots [0,1,2,3,4,7,9]): `R_phi = 0.9468978101681209` **exact tie**, `R2 = 0.6032225582098114` **lower by 0.000356448986880877** (genuine secondary R2 improvement), `R_J = 0.4177572119258315` higher by .0015883 (tradeoff), `R_full = -0.46817531913866617` same, `D = 7721`, bad 0. Not an R_phi record.
- **Wide order-neighborhood audit**: 820 neighbours (210 swaps + 420 insertions + 190 reversals) around D7721 identity order — **0 improving** under 1e-13; around peer R2 candidate — **0 improving**. Both strict local optima under the wide 820-neighbourhood.
- Note on peer w3's `03_shear.json`: its `all_checks_ok=False` D-transport bug produced spurious low values (e.g. shear [0,2,1] reported D 6341/R_phi .9098); our independent exact evaluation gives true D 7885/R_phi 1.004479 (worse). No genuine lower from those candidates.

## Exact record rows (D7721 baseline, unchanged record)

```
[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2]
[0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0]
[0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5]
[0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0]
[0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0]
[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]
```

| quantity | value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,7,11]` |
| hitting | staged 0; independent brute 0 / 823542 |
| D | 7721 |
| `R_phi` | `0.9468978101681209` (Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624`) |
| `R2` | `0.6035790071966929` (Decimal80 `0.6035790071966915026059550303387601813681540874876171683895709524225976`) |
| `R_J` / `R_full` | `0.4161688672918826` / `-0.46817531913866617` |
| Z / E_a / target / C_full | `7.832192218161073` / `7.4952505068511135` / `4.4136727443008965` / `0.019341592981391726` |

## Search executed (3 waves; all finite, checkpointed under `outputs/states/`, `outputs/queue/`, `outputs/history/`)

- **Wave1 (200 s, 15 workers)**: order ILS/evo (02_order_mix), wide order audit + ILS2 (13_deep_order on D7721), random-gauge colorder SA x2 and random-gauge wide-polish anneal with big kicks (03_search_p78g), colsa + anneal (03_search_p77), single-entry+shear sweep (08), colfull exhaustive for small cols (12,4,9,15,8,13,7 complete; 10 partial) and partial big cols 1/14/19, peer poll (372 peer matrices exact-evaluated).
- **Wave2 (140 s, 12 workers)**: exact shear sweep shards, exact single-entry sweep, colfull shards for cols 0/20, colfull for 10/2/18, and random-gauge colorder/anneal/colsa + wide order seeded from the peer R2-better alternate-order candidate.
- **Wave3 (120 s, 10 workers)**: completion of exact shear/single sweeps, colfull completion for cols 2,18 and remainder of 10, plus two continuation gauge/anneal workers from D7721.
- **Collector / exact audit**: `07_collect_best.py` (float best only; K9 tie), `12_exact_audit.py` at Decimal160 (distinguishes ties from strict improvements), `15_order_neighborhood_audit_p78.py`.

### Counts (aggregated from logs/states/JSON summaries; see `outputs/final_summary.json`)
- Structural workers (10 logs; proposals/feasible_evals/order_evals/chains/etc.): `{"proposals": 7641, "feasible_evals": 3957, "rejected": 3646, "order_evals": 7716, "chains": 36, "repairs": 654, "repair_failed": 649, "peer_imports": 333, "accepted": 350, "crossover": 13, "best_hitting_checks": 1, "improved": 10, "repair_ok": 5, "improvements": 5}`
- Order-only workers: `{"order_evals": 124531}` (state cross-check `{"order_evals": 124531, "improvements": 1818, "restarts": 0, "beam_expansions": 0, "beam_levels": 0}`)
- Exact shear/single sweep (sweep13): `{"proposals": 3557, "infeasible": 1802, "rank_fail": 0, "feasible": 1755, "order_evals": 0, "improvements": 0}`
- Colfull (09): `{"proposals": 1107, "feasible": 1107, "rank_fail": 0, "order_evals": 9262, "improvements": 0}`
- Colfull shards (14): `{"proposals": 3007, "feasible": 3007, "rank_fail": 0, "order_evals": 0, "improvements": 0, "skipped_other_shards": 2618}`
- Single sweep 08 (partial, wave1): `{"proposals": 478, "infeasible": 282, "rank_fail": 0, "feasible": 196, "order_evals": 8420, "improvements": 0}`
- Peer poll: `{"n_exact_evaluated": 372, "evals": 372, "best_peer_R_phi": 0.9468978101681191}`

### Colfull coverage (our w2 shards; only cols with a shard/summary present)

| col | tested | total | complete |
|---|---:|---:|---|
| 0 | 690 | 2057 | no |
| 1 | 310 | 33613 | no |
| 2 | 587 | 587 | yes |
| 4 | 3 | 3 | yes |
| 7 | 97 | 97 | yes |
| 8 | 27 | 27 | yes |
| 9 | 3 | 3 | yes |
| 10 | 391 | 391 | yes |
| 12 | 1 | 1 | yes |
| 13 | 27 | 27 | yes |
| 14 | 307 | 33613 | no |
| 15 | 13 | 13 | yes |
| 18 | 685 | 685 | yes |
| 19 | 307 | 33613 | no |
| 20 | 654 | 2057 | no |

Large columns 1, 14, 19 remain partial (~310/33613 each); cols 0,20 partial; cols 3,5,6,11,16,17 not exhausted. Cols 12,4,9,15,8,13,7,10,2,18 are complete subject to shard completion in `final_summary.json` (col10 tested count 403 includes 12 duplicate evals across overlapping runs; unique coverage is 391).

## Reproduction

```bash
cd runs/phase78/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p77.py                    # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_baseline_D7721.json --out outputs/01_validation_baseline_D7721.json --allow-equal --expected-d 7721   # 31/31 PASS
bash scripts/40_run_wave1_p78.sh 200
bash scripts/41_run_wave2_p78.sh 140
bash scripts/42_run_wave3_p78.sh 120
$PY -B -W error scripts/07_collect_best.py --filter 0.9470
$PY -B -W error scripts/12_exact_audit.py --prec 160
$PY -B -W error scripts/16_finalize_p78.py
```

## Caveats

- Finite stochastic search under heavy shared-machine load (load average ~50); no global optimality or all-n claim.
- `R_phi` remains positive (`0.9468978101681209`); no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
- Multiple structurally distinct D sets are exact ties in R_phi/R2 at Decimal160; float64 comparison at ~1e-13/1e-15 is summation-order noise and must not be reported as a record.
- Peer w3's apparent shear improvements were due to its own failed D-transport check (`all_checks_ok=False`); independent exact evaluation refutes them.
- R2-better alternate order is a peer (pod_s w2) candidate, independently validated here; R_J is worse (higher), so not Pareto-dominating in all metrics and not an R_phi record.
