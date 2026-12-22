# c7-pod-e/p80-w2 -- Phase 80 independent fresh random-gauge structural/column/order search from D7721

**Member:** `c7-pod-e/p80-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase80/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** finite multi-worker fresh-seed search completed (wave2 stopped early at parent FINALIZE request) with independent exact validation and Decimal160 audits. NOT a global-optimality/all-n proof; corridor unchanged.

## Headline

- **D7721 baseline independently verified exactly:** `01_baseline_verification.json` **38/38 PASS** and `01_validation_baseline_D7721.json` **31/31 PASS**: rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542**, `D = 7721`, `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
- **NO strict improvement over D7721 `R_phi = 0.9468978101681209` and NO `R_phi <= 0` found.** Record holds.
- **Exact Decimal160 audit** (`outputs/exact_audit.json`): **10 distinct kernel D sets** across **54 near-baseline records**; class counts **{"EXACT_TIE_RPHI_R2": 9, "RPHI_TIE_R2_LOWER": 1}**: strict R_phi lower = **0**, exact R_phi+R2 ties = **9**, R_phi tie + R2 lower = **1**, R_phi tie + R2 higher = **0**, worse = **0**. All non-baseline D sets are exact ties at precision (deltas ~1e-159..1e-100 rounding). The float `.9468978101681191` seen as best is **summation-order noise**, not a record.
- **Order-only candidate exact Decimal160 audit** (`outputs/order_exact_audit.json`): **13 order candidates** (from o_ils/o_evo archive top orders and the wide-820 best neighbour) collapse to **12 distinct D sets**; class counts **{"RPHI_TIE_R2_HIGHER": 7, "EXACT_TIE_RPHI_R2": 5}**, strict R_phi lower = **0**. Float `.94689781016812` / fast `.9468978101682399` are also exact Decimal160 ties (not improvements).
- **R2-lower tie remains the peer pod_s alternate order** (`D_key` in exact audit, pivots [0,1,2,3,4,7,9]): `R_phi` exact tie, `R2` lower by `.0003564489868808772125...`; listed in `outputs/near_baseline_candidates.json` for independent audit. Not an R_phi record.
- **Wide order-neighbourhood audit**: 820 neighbours (210 swaps + 420 insertions + 190 reversals) around D7721 identity order — **0 improving** under 1e-13 (`base .9468978101682843`, `best_neighbour .9468978101682399`, both float noise; exact Decimal160 tie). Strict local optimum.
- **Peer poll (w1 + all phase80 members)**: **417** peer matrices exact-evaluated; best peer float `0.9468978101681191` (`D=7721`); `improved_vs_baseline=False`; peak peer matrices no better than the baseline up to rounding tie.

## Exact baseline rows (D7721, unchanged record)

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
| hitting | staged 0; independent int16 brute 0 / 823542; w3 projective brute 0 |
| D | 7721 (MITM == 3^14 free-variable enumeration == w3 MITM; splits 8..13 equal) |
| `R_phi` | `0.9468978101681209` (Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624`) |
| `R2` | `0.6035790071966929` (Decimal80 `0.6035790071966915026059550303387601813681540874876171683895709524225976`) |
| `R_J` / `R_full` | `0.4161688672918826` / `-0.46817531913866617` |
| Z / E_a / target / C_full | `7.832192218161073` / `7.4952505068511135` / `4.4136727443008965` / `0.019341592981391726` |

## Fresh seed provenance (`outputs/seed_provenance.json`)

- Fresh seed block **801001-801040**, disjoint from **137** prior seed literals scanned across phase70-80 pod_e and phase80 pod_s/pod_v scripts; **collisions = {}**.
- Phase77 seeds `761001, 763003-769009`; Phase78 seeds `782001-782010, 783001-783002, 784001-784002`; record-discovery blocks 771xxx-781xxx all excluded.
- Seeds used: wave1 `801001-801012`; wave2 `801013-801018, 801021` (wave2 stopped early).

## Search executed

### Wave1 (200 s, 13 workers; fresh seeds 801001-801012; `outputs/logs/_launch_wave1.txt`, all exit 0)
- Order-space: `o_ils` (02_order_mix ils), `o_evo` (02_order_mix evo), `o_wide` (13_deep_order wide: full 820-wide sweep + ILS), `o_ils2`, `o_lahc`, `o_evo2` (13_deep_order). Total order evals (state cross-check) = **210043** plus structural order-polish evals **1040**.
- Random-gauge structural: `g_colord1`/`g_colord2` (03_search_p78g colorderg with `--gauge --widepolish`), `g_anneal1`/`g_annealg` (03_search_p78g anneal1 with `--gauge --widepolish --bigkick --wide-thresh 0.012`), `p_colorder1`/`p_colsa1` (03_search_p77 colorder/colsa with wide-order adjacent polish). Moves included single/multi-entry edits, shears, feasible column replacements, sparse row adds, wide-kick repairs, crossover+re-RREF, and column-permutation gauge restarts. (Row GL(7,7) and sign gauges are code/hitting-equivalent symmetries; the `--gauge` flag permutes the 21 coordinate columns before each SA chain.)
- Peer poller: `04_peer_poll.py --seconds 214 --interval 8 --filter 0.955`, scanning phase80 members/pods.

### Wave2 (planned 150 s; stopped at ~45 s on parent FINALIZE; fresh seeds 801013-801021)
- Peer-lift from `outputs/peer_poll/best_peer_candidate.json` (w1 poll best float `.9468978101681191`, D7721) with `l_colord1`, `l_anneal1`, `l_wide`; peer-lift from R2-better alternate-order candidate (`l_colord_r2`); continuation `c_colord1`, `c_anneal1`, `c_colsa1`, `c_lahc`, `c_evo2`; colfull shards `cf0_rem_a/b` (tstart 690), `cf20_rem_a/b` (tstart 650), `cf3_a` (tend 2500). All stopped cleanly; partial states/queues retained.

### Counts (aggregated; see `outputs/final_summary.json`)
- Structural workers (12 logs; partial wave2): `{"accepted": 181, "best_hitting_checks": 2, "chains": 28, "crossover": 5, "feasible_evals": 2772, "improved": 10, "improvements": 2, "order_evals": 1040, "peer_imports": 597, "proposals": 5248, "rejected": 2471, "repair_failed": 323, "repair_ok": 2, "repairs": 325}`
- Order-only workers (9 state files): `{"beam_expansions": 0, "beam_levels": 0, "improvements": 2418, "order_evals": 210043, "restarts": 0}`
- Colfull wave2 partial (logs only; JSON not written before stop): `{"feasible": 285, "improvements": 0, "order_evals": 0, "proposals": 285, "rank_fail": 0}`
- Peer poll: `{"best_peer_D": 7721, "best_peer_R_phi": 0.9468978101681191, "evals": 417, "improved_vs_baseline": false, "n_exact_evaluated": 417, "seen_matrices": 417}`
- Collector `07_collect_best.py --filter 0.9470`: `{"delta_vs_brief": -1.7763568394002505e-15, "elapsed_sec": 3.79, "n_exact_below_filter": 10, "n_exact_fail": 0, "n_exact_reevaluated": 10, "n_records_collected": 4032, "n_unique_rref": 3383}`

### Colfull wave2 continuation progress (partial; phase78 frontier was col0 t~690, col20 t~650)

| worker | col | t/total | counts | complete |
|---|---|---|---|---|
| cf0_rem_a | col 0 | 837/2057 | {"feasible": 74, "improvements": 0, "order_evals": 0, "proposals": 74, "rank_fail": 0, "skipped_other_shards": 73} | False |
| cf0_rem_b | col 0 | 834/2057 | {"feasible": 72, "improvements": 0, "order_evals": 0, "proposals": 72, "rank_fail": 0, "skipped_other_shards": 72} | False |
| cf20_rem_a | col 20 | 789/2057 | {"feasible": 70, "improvements": 0, "order_evals": 0, "proposals": 70, "rank_fail": 0, "skipped_other_shards": 69} | False |
| cf20_rem_b | col 20 | 720/2057 | {"feasible": 35, "improvements": 0, "order_evals": 0, "proposals": 35, "rank_fail": 0, "skipped_other_shards": 35} | False |
| cf3_a | col 3 | 67/67227 | {"feasible": 34, "improvements": 0, "order_evals": 0, "proposals": 34, "rank_fail": 0, "skipped_other_shards": 33} | False |

## Exact Decimal160 audit of near-baseline records (`outputs/exact_audit.json`, `outputs/near_baseline_candidates.json`)

| D_key | baseline D? | D | pivots | status | R_phi_float | R2_float | delta_Rphi (dec) | delta_R2 (dec) | records |
|---|---|---|---|---|---|---|---|---|---|
| 77b101868f27bbbf | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -1e-159 | 0e-159 | 6 |
| 4f4b5834188ec8a6 | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -1e-159 | 0e-159 | 1 |
| 9296c650c67840b9 | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -1e-159 | -1e-159 | 13 |
| b68bb18137b392f4 | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -1e-159 | 0e-159 | 1 |
| bcce8e01f65b65e5 | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -2e-159 | -1e-159 | 9 |
| 7b326633af39bcfe | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | -3e-159 | -1e-159 | 1 |
| 6952b67e62cae59a | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 0e-159 | 0e-159 | 8 |
| fc78ac40fdcc8197 | no | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 0e-159 | 0e-159 | 1 |
| 27f1fa59d5934c7f | yes | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 0e-159 | 0e-159 | 13 |
| 2dfae24ef220956f | no | 7721 | [0, 1, 2, 3, 4, 7, 9] | RPHI_TIE_R2_LOWER | 0.9468978101681192 | 0.6032225582098106 | 0e-159 | -0.00035644898688087721253 | 1 |

Tolerance = 10^-80 at precision 160; values printed to 100 decimals. All non-baseline groups are exact ties within precision; they differ from baseline as kernels but have identical |D|=7721 and weight histogram and identical Decimal R_phi/R2 to 159 digits. The R2-lower group is the peer alternate order (pivots [0,1,2,3,4,7,9]).

## Exact Decimal160 audit of order candidates (`outputs/order_exact_audit.json`)

| D_key | D | pivots | status | R_phi_float | R2_float | delta_Rphi (dec) | delta_R2 (dec) | n orders |
|---|---|---|---|---|---|---|---|---|
| 6446e8aa8f84126e | 7721 | [0, 1, 2, 3, 4, 7, 12] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -1.4e-158 | 0.000109778634418515827778 | 1 |
| 15b43badec139ed0 | 7721 | [0, 1, 2, 3, 4, 7, 11] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -1.4e-158 | 0.000109778634418515827778 | 1 |
| 04e580c3ae49b74a | 7721 | [0, 1, 2, 3, 4, 7, 12] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -1.4e-158 | 0.000109778634418515827778 | 1 |
| 44c61ae418d5d818 | 7721 | [0, 1, 2, 3, 4, 7, 11] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -2.1e-158 | 0.000109778634418515827778 | 1 |
| 6eb33af2447657df | 7721 | [0, 1, 2, 3, 4, 7, 12] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -2.1e-158 | 0.000109778634418515827778 | 1 |
| b1dd5375a63216cb | 7721 | [0, 1, 2, 3, 4, 7, 12] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -2.1e-158 | 0.000109778634418515827778 | 1 |
| 5528df9cda996a38 | 7721 | [0, 1, 2, 3, 4, 7, 11] | RPHI_TIE_R2_HIGHER | 0.9468978101681192 | 0.60368878583111 | -2.1e-158 | 0.000109778634418515827778 | 1 |
| 0f6253eb95dd2931 | 7721 | [0, 1, 2, 3, 4, 7, 9] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 0e-159 | 3e-159 | 1 |
| 27f1fa59d5934c7f | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 0e-159 | 0e-159 | 2 |
| 25ebce97063fcb10 | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 9e-159 | 1.0e-158 | 1 |
| b24e74cff8f19c62 | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 9e-159 | 1.0e-158 | 1 |
| 7d57f60e518ff661 | 7721 | [0, 1, 2, 3, 4, 7, 11] | EXACT_TIE_RPHI_R2 | 0.9468978101681192 | 0.6035790071966916 | 9e-159 | 1.0e-158 | 1 |

## Wide order-neighbour audit (`outputs/order_neighborhood_audit_D7721.json`)

- 820 neighbours (210 swaps + 420 insertions + 190 reversals), **improving = 0** at tol 1e-13; `identity_fast_R_phi = 0.9468978101682843`; `best_neighbour_fast = 0.9468978101682399` (C++ float difference, exact Python/Decimal = tie). `strict_local_optimum_wide_1e-13 = true`.

## Deliverables

- `README.md` (this file), `submission.json`
- `scripts/`: copied/reused Phase77/78 w2 evaluator+search stack plus phase80 launch/finalize scripts (`43_run_wave1_p80.sh`, `44_run_wave2_p80.sh`, `17_order_state_check_p80.py`, `18_order_candidates_exact.py`, `16_finalize_p80.py`)
- `outputs/`: baseline verification/validation (`01_*.json`), `seed_provenance.json`, `best_overall.json`, `exact_audit.json`, `near_baseline_candidates.json`, `order_state_exact_check.json`, `order_exact_audit.json`, `order_neighborhood_audit_D7721.json`, `final_summary.json`, `peer_poll/`, `logs/`, `states/`, `queue/`, `history/`, `colfull_shard_w2_*.json` (none written before stop; see logs).

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p77.py        # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_baseline_D7721.json --out outputs/01_validation_baseline_D7721.json --allow-equal --expected-d 7721   # 31/31 PASS
bash scripts/43_run_wave1_p80.sh 200
bash scripts/44_run_wave2_p80.sh 150
$PY -B -W error scripts/07_collect_best.py --filter 0.9470
$PY -B -W error scripts/12_exact_audit.py --prec 160
$PY -B -W error scripts/15_order_neighborhood_audit_p78.py --out outputs/order_neighborhood_audit_D7721.json
$PY -B -W error scripts/17_order_state_check_p80.py
$PY -B -W error scripts/18_order_candidates_exact.py
$PY -B -W error scripts/16_finalize_p80.py
```

## Caveats

- Finite stochastic search on a shared 8-core machine; no global optimality or all-n claim. Wave2 partial due to parent FINALIZE request.
- `R_phi` remains positive `0.9468978101681209`; no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
- Multiple structurally distinct D sets are exact ties in R_phi/R2 at Decimal160 precision; float64 differences at ~1e-13..1e-15 are summation-order/C++ rounding noise and must not be reported as a record.
- Colfull exhaustive coverage remains partial: cols 0/20 advanced only to t~837/t~789 of 2057 (wave2 stopped), col3 reached t~67 of 67227; large cols 1/14/19 untouched in this member; phase78 complete small cols unchanged.
- No new-best candidate exists for independent validation; the only validated record is the D7721 baseline (31/31 PASS). `outputs/near_baseline_candidates.json` lists the tie D sets for the independent pod-V/w5 audit.
