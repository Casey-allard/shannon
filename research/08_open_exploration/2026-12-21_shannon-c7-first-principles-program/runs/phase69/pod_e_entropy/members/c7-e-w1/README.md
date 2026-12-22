# c7-e-w1 (p69-w1) — Phase 69: deep multi-start anneal/evolution on n15 rank-5 from the D563 record

**Member:** `c7-pod-e/p69-w1` (n15 search; n18 is w2's scope).
**Verdict:** **NO improvement.** The Phase 67 final n15 D563 baseline
`R_phi = 0.6874849560509868` (exact Decimal `0.687484956050986319391373981148873460695794098531819743712886993026237`)
was confirmed exactly and remains the best record found. No candidate with a
meaningful `R_phi` below it and no candidate with `R_phi <= 0` was found.
The search was stopped at the parent's request after **93 completed chains**
(47 + 46) across two concurrent processes, ~328 s each of a planned 480 s
budget; checkpoints were saved at every chain end and finalized.

## 1. Baseline confirmation (`scripts/00_verify_baseline.py`, `outputs/00_verify_baseline.json`)

Canonical identity-order RREF rows from PHASE69_BRIEF (rank 5, pivots [0,1,2,5,9]):
```
[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0]
[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3]
[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0]
[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]
[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]
```
- rank 5; RREF true; pivots match brief; **bad = 0 / 16806** by both
  `n15eval.bad_count` and `fast15.HittingMasks`.
- `D = 563` by three independent constructions: phase65 `(7,8)` MITM,
  `(8,7)` MITM and `fast15.build_D_rref`; the three row sets are identical.
  Weight histogram `{0:1, 3:2, 4:4, 5:10, 6:12, 7:28, 8:44, 9:70, 10:98, 11:100, 12:106, 13:66, 14:20, 15:2}`.
- Stats: `R_phi = 0.68748495605098725` (n15eval) / `0.68748495605098636` (fast15),
  max abs diff between evaluators `3.11e-15`; `R2 = 0.42503544806341464`,
  `R_J = 0.30796384157479073`, `R_full = -0.27497497505774993`,
  `HminusL = 1.4701731768522621`, `Ea = 5.228641366336081`,
  `target = 3.0789513795739736` — all match the brief values to float roundoff.
- 60-digit Decimal: `0.687484956050986319391373981148873460695794098531819743712886993026237`
  (matches brief exact prefix `0.68748495605098631939`).
- The raw phase67 search representation at its non-identity order reproduces
  the same value (`D=563`), and permuting its columns by that order
  re-canonicalizes to the brief rows.
- `all_checks_ok = true`.

## 2. Deep search design and completed budget

Script `scripts/01_deep_search69.py` (adapted from phase67 w1 `02_deep_search.py`;
reuses exact `fast15.py`/`n15eval.py`). Two concurrent processes were launched
with independent seeds/A prefixes and chain-end checkpoints:

| run | prefix | seed | budget s | completed wall s | completed chains | exact evals | proposals | accepted | repairs ok/attempted | repair steps | below-baseline evals |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 01a | 69001 | 480 | 328.64 | 47 | 23192 | 55510 | 4028 | 989/3709 | 179262 | 0 |
| B | 01b | 69002 | 480 | 327.79 | 46 | 22445 | 54410 | 3926 | 997/3778 | 180781 | 0 |
| **total** | | | | **max 328.64 / sum 656.43** | **93** | **45637** | **109920** | **7954** | **1986/7487** | **360043** | **0** |

Also: infeasible proposals 66970; polish evals 1770;
order-polish evals 9765; exact evals/s ~
138.9 per process. A 30 s pilot
(`pilot_*`: 6 chains, 3,535 evals) was used only to validate the patched
script and is not included in the totals above.

**Warm start / seeds (64):** brief canonical D563 rows (identity order); its
raw search representation with order pi; three older structured seeds
(D539 baseline, D153+line, n9C1+K6min); and all 60 distinct plateau keys from
the phase67 w1 archive (same `R_phi` to float noise) as parents/crossover pool.

**Move classes** (SA/Metropolis with per-chain temperature schedules; archive 120;
all-swap order polish every chain; all single edits + all 1260 shears + all swaps
deterministic polish on baseline):
single/multi RREF-entry edits; **wide edits** k=10..30; column shears,
multi-shears, **block shears** (1-2 sources into 2-6 targets), column swaps;
sparse row additions; row replacements; **multi-row replacements**;
crossover and **wide crossover** of 2-4 parents; random-repair, small-kick,
**wide-kick** (8-20 entries) and parent-kick repair via greedy exact-mask
bad-count hillclimb; order swap/insertion/reversal/rotation/segment shuffle/
full shuffle. Baseline deterministic polish: 450 single (199 feasible, 0 below),
1260 shears (581 feasible, 0 below), best .6874849560509864, improved=false.

**Combined per-move counts** (attempts / feasible hit / accepted / best R_phi seen):

| move | attempts | feasible | accepted | best R_phi |
|---|---:|---:|---:|---:|
| block_shear | 5789 | 748 | 33 | 0.6986858129872564 |
| col_shear | 8375 | 3945 | 440 | 0.6874849560509864 |
| col_swap | 2464 | 2464 | 936 | 0.6874849560509864 |
| crossover | 5810 | 433 | 39 | 0.6874849560509864 |
| multi_edit | 14842 | 1163 | 31 | 0.6878027572909629 |
| multi_row_replace | 5827 | 3 | 0 | 0.8756905047443109 |
| multi_shear | 4260 | 544 | 15 | 0.7084467137130668 |
| order_move | 15929 | 15929 | 5663 | 0.6874849560509864 |
| random_repair | 7487 | 1964 | 24 | 0.6971040961055675 |
| row_replace | 6751 | 116 | 5 | 0.6886698662292234 |
| row_sparse_add | 7406 | 1846 | 186 | 0.6874849560509868 |
| single_edit | 11726 | 4816 | 581 | 0.6874849560509864 |
| wide_crossover | 4146 | 30 | 1 | 0.7522515385546957 |
| wide_edit | 5688 | 1 | 0 | 0.9698789912392427 |

## 3. Best candidate found / exact validation

The checkpoint `best` is the first feasible single-entry polish neighbor, a
phase67-style plateau key distinct from the brief canonical rows:
```
[1,0,0,4,3,0,0,6,0,0,5,0,6,0,0]
[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3]
[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0]
[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]
[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]
```
(order identity). It is rank 5 RREF, **bad 0/16806**, `D=563` by three MITM
constructions **and** direct 3^15 enumeration (=563, set-equal),
`R2=0.4250354480634142`, `R_J=0.30796384157479029`,
`R_full=-0.27497497505775037`, `H_minus_L=1.4701731768522626`,
`Ea=5.228641366336082`, `target=3.078951379573974`, `C_full=0.060568737339024195`,
`Z=4.349988393135243`. Evaluators agree to `3.55e-15` (fast vs n15eval) and
`1.73e-14` (phase66 lib_eval independent vs n15eval). `all_validation_checks_ok = true`
(`scripts/02_validate_best.py` -> `outputs/02_validate_best.json`).

**No meaningful improvement.** Its 60-digit Decimal is
`0.687484956050986319391373981148873460695794098531819743712886993026236`,
versus the canonical baseline `...993026237`: a difference of `-1e-69` in the
last rounded digit of 60-digit arithmetic (the two keys are plateau-equivalent
to at least 68 decimal places; float evaluators differ at ~1e-15). Reported as
agreement within numerical noise, not as an improvement; the `below_baseline`
booleans in raw JSON refer only to that last-digit Decimal comparison.
Canonical brief rows remain the n15 record.

## 4. Conclusions / honesty

- Baseline n15 D563 record `.6874849560509868` / exact Decimal
  `.68748495605098631939...` confirmed (rank5, bad0/16806, D563, all metrics).
- Completed 93 chains, 45,637 exact evals, 109,920 proposals over two concurrent
  processes (~328.6 s and ~327.8 s; sum ~656.4 s), checkpoint/archive preserved.
- No candidate below baseline beyond last-digit rounding noise; no `R_phi <= 0`.
  Stochastic search only, not a global optimality proof; corridor unchanged.
- Prepared but NOT run because of the parent's stop order: `scripts/04_gl_search69.py`
  (GL(5,7)-scrambled-basis move wave) and `scripts/03_order_sa_best.py`
  (dedicated order SA); their outputs are not claimed.

## Files
`README.md`, `submission.json`;
`scripts/00_verify_baseline.py`, `01_deep_search69.py`, `02_validate_best.py`,
`03_order_sa_best.py` (prepared, not run), `04_gl_search69.py` (prepared, not run),
`05_finalize.py`, `fast15.py`, `n15eval.py`, `phi_collision.py`,
`p67_validate_lib.py`;
`outputs/00_verify_baseline.json/.log`, `01a_deep_search.log`,
`01b_deep_search.log`, `01a_checkpoint.json`, `01b_checkpoint.json`,
`01a_deep_search_results.json`, `01b_deep_search_results.json`,
`01a_archive.json`, `01b_archive.json` (top archive entries finalized from
checkpoints), `02_validate_best.json/.log`, `05_finalize.log`, `summary.json`,
`final_best.json`, `pilot.log`, `pilot_checkpoint.json`,
`pilot_deep_search_results.json`, `pilot_archive.json`.
