# Phase 73 / Pod S / c7-s-w2 — NEW n21 order record .968912503363 (FULL-KERNEL MITM)

**Write scope:** this directory only (`runs/phase73/pod_s_spectral/w2_orders_edits/`).
All kernel evaluations rebuilt by full n21 MITM split10+11; no kernel slicing.

## HEADLINE: coordinate swap improves n21 D7317 record
- Baseline identity order: Rphi=.9694505041316699 (assignment .9694505041325705),
  R2=.6109684990841853, D7317, rank7, hitting full823542/0bad.
- **NEW BEST ORDER perm=[0,1,2,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]**
  (swap coords4↔5 only).
- Independently verified with full MITM:
  **D=7317, rank7, hitting True all823542/0bad, Rphi=.9689125033626755,
  R2=.6110452716250192, R_J=.44878238980318397,
  Rfull=−.41908259929045055, Ea=7.405797397545265,
  target=4.36099715326157, Cfull=.019411015709756934.**
  Full ordered K rows/EC in **`02_order_record.json`** (same as
  `02_witness_verified.json`).
- Improvement vs previous record: **Δ=−.000538000770**.
- Note during exhaustive swaps another one-swap order [0,2,1,3,4,...] gave
  .969450490424 (tiny improvement); final best swap4↔5 .968912503363 dominates.
- No Rphi≤0; no lower than new order found.

## (a) Order search (329 unique evals,30.6s)
- **All210 single swaps** from identity; **40 random full21 permutations**;
  **80-swap annealing** from best.  Best Rphi new order .9689125033626755;
  no random/anneal candidate lower.
- Best R2 order `.3941273561908787` at perm
  `[1,0,2,3,5,4,10,7,8,17,13,9,11,18,20,14,19,16,6,15,12]`, Rphi
  `1.0230362601436997` (tradeoff); best R_J `.2734005814866105` same perm.
- Best R2 seen among pure swaps `.4038211652208794`.

## (b) Local edits (full MITM + full hitting each)
- Free columns for pivots[0,1,2,3,4,8,12]:
  `[5,6,7,9,10,11,13,14,15,16,17,18,19,20]` (14).
- Sample24 random single entries in free columns:24 rank7, **9 hitting** full
  check; best Rphi **1.0370007698231234** — worse than new order; full MITM D
  in JSON.
- Sample10 random row replacements:1 hitting; best Rphi
  **1.291472456452488** — worse.
- **Sign flip col0 invariant:** Rphi diff0.0,R2 diff0.0.
- Two-entry edits/general shears/twists not run before wrap; no shortcut or
  sliced D used anywhere (all candidates full MITM).

## Timings/coverage
Total41.1s: order30.6s; edits8.1s; rows included.  Order evals329; single edits
24/9 hitting; rows10/1 hitting.  No Rphi≤0.

## Caveats
Order search stochastic + exhaustive swaps, not exhaustive21!; edit sample24
only (not all588 free-col entries); no shears/twists; no global-min/all-n proof;
all numeric double; no exact rational certificate; no finite-only Theta(C7)
claim.

## Files
- `scripts/01_deep.py`
- `outputs/01_deep.json`, **`02_order_record.json`**, `02_witness_verified.json`,
  `03_summary.json`, `run.log`
