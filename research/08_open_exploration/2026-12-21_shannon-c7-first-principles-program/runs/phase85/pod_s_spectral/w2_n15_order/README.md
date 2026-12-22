# Phase 85 / Pod S / c7-s-w2 — exhaustive-block/SA order search on CURRENT n15 D563

**Write scope:** this directory only (`runs/phase85/pod_s_spectral/w2_n15_order/`).
Own full MITM split7+8 + full hitting16806; order only; no D-slicing.

## Result: identity order remains optimal for Rphi; no lower / no counterexample

K15 exact Phase79 w2 factors.n15final.K_rows; own full MITM:
**D=563, rank5, hitting True all16806/0bad, Z=4.349988393135243,
Rphi=.687484956042697, R2=.4250354480634222,
R_J=.3079638415747965, Rfull=−.27497497505775,
Ea=5.228641366336081, target=3.078951379573974,
Cfull=.0605687373390242.**
(assignment Rphi .6874849560509868; ~8.3e−12 float/phi rounding.)
**No Rphi≤0; no order lower than baseline.**

### Clarification on 5!=120
15 coordinates cannot be exhaustively permuted in120 (15! huge); 5! only covers
a five-coordinate slice.  We exhaustively enumerated **all120 permutations of
each contiguous five-block [0..4], [5..9], [10..14]**, plus all105 swaps, random
full15 permutations, and SA.

### Results (`01_order.json`)
- **All120 of block0 [0..4]:** best Rphi identity `.687484956042697`; best R2
  `.3039139398105508` at perm `[0,4,2,1,3,5..14]` with Rphi `.743876447356`
  (tradeoff); best RJ `.2215746973337267` at `[0,4,1,3,2,5..14]`, Rphi
  `.743928174645`.
- **All120 of block5 [5..9]:** identity best Rphi/R2/RJ all `.687484956042697`
  /`.4250354480634222`/`.3079638415747965`.
- **All120 of block10 [10..14]:** identity best all three.
- **105 single swaps +100 random full15 permutations +150 SA moves**
  (51 insertions,50 reversals): **unique676 evals,1.3s total**.
  - **Best Rphi remains identity `.687484956042697`** (no improvement).
  - **Best R2 `.17694674916724873`** and **best RJ `.09821118504815374`** at
    perm `[0,1,2,13,4,5,6,7,8,9,10,11,12,3,14]` (swap3↔13), Rphi
    `.8142786866357441` (tradeoff).
- **Validated best order:** full MITM D563, rank5, hitting all16806/0bad,
  Rphi `.687484956042697`, R2 `.4250354480634222`, RJ `.3079638415747965`,
  Rfull/Ea/target/Cfull unchanged.  (Ordered rows/EC in JSON.)

### Additive propagation (no change)
No genuine lower n15, so thresholds unchanged:
**n30=n15² stays 1.3749699121019736; n36=n21(D7721)⊕n15 stays
1.6343827662191059.**  No new record propagated.

## Timings/coverage
1.3s total: baseline MITM/hitting; 3×120 five-block perms;105 swaps+100 random+
150 SA/insertion/reversal.  Exhaustive only over three five-coordinate blocks and
all single swaps; not full15!; no multi-entry edits/shears.

## Caveats
No lower Rphi/counterexample. All numeric double; no exact rational certificate;
no global-min/all-n proof; no finite-only Theta(C7) claim.

## Files
- `scripts/01_order.py`
- `outputs/01_order.json`, `02_summary.json`, `run.log`
