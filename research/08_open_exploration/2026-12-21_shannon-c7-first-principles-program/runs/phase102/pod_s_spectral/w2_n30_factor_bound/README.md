# Phase 102 / Pod S / c7-s-w2 — n30new factor-decomposition attempt: PARTIAL, factor evaluator INVALID

**Write scope:** this directory only (`runs/phase102/pod_s_spectral/w2_n30_factor_bound/`).
Recurrence-only; no Θ overclaim. **Wrap status: no rigorous P1max bound, no
counterexample; factor decomposition assumption failed verification.**

## Verified facts (direct D30)
- Dnew shape **355543×30**; weights u^wt; **correct full Z=18.92239902041133**;
  p normalized.
- All 30 coordinate P1 values computed directly; **best coordinate P1
  `.5101904411334253`** at j22 (matches Phase100/101 .5101904411334426 float).
  Margin to p*=.5260475418008436 is **−.0158571**.
- Best coordinate distribution π=[.48980956,.25509522,0,0,0,0,.25509522];
  full cost `Σπ_c R21(c t*)=.946594075299`; effective p=`.5101904411332793`;
  **does NOT beat p*** (cost exceeds target gain cost by ~9.44e−6).
- 250 random b functionals via nested evaluator found no P1 above .51019044
  (but evaluator invalid for general a,b—see below); SA killed at wrap.

## Factor decomposition verification FAILED — evaluator discarded
Attempted n30new as Phase94 nested F2 A=n21,B=n9: y∈D9 (47 rows), x∈K21 coset
0,±t* according to y5. Nested vs direct P1 checks differed:
`.329699 vs .299533 (diff .03017)`, `.282582 vs .276788 (.00579)`,
`.309714 vs .281619 (.02810)`.
Direct inspection of Dnew: K21·x syndromes include 75 distinct values in first
rows and y5 counts (0:84931, ±1:135306 each) do not match the simple 9+21
factor assumption/orientation. **Therefore factor evaluator is INVALID and all
general-b search results are discarded; no factor proof, no exact P1max bound
over all functionals.** Only direct coordinate P1 values and direct full-cost
calculation for the best coordinate are valid.

## Result / coverage
- **No counterexample P1>p* found** (direct coordinates only valid search).
- **No rigorous proof P1max≤p***; P1max remains open.
- Full gain bound: best verified candidate is coordinate j22 with effective p
  .5101904411332793 < p*; no record/propagation/validation triggered.
- Scripts: `scripts/01_nested_p1.py` (contains invalid factor assumption marked
  here); `outputs/run.log`; corrected `outputs/01_summary.json`.
- Numeric double; no exact rational certificate; recurrence-only; no
  finite-only Theta(C7) claim.
