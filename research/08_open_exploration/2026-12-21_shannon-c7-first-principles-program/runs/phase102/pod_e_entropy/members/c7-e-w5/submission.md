# c7-e-w5 — Phase102 independent PTC audit submission

**Verdict: FAIL / INCOMPLETE on the Phase102 core target at finalize snapshot.**
No completed rigorous all-ℓ proof of `P_B(ℓ=±1)≤p*` for n24new/n30new; no counterexample.
**Critical:** the Phase101 n21 "complete exhaustive" BnB proof is **UNSOUND as written**
(`bnb_bad.cpp` calls `dfs(1,0,t)` fixing `t[0]=0`, covering only a hyperplane), and the
corrected full n21 BnB did **not complete** at snapshot (w3: 69.2M nodes, 300 s cap,
`complete=false`; w5 independent no-cap run still running). Do not cite Phase101 n21.

`p* = 0.526047541800843515323827385989659804076866996857…`. Recurrence-only; not Θ(C7);
corridor unchanged; no rate/fixed-point update.

## Verified PASS

- **Baseline**: D signed ternary/zero/±-closed/K·Dᵀ=0; dimW **13/14/19**; rankK 7/8/10;
  Z=**7.8321922181610704917… / 10.5094734419566001830… / 18.9223990204113230301…**;
  coordinate p_+ .4968534945908326/.4968534945908151/.4968534945902757 < p*.
  θ_B=1−1/Z_B−p*: n21 `.34627428430536111999…`, n24new `.37880021241605804064…`,
  n30new `.42110503653125305420…` (Phase101 partial n24 θ `…211416058` was a 1e-9 typo).
- **F2 decomposition** (independent): n24new blocks y=0 7721 (=D21), y=±r 7517 each
  (coset); n30new 47 y patterns: y5=0 11×7721=84931 D21, y5=±1 18×7517 each coset;
  dual parametrizations t=(s,t21) / (s6,t21) exact (maxdiff 0); distribution decompositions
  match direct to 4.3e-15 / 1.2e-13. Exact field identity `Σ_coset u^wt = Z21` (integer
  difference polynomial divisible by u³−2u²−u+1) ⇒ `Z24=(1+2u³)Z21`,
  `Z30=W0 Z21+2W1 Z21`.
- **w1 prep/bnb_input**: C0/Cp/q0/qc/B21/x0 reproduced; p_+ formula diff 8.3e-17;
  11377 rows, q formula err ≤6.9e-18, bad-mass→p_+ diff 7.5e-14; θ_bnb
  `0.5082856320817906` is 2.8e-17 above exact (conservative); 04_exact candidate
  p±1=.49845663482408279050, p±2=.06328654520095440692, p±3=0,
  G21=−.004699871858088284, G12=−.004275135361906952 verified.
- **w2 n30 factor**: binary independently verified (C0=D21 chart, C1=coset, Y0/Y1=11/18
  patterns; random factor distributions match direct D30 to 7.9e-14). All 24 search
  restarts recomputed exhaustively over 7⁶ τ match to 2.2e-16. Best exact
  p±1=**.5006822623893140519…**, p±2=.0308718658867, p±3=.0082546960045,
  G21=−.003163544556, G12=−.002164092183 (<p*, below prior n30 best .5101904411334427).
- **w3**: 01_verify **65/65**, validator **33/33** (after fixing n30 sign-class bug,
  pstar tolerance, Z identity); bib_n24f2.txt independently verified (11377 rows;
  qsum 2.2e-16; random t' rows-vs-direct D24 7.9e-15); corrected BnB source logic sound.
- **Coset-only failure**: independently confirmed max good_C/Cw ≥.81396 > p* (w3 found
  .83246); decoupled bound cannot close n24. Not a total-p_+ counterexample.

## FAIL / open at snapshot

- Corrected full n21 BnB: w3 capped 300 s: nodes 69,206,016, pruned 59,319,435, leaves 0,
  `complete=false`, minSlack 8.07e-9 → **not a proof**. w5 no-cap run still running.
- w1 n24new BnB: 05_bnb_b0/b1/b2.json and 04_bnb_n21_corrected.json 0 bytes at finalize
  (bnb3 processes still running) → **no completed certificate**.
- w3 n24f2 BnB partial: 1,000,001 nodes, pruned 857,133, leaves 0, `complete=false`,
  minSlack 5.17e-7 → **not a proof**. n30new BnB not attempted.
- w2 n30new: heuristic search/prefix simulations only, no proof. q_* component maxima
  (up to .8778) are single-component objectives, not total p_+.
- Residual w3 constant typo: `L3_12=0.1203379358188499478328…` vs authoritative phase98
  `0.1203379358188478944743…`; no effect for audited candidates (p±3=0), fix before use.

## Gains / rates

No p_+>p* counterexample → no fixed-point update/rate improvement. All best candidates
`G_A < δ_A p*` (δ21p*=.000313175176067323, δ12p*=.001868465767856766); universal p_+≤p*
would imply G_A≤δ_A p*. Full details/evidence in `README.md`, `submission.json`,
`outputs/final_summary.json` and scripts/outputs listed there.
