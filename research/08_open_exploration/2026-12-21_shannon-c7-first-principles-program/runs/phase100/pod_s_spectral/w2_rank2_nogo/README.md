# Phase 100 / Pod S / c7-s-w2 — general rank≥2 F2 no-go analysis/search (A=n21/n12)

**Write scope:** this directory only (`runs/phase100/pod_s_spectral/w2_rank2_nogo/`).
Exact full n21/n12 coset spectra; exact B distributions n21 D7721, n24new D22755,
n30new D355543; recurrence-only; no Θ overclaim.

## Result: no counterexample / no map with effective p>p*; no record
γ=.04507545880914533, p*=.5260475418008436.
- **A=n21 exact structural bound:** R0=.9468978101681138,
  Rmin=.946302473908208, δ=.000595336259905821,
  c=next-above-baseline=.05588606702368182, r=c/δ=**93.87311136**,
  **Omax=(1−p*)/(1+r)=.00499564578**.
  For any linear U over B:
  cost c_A(U)≥R0−δQ+cO where Q=Pr(Uy∈±t*), O=Pr(other nonbaseline
  cosets); effective p=(R0−cost)/δ≤Q−rO.
  **Q≤P1max(B)=max_v Pr(v·y∈{±1})** because if image contains ±t*, choose a
  scalar linear functional v on the image with v(t*)=1; Uy=±t*⇒v(Uy)=±1;
  if image misses ±t* line Q=0.  Hence necessary effective p>p* requires
  **P1max(B)>p***.
- **A=n12 impossible by term rate alone:** Rmin/12=.04629469875>γ; any
  B block with rate≥γ gives total weighted rate>γ regardless U.  (c=.0485472183,
  r=13.6679758.)
- **B stats and searched P1max:**
  |B|D|pmax|pzero|P1max searched|evals|
  |---|---|---:|---:|---:|---:|
  |n21|7721|.49685349|.12768|**.49685349459**|2015|
  |n24new|22755|.49685349|.09515|**.49845663482**|2020|
  |n30new|355543|.51019044|.05285|**.51019044113**|369|
  All three P1max < p*=.52604754 (margins .02919,.02759,.01586).
  Thus subject to exact P1max certification, **no U of any rank** can reach
  effective p>p* for these B.  (Lead/w1/w4 report exact hyperplane bounds for
  n21,n24new: outside mass≥.09091898≫Omax; n30new residual dim10 sampled
  outside min .39147 still incomplete.)
- **Explicit rank≥2 random/hillclimb/SA U search** (6 pairs A=n21/n12 ×
  B=n21/n24new/n30new): evals A=n21 1101/551/71, A=n12 1101/551/71; best costs
  above base (effective p negative); **no map exceeds p*, no candidate/record**;
  search is not exhaustive, the P1 necessary bound above is stronger.

## Derivation/initial bug note
Corrected c=min R above baseline (excluding zero), and P1 coordinate seed
initialization; final run/JSON fixed.  Earlier run produced c=0/P1 values from
empty zero seed—discarded, no result used.  No candidate validation needed
(none found); no propagation.

## Coverage/caveats
Coverage: exact derivation and full spectra; P1max n21/n24new exact bounds
reported externally by w1/w4, n30new P1max only SA/sampled (not exhaustive);
rank≥2 U search random/SA only, not exhaustive.  Numeric double; no exact
rational certificate; no global-min/all-n proof; recurrence-only; no
finite-only Θ.

## Files
- `scripts/01_rank2_nogo.py`
- `outputs/01_rank2_nogo.json`, `02_summary.json`, `run.log`
