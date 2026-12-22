# Phase 100 submission — general rank≥2 F2 no-go analysis/search: no candidate

**Worker:** c7-s-w2 (timeline solve-phase100).

## Result
γ=.04507545880914533,p*=.5260475418008436. **No counterexample / no effective
p>p* / no record.**
- **A=n21 bound:** R0=.9468978101681138,Rmin=.946302473908208,
  δ=.000595336259905821,c=.05588606702368182,r=93.87311136,
  Omax=.00499564578. For any U: cost≥R0−δQ+cO, effective p≤Q−rO.
  **Q≤P1max(B)=max_v Pr(v·y∈±1)** (linear functional on image). Necessary
  p>p* ⇒ P1max(B)>p*.
- **P1max searched:** n21 .49685349459 (2015 evals), n24new .49845663482 (2020),
  n30new .51019044113 (369) — all <p* by≥.01586.  External w1/w4 exact
  hyperplane bounds n21,n24new outside≥.09091898≫Omax; n30new residual dim10
  sampled outside .39147 incomplete.
- **A=n12:** Rmin/12=.046294699>γ; any B with rate≥γ gives total>γ for all U.
- **Explicit rank≥2 U search (random/hillclimb/SA):** 6 pairs; evals A=n21
  1101/551/71 over B=n21/n24new/n30new; A=n12 1101/551/71; best effective p
  negative/above base, **exceeds_pstar False all**. Search not exhaustive;
  P1 bound stronger.
- B stats: n21 D7721 pmax.49685349 pzero.12768; n24new D22755 pmax.49685349
  pzero.09515; n30new D355543 pmax.51019044 pzero.05285.
- No candidate validation/propagation. Initial c=0/P1-empty-seed bugs fixed
  before final JSON; no stale result used.

## Coverage/caveats
P1max n30new SA only; rank≥2 search stochastic; exact full n21/n12 spectra and
B distributions. Numeric double; no exact rational certificate; no global-min/
all-n proof; recurrence-only; no finite-only Θ.

## Files
- `scripts/01_rank2_nogo.py`; `outputs/01_rank2_nogo.json`, `02_summary.json`,
  `run.log`
