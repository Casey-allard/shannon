# Phase 98 submission — alternative A coset-rate bounds: no effective lower; n42 ideal-only

**Worker:** c7-s-w2 (timeline solve-phase98).

## Result
Target .04507545880914533 at p*=.5260475418008436. **No validated A with
effective rate below target; no new propagation/record.**
- Full small spectra n3/n6/n9 minima baseline; rates .05083/.04947/.04655>target.
- n12/n15/n18 full spectra baseline unique; rates>.04556. n21 rate≈target.
- **n24 exact nested min = baseline1.0992368116128441** (rate.04580153).
- **n42 EXACT global min R=1.892904489177364 at (a=0,b=−t*), baseline
  1.8934998254351374.** Ideal rate=.045069154504222955 < target (ideal-only
  beats by6.3e−6), **but effective at p*=.04507587262524264 > target**
  (fails by4.14e−7); required p≈.55524>p*. Exact min over all7^14 syndromes
  (other b lower bound>Rmin).
- **n63 lower bound only:** minR42+R21min=2.839206963085572 gives ideal/effective
  lower bounds .04506677719/.04507339347<target; **actual n63 coset min not
  computed; unconfirmed, not a record.**
- Other alternative records n30,n33,n36,n39,n45,n48,n54,n57,n60 lower bounds
  all >target cannot beat.

## Files
- `scripts/01_altA.py`; `outputs/01_altA_bounds.json`, `02_summary.json`,
  `run.log`; root README/submission.
- Numeric double; no exact rational certificate; no global-min/all-n proof; no
  finite-only Theta(C7) claim.
