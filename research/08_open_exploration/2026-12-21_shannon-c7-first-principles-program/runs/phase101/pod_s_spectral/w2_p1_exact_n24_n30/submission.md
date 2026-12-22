# Phase 101 submission — P1max/full-gain bound n24new,n30new: no counterexample

**Worker:** c7-s-w2 (timeline solve-phase101).

## Z correction
Correct full Z: **n24new10.509473441956604, n30new18.92239902041133** (recomputed
u^wt sums; p normalized). Earlier console Z diagnostic was wrong expression
p[0], **not used** in P1/full-gain computations. P1 match Phase100:
n24new .49845663482408264, n30new .5101904411334428.

## Results
p*=.5260475418008436; γ=.04507545880914533; R0=.9468978101681138,
Rmin=.946302473908208,δ=.000595336259905821.
- **n24new:** exhaustive support≤1/2 and ALL2024 support-3 functionals:
  max P1=**.49845663482408264** at support-2 v (cols2,13); dense SA3000 no
  higher. π=[.43825682,.24922832,.03164327,0,0,.03164327,.24922832]; full
  cost .951597682>R0; effective gain/delta **−7.8945** (penalties dominate).
- **n30new:** exhaustive support≤1 and ALL pair support-2: max P1=
  **.5101904411334428** at coordinate e22; 600 random support-3 + dense SA300
  no higher. π=[.48980956,.25509522,0,0,0,0,.25509522]; full cost
  .946594075299; effective **.5101904411332793 < p***.
- **No P1>p*, no full-gain beat γ; no candidate/record/propagation.** Sparse
  classes exhaustive; dense global P1max still open (SA/search only), not exact
  proof. Consistent with Phase100 hyperplane rank≥2 no-go.

## Files
- `scripts/01_p1_exact.py`; `outputs/01_p1_exact.json`, `run.log`.
- Numeric double; no exact rational certificate; recurrence-only; no
  finite-only Theta(C7) claim.
