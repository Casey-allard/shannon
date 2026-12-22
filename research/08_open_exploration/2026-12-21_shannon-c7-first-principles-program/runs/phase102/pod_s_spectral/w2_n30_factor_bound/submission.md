# Phase 102 submission — n30new factor decomposition attempt: PARTIAL, no bound/counterexample

**Worker:** c7-s-w2 (timeline solve-phase102). Recurrence-only; no Θ overclaim.

## Actual results
- Correct D30 355543×30,Z=18.92239902041133 verified via u^wt sum.
- Direct all30 coordinate P1: **best `.5101904411334253` at j22** (matches known
  .5101904411334426 float), below p*=.5260475418008436 by .0158571.
- Best coordinate π=[.48980956,.25509522,0,0,0,0,.25509522]; full cost
  .946594075299; effective p=.5101904411332793 **<p***; no beat gamma.
- 250 random nested-b trials no improvement, but **factor evaluator
  verification FAILED** (nested vs direct diffs .03017/.00579/.02810; direct
  D30 has75 x-syndromes/y-counts inconsistent with simple D9+cosets). Evaluator
  and general-b searches are **INVALID and discarded**.
- **No factor proof, no rigorous P1max≤p* bound, no counterexample; no record/
  propagation.** P1max remains open (only direct coordinate coverage valid plus
  prior Phase101 sparse support results).

## Files
- `scripts/01_nested_p1.py` (invalid factor assumption; retained for audit)
- `outputs/run.log`, `outputs/01_summary.json` (corrected actual summary).
- Numeric double; no exact rational certificate; recurrence-only; no finite-only
  Theta(C7) claim.
