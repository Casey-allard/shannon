# Phase 58 synthesis — second-order test: C1 vertex is a log-cusp local min

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-58 ledger: 33 entries, **0 solution claims**.

## Second-order behavior at the n9 C1 vertex

Baseline q=δ0: `R_phi=.429682791149131`, R2 `.261451487652`.

All 342 pure coset rays have:

- positive one-sided first slope, increasing as t→0;
- negative raw symmetric second differences whose magnitude grows like 1/t.

The reason is the boundary singularity
`φ(1−δ)=.5δ ln(2e/δ)(1+o(1))`, `φ'→−∞`.  A fit
`R(t)=R0+A t+C log·t log(1/t)+.5B t²` gives **C_log>0 on all 342 rays**
(range .642822–1.000026, A .59677–2.64824).  Thus

`R'(t)~A+C_log log(1/t)→+∞`, `R''(t)~−C_log/t→−∞`.

There is **no finite classical Hessian** at the vertex and standard
second-order KKT is inapplicable.  Positive diverging slope dominates, so
δ0 is a strict first-order boundary local minimum.  Finite curvature
numbers from different step sizes are effective secants, not true
Hessian eigenvalues.

## No lower value found

- All interior ray profiles t∈(0,1) remain above baseline; t=1 returns to
  baseline (a reported g1 t=1 value `.8685` was an endpoint evaluator
  anomaly, not a drop).
- SLSQP, random line search and top-negative-curvature ray searches all
  return to the vertex; best remains `.429682791149`.
- Finite negative curvature does exist at high-R_phi interior states and
  along many tangent directions, but those are humps/local maxima far
  above the vertex.  No finite-step descent reaches or passes baseline.
- Apparent low baselines from coarse φ grids (`.4296870`) are high by
  `4.24e−6`, not improvements.

No R_phi≤0, no interior dip below the vertex, no global no-dip proof and
no all-n proof.  R_phi remains the sole live positive entropy relaxation.
