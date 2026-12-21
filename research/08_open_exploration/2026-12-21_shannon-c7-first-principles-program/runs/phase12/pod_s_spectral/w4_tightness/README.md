# Phase 12 / W4 — theta-tightness of m=4 quotient graphs

**Worker:** `c7-pod-s/c7-s-w4` (task-105, tree-6be26c8968d658d3)
**Write scope:** `runs/phase12/pod_s_spectral/w4_tightness/` only.

## 0. Bottom line

- Equality implication and H-invariant lifting are correct and recorded below.
- Theta status resolved by w1/w5 (cited): **six** theta-tight m=4 quotient reps;
  `(0,0,1,2)` theta `11.0069156990`, `(0,1,1,3)` theta `16.5768640430` are
  not tight. Our own quick circulant LP probe was flawed and removed; theta
  values here are cited from `w1_lines_graphs/outputs/01_lines_graphs_theta.json`
  and w5 audit, not independently recertified.
- Our alpha run for `(0,1,2,3)` found `alpha(Q_H)>=14` (HiGHS time limit 120s,
  dual bound 19); known universal floor14. No exact alpha, no new
  `alpha(Q_H²)` construction obtained. Theta-tightness of the six quotients
  remains open.

## 1. Quotients and equality implication (verified)

`D4={0,±1}^4` (81 vectors). For a line `H=<h>` with `H∩D4={0}`,
`Q_H=Cay(F7^4/H,S)` with vertices cosets (343), `S`=distinct nonzero cosets
hit by D4; degree `|S|-1` (80 for 0123/1123; 62,68,74,72,78,76,80,80 across
eight reps). `π:C7^4→Q_H` degree7, generally not injective; lift equivalence
does **not** require injectivity:

- Preimage of an independent set in `Q_H^n` is independent in `C7^{4n}`:
  adjacent `x,y` ⇒ coset difference ∈S ⇒ adjacent cosets.
- Conversely an `H^n`-invariant independent set descends: if cosets are
  adjacent there are representatives with difference in D4; translating by
  H gives an edge between selected representatives.

Hence `α^H(C7^{4n})=7^n α(Q_H^n)` and `Θ(C7)^4≥7Θ(Q_H)`. Since
`Θ(C7)≤θ(C7)` and `θ(Q_H)=θ(C7)^4/7`:

`7Θ(Q_H) ≤ Θ(C7)^4 ≤ θ(C7)^4 = 7θ(Q_H)`.

Therefore **`Θ(Q_H)=θ(Q_H)` for any theta-tight H implies `Θ(C7)=θ(C7)`**.
Contrapositive: `Θ(C7)<θ(C7)` ⇒ all quotient `Θ(Q_H)<θ(Q_H)`. Theta-tightness
is sufficient, not necessary for `Θ(C7)=θ`.

## 2. Theta-tight list (cited resolution)

Six tight reps:
`(0,1,1,2), (0,1,2,3), (1,1,1,2), (1,1,1,3), (1,1,2,2), (1,1,2,3)`,
theta `17.3074561721845 = θ^4/7`. Non-tight:
`(0,0,1,2)` theta `11.0069156990`, `(0,1,1,3)` theta `16.5768640430`.
Five theta'-tight = the five old reps excluding `(0,1,1,2)`.

## 3. Alpha and alpha(Q_H²) targets

- Our `(0,1,2,3)` HiGHS run: alpha lower **14** (indices in JSON), dual bound
  19 at 120s time limit; not exact. w3 trivial floor14. Theta bound gives
  `α(Q_H)≤floor(17.307456)=17`; exact alpha ∈[14,17] open.
- `θ(Q_H)^2=299.548039152089`, so `α(Q_H²)≤299` (≥300 impossible if θ
  correct). Product construction baseline: `14²=196`; no new Q_H² independent
  set constructed in this sprint.
- Thresholds: `α(Q_H²)≥290` ⇒ `sqrt≥17.0294` (signal, close to17.307);
  via quotient lift `Θ(C7)^4≥7√M`, beating known `B=3.2588407547461085`
  requires `M≥260` (`(B^4/7)^2=259.603`). Thus even `M≥260` would improve the
  certified C7 lower bound; `M≥290` is much stronger; `M≥300` contradicts θ.
- Assessment: no obstruction to theta-tightness found; exact alpha(Q_H) for
  six tight quotients and any α(Q_H²) beyond196 remain open. No finite-only
  Θ(C7) claim.

## 4. Files

- [scripts/01_quotient_build_alpha.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_s_spectral/w4_tightness/scripts/01_quotient_build_alpha.py>)
  (builds quotient graphs, MILP alpha; partial run only)
- [scripts/03_summary.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_s_spectral/w4_tightness/scripts/03_summary.py>)
- [outputs/01_equality_and_targets.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_s_spectral/w4_tightness/outputs/01_equality_and_targets.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_s_spectral/w4_tightness/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
