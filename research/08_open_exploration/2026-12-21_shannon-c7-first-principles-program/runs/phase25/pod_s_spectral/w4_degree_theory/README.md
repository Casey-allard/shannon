# Phase 25 / W4 — higher-degree P2 certificate theory, field and verification design

**Worker:** `c7-pod-s/c7-s-w4` (task-143, tree-6be26c8968d658d3)
**Write scope:** `runs/phase25/pod_s_spectral/w4_degree_theory/` only.

## 0. Bottom line

- P2 Handelman/orbit column counts grow: cumulative G2-orbits **85 (d3),
  893 (d4), 8532 (d5), 75756 (d6)**; degree5=7639, degree6=67224. Known
  ranks only d3=12,d4=81 (Phase23 w1); d5/d6 ranks not computed.
- No higher-degree certificate constructed: d3/d4 Handelman LP infeasible
  (Farkas duals), corrected level1 quadratic-module SOS SDP infeasible in
  CLARABEL/SCS (Phase24). Positivity margin on samples is large
  (`min L≈.159997`), so obstruction is rank/multiplier/degree, not observed
  negativity.
- Exact u1 field: `u1³−2u1²−u1+1=0`, degree3, discriminant49, basis
  `{1,u1,u1²}`; W and polynomial coefficients in `Q(u1)`, logs/C0* require
  rational interval enclosures. Rational/interval reconstruction design
  recorded for any future feasible Gram/Handelman coefficients.
- No feasible target/analytic decomposition found; no counterexample; no
  finite-only Θ(C7) claim.

## 1. Degree/orbit estimates for P2

Symmetry `G2=F7²⋊(C2²⋊S2)` order392 on 49 coordinates. Burnside orbit counts
for monomials in p of exact degree d (cyclic types6):

| d | raw C(48+d,d) | orbits exact d | cumulative cols |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 |
| 1 | 49 | 1 | 2 |
| 2 | 1,225 | 10 | 12 |
| 3 | 20,825 | 73 | 85 |
| 4 | 270,725 | 808 | 893 |
| 5 | 2,869,685 | 7,639 | 8,532 |
| 6 | 25,827,165 | 67,224 | 75,756 |

Matches Phase23 w1 columns d3=85,d4=893. Ranks d3=12,d4=81; d5 (7639 cols) and
d6 (67224 cols) ranks uncomputed; LP sizes already large but symmetric/sparse
column generation possible. Degree5/6 not attempted; no guarantee any finite
Handelman degree suffices (Putinar/Handelman on compact polytope under
interior-point/Archimedean conditions suggests some degree if strictly positive
on P2, but margin `.16` and boundary zeros `p_i=0` can require higher degree;
d5/d6 unknown).

`L_C0*` coefficients (corrected Phase24): range `[-59.691066,65.948726]`,
constant `.959181065`; sampled min `.159996678` at support23 vertex, all
P2 vertices/mixtures positive (Phase24 w3). Large coefficient cancellation vs
margin `.16` → high sensitivity/conditioning, naive rounding may need fine
denominator.

## 2. Algebraic field / exact verification

`u1=1/(2cos(π/7))` is the root of `x³−2x²−x+1=0` (residual0; discriminant49,
degree3, all real). `θ=7/(1+2u1)` in `Q(u1)`. W entries and polynomial
coefficients for `C_full,target` lie in `Q(u1)`; `ln(1/u1)` is transcendental,
and `C0*` is a numerical real; for exact certificate:
- enclose `u1` by rational intervals (e.g. bisection on minpoly);
- enclose `ln(1/u1)`, `lnC0*` via rational series with remainder;
- do all polynomial identity checks coefficient-wise in interval extension of
  `Q(u1)` (basis 1,u,u²; reduce u³=2u²+u−1);
- verify PSD blocks via exact rational LDL^T (round Gram entries to common
  denominator D); residual bounds vs PSD margin and compact ranges of p_i
  (`0≤p_i≤m`? at least p_i≥0, sum1; z bounded via B) dominate.
No actual Gram/coefficients available in Phase24 (infeasible), so reconstruction
not executed here.

## 3. Multiplier/SOS/denominator variants (tractable symmetry)

- Handelman d5/d6 with G2 orbit basis: use sparse LP; maybe restrict to selected
  orbits/low-rank; ranks unknown.
- Quadratic module level2: `L=σ0+Σ p_i σ_i` with σ_i SOS of degree2/3 or
  multipliers p_i p_j / quadratic; invariant Gram matrices under G2 order392
  can be averaged; block dimensions can be reduced by symmetry; identity
  degree4/5.
- Denominator strategies: rationalize/round only at final stage; use common
  denominator D; exact LDL and interval residual; high coefficient range
  implies need enough D/PSD margin; alternatively solve dual Farkas exactly to
  certify infeasibility.
- Analytic decomposition using `p≥0,Wp=m`: not found; could try express L via
  collision `C_full`/energy `T` bounds or entropy inequalities; no explicit
  SOS/Handelman decomposition derived.

## 4. Files

- [scripts/01_degree_field_summary.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase25/pod_s_spectral/w4_degree_theory/scripts/01_degree_field_summary.py>)
- [outputs/01_degree_field_summary.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase25/pod_s_spectral/w4_degree_theory/outputs/01_degree_field_summary.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase25/pod_s_spectral/w4_degree_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
