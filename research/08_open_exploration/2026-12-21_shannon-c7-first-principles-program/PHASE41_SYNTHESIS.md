# Phase 41 synthesis — P6 LP vertex sampling blocked by solver time

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-41 ledger: 29 entries, **0 solution claims**.

## P6 LP formulation (verified)

`P6={p≥0: W1^{⊗6}p=θ^{-6}1}` has 117,649 variables, rank 15,625.
The reduced sparse matrix `A=R^{⊗6}` (`R=W1[:5,:]`, rank5) is
15,625×117,649 with 11,390,625 nonzeros; `b=θ^{-6}1`.  Uniform and known
K/K* crystals satisfy the constraints to ~1e−18.  Affine dimension is
102,024; vertices have support ≤15,625.  Known uniform-hitting crystals
were argued to be degenerate vertices of the full P6.

No random-objective LP vertex was actually returned:

- Pod S w2: one Gaussian objective with HiGHS `time_limit=25` hit
  time-limit status (`success=False`, no vertex).
- Pod E w1/w2: HiGHS runs of 180–240 s timed out; zero vertices/objectives.
- Solver-time failure is not P6 infeasibility; known crystals are feasible.
- Hence no P6 vertex R2/R_phi values exist; the finesse of generic
  vertices vs degenerate crystals is unresolved.

## Baseline correction

The n6 minima are not attained by one crystal:

- `R2=.021955432225` at the orbit5 R2-min, whose R_phi is `.327422050195`;
- `R_phi=.296847404341` at a different orbit/order, whose R2 is
  `.171954789950`.

The earlier pairing `.030747108/.296847404` mixed K* R2 with another
orbit's R_phi minimum; K* R_phi is `.328194578473`.

Same-K coset/random scans found no improvement.  No R2/R_phi≤0
counterexample; no all-n proof.  No Θ(C7) bound moved.
