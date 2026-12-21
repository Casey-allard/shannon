# Phase 4 / Pod S / c7-s-w2 — graph-limit / weighted-type functionals on Q_H

**Write scope:** this directory only
(`runs/phase4/pod_s_spectral/w2_graphlimit_qh/`).  No git, no installs, no `__pycache__`,
no writes outside.  Prior phase dirs read-only.

## Target built and verified

`Q = Q_H = Q_{<(1,2,3)>}`, Cayley graph on `Z7^2` with
`S_H=pi({-1,0,1}^3\\{0})`, `pi(x1,x2,x3)=(x2-2x1 mod7, x3-3x1 mod7)`:
**49 vertices, 637 edges, 26-regular, connected**, `S_H` size 26, 26 multipliers only
`{1,6}`; affine automorphism group `Z7^2 : C6` of order **294** (verified by enumerating
all 2016 matrices in `GL(2,7)`; stabilizer of `S_H` has order 6); adjacency algebra rank
**11** (11 distinct eigenvalues).  Verified exact:
`alpha(Q)=4` (MILP exact), `omega(Q)=8` (MILP on complement), spectrum min
`-6.405813`, max `26`, Hoffman bound `9.686066 > theta(Q)`,
`theta(Q)` SDP `5.216754757` vs closed form `theta(C7)^3/7=5.2167547527`.
`alpha(Q^2) in [21,23]` is taken from the Phase-3 record (lower bound 21 used as an
exact constraint); no independent Q² computation attempted.

## Verdicts

1. **(a) Reflexive hom-density monomials with Q constraints — falsified.**
   Extending the Phase-2 LP with the exact constraints `f(Q)>=4` and
   `f(Q^2)=f(Q)^2>=21` (so `f(Q)>=sqrt21=4.582575695 < theta(Q)=5.216754753`) makes the
   LP feasible with **f(Q)=sqrt21 exactly** for all three F sets (lead F, all connected
   F with <=5 vertices, extended F with cycles/paths >=6), including with the known
   `f(C7)>=Theta_lo` constraint.  `small_F`/`extended_F` candidates satisfy
   `f(C5)=sqrt5`, `f(G27)=6<=7`, `f(Q)=sqrt21<theta(Q)`, `f(C7)>=Theta_lo`.  But every
   candidate fails global validity: random connected graphs give `f<alpha` (28-31
   violations), and disconnected graphs give massive violations (e.g. `K2+K1`:
   `f=0.3506<alpha=2` for the lead-F candidate; worst extended `drand_7`:
   `f=0.0369<alpha=6`).  All candidates also fail cohomomorphism monotonicity (explicit
   `conn5` witnesses in `outputs/03_validate_qh_candidates.json`).  Hence no valid
   monomial was found; the LP optimum `sqrt21` is only a finite-testbed artifact.
2. **(b) Weighted-type / Vrana refinements — no improvement possible by symmetry.**
   Proved: for any spectral point `f` and vertex-transitive `Q`, `P |-> F(Q,P)` is concave
   and Aut(Q)-invariant, hence `F(Q,P)<=F(Q,U)` and `f(Q)=F(Q,U)`; type-adaptive
   refinements cannot exceed the uniform value.  Numerically (Marton weighted-theta SDP,
   SCS): uniform `theta(Q,U)=5.216754422` (closed form 5.216754753), nonuniform types
   `spike_50 -> 3.096196`, `random Dirichlet -> 4.562305`, `line-weighted -> 4.995716`
   (all strictly below uniform).  Also `Theta(Q,P)<=theta(Q,P)<=theta(Q)`.
   Delsarte LP = theta' = theta on Q and powers (Phase 2/3 record); spectrum/Hoffman
   bound is weaker (9.686).  No type-adaptive or Fourier/character functional gives a
   value below theta(Q) at uniform.
3. **(c) Quotient/catalytic/target-cover closures — no new all-graph parameter.**
   A Q-specific value or typed capacity is not a well-defined monotone multiplicative
   function on all finite graphs (no values on `K1,K_n,Kbar_m`, no S1-S2-S3 extension);
   typed capacities are bounded by theta(Q).  Phase-2 closure theorems apply but produce
   no new non-theta-tight base bound on Q; the only useful closure statement remains:
   a new spectral point below theta(Q) on Q would be needed, circularly.

## Calibration summary

- C5: `small_F` and `extended_F` candidates give exactly `sqrt5`; `lead_F` candidate
  gives 2.628>sqrt5.
- G27 quality: `small_F` and `extended_F` give 6<=7; `lead_F` gives 15.732 (fails the
  quality gate, still >=alpha=6).
- C7 ladder: `small_F` candidate f(C7)=3.5; `extended_F` candidate f(C7)=5.142759;
  both pass `f(C7)>=Theta_lo` in the thetaLo variants.
- Q: all candidates give `f(Q)=sqrt21=4.582575695<theta(Q)`, `f(Q^2)=21`, but are
  invalid globally as above.
- No finite-level value is claimed as a Theta(C7) or Theta(Q) bound.

## Files

- `scripts/qh_lib.py` — Q builder + verification + exact alpha MILP.
- `scripts/01_qh_build.py` — Q invariants, theta SDP, spectrum, reflexive densities.
- `scripts/02_qh_monomial_lp.py` — LP with Q/Q² constraints (all F sets).
- `scripts/03_validate_qh_candidates.py` — calibration, random/disconnected validity,
  monotonicity witnesses.
- `scripts/04_qh_weighted_type.py` — weighted theta SDP uniform/nonuniform.
- `scripts/05_qh_aut_closures.py` — Aut order/rank verification, closure remarks.
- `outputs/01_qh_build.json`, `02_qh_monomial_lp.json`,
  `03_validate_qh_candidates.json`, `04_qh_weighted_type.json`, `05_qh_aut_closures.json`.

## Reproduce

```bash
cd runs/phase4/pod_s_spectral/w2_graphlimit_qh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_qh_build.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_qh_monomial_lp.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_validate_qh_candidates.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_qh_weighted_type.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_qh_aut_closures.py
```
