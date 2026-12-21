# Phase 12 synthesis — wildcard tests: Fourier-width dead, m=4 quotients

**Date:** 2026-12-21. **Team:** Pods E,S,L,A,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-12 ledger: 31 entries, **0 solution claims**.

## Wildcard Fourier-width lemma is false

The proposed lemma `H₂(q)≤(n/3)ln7` for the normalized Fourier distribution
`q_ξ=|p̂(ξ)|²/||p̂||²` is false at exact `u1` global minimizers already for
n=1,2,3.  Examples:

- n=1 p1: `H₂(q)=.78615230 > .64863672`;
- n=2 p2 (nonlinear vertex): `H₂(q)=1.80688767 > 1.29727343`;
- n=3 `p1³`: `2.35845689 > ln7=1.94591015`;
- n=3 `p1⊗p2`: `2.59303997 > ln7`.

The true collision bound still holds at all these points.  Rényi-2
uncertainty has the direction
`H₂(p)+H₂(q)≥n ln7`; Fourier-width was only a sufficient condition for
collision and is not necessary.  No q-only linear width can imply the
collision floor: `p1^{⊗n}` forces any width constant above `.7861523`,
which is too large to recover `H₂(p)≥(2/3)n ln7`.

The true collision/entropy floor remains open and unrefuted.

## Gibbs variational wildcard: wrong direction

`D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p)`, so the Gibbs variational
functional with local potentials provides an **upper** bound on minimum
entropy, not a lower-bound certificate.  No `D_f<ln49` counterexample was
found; numerical dual values are above `ln49`, and local potentials are
far from tight on the global hyperplane.  This wildcard route is dead as a
lower-bound proof.

## m=4 theta-tight quotient graphs

For independent lines `H≤F7^4`, `Q_H=C7^⊠4/H` has 343 vertices.
There are **8** line orbits; **6** are θ-tight with
`θ(Q_H)=θ(C7)^4/7=17.307456172184565` (the earlier five was the θ′ count).

Certified finite independence bounds (final Pod V correction):

- exact α=15 for `(1,1,2,3)` (deg80), from its own HiGHS MILP; independent
  of any α(C7^4) assumption;
- `15≤α≤16` for `(1,1,1,3)` (deg78) and `(1,1,1,2)` (deg72);
- `14≤α≤16` for `(0,1,2,3)` (deg80), `(1,1,2,2)` (deg76),
  `(0,1,1,2)` (deg68);
- non-tight `(0,0,1,2)` has α=10 exact; non-tight `(0,1,1,3)` has
  `14≤α≤16`.
- The upper 16 comes from `7m≤α(C7^4)≤112`; the bare theta upper is 17.
  No independent set ≥16 was found. The exact values of the remaining five
  θ-tight quotients are open.

Pod L's reported exact `α=15` (and `α≤15`) used `α(C7^4)=108` as an exact
input.  That is invalid: the authoritative record has only
`108≤α(C7^4)≤112` (Lean upper 114), so 108 is a lower bound, not an exact
value.  Pod V retracted this in `P12-CORR-ALPHA108`; only the
`(1,1,2,3)` exact value survives from its own MILP.
Each independent m-set in `Q_H` lifts to a 7m-word code in `C7^4`.  The θ-tightness
`Θ(Q_H)=θ(Q_H)` remains open for all six.  The one-way implication still
holds: if any one is θ-tight, then `Θ(C7)=θ(C7)`.  The proposed target
`α(Q_H²)≥300` would contradict `θ(Q_H)²≈299.548`; no `Q_H²` code was
constructed.

## Correction: n=2 interval B&B lower bound

The Phase-12 report of a certified n=2 global lower bound `1/16` from box
B&B was **invalid** — it aggregated the maximum seen box bound instead of
the minimum over open leaves.  The correct certified lower bound from that
run is `0`.  The Phase-11 rigorous lower bound
`m₂(s)≥.0908519569864053` remains valid separately.  n=2 global optimality
is still open.

## Carried

`α(Q_H²)=21` exact finite remains valid.  No finite-only value or
conditional bound has been promoted to a Θ(C7) estimate.
