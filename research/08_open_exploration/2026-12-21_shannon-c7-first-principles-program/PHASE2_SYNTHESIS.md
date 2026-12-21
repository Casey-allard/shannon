# Phase 2 synthesis — proof-development round 2

**Date:** 2026-12-21. **Team:** same six pods, 36 agents.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-2 ledger: 71 entries, 0 solution claims
(26 valid fragments, 10 proved, 12 conditional, 10 refuted, 5 prior art,
4 overclaim, 2 open, 2 other).

## Main target: the 49-vertex quotient Q_H

- All eight quotient graphs are **one GL(2,7)-isomorphism class** (`Q=Q_(1,2,3)`):
  49 vertices, 637 edges, 26-regular, vertex-transitive, Aut order 294,
  rank-11 translation scheme, not SRG/Paley/product.
- Exact: `alpha(Q)=4` (735 maximum 4-sets), `omega=8`,
  `theta(Q)=θ³/7=-35+98y−42y²` with `y=2cos(π/7)`, numerically
  5.216754752740535. Pod V accepts an exact algebraic certificate.
- `theta(Q^2)=theta(Q)^2=27.214530150240957`; Delsarte LP and Schrijver
  theta' equal theta on Q and all powers; no gap found. Fractional clique
  cover = 49/8 = 6.125. Haemers probes find no rank ≤5.
- Finite codes: `alpha(Q^2) ∈ [20,27]` (verified 20-set; lift 980 words into
  C7^6, rate 3.1516478), `alpha(Q^3) ∈ [80,141]`.
- **Conditional equality theorem remains:** if `Theta(Q)=theta(Q)` then
  `Theta(C7)=theta`. Equivalently if `Theta(C7)<theta` then
  `Theta(Q)≤Theta(C7)^3/7<theta(Q)`.
- Open: no all-n code family approaching 5.21675 and no multiplicative upper
  bound below theta(Q).

## Sparse tensor Q~ route

- **Repaired 40×40 interval Krawczyk** (covering all 40 distinct symmetric
  equations, independently audited in exact rational intervals) proves
  `Q(T)≥4` for the O34_allones tensors in the F357 and F367 families.
  F567 stays numeric-only. Original 36×36 Krawczyk was retracted.
- Lead found exact O7 D4 certificate; 11/16 Phase-1 support strata are
  coordinate-sealed for all admissible T. 31 new 77-support escape strata
  enumerated; hard sparse candidates remain.
- No Q(T)=3, no certified Q~(T)<θ, no new spectral point H(T)<θ. The earlier
  tangent-rank "stratum dominance" claim was retracted; the Phase-1 generic
  full-77 maps-only-rank-64 dominance stays valid.

## Entropy and global optimization

- No all-n proof of TRMI(1/8), no certified-global counterexample inside the
  stated window at n=3/4. Stronger EOH remains locally refuted and out of scope.
- New proved spectral identities and sufficient candidates: `S8`
  (`nΔ≥(1/8)ln(1+χ²)`) fails local KKT; **RENYI(3/2)**
  (`8nΔ≥D_{3/2}`, `α*=1.693415`) survives S62/S65; no proof. Exact n=2/3 KKT,
  exact rational certificates, DNN value θ^{-n}; global optimality remains open.

## Closure and Schatten-p

- Pod S exact-falsified the main reflexive-closure hom-density monomial
  hypothesis: all 31 connected loopless F≤5 satisfy
  `t_F(C7)=t_F(C6)(6/7)^{d_F}`, forcing f(C7)≥3.5 when f(C6)≥3.
  Larger-F LP sub-theta points were invalidated by exact disconnected-graph
  counterexamples and monotonicity failures. Asymmetric-corner and
  weight-type candidates killed or conditional; `F_2/ρ2` still only
  numerically theta-tight (H2 proved, supermultiplicative, H3 open).
- Pod A proved the **rank-7 d=2 G_p classification**: every rank-7 d=2
  representation is block-diagonal similar to N7, giving
  `G_p(C7)≤(7/2)2^p` and exactly that on the rank-7 stratum; any sub-θ
  counterexample needs rank≥8 at d=2 or d≥3. All searches stayed above θ.
  The block-identity Schatten lemma `Σσ_i(M)^p≥d n^p` is an open conjecture.

## Corrections recorded this round

- `theta_box` closure is prior art (Stage-27); G_p is the only new Pod-A lead.
- Q_H subgroup quotient concept is prior art (Cycle-18 S18.1); the 49-vertex
  theta-tightness specialization is the new target.
- Invalid 36-row Krawczyk, tangent-only dominance, early `q2_milp`/`q2_delsarte`
  bugs, G_p `n^p` trace claim, and several reporting/tolerance errors were
  retracted in the ledger.

## Next round

1. **Q_H:** seek an all-n code family toward theta(Q), or a symmetry-reduced
   upper bound below theta(Q); exact `alpha(Q^2)=27?` is the finite test.
2. **Q~:** continue hard sparse candidates (F567 O34, hard P3/77 supports),
   attempt exact Q(T)=3 or a proof Q~≥7/2/4.
3. Secondary: RENYI(3/2)/TRMI proof, G_p block-identity lemma, F2 H3.

No finite-level number may be promoted without the all-n theorem.
