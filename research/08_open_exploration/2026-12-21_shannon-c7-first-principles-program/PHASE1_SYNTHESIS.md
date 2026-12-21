# Phase 1 synthesis — proof-development round

**Date:** 2026-12-21. **Team:** same six pods, 36 agents.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V's Phase-1 ledger has 80 entries (0 solution claims: 28 valid fragments,
16 conditional, 13 proved fragments, 9 refuted, 8 prior-art, 3 overclaim,
2 open, 1 other).

## Surviving proof obligations after Phase 1

### 1. Equality branch: the 49-vertex quotient `Q_H`

Pod L's universal weighted-theta ceiling `theta_w(G_A)≤θ^m` proves that a
theta-tight block system requires weighted-theta tightness, but is not enough.
At m=3, eight coset lines `H=< (1,b,c)>` with `bc=±1 mod 7` give quotient
graphs `Q_H` on 49 vertices with

`theta(Q_H)=θ^3/7=5.2167547…`, `alpha(Q_H)=4`.

**If any one of these `Q_H` has `Theta(Q_H)=theta(Q_H)`, then Θ(C7)=θ.**
This is a concrete finite equality target (better than the original v1
six-cycle statement, and falsifiable numerically). The quotient is a normal
Cayley graph on `Z7²`; its capacity is still open. Pod L screened m=2
weighted-tight systems too: 980 maximum 10-codes in three Aut orbits, but
weighted capacity is not tight there.

### 2. Strict upper bound: sparse sound pattern-fitting tensor `Q~`

Pod T:

- three maximal 77-support sound families `F357,F367,F567`; P3-star is not
  maximal;
- generic dense 77-support tensors have exact `Q(T)≥4` (two independent
  rational maps-only Jacobian witnesses of rank 64; implicit-function theorem);
- 16 exact rational `<4>≤T` certificates cover the P3 escape all-ones tensor
  and many sparse cases; the monomial hitting set is 36/70 (77-family) and
  36/56 (P3), so every P3 tensor with ≥21 nonzero off-diagonal triples and
  every 77 tensor with ≥35 are sealed at `H≥4` for every admissible spectral
  point;
- the **only remaining escape** is sparse (`≤20` nonzero off-diagonal triples
  for P3, `≤34` for 77) and singular (maps-only Jacobian rank 40 at
  `T_cover/T_Q4`). Three O34 all-ones candidates are numerical-only;
  no `Q(T)=3`, no `Q~<θ`, no `H<θ`.

### 3. Entropy global-minimizer inequalities

Pod E's Phase-1 corrections: TRMI(1/8) **holds** at the exact strict-local KKT
points S62/S65 where EOH fails; only EOH is locally refuted. No all-n proof
or global counterexample in the stated windows. Conditional bounds remain
TRMI→Θ≤3.3093664483, EOH→3.3165633946. Both fail at certified-global crystals
outside their windows; stated intervals are essential.

### 4. Tensor-power closures

Pod S proved cohomomorphism monotonicity H2 for level-2 Lasserre `rho_2` on
all finite graphs (28,594 tested pairs; pushforward proof) and proved
**supermultiplicativity** `rho_2(G⊠H)≥rho_2(G)rho_2(H)`.
`F_2=sup_n rho_2(C7^n)^{1/n}` exists by Fekete and is ≥Θ; it is not proved
to be a spectral point (exact multiplicative/additive laws open). Finite
values: 3, [3.16327,3.16461], [3.24127,3.24322], [3.27440,3.28680] for
n=1..4; deficits halve like 1/2, strongly θ-tight numerically. H3 with
constant C is open (C≥5/4 exact from C5²); no finite-data bound can absorb C.
VSC/odd-cycle/other closures fail or are θ-tight.

### 5. PSD box and Schatten-p

Pod A:

- exact `bar-chi(C7²)=14`, `bar-chi(C7³)=49`; block-simplex gives
  `r_+(C7⁴)≤146` (explicit integer strict Gram, all 2,785,160 nonedges
  negative, rank 146 mod primes and SVD), so `Phi_box(C7⁴)≤147` and
  `147^{1/4}=3.482>θ`; target ≤120 not reached and the whole block-simplex
  lift-rate is ≥3.5>θ. Stage-27 prior-art rank-24 floor is refuted by an
  explicit rank-16 symmetric Gram. Theta_box is prior art; no power law below
  θ.
- new submultiplicative Schatten-p block functional `G_p`; exact d=2
  certificate `G_p(C7)≤(7/2)2^p`, all values >θ (3.51215 at p=.005 … 6.7616
  at p=.95); `G_p≥H_f` remains open. A first-draft counterexample `G_p≥n^p`
  was arithmetically wrong and corrected.

### 6. Versioned block products

Pod L proved the weighted-theta ceiling and renormalization no-free-lunch;
perfect-conflict graphs cannot be theta-tight for m≥2. m=2 classification:
83,181 maximal codes, 980 maximum 10-codes in 3 orbits; random partial
colorings exact. m=1 theta-tightness only all seven singletons. All
no-go/sufficient results are in `runs/phase1/pod_l_lower/`.

## Next proof round

Phase 2 should focus on the two most concrete targets:

1. decide `Q_H` theta-tightness for the eight 49-vertex quotient graphs — a
   positive result gives the equality branch; a stronger upper bound
   (weighted clique cover/Haemers/umbrella defect) can refute this candidate;
2. push sparse `Q~` escape tensors with exact `Q(T)` / border-rank / algebraic
   geometry; or prove `Q~≥7/2` for all sound C7 tensors.

TRMI all-n proof and G_p/F_2 closures remain secondary conditional leads.
Pod V must audit every next claim and no finite-level number may be called a
`Θ(C7)` bound without the missing all-n theorem.
