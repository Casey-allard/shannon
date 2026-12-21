# Pod S — Phase 4 BLOCKER (task-68, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Evidence under `runs/phase4/pod_s_spectral/`. Target
`Q=Q_H=Q_{<(1,2,3)>}`, 49-vertex normal Cayley graph; `θ(Q)=θ(C7)^3/7=5.216754752740535`,
`α(Q)=4`, `α(Q²)∈[21,23]`.

## B1. Main new finding: finite-level separations exist; all-n separation conditional on H3

- **Lasserre-2 `ρ₂(Q)=4=α(Q)`** (w1): strictly below θ(Q) by 1.21675475.
  Certified numerically `4 ≤ ρ₂(Q) ≤ 4.00657 < θ(Q)` via primal feasible
  moment matrix (SCS, min eig −1.8e-8) and rounded dual residual certificate
  (denom 1e6, PSD +8.2e-6, objective 4.00001, residual sum 0.00656).
- **VSC(Q)=5.07863647 < θ(Q)** (SCS 5.07863466) (w3): strict finite-level
  separation by 0.1381183 (2.65%); symmetry-reduced perspective SDP.
- These are **finite-level only**: ρ₂ is supermultiplicative (not all-n upper
  bound); VSC is non-submultiplicative (C5 counterexample). No finite number is
  promoted to a Θ bound.

**Conditional all-n theorem (H3 ⇒ Q separation).** If H3 holds for ρ₂ with
constant `C<θ(Q)/4=1.3041886882` (C=5/4 sufficient, forced C≥5/4, observed sup
ratio 1.25), then `Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)`; `F₂` is exactly multiplicative under
H3, cohom-monotone (H2 proved), normalized. Missing: **H3** (open; C=1 false;
no finite-C proof, no unbounded sequence). Even granted, this separates Q only,
not C7: covering direction is `Θ(C7)³≥7Θ(Q)` (lower bound on C7), and the
conditional equality theorem only says `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`.

## B2. No all-graph monotone multiplicative functional below θ(Q) found

- Reflexive hom-density monomial LP with Q constraints gives finite-testbed
  f(Q)=√21=4.582575695<θ(Q), but all extremals fail global validity on
  connected/disconnected graphs and cohom monotonicity (explicit exact
  counterexamples: lead `K2+K1` f=0.3506<2; extended `c2→c5` f=4.2993>2.0).
- Weighted-type/Vrana: Q vertex-transitive ⇒ uniform type maximizes concave
  Aut-invariant refinement; nonuniform weighted theta values lower than uniform
  (spike50 3.096, Dirichlet 4.562, line 4.996 vs uniform 5.2168) do not yield a
  spectral point below θ(Q). θ′=Delsarte=θ.
- Asymmetric corners: K̄2 forcing; `C_λ` exact conflict (Q threshold
  λ_Q=2.348>1; Q̄ λ0=0.6520943 vs K̄2 λ≤0.5; product ≥49); wrong-side
  operations fail on Q̄ (α(Q̄)=8); tensor roots stay θ.
- Quotient/coset covering: `π:C7³→Q` 7-fold covering, `Θ(C7)³≥7Θ(Q)` wrong
  direction for upper-bounding Q; H-invariant code rate =Θ(Q) unknown;
  weighted theta on cover =θ(Q). No H-invariant all-graph functional.
- PSD box: no rank-4 negative-obtuse Gram (only rank-4 would give Φ_box=5<θ);
  rank-6 witness gives ≤7>θ. Haemers minrank 7>θ. Inertia 21. Others ≥θ.
- **Missing lemma:** a new C1–C4 corner family with `C(Q)⊋TH(Q̄)`,
  `C(Q̄)⊊TH(Q)`, C5 tight (K̄2 forcing/product constraints block natural
  enlargements), or a new monotone multiplicative functional with
  `f(Q)<θ(Q)`; or a proof no such standard mechanism exists.

## B3. Secondary blockers

- VSC closure: prove exponential absolute deficit `VSC(Q^n)≤(cθ(Q))^n` i.o.
  (c<1) or ratio→1; VSC not submultiplicative.
- PSD box `r_+(Q)≥5` exact lower bound (to rule out rank4 separation).
- ESH k=3 / Terwilliger 3-point on Q not computed (w1 wrap budget); unknown if
  any stronger local hierarchy equals α(Q)=4 (likely; Lasserre-2 already exact).
- H3 constant for ρ₂ (Phase-1 open) is exact missing law for the conditional
  all-n Q separation.

## Single most important blocker to carry forward

> **Prove H3 for ρ₂ with `C=5/4` (then `F₂(Q)≤5<θ(Q)` is an all-n separation
> of Q, and F₂ becomes a monotone multiplicative spectral point), or find a
> genuinely new monotone multiplicative functional/corner with `f(Q)<θ(Q)`
> outside the killed reflexive-monomial/corner/quotient classes.**
