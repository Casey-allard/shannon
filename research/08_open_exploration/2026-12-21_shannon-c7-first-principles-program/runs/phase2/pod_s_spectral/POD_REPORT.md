# Pod S — POD_REPORT (Phase 2)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-61` |
| Phase | 2 — strict spectral points beyond ρ2 closure |
| Write scope | `runs/phase2/pod_s_spectral/` only |
| Corridor | **unchanged**: `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no unproved all-n claim |
| Status | Phase-2 complete; all six members completed |

## Verdict
No genuinely new admissible monotone multiplicative invariant/closure with a
strict value below θ(C7) was found. Main new graph-limit hypothesis (reflexive
hom-density monomials) was exact-falsified for all connected F≤5 (LP optimum
f(C7)=3.5; exact C7=(7/6)C6 identity) and its larger-F sub-θ finite-testbed
extremals were falsified on disconnected graphs (exact rational) and by
cohomomorphism monotonicity failures. ESH, inertia, Schrijver θ′, Φ_box
closure, VSC closure are θ-tight/≥θ/invalid; asymmetric corners killed by
K̄2 forcing and interval contradiction; tensor-root corners open but value
stays θ on vertex-transitive graphs; weighted-type route gives only weighted
category points, not C7.

## Key results
- **Reflexive hom-density algebra:** t(F,G^refl) exactly strong-product
  multiplicative (I+A_{G⊠H}=(I+A_G)⊗(I+A_H)); real-exponent monomials exactly
  multiplicative; positive exponents fail validity; single negative fails
  validity/monotonicity. LP over all 38 connected F≤5: min f(C7)=3.5; exact
  identity hom(F,C7^refl)=(7/6)hom(F,C6^refl) for all 31 connected F≤5 ⇒
  f(C7)≥(7/6)f(C6)=7/2 (dual marginals only C6+edgeless). Larger-F LP drops to
  √10 or Θ_lo but those monomials fail validity on disconnected graphs
  (K2⊔K1⊔K1 etc.) and monotonicity (conn pairs). Ordinary hom-density
  monomials impossible; complement densities not multiplicative.
- **Closure operations:** catalytic identities (no new point); target closure
  f_β=inf_{G≤_cT}β(T) equals β when monotone; Φ_box target closure exact
  counterexample (f(C7)=3 would need f(C7²)≤9 vs α=10); operator norm fails K̄m.
- **Weighted-type (w1):** strict C5 gap gives weighted-bloy-up-category point
  only, no C7 conclusion; C=min_f F_f not P1–P4; θ vs H_f minimizer crossing;
  W32.3 any f≤θ pointwise ⇒ f(C7)=θ. All 120 C5 types n≤4 have α=θ=θ′;
  named H5(U): α=25 exact, θ=30.0000000, θ′=29.0018117<θ; new F_θ′ candidate
  valid/pinned/monotone at graph level but P1–P4 open and G27=9>7 fails.
- **Nonconic invariants (w3):** ESH k=3,4 on C7² = θ² exactly (to 2–3e-8
  tolerance), no improvement over θ; ESH exact α on C5,C7 at k=3; k=5 not
  finished. Inertia B_n: 3,21,117,825,5853,45765,... root→7>θ; killed.
  Schrijver θ′≈θ; FC cover (7/2)^n; no exponential absolute deficit.
- **Asymmetric corners (w4):** K̄2 forcing theorem; C_λ=conv(TH(Ḡ)∪λVP(G))
  exact interval contradiction (C7<θ needs λ>0.7033054214; K̄2/C3 needs λ≤1/2;
  gap 0.2033054; product ≥7 fails; C7² 9.8<α=10). Tensor-root D_k^A/B: strict
  set enlargement of TH on C5 exists (x=(0.8,0.4,0,0,0.4)), axioms partly open,
  vertex-transitive value exactly θ for every k. No admissible sub-θ corner.
- **Certification (w5):** anchors no discrepancies; exact hom-density
  identities; LP dual/complementarity reproduced; disconnected-graph exact
  falsifications; monotonicity violations; VSC C7²=10.9367220726; Φ_box integer
  rank certs; inertia/ESH/asymmetric threshold checks; tolerance/discrepancy
  list (phase2_audit_report.json).

## Blockers
See BLOCKER.md: (B1) exponential absolute deficit / new non-θ-dominated
invariant; (B2) reflexive monomial residual global-validity question; (B3)
crossed C1–C4 corner functor; (B4) weighted-type P1–P4/G27/asymptotic gap;
(B5) minor ESH k=5, numerical LP 3.5 not exact rational, tolerances.

## Files
Top: PHASE2_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json,
README.md. Lead: PHASE2_LEAD_NOTES.md, README.md, submission.md, scripts/
reflexive_monomial_lp.py, outputs/reflexive_monomial_lp.json. Workers:
w1_weighted_type/, w2_closure_hypotheses/, w3_nonconic_invariants/,
w4_asymmetric_corners/, w5_phase2_cert/ (each README/submission/scripts/outputs).
