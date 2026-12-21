# Pod S — POD_REPORT (Phase 5)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-74` |
| Phase | 5 — H3 attack for rho2 |
| Write scope | `runs/phase5/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-5 complete |

## Verdict
H3 with a universal finite constant remains OPEN. Proved general
size-dependent bound `R(G,H)=ρ₂(G⊠H)/(ρ₂(G)ρ₂(H)) ≤ min(|V(G)|/ρ₂(G),
|V(H)|/ρ₂(H)) ≤ min(|V(G)|,|V(H)|)` via slice marginal pseudoexpectations
(w3). Q² 21-set (independently verified 210 pairs, 0 conflicts) forces
`C≥21/ρ₂(Q)²`; with numerical `ρ₂(Q)≤4.006566` gives `C≥1.308202>θ(Q)/4=
1.3041887` (or exact `21/16=1.3125` if ρ₂(Q)=4), killing the Phase-4
`C≤5/4 ⇒ F₂(Q)≤5<θ(Q)` route; rigor caveat: `ρ₂(Q)≤4.00657` is a numerical
rounded-dual residual bound, not exact rational PSD, so exact statement is
`[ρ₂(Q)≥√(21/(5/4))=4.0987803] OR [H3 C≤5/4 fails]`. w2 reports Paley13
`α(P13²)=13`, `ρ₂(P13)=3.00000000006`, `ρ₂(P13²)=13` ⇒ `R=13/9≈1.44444`
(conservative ≥1.43486), not independently re-certified. No unbounded-ratio
family found; necessary condition constant H3 ⇒ `Θ(G)≤Cρ₂(G)` all G,
`C≥sup_G Θ(G)/ρ₂(G)`.

## Key results
- **w1:** Q² correction verified; n≤6 all 207 graphs exact α(G²), max ratio
  1.25; all 1326 pairs |V|≤5 max R=1.25; exact equality theorem θ=ρ₂ factors
  ⇒R=1; theta comparator d unbounded evidence (Mycielski complements).
- **w2:** Paley13 R=13/9 reported; Mycielski complements α(M_k²)=5 (Ramsey
  R(3,3)=6 bound) ⇒R=5/4 constant despite θ growing; family table C5 1.25,
  C7 10/9, C9 1.125, C11 1.08, Kneser/Paley9 R=1; no unbounded sequence.
- **w3:** proved size-dependent H3 bound (slice marginals); necessary condition
  Θ≤Cρ₂; obstruction data (forced C lower bounds; d values).
- **w4:** independent Q² 21-set and C bounds rationals; α(G²) exact table
  (C5 5,C7 10,C9 18,C11 27,Petersen 16,Grötzsch 25,Paley9 9,KG(6,2) 25);
  45 pair search max 1.25; Q³ bound.
- **w5:** independent Q² set, ρ₂(Q) interval 4≤ρ₂(Q)≤4.006566, C lower
  bounds, anchors; audit pass; discrepancies tolerances only.
- **Lead:** Q² 21-set verification; honest C lower bound and rigor nuance;
  Phase-4 conditional correction; synthesis.

## Blockers
Universal finite C for H3 (prove rounding with universal loss, or unbounded
family Θ/ρ₂→∞); exact/interval certificate of ρ₂(Q)<4.09878 to remove rigor
caveat; independent Paley13 verification; F₂(Q)<θ(Q) after C≥1.3082 needs
n≥2 control (n=1 gives 4C≥5.2328>θ(Q)). Files: PHASE5_RESULTS.md, BLOCKER.md,
LEDGER.md, ROSTER.json, POD_REPORT.md/json, README.md, lead/, w1_h3_theory/,
w2_unbounded_search/, w3_h3_upper/, w4_h3_cert/, w5_h3_verify/.
