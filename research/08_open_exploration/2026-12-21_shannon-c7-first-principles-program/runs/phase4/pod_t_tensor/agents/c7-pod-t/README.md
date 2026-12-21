# c7-pod-t — Phase 4 lead (task-69)

Same 6 roster (no new agents). Phase-4 writes under `runs/phase4/pod_t_tensor/`.

**Lead work.**
- `scripts/fullrank_o34_search.py` — general non-symmetric (84-var) least-squares
  search for full maps-only rank D4 solutions on O34_allones F567/F357/F367
  (diagnostic; F567 numeric ranks 58–59, no rank-64 point found; run stopped
  before output persisted, recorded as diagnostic in PHASE4_RESULTS).
- Coordination/audit triage: identified w3 E77_9 / E77_20 Krawczyk64 passes and
  routed to w1/PodV/w5 for exact-rational Fraction audit; reconciled retractions
  (w3 36-row Krawczyk, w5 tangent stratum dominance), acceptance statuses, and
  the new all-T support-size threshold; compiled root deliverables.

**Phase-4 outcome:** no corridor move. Two hard sparse 77-escape tensors E77_9
(idx 9, size 33, ranks (7,7,7)) and E77_20 (idx 20, size 34, ranks (7,7,6))
are now **accepted computer-assisted exact with `Q(T)≥4`** (maps-only Jacobian
rank 64; exact-rational Krawczyk64 on all 64 equations; w1/w5/PodV independent
audits: exact margins ~3.06e-7 / 3.58e-7). New all-`T` bound: every support with
≤6 nonzero off-diagonal triples (support ≤13) is coordinate-sealed ⇒ `Q(T)≥4`
for all tensors on that stratum (P3 and all 77 families). F567 O34 remains
numeric-only (general maps-only rank max ~59); other hard P3/77 candidates
remain numeric-only (tiny D4 residuals, no Q=3 flag; w4 420-candidate screen
zero flags). Details in `../PHASE4_RESULTS.md`, `../BLOCKER.md`, `../LEDGER.md`.
