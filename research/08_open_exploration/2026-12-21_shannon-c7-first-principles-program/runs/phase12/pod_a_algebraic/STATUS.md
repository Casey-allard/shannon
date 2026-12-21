# Pod A Phase 12 — FINAL STATUS

**Task-107** (`solve-p12-a`), tree-6be26c8968d658d3, owner c7-pod-a.
Deliverables: `PHASE12_RESULTS.md`, `PHASE12_BLOCKER.md`, `PHASE12_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`; member dirs (w4 incomplete:
only script; recorded).

**Outcome:** Gibbs variational dual with local potentials is an upper-bound
tool and cannot certify the entropy lower floor (wildcard direction error;
n3 local D 4.573–4.711 > ln49; local potentials not tight on p_H; no D<ln49
counterexample). Fourier-width wildcard refuted at n3 by explicit LP vertex
(R<1,H2q>ln7; w5 recompute R=.3722,H2q=2.9342; w3 stored .4246/2.8025 also
violates). Exact rational box B&B for n2 valid but LB=1/16 at 60 nodes — far
too weak; finite certificate logically possible but not practical with naive
box B&B; need tighter bounds/rational SOS K1/K2+support reduction. Corridor
unchanged; no finite-level Θ claim.

**Late addendum:** w4 README/submission/outputs arrived and integrated; all 6
member dirs complete. w4 independently confirms U(φ)=logZ(φ)−max E_pφ is an
upper bound on min entropy; non-invariant order-3 hyperplane indicator
φ_α=α·1_{x0+2x1+3x2=0} gives U=log(294+49e^α)−α → ln49 from above as α→∞
(nonlocal potentials approach sharp value but no lower certificate); partial
n2 U 3.0034–3.0553, n3 TI1 4.5829>ln49; rational B&B over P3 impractical.
No change to verdict.
