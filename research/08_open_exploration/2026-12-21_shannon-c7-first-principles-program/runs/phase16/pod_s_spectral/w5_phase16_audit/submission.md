# w5_phase16_audit — Phase 16 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-118** · **tree-6be26c8968d658d3**
**Status:** complete; pass true; no discrepancies. Write scope only `runs/phase16/pod_s_spectral/w5_phase16_audit/`.

## Deliverables
`README.md`, `submission.md`; `scripts/rphi_audit.py`; outputs `rphi_audit.json`, `rphi_audit.log`, `h_n3_sparse_mix.json`, `verify_phase16_audit.json`.

## Findings
- **H n3 u1:** EH=.744071682376, target=.450037047006, **Rφ=.152490662954**, **R2=.081251211089**, H−L=.294034635370, chain residual −1.7e-16; Rφ/R2≤H−L; row H(q_i)≥φ(C_i). Matches w3.
- **p1 n1:** Rφ=.3279569322, R2=.2639630262. **p2 n2:** .4316853509/.3114687461. **uniform n3:** 2.2197986732/2.1107982324. Matches w3.
- **H×H n6 additive:** Rφ=.304981325907, R2=.162502422177, target=.900074094011, EH=2×, H−L=2×; exact by q factorization/row concatenation.
- **Local perturbations H n3:** feasible convex mixes all increase at small t — toward uniform (t=.001/.01/.1): ΔRφ=+.007835/+.058615/+.388695; toward lead n3 sparse (t=.001/.01/.05): ΔRφ=+.006392/+.045941/+.166651; R2 also increases. H is local min along tested directions, not saddle. Raw zero-mode d perturbation invalid due positivity (d nonzero outside support); flagged, not counterexample. H×H block perturbations positive by exact additivity; full n6 nullspace not exhaustively tested.
- **Workers/LP mixtures:** no Phase16 w1–w4 JSON outputs present at audit time; LP mixture results not independently recomputed (Phase14/15 synthesis only). No finite-only Θ(C7) claim.
