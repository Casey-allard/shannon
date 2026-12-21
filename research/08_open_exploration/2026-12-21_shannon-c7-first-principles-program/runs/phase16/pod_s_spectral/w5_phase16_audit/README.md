# w5_phase16_audit — Phase 16 independent audit of sequential R_phi/R2

**Worker:** `c7-s-w5` · **task-118** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase16/pod_s_spectral/w5_phase16_audit/`.

## Files
- `scripts/rphi_audit.py` — own sequential q_i/C_i/φ implementation; H n3, p1,p2,uniform, H×H additivity, convex local perturbations; writes `outputs/rphi_audit.json`.
- `outputs/h_n3_sparse_mix.json`, `outputs/rphi_audit.log`, `outputs/verify_phase16_audit.json`.

## Certified results
- **H n3 (u1):** EH=`0.744071682376`; target nΛln(1/u1)=`0.450037047006`; **Rφ=`0.152490662954`**, **R2=`0.081251211089`**; H−L=`0.294034635370`; chain-rule residual `−1.7e-16`; Rφ,R2≤H−L; row-min H(q_i)−φ(C_i)≥0. Matches Pod E Phase14 w3.
- **Other candidates:** p1 n1 Rφ=.3279569322/R2=.2639630262; p2 n2 .4316853509/.3114687461; uniform n3 2.2197986732/2.1107982324 — all match w3.
- **H×H n6 additive:** Rφ=`0.304981325907`=2×H; R2=`0.162502422177`; target=`0.900074094011`=2×H target; EH=2×; H−L=2×. q factorizes, conditional rows/C_i concatenate, so additivity exact.
- **Local perturbations at H n3:** feasible convex face mixes all increase both quantities at small t:
  - to uniform t=.001/.01/.1: ΔRφ=+.007835/+.058615/+.388695, R2 .08381/.10689/.34008;
  - to lead n3 sparse t=.001/.01/.05: ΔRφ=+.006392/+.045941/+.166651, R2 .08311/.09983/.17455.
  H n3 is local min along tested directions, not saddle. (Zero-mode raw d perturbation invalid: d nonzero outside H support makes p negative; flagged, not counterexample.)
  H×H: by exact additivity, block perturbation gives same positive increase; full n6 nullspace not exhaustively tested.
- **Workers / LP mixtures:** no Phase16 w1–w4 JSON outputs present at audit time; no new candidate counterexamples/witnesses; LP mixture results not independently recomputed (Phase14/15 synthesis only). `pass:true`, discrepancies empty. No finite-only Θ(C7) claim.
