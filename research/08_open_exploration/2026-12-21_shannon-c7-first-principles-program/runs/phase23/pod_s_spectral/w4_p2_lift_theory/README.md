# Phase 23 / W4 — P2 face geometry and lift assessment to P3

**Worker:** `c7-pod-s/c7-s-w4` (task-137, tree-6be26c8968d658d3)
**Write scope:** `runs/phase23/pod_s_spectral/w4_p2_lift_theory/` only.

## 0. Bottom line

- P2 has N=49, `rank W^{⊗2}=25`, affine face dim **24**, symmetry group
  `F7²⋊(C2²⋊S2)` order392; ambient monomial-orbit counts degree0..3 are
  **`[1,1,10,73]`** (vs P3 `[1,1,20,564]`) — much smaller geometry.
- Known/sampled P2 points: p2 n2 vertex support21; p1² support25; uniform
  interior support49; 300 random LP vertices all support23–25. All Q_C0*
  margins positive and much larger than P3 H:
  p2 `.161684456`, p1² `.384305579`, uniform `.959181065`;
  sampled vertex min `.159996678` (support23), max `.482186946`.
- **Lift is not automatic.** P2 proof would cover only product subclass
  `P2⊗P1` (and tensor products P2⊗P2 etc) by R_full additivity; P3 contains
  nonproduct points such as H (support49, L=.002224737), p1³, p1⊗p2, and
  P6 p_outer. A P2 certificate alone does not prove P3/P6. No P2 certificate
  assembled here; no counterexample; no finite-only Θ(C7) claim.

## 1. P2 geometry / values

`P2={p≥0, sum1, W^{⊗2}p=θ^-2 1}`; `W1=I+u1 A(C7)`, `W=W1⊗W1`; rank25
(=5²), affine dim24. Vertices support≤25 (constraint rank25). Known:
- p2 (Phase6): support21 nonuniform vertex (min entropy/Rfull among known P2
  points); C_full=.612973525,T=.228518858,R_full=.260914676,L=.161684456.
- p1²=p1⊗p1: support25, C=.503727011,T=.275720995,R=.409999807,
  L=.384305579.
- uniform (interior support49): C=.131764601,T=.619539452,R=1.407198822,
  L=.959181065.
- 300 random objective LP vertices: support distribution 23:14,24:47,25:239;
  min L `.159996678` at support23 (C=.570917273,T=.334079562,R=.226431399);
  max L `.482186946`.
Symmetry group order392; orbit counts ambient monomials degrees0,1,2,3:
`1,1,10,73` (unique cycle types6). Much smaller than P3 (`1,1,20,564`), so
Handelman/SOS on P2 would be far more tractable.

Output: [01_P2_geometry.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_s_spectral/w4_p2_lift_theory/outputs/01_P2_geometry.json>).

## 2. What a P2 proof would/wouldn't imply

Exact tensor identities: `C_full(p⊗q)=C_full(p)C_full(q)`,
`T(p⊗q)=T(p)+T(q)`, `R_full(p⊗q)=R_full(p)+R_full(q)`; `R_J,R2,Rφ`
also additive on products. Hence a proof `R_full≥0` (or a valid certificate
`Q_C0*≥0`) on all P2 plus P1 would imply nonnegativity on **products**
`P2×P1` in P3 (and tensor products P2⊗P2 in P4, etc.), by additivity. It would
NOT imply arbitrary P3/P6 points:

- P3 dim218; product locus P1×P2 dim2+24=26 (P2×P1) or products P1³ only
  dim6; most of P3 is non-product. H (support49) is not a product of P1/P2
  points; p1⊗p2 support105; p1³ support125; uniform n3 etc.
- p_outer n6 hyperplane minimizer is nonproduct (support16807); product
  P2/P3 factors cannot reach it.
- Product `H×H` in P6 has margin `.150592`; P2 p2 margin `.161684`, uniform
  `.959`; P2 geometry has much larger margins, so a P2 proof would avoid the
  active H/p_outer `.0022247` bottleneck entirely. That makes P2 evidence
  non-transferable for the hard directions.

## 3. Obstruction / what extra is needed

To lift to P3/P6 need a **non-product** argument:
- Handelman/SOS on P3 face using affine constraints and positivity, not just
  P2 orbit sums; or
- an inequality controlling `C_full`/`T` on nonproduct face points; e.g. prove
  `R_full≥0` via entropy/collision inequality or cross-coordinate structure.
P2 sign/margin evidence and any P2 certificate cannot settle P3; no P2
certificate was available here and no lift found. P3/P6 remain open; no
counterexample; no finite-only Θ(C7) claim.

## 4. Files

- [scripts/01_P2_geometry.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_s_spectral/w4_p2_lift_theory/scripts/01_P2_geometry.py>)
- [outputs/01_P2_geometry.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_s_spectral/w4_p2_lift_theory/outputs/01_P2_geometry.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_s_spectral/w4_p2_lift_theory/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
