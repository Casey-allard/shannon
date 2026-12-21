# MS-QUAD partial exact record (stopped per Round-2 directive)

The lead's 19:20 EST directive refuted PO-2 (`P2-W22-MS-QUAD-47`) by Vrana
monotonicity under gate v7 and instructed the lab to stop counterexample searches
for dead objects while keeping exact work already done. This directory retains
that work and makes no proof claim.

Object: `phi(G)=1/q(G)`, `q(G)=min_{x∈Δ} x^T(I+(4/7)A_G)x`.
Refutation would require a pair `G,H` and `x` with `x^T M_{G⊠H}x < q(G)q(H)`.

## Exact rational q(G) values (`../explore/`)
- `msquad_core.py`: exact rational solver `q(G)` by full support/KKT enumeration
  (stationary point `M_S x=λ1, Σx=1, x≥0` on every support S), verified against
  independent numerical projected-gradient minimization on all 52 graphs n≤5
  (0 lower numeric violations).
- `small_graphs_q.json`: **52/52** unlabeled graphs with n≤5 (1,2,4,11,34),
  exact rational `q`, `phi`, minimizer support/x. Reproduces candidate gate values:
  `q(C5)=3/7`, `q(C7)=61/201`, `q(Cbar7)=61/140`, `q(C6?)` etc.
- `small_graphs6_q.json`: **156/156** unlabeled graphs on n=6, exact rational q.
- Selected exact values: `q(C7)=61/201` (`phi=3.295081967`), `q(Cbar7)=61/140`
  (`phi=2.295081967`), `q(C5)=3/7` (`phi=7/3`), `q(P6)=61/201`, `q(C4)=1/2`,
  `q(K2)=11/14`, `q(K3)=5/7`, `q(K4)=19/28`.

## Negative pair screen (`scan_pairs.py`, `pair_scan_hits.json`)
- 1450 graph pairs: all unordered pairs among the 52 n≤5 graphs, plus
  `C6,C7,Cbar7,P6` each paired with every graph on ≤4 vertices.
- Each product minimized by multi-start projected gradient (20 starts, 800 iters);
  compared with exact `q(G)q(H)`. Result: **0 hits** (`gap < -1e-7`); 988 pairs had
  numerical gap `<1e-4` (987 ties within `1e-9`, one +1.53e-9 noise).
- This is a finite negative screen and NOT evidence of a proof.
- The n=6-vs-n≤5 scan (`scan6.py`) crashed on a graph6 parsing bug and was **not**
  rerun after the lead's stop directive; `scan6.log` records the stopped state.

No asymptotic upper bound is claimed.
