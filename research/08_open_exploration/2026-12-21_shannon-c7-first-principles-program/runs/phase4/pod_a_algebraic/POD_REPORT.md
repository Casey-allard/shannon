# POD_REPORT.md — Pod A Phase 4 (`c7-pod-a`, task-67)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 4 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-67` (`solve-p4-a`) |
| Roster | 6 (lead + c7-a-w1..w5) |
| Targets | Q_H fractional Haemers / G_p / other nonconic bounds; G_p(C7) lower bound |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
- **Q_H theta-tightness NOT refuted.** No certified bound `< θ(Q_H)=5.216754752740535`.
  `H_f(Q_H) ∈ [√21=4.5825757, 49/8=6.125]`; best certified
  `G_p(Q_H) ≤ 6.398402` (d=3 clique partition, exact rational/Sturm);
  box-secant numerical `r_+=5` ⇒ `Φ_box=6>θ` (and not all-n multiplicative);
  θ′ = θ, θ(complement)=9.3928, fractional clique cover 6.125. Lower:
  `Θ(Q_H) ≥ √21`. Q_H verified: 49 vertices, 26-regular, 637 edges, α=4,
  ω=8, 1379 maximal cliques, θ exact = θ(C₇)³/7.
- **Major proved theorem (w4): block-identity Schatten lemma.**
  `Σσ_i(M)^p ≥ d n^p` for every `M∈C^{nd×nd}` with diagonal `I_d` blocks and
  `0<p≤1` (Rotfel'd–Thompson subadditivity + phase-averaging pinching).
  Hence `G_p(G) ≥ n^p` for every n-vertex graph; `G_p(C₇) ≥ 7^p`, so
  **`G_p(C₇) ≥ θ(C₇)` for `p ≥ log₇ θ = 0.6162986961…`** (and at p=1 both
  equal 7). Also `G_p(Q_H) ≥ 49^p`, closing `G_p(Q_H)≥θ(Q_H)` for
  `p ≥ log₄₉ θ(Q_H)=0.42443…`.
- Remaining open: `G_p(C₇)≥θ` for `p<0.6163`; `G_p≥H_f`; rank≥8 d=2 bound;
  certified Q_H fractional-Haemers/G_p bound in `[√21, θ(Q_H))`; exact
  rational rank-7 certificate for `minrank_R(Q_H)` (numeric residual 4.4e−9).
- Workers: w1 fractional Haemers/minrank fields/rings + exact F2 group-circulant
  min rank 7 (corrected from rank-formula bug 1); w2 G_p Q_H clique/Fourier/
  general tests; w3 box-secant/theta variants/rings; w4 theorem + Q_H probe;
  w5 independent Q_H verification, exact G_p(Q_H)≤6.398402 certificates,
  sibling rechecks all PASS. No finite-level Θ claim.

Artifacts: `PHASE4_RESULTS.md`, `PHASE4_BLOCKER.md`, `PHASE4_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs
`agents/{lead,c7-a-w1..w5}/`.
