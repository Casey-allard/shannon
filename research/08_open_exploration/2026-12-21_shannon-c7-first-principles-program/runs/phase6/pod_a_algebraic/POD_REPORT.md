# POD_REPORT.md — Pod A Phase 6 (`c7-pod-a`, task-81)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 6 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-81` (`solve-p6-a`) |
| Roster | 6 (lead + c7-a-w1..w5) |
| Scope | `G_p(C7)` for `0<p<p*=0.12381820485186351`; top-k singular-product conjecture |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
- **Top-k singular-product conjecture survives all Phase-6 tests, unproved,
  no counterexample.** For every d-representation M of C7,
  `∏_{i=1}^{⌈7d/2⌉}σ_i(M) ≥ 1` would imply `G_p(C7) ≥ 7/2 = H_f(C7)` for
  all p>0 via AM–GM (`G_p>θ` every p, `G_p≥H_f`, `lim_{p→0}G_p=7/2`),
  closing the whole G_p program. Numerically, every minimization and family
  (d=1,2,3,4; dense/sparse/unitary/tI/translation-invariant/N7-similarity;
  rank strata; identity perturbations) gives product ≥1 with minimum **1.0 at
  identity**. d=2 real (56 params) and complex (112 params) L-BFGS =1.0;
  w1 d=2/3/4 minima 1.0; w2/w4 d=1,2,3 minima 1.0; w3 dense minima
  1.0439/1.0958/1.1531, etc.
- **New weaker sufficient target (w3):** `∏ top k σ_i(M) ≥ e^{−d}` for all
  d-representations ⇒ `G_p(C7) ≥ (7/2)e^{−2p/7} ≥ θ(C7)` for all
  `p ≤ 0.18725`, closing the entire `p<p*` window (and more). Open.
- **G_p status:** no certified sub-θ block representation for `p<p*`; no
  proof of `G_p(C7)≥θ` there. Proved window unchanged:
  `max(B(p),3.2588407547461085) ≤ G_p(C7) ≤ 3.5·2^p`, `B(p)=2^{p−1}(5+2^p)`,
  `G_p≥θ` for all `p≥p*=0.12381820485186351`. `G_p≥H_f`, `liminf_{p→0}G_p≥7/2`,
  rank≥8 d=2 lower bound remain open.
- Why hard: product of all nonzero singular values can be <1 (t=1.1 gadget:
  0.0441; top7=4.41), so top-k cutoff essential; standard
  rank/H_f/trace/Frobenius/Fan/block-identity/pinching inequalities do not
  imply top-k product (abstract profiles satisfy them with small-p G_p<3.5);
  minor/exterior route incomplete (independent 3-set gives only 3d identity
  minors; no fixed k-minor=1; Hadamard gives upper).
- Small-p `G_p≥H_f` / `liminf≥7/2` open; `limsup≤7/2` proved via N7;
  variational dual gives upper bounds only; no monotonicity/interpolation.
- No strict Θ(C7) bound; no finite-level Θ claim.

Artifacts: `PHASE6_RESULTS.md`, `PHASE6_BLOCKER.md`, `PHASE6_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs
`agents/{lead,c7-a-w1..w5}/`.
