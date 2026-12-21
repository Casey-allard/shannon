# POD_REPORT.md — Pod A Phase 5 (`c7-pod-a`, task-75)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 5 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-75` (`solve-p5-a`) |
| Roster | 6 (lead + c7-a-w1..w5) |
| Scope | `G_p(C7)` for `p<0.6162986961` only |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
**New rigorous lower bound:** `G_p(C₇) ≥ B(p)=2^{p−1}(5+2^p)` for all `0<p≤1`,
strictly increasing, so **`G_p(C₇) ≥ θ(C₇)=3.3176672073940954` for all
`p ≥ p* = log₂((√(25+8θ)−5)/2) = 0.12381820485186351…`**. This supersedes
Phase 4's `p≥log₇θ=0.6162986961` closure (B(p)≥7^p throughout). Proof:
Rotfel'd–Thompson subadditivity + pinching for arbitrary orthogonal
projections (constant `k^{1−p}`, proved sharp even for unequal ranks) +
component additivity + exact `G_p(K2)=2^p`, `G_p(E_m)=m`, block identity,
partition `{0,2,4,5}|{1,3,6}`.

**Remaining open:** `0<p<p*`. No proof of `G_p(C₇)≥θ` there; no certified
`d`-representation with `Σσ_i^p/d<θ` found. Best lower for `p<p*` is
`max(B(p), 3.2588407547461085)`; upper `3.5·2^p` (N₇ witness).
`limsup_{p→0}G_p≤7/2`; `liminf≥7/2` ⇔ open `G_p≥H_f`. New **top-k product
conjecture** (w3): `∏_{i=1}^{⌈7d/2⌉}σ_i(M)≥1` for every d-representation;
would imply `G_p(C₇)≥7/2` for all p>0 via AM–GM, closing everything; no
counterexample (d=1,2,3 numeric min product 1 at identity). Variational
concave tangent gives upper bounds only; no monotonicity/interpolation proof.
Rank≥8 d=2 and `G_p≥H_f` remain open; small-p complex d=2 search best=N₇
exactly; no rational/integer sub-θ matrix. w2 proved exact even-path values
`G_p(P_{2m})=m2^p`; path bases don't improve p*. w5 verified DP threshold and
found/corrected a numeric artifact: zero singular values (≈6.6e−16) raised to
small p contribute ~0.7 and can fake pinching violations — threshold
`s>1e−9` restores all-valid.

Artifacts: `PHASE5_RESULTS.md`, `PHASE5_BLOCKER.md`, `PHASE5_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs
`agents/{lead,c7-a-w1..w5}/`.
