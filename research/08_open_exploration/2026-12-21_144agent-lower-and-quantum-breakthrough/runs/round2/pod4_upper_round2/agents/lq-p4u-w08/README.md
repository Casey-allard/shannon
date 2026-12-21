# R2-5 — Seat 8 (`lq-p4u-w08`): strip/Gap counterexample search and projection-family sharpening

| Field | Value |
| :--- | :--- |
| Agent | `lq-p4u-w08` (Pod 4 Upper Round 2, seat 8) |
| Task | R2-5 / `task-32`; continue Round-1 strip counterexample search and sharpen projection-family obstruction |
| Status | **no exact strip-local counterexample with `Tr V_P > 3` found; restricted-class obstructions proved; projection family sharpened exactly for d<=3** |
| Round-1 reference | `../../../../round1/pod4_quantum_alpha/upper/agents/lq-p4u-w08/` (read-only) |

## Files

- `scripts/strip_search_r2.py` — multi-message strip-local PSD-effect gradient search (weak penalties, two starts per d; writes `outputs/strip_multimessage_search.json`).
- `scripts/strip_penalty_r2.py` — same problem, strong quadratic penalties (`lam=200`), 600 Adam iterations, classical/random starts for d=2,3,4; writes `outputs/strip_multimessage_refined.json`.
- `outputs/strip_multimessage_search.json`, `outputs/strip_multimessage_refined.json` — captured results.
- `outputs/strip_matrices_d4_from_round1.npz` — copy (provenance: Round-1 own output) of explicit 4×4 projections for cyclic ranks `[1,2,2,2,1,2,2]` (sum 12 = 3d) with adjacent product residual ~4.2e-9 and `sum_b P_b = 3 I` to 5e-9.

## 1. Strip-local multi-message PSD-effect search (no counterexample)

Strip-local formulation after aggregating the two rows of the 2×7 strip into
column effects (vertices in same/adjacent columns are confusable):

`X_i^b >= 0` (i=1..11, b in Z7), `sum_b X_i^b <= I_d` for every message i,
`X_i^b X_j^{b'} = 0` for i≠j and cyclic `|b-b'| <= 1`,
maximize `T = (1/d) sum_{i,b} Tr X_i^b`.
A feasible configuration with `T>3` would be a strip-local falsifier of the Gap
Lemma strip inequality `Tr V_{P_a} <= 3`.

Search: real symmetric `X_i^b = V_i^b V_i^{bT}`, Adam on combined objective
`-T + lam * (sum-violation penalty + orthogonality penalty)`.

- Weak penalties (`lam=4`, 500/500/400 iters, d=2,3,4, random and perturbed-classical starts): optimiser drives to huge `T ~ 12`, but every run is infeasible: `sum_b X_i^b <= I` violation `9.6e-2..9.8e-2`, orthogonality max `2.5e-2..1.4e-1`. Not a counterexample.
- Strong penalties (`lam=200`, 600 iters):
  - classical start: `T = 3.2219 (d=2), 3.2463 (d=3), 3.4477 (d=4)` but violations remain `sum<=I` `3.5e-2..1.5e-1`, orth `1.6e-2..2.7e-2`; not feasible.
  - random start: `T = 10.95, 10.98, 8.20` with `sum<=I` violation `3e-4..2e-2` but orth `0.073, 0.206, 0.120`; far from feasible.
- **Conclusion:** no feasible `T>3` multi-message effect configuration found; residual violations are 2-6 orders above machine tolerance, so the search is inconclusive-to-negative, not a falsifier. The only exact `T=3` configurations known are diagonal/projection and satisfy `sum_b X = I` on messages placed on a 3-column independent set.

## 2. Rigorous restricted-class obstructions

### 2.1 Commuting / diagonal strip-local effects: `T <= 3` (proved)

If all `X_i^b` commute, diagonalize in a basis `e_k`. For each coordinate k let
`w_i^b = <e_k, X_i^b e_k> >= 0`. Then `sum_b w_i^b <= 1` for each i (from
`sum_b X_i^b <= I`), and for i≠j with `|b-b'| <= 1`, `X_i^b X_j^{b'}=0` implies
`w_i^b w_j^{b'} = 0`. Pick for each active message i one column `b_i` with
`w_i^{b_i}>0`; all chosen columns are pairwise non-adjacent and distinct, so
they form an independent set in cyclic C7. Hence at most `alpha(C7)=3` messages
are active, and each contributes total weight `<= 1`; therefore for each k
`sum_{i,b} w_i^b <= 3`, and summing over k gives `T <= 3`. This rigorously
excludes the commuting/diagonal strip-local counterexample (all d, all m).

### 2.2 Projection family `P_0..P_6` with `P_b P_{b+1}=0`: exact small-d maxima

Let `r_b = rank P_b`. The pair inequality `r_b + r_{b+1} <= d` and the
classification below give:

- **d=1:** `P_b in {0,1}` and no cyclic-adjacent 1s, so `sum r_b <= 3 = 3d`
  (attained by `(1,0,1,0,1,0,0)`).
- **d=2:** `r_b in {0,1,2}`; adjacent 2s impossible. If some `r_b=2`, its two
  neighbours are 0; enumerating cyclic patterns gives max `sum r_b = 6 = 3d`
  (attained by `(1,1,1,1,1,1,0)`). No pattern with sum>=7 is feasible; the only
  sum-7 pattern `(1,1,1,1,1,1,1)` would require 7 nonzero lines in C^2 with
  adjacent orthogonal, which is impossible by the alternating-line argument.
- **d=3:** pair inequalities allow `sum r_b > 9` only for the (dihedral-unique)
  pattern `(2,1,2,1,2,1,1)` with sum 10. This is impossible: dims force
  `R_1=R_0^⊥`, `R_2=R_0`, `R_3=R_1`, `R_4=R_0`, `R_5=R_1`, then
  `R_6 ⊆ R_5^⊥ ∩ R_0^⊥ = R_0 ∩ R_0^⊥ = 0`, contradicting `r_6=1`.
  Hence `sum r_b <= 9 = 3d`.
- **d=4:** explicit feasible equality `(1,2,2,2,1,2,2)` sum 12 (Round-1
  matrices copied here; `sum_b P_b = 3 I`). Every tested excess pattern has
  strict positive loss floor `~0.3466` (Round-1).
- **d=5..9:** numerical evidence (Round-1) only: maximum found `3d`; all excess
  patterns infeasible with positive loss (`>=0.3466` for excess 1; larger d
  optimizer less reliable).
- **General conjecture:** `sum_b P_b <= 3I` (stronger than trace `sum r_b <= 3d`).
  It holds exactly in the explicit d=4 equality solution (`eigs = 3,3,3,3` to
  5e-9) and for d=1,2,3 equality patterns; no proof completed in this seat.
- **Rank-1 projections:** immediate: nonzero lines with adjacent orthogonality;
  d=1 at most 3, d=2 at most 6 (same classification), d>=3 `<=7 <= 3d`.

## 3. GNS rank-16 candidate polish

Not run in Round 2 (wrap-up called before a polish attempt). Round-1 numbers
remain: 16×16 near-feasible PSD tuple `min eig(G_a)=+1.63e-6`,
`min eig(H_0)=+8.0e-5`, `max confusable product = 4.895e-6` Frobenius
(`2.29e-5` after `Tr H=1`), not an exact code. Flagged for lower-half / future
polish; not claimed here.

## 4. Bottom line

- No exact strip-local `Tr V_P > 3` counterexample: multi-message PSD-effect
  gradient search only approached infeasible points (`T` up to 3.45 with
  violations `~1e-1`, or large `T` with orth violations `~1e-1`).
- Commuting/diagonal strip-local effects are rigorously bounded by `T <= 3`.
- Cyclic projection family: exact `sum ranks <= 3d` proved for d=1,2,3; explicit
  d=4 equality; numerical evidence up to d=9; operator-level `sum P_b <= 3I`
  observed and conjectured but not proved.
- Gap Lemma `sum_Q d(Q) >= 9` remains open; nothing here claims `alpha*(C7^2) <= 10`.
