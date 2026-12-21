# lq-pod4-upper — lead seat (12) of the Upper half

Lead of the 12-seat Upper half of Pod 4 (`tree-cf3b9aaf4be9b9c1`, tasks
`lq-pod4`, shared task `task-25`). The 11 direct workers `lq-p4u-w01` …
`lq-p4u-w11` are recorded in the half's `ROSTER.json` (total 12 seats).

## Mission

Decide `alpha*(C7 ⊠²) ≤ 10` (or produce a rigorous obstruction/falsifier) via
(1) symmetry-reduced degree-4 NPA with explicit 2×2 clique localizers and a
CLARABEL primal/dual + dual-eigenvalue receipt, and (2) Gap Lemma
`sum_Q d(Q) ≥ 9` with operator inequalities valid for indefinite `R_Q`.
This directory holds the lead's own analysis, independent checks, and the
synthesis entry point.

## Lead contributions (this directory)

### 1. Strip-defect reduction of the Gap Lemma (exact arithmetic)

`scripts/strip_defect_arithmetic.py` → `outputs/strip_defect_arithmetic.json`
(exact integer enumeration, no floats). For `n = 7` (and general odd `n`):

- `Q_{a,b}` = the 49 maximal `2×2` cliques (squares) of `C7 ⊠²`; each vertex
  lies in 4 cliques; each square belongs to exactly one row-pair
  `P_a = {rows a, a+1}`; each row-pair carries 7 squares and each of its
  vertices lies in exactly 2 of those squares.
- With `V_{P_a} = Σ_i Σ_{u∈P_a} A_i^u` and `d(Q)=Tr(H−V_Q)`:
  `2 Tr V_{P_a} = Σ_{b∈Z7} Tr V_{Q_{a,b}} = 7 − S_a`,
  where `S_a := Σ_b d(Q_{a,b})`. Hence
  `Tr V_{P_a} ≤ 3  ⇔  S_a ≥ 1`.
- `D = Σ_Q d(Q) = Σ_a S_a = n² − 4m`; for `n=7`, `D ≡ 1 (mod 4)`, so
  `S_a ≥ 1` for every row-pair implies `D ≥ 7` hence `D ≥ 9`, i.e.
  `m ≤ 10`.
- Equivalently, the old "strip mass inequality" `Tr V_P ≤ 3` on the 2×7 strip
  proves `alpha*(C7⊠²) ≤ 10` (via `D≡1 mod 4`), and for general odd `n` it
  yields the Hales bound `m ≤ n(n−1)/4`. The degree-3 symmetric near-feasible
  pseudo-moment at `m=11` has every `d(Q)=D/49=5/49`, i.e. `S_a=5/7<1`, so the
  desired degree-4 tightening must lift `S_a` to at least 1.

### 2. Strip-local projection probe (numerical observation only)

`scripts/strip_projection_probe*.py` → `outputs/strip_projection_probe*.json`.
Putting one message per column on the 2×7 strip with projection `P_b` at
column `b` (and zero elsewhere), `P_b P_{b+1}=0`, gives
`Tr V_P = (1/d) Σ_b rank P_b`. We found an explicit real feasible family in
`d=4` with ranks `[1,2,2,2,1,2,2]`, sum `12 = 3d` (orthogonality defect 0).
For many tested rank patterns with `Σ rank P_b > 3d` (d=4..9), Riemannian
gradient descent on the orthogonality defect converges to a positive
remainder (multiples of ≈0.346609), never 0. Numerical conjecture: for
orthogonal projections with `P_b P_{b+1}=0` cyclic,
`Σ_b rank P_b ≤ 3d`; equality is attainable. This is *not* a proof and does
not yet cover general positive strip operators; it is recorded as a
lead-level diagnostic for w07/w08/w10.

### 3. Integration and verification

- `../ROUPER_REPORT.md` / `../ROUPER_REPORT.json`: synthesis over all 12 seats.
- `../ROSTER.json`: headcount 12.
- Lead re-runs the workers' verification scripts and Pod 6's
  `checks/verify_lower_and_quantum.py` on submitted `npa_degree4` manifests
  before final reporting.

## Final status (Round 1)

**`alpha*(C7⊠²) ∈ {10,11}` remains open.** The upper half obtained no degree-4
CLARABEL exclusion certificate, no dual/Farkas certificate below 11, no m=11
protocol, and no proof of the Gap Lemma `Σ_Q d(Q)≥9`. Certified upper bound:
`⌊θ(C7)²⌋ = 11`. Deliverables: 12-seat roster, 11 worker submissions, this
lead seat's `submission.json`, and `../ROUPER_REPORT.md/json`. See the half
report for the complete evidence ledger, exact counts, receipts and open
obligations.
