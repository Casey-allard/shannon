# POD_REPORT.md — Pod A Phase 11 (`c7-pod-a`, task-102)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 11 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-102` (`solve-p11-a`) |
| Roster | 6 (lead + c7-a-w1..w5) |
| Scope | Exact n=2 global certification (DNN copositive gap) / new entropy-gap proof |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
- **n=2 global optimality still open, but gap substantially reduced.**
  Exact rational KKT candidates for s=.56/.58/.60 certified strict local
  minima, exact dual feasible, supports 21/20/20, tangent Hessian min eig
  .1243/.1097/.0963. K1 copositive SDP lower bounds `.091080363083`(.56),
  `.091954596054`(.58), `.092765173`(.60 exact rational) vs exact candidates
  `.091162998135`, `.092265387711`, `.093257070168` ⇒ remaining K1 gaps
  **8.2635e−5, 3.1079e−4, 4.9190e−4**; K1 closes ~73% of DNN gap at .56.
  No better minimizer found (260 starts + grid); support orbits size98,
  stabilizer4; .58/.60 same orbit; translation-average worse; 20 negative
  eigenvalues of W⊗W explain DNN looseness. K1 at .56/.58 and DNN floating
  SDP; global certificate missing (K2/interval B&B/exhaustive supports).
- **Entropy gap: no proof of any positive uniform c/β; no counterexample.**
  w3 proved the Phase-10 CE bound is **NOT uniformly positive**: uniform
  p=7^{-n} at u1 is a global minimizer and gives CE RHS n1 +.382020,
  **n2 −.08683245**, **n3 −.59025036** (actual H−L positive; not a gap
  violation). So CE positivity cannot be the uniform mechanism.
  `H≥H2=L_n+ln(1/q_x)`; any exponential collision decay
  `q_x=‖p‖²/m_n≤e^{−cn}` (c>0) proves H≥L_n+c n ⇒ TRMI(β=c/lnθ) ⇒
  conditional Θ<θ. Uniform qx n2 .2246309, n3 .1064644; hyperplane .74525;
  max-atom only q_x≤1. Rényi-2 row bound dominated by H2; Rényi α family
  only ≤L_n; α→∞ max atom≤m. u1 norm floor and all-n/s>u1 proof open.
- w5 verification receipts in `agents/c7-a-w5/outputs/`; w2 README/submission
  not received at close (outputs/scripts present; recorded).

Artifacts: `PHASE11_RESULTS.md`, `PHASE11_BLOCKER.md`, `PHASE11_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs.
