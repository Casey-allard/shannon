# POD_REPORT.md — Pod A Phase 10 (`c7-pod-a`, task-98)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 10 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-98` (`solve-p10-a`) |
| Roster | 6 (lead + c7-a-w1..w5) |
| Scope | Independent entropy-gap / weak-TRMI attack (algebraic/optimization/nonconic) |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
**No proof of any positive uniform beta / c>0 and no certified
counterexample.** All tested window candidates pass `H≥(17/16)L_n`, `c>0`,
collision `q_x≤m_n^{1/16}`; tightest remains u1 hyperplane n=3
`c=.0980115451`, gap17=+.069173. No finite-level Θ claim; corridor unchanged.

## New results
- **w3 proved a new nonlinear conditional-entropy bound:** with Gibbs
  coupling `q`, marginals of q equal p, and
  `H(p)−L_n = H(Y|X)−nΛ_n ln(1/s) ≥ Σ_x p_x h(p_x/m_n) − nΛ_n ln(1/s)`.
  At the tightest candidate RHS=**+.11745586>0** (actual gap .29403464).
  Uniform positivity remains open. All Rényi-monotonicity bounds are ≤L_n
  (obstruction); max-atom cap insufficient.
- **w2 n=1 exact global minimizer:** support `{0,1,2,3,5}`,
  `m1=(1+s−s²)/(5−s−s²)`, `D=1+s−s²`,
  `p=[m/D,m(1−s)/D,m(1−s)/D,m/D,m]`; `m(.6)=31/101`, c≈.328–.331,
  gap17>0 throughout.
- **w2 n=2 exact rational KKT candidates:** non-product beats product for
  s>u1 (`m(.6)=.093257070<m1²=.09420645`); c=.181535–.224005, gap17>0;
  global optimality open (DNN copositive gap ~3e−4). `m_n=m1^n` fails for
  s>u1; full-support KKT point is the product `(W_s^{-1}1)^{⊗n}`.
- **w1 u1 face:** no proof/counterexample for `‖p‖²≤7^{-2n/3}`; box-line
  enumeration F7²/F7³, hyperplanes attain floors exactly; tensor Delsarte LP
  insufficient; nonlinear n=2 vertex p2 passes (norm²=.063173≤.074680,
  H=2.846534≥2.594547≥2.548432); Frank-Wolfe/SLSQP/sparse-L1 no violation.
- **w4 counterexample search n=1..5:** 0 violations; all c>0, gap17>0;
  min c=.0980115451; max qx ratio .9332; correlated beats product for s>u1.
  Lead multistart agrees; a lower-entropy n=2 local min with higher energy
  is not a counterexample.
- **w5 verification:** hyperplane n3 `W1(u1)` PSD and `W3p=m·1`
  (`m=θ^{-3}`); 11 candidate rows pass; n1 exact rational intervals;
  definitions (`I_q=D(q‖p⊗p)≥0`, `q_x=‖p‖²/m`, `H2=L_n+ln(1/q_x)`) verified.

## Missing
Uniform positivity of (★): `Σp h(p/m_n) ≥ nΛln(1/s)+c n`; u1-face norm
floor `‖p‖²≤7^{-2n/3}`; n≥2 global certification; all-n/s>u1 proof
(boundary support KKT classification or entropy argument); any global
counterexample.

Artifacts: `PHASE10_RESULTS.md`, `PHASE10_BLOCKER.md`, `PHASE10_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs.
