# POD_REPORT.md — Pod A Phase 12 (`c7-pod-a`, task-107)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 12 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-107` (`solve-p12-a`) |
| Roster | 6 (lead + c7-a-w1..w5; w4 incomplete at close—only script) |
| Scope | Gibbs variational dual with local potentials for u1 entropy floor; rational interval B&B for n=2 global certification |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

## Verdict
- **Gibbs variational dual with local potentials cannot certify a lower
  entropy floor; the wildcard's direction is wrong (w1/w5 flag).**
  `D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p)`, equality f=−log p. Gibbs
  gives an upper bound on entropy: `U_min(f)=logZ+min_{P_n}E_p[f]` upper
  bounds min entropy; only `U_min(f)<ln49` would be a counterexample
  (p with H≤D<ln49); `U_min≥ln49` gives no lower certificate. w1 n=3 best
  local D values `4.573–4.711` all >ln49=3.89182; no `D<ln49`. At hyperplane
  p_H every local class including full 1+2-body gives D=ln343=5.83773
  (f=0 optimal, gap ln7) ⇒ finite-range local potentials not tight; nonlocal/
  global constraints required. **Finite local-potential Gibbs certificate
  for H≥ln49 is impossible in principle from this inequality.** No
  counterexample found (no D<ln49).
- **Fourier-width wildcard lemma REFUTED at n=3** (w3 vector, w5 checked):
  explicit LP vertex p (support125) has `R<1`, `H2(q)>ln7` (w3 stored
  R=.42460,H2q=2.80252; w5 recompute from saved vector R=.3722,H2q=2.9342;
  both violate; w3 notes inconsistent). Rényi-2 uncertainty and strong
  collision hold on vector; only the Fourier-width sufficient condition
  fails. 120/120 random LP vertices R<1; hyperplane cosets R=1; uniform R=7.
- **Rational interval B&B for n=2 valid but far too weak.** Exact-rational
  box bound via fractional knapsack; 60 nodes per s gives certified global
  LB only **1/16** at .56/.58/.60 (gaps .028663/.029765/.030757; ~3.5 s).
  w5 audited method and reproduced LB/open boxes. Finite certificate is
  logically possible but not practical with naive box B&B (49 dims
  exponential; order392 symmetry still high dim); need αBB/interval-Hessian
  tighter bounds, exact rational K1/SOS+K2, or support-orbit exclusion. K1
  brackets widths 8.26e−5/.58 3.11e−4/.60 4.92e−4; global optimality open.
- **Entropy gap and n=2 global certification remain open; no counterexample
  to H≥L_n+c n; no strict Θ(C₇) bound; no finite-level Θ claim.**
  w4 delivered only `scripts/gibbs_local.py` at close (no README/submission/
  outputs); recorded honestly; w1/w5 independently cover Gibbs results.

Artifacts: `PHASE12_RESULTS.md`, `PHASE12_BLOCKER.md`, `PHASE12_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs.
