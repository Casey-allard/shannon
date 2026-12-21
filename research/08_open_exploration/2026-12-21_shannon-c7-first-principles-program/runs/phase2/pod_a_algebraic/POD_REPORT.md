# POD_REPORT.md — Pod A Round 2 (`c7-pod-a`, task-62, G_p only)

| Field | Value |
|---|---|
| Pod / round | `pod_a_algebraic` (`c7-pod-a`), Phase 2 / Round 2 |
| Timeline / task | tree-6be26c8968d658d3 · shared `task-62` (`solve-p2-a`) |
| Roster | 6 (lead + c7-a-w1..w5; same as Phase 0/1) |
| Scope | `G_p(C₇)=inf_{d,M}‖M‖_p^p/d` only; Θ_box not revisited |
| Corridor | `3.2588407547461085 ≤ Θ(C₇) ≤ 3.3176672073940954` unchanged |

**Verdict.** No d-representation with certified `‖M‖_p^p/d<θ(C₇)` was found; no
proof of `G_p(C₇)≥θ` or `G_p(G)≥H_f(G)`. Rigorous window
`3.2588407547461085 ≤ G_p(C₇) ≤ (7/2)2^p` (all p∈(0,1)), `G_p(C₇)=7` for
p≥1, `G_p→H_f=7/2` as p→0⁺. Exact d=2 clique witness `N₇` remains best,
certified by a new exact Fraction/Sturm certifier (θ enclosure width
3.73×10⁻⁶¹).

**New proved theorem (w1):** every rank-7 d=2 representation over C is
block-diagonal similar to `N₇`; hence `M²=2M`, `spec={2⁷,0⁷}`, product of the
seven nonzero singular values `≥2⁷`, and `G_p≥(7/2)2^p>θ` on the whole rank-7
stratum. Any counterexample must have rank≥8 at d=2 or d≥3. This corrects the
Phase-1 open status of the rank-7 stratum. (Lead's first rank-7 script had an
incomplete non-edge list; its low-pseudodet samples were invalid and are
marked INVALID; corrected random starts confirm `M²−2M≤3e−11` and
pseudo-det≥151.3.)

**Other new results.**
- Exact block-circulant Fourier reduction + identities (w2); proved
  block-circulant lower bound `L_p(d)=(3d−1+(4d+1)^p)/d` strictly below the
  witness; similarity-orbit theorem `G_p(DN₇D⁻¹)≥(7/2)2^p`; cyclic averaging
  fails for p<1.
- Rigorous trace/Fan/Frobenius/rank/tensor-hierarchy bounds reduce to
  `Θ_lo`; PSD/Hermitian subclass `(7−2/d)3^{p−1}` (exceeds θ only p≥0.3204);
  explicit profiles show all standard inequalities admit sub-θ values, so
  block-tridiagonal structure is required (w3/w4).
- Open block-identity Schatten lemma `Σσ_i(M)^p≥d n^p` (`M_vv=I_d`,
  0<p≤1; numerically unrefuted; would close p≥0.6163) (w4).
- Exhaustive negative searches: block-circulant d=1..7, general complex d=2
  multistart/ε-homotopy, d=3..6, Hermitian, rank-deficient AP, weighted
  clique polytopes, D7-symmetric, 920 random integer/rational, 1120 sparse,
  16,640 perfect matchings, 12,480 symmetric clique partitions, 16,384 signed
  matchings, 2,000 phase samples, diff ev, seeded basins, 0/1 SA — all ≥
  witness or worse. w5 independently certified candidates and rechecked
  w1–w4 read-only: all PASS.

**Missing lemmas:** `G_p≥H_f` all G,p; direct `G_p(C₇)≥θ`; block-identity
lemma; symbol-level block-circulant inequality; or an explicit certified
sub-θ d-representation. See `PHASE2_BLOCKER.md`, `PHASE2_LEDGER.md`.

Artifacts: `PHASE2_RESULTS.md`, `PHASE2_BLOCKER.md`, `PHASE2_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`, member dirs
`agents/{lead,c7-a-w1..w5}/`.
