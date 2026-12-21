# w5_certification — Phase 1 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **Status:** complete, no blockers. Only this directory was written;
Phase-0 `w5_calibration` was read-only input (three helpers copied, never modified).

## Files written

`README.md`, `submission.md`, `outputs/certification.md`, and:
- `scripts/rho2_eval.py` — independent second rho_2 implementation (sparse affine
  moment-matrix formulation, primal + dual, residuals) + exact certificates.
- `scripts/verify_exact_certificates.py` — standalone exact re-verifier (no rho2_eval import).
- `scripts/verify_phase1.py` — Phase-1 verification helper (closure candidate filter,
  rho_2 validity table check, H2/H3 tolerance auditors, independent pair recheck CLI).
- `scripts/reproduce_findings.py` — reproduction of w1/w2/w3/lead claims.
- `scripts/anchors_check.py` — Phase-0 anchors recheck.
- `scripts/pushforward_product_check.py` — exact pushforward/product-moment checks.
- `outputs/rho2_values.json` (all small graphs both solvers + level-1 C5² + big attempts
  C5² level-2 & G27), `outputs/exact_certificates.json`, `outputs/exact_certificate_recheck.json`,
  `outputs/anchors_recheck.json`, `outputs/reproduce_findings.json`,
  `outputs/h2_violation_recheck.json`, `outputs/pushforward_product_check.json`,
  `outputs/rho2_table_check.json`, `outputs/verify_phase1_selftest.json`, logs.

## 1. Independent rho_2 implementation

`rho2_eval.py`: basis independent `S⊆V(G)`, `|S|≤2`; variables `μ_U` for independent
`U`, `1≤|U|≤4`; `M(x)=A0+Σ x_U A_U` assembled with `scipy.sparse` and passed to cvxpy in
vectorised Fortran-order reshape (independent of w2/lead/w1/w2/w3 code). Primal
`max Σμ_v` and dual `min Y00 s.t. Y⪰0, ⟨Y,A_U⟩=-c_U` are both solved for CLARABEL and SCS;
per-solver objective residuals, min-eigenvalues of `M`/`Y`, equality/constraint residuals
are in `rho2_values.json`. `verify_phase1.py --rho2-table outputs/rho2_values.json`
checks `rho_2(G)≥α(G)` (all pass at `tol=1e-4`).

## 2. Exact rational certificates (all verified over Q)

- **C5: `rho_2(C5)=2`.** Primal = indicator moment matrix of independent set `{0,2}`
  (rank-one `vvᵀ`, objective 2). Dual = exact rational PSD `Y` (11×11, `Y00=2`, all 10
  dual constraints exact, LDL^T PSD). Found via D5-orbit ansatz: 12 orbit vars, rank 9,
  free rational orbit values `[2, 3/2, 1]`.
- **C7: `rho_2(C7)=3`.** Primal = indicator moment matrix of `{0,2,4}` (basis 22,
  variables 28, objective 3). Dual = exact rational PSD `Y` (22×22, `Y00=3`, all dual
  constraints exact). D7 ansatz: 28 orbit vars, rank 17, free rational orbit values
  `[3/5,-1/5,1/5,3/5,1/4,-1/5,-1/5,1,0,1/4,1/4]`.
- **C5²: `rho_2(C5²)=5` (exact sandwich).** Lower: exact rational indicator moment matrix
  of the 5-code `I={(t,2t)}` = flat `[0,7,14,16,23]` (basis 226, 1400 variables, rank-one
  `vvᵀ`, objective 5). Upper: `5=α(C5²) ≤ rho_2(C5²) ≤ rho_1(C5²) = θ(C5²) = θ(C5)² = 5`
  (level nesting, first Lasserre level = Lovász theta — numerically confirmed on
  C5,C7,C5²,P3,C4 — and exact `θ(C5)=√5` from Phase-0). Numeric SCS level-2
  `5.000000106` (eig −1.5e-8).
- **`rho_2(K_n)=1`, `rho_2(K̄_n)=n` for all n≥1** — analytic proofs in
  `exact_certificates.json`/`certification.md` (Schur complement `diag(μ)-μμᵀ⪰0`
  gives `Σμ≤1` for `K_n`; 2×2 minor gives `0≤μ_v≤1` for `K̄_n`; attained by indicator
  moments). Numerically confirmed n=1..5 both solvers.
- Standalone `verify_exact_certificates.py` re-checked all saved rational matrices and
  constraints exactly: PASS.

## 3. Other verified values and C5×C7

- **G27:** SCS `rho_2(G27)=6.000000000003` (basis 244, 2043 μ vars, min eig −3.9e-13,
  residual 6.4e-16). So G27 positive control passes the ≤7 gate (α(G27)=6, θ=9).
- **C7bar:** CLARABEL `2.0000000104`, SCS `2.0000048328`; numeric ≈2, bracket
  `[α=2, θ=2.109916]`; not exact-certified.
- **Other small values (two solvers):** K1=1, K5=1, K̄5=5, P3=2, C4=2, C5=2, C6=3,
  C7=3, P6=3; all within solver tolerance; per-solver residuals in JSON. (SCS on
  K5/K̄5/C5/C7bar has errors up to ~6e-5.)
- **C5×C7:** exact `α(C5×C7)=7` (our exact B&B, 309 nodes); exact
  `θ(C5×C7)=√5·θ(C7)=7.418529402455…`; therefore the true `rho_2(C5×C7)` lies in
  `[7, 7.418529402455…]`. w2's SCS value `6.9999972707` is **2.73e-6 below α=7**, so it
  is a numerical underestimate; it corroborates `≈7` but does **not** certify the lower
  endpoint. No exact `rho_2(C5×C7)=7` certificate is claimed here (a rational dual of
  size 491/106 orbit vars was not attempted given the time/check-in).

## 4. H2 pushforward proof + supermultiplicativity product moments

- **Pushforward (H2):** w1's proof reviewed and found sound (cohom `φ:G→H` sends
  non-edges of G to non-edges of H; fibers are cliques; `F_h=Σ_{g∈φ⁻¹(h)} x_g` satisfy
  `F_h²=F_h`, `F_hF_{h'}=0` on edges; pushforward moment matrix `B M Bᵀ⪰0`, objective
  preserved). Independently checked both w1 maps (`C5→C7` `[0,0,2,2,4]`,
  non-injective `C7bar→C5` `[0,2,0,2,4,1,3]`): cohom valid, fibers cliques; exact indicator
  pushforwards map maximum independent sets to independent sets of the same size with
  objective preserved (2→2). `pushforward_product_check.json`.
- **Supermultiplicativity:** exact product-moment checks with rank-one indicator moment
  matrices: `C5×C5` product set size `2·2=4` (objective 4, basis 226); `C5×K̄2`
  objective `2·2=4` (basis 46); `K̄3×K̄4` objective `3·4=12`. All independent-set and
  moment-definition checks exact. This certifies the moment-level product construction;
  no upper bound on `rho_2(G×H)` is claimed.
- w1's `04_pushforward_product.json` reports objective equality and PSD tolerance for
  these pairs; our independent maps/fiber/indicator checks agree.

## 5. Tolerance issues — how to treat (important)

Raw optimizer values can fall **below exact α(G)** on small/degenerate graphs because of
solver tolerance, e.g. lead's K̄5→cone(K̄5) `rho_H=4.999949 < α(H)=5`; our own CLARABEL
gave `4.9999616` for H while SCS gave `5.0000151` (straddling 5). Similar: w2 C5² SCS
`4.9999999159 < 5`; w2 C5×C7 SCS `6.99999727 < 7`; SCS K5 `0.99998275 < 1`.
**Rules:**
1. A value below exact `α(G)` (or below a certified lower bound) is necessarily numerical
   noise; it cannot be a valid lower-bound witness or a genuine H2 counterexample.
2. For raw solver tables use `tol ≥ 1e-4` absolute (SCS errors observed up to 6e-5);
   state the tolerance and do not promote solver numbers to proven bounds.
3. Prefer exact rational primal (lower) and rational dual PSD (upper) certificates where
   available; otherwise report intervals `[α(G), θ(G)]` plus residuals.
4. For H2 tests, check exact `α` consistency: if reported `rho_2(H)<α(H)`, flag the
   solver run as underestimated before flagging a violation.

## 6. Discrepancies / findings from reproduction (`reproduce_findings.json`)

1. **Lead H2 n=6 flagged "violation" `5:0 → 6:5` is a numerical artifact.** Exact
   `α(G)=α(H)=5`, `rho_2(G)=rho_2(K̄5)=5`; lead `rho_H=4.999949` is below exact α(H)=5.
   Our independent CLARABEL/SCS `[4.999962, 5.000015]` straddle 5. No genuine H2 violation.
2. **Lead `h2_n6` pair count 13,556 vs w1 28,594:** lead's `hom_complement_exists`
   (`h2_small.py:86-118`) uses a `used[]` array → injective homomorphisms only; the
   cohomomorphism order allows non-injective homomorphisms (w1 `rho2lib.py:163-208`).
   Lead's H2 enumeration covers a strict subset (direction itself is correct in both:
   `G≤_c H ⇔ hom(Ḡ→H̄)`; w1 also notes the Phase-1 brief's parenthetical was reversed).
3. **w2 numeric underestimates:** C5² SCS below exact α=5 by 8.4e-8 (exact value is 5);
   C5×C7 SCS below exact α=7 by 2.73e-6 (true rho_2∈[7,7.418529…]).
4. w1 18 calibration cases reproduced with max |CLARABEL diff| 5.09e-8; w1 exhaustive
   n≤6: 208 graphs, 28,594 cohom pairs, 0 violations at 1e-4 (min margin −1.6e-7).
5. w3/lead C5² SCS values (`5.0000000000`, `5.0000000271`) agree with exact 5 within
   tolerance. w2 02b C7² output was not present at check time; no claim made.

## 7. Phase-0 anchors

`anchors_recheck.json`: all matched Phase-0 w5 output with **no discrepancies**:
`θ(C5)=√5`, `θ(C7)=3.3176672073940954…` (rational bracket root of cubic), `θ(C7bar)=
2.109916264174742…<√5`; `α(C5^n)=2,5,10,25` (n=1..4; n=3 exact slice DP over 1411
independent sets of C5²); `α(C7)=3`, `α(C7²)=10` (exact B&B 3725 nodes), `α(C7³)=33`
cited prior Lean; G27 SRG exact, α=6, `rank_Q(I−A)=7`, θ=9 exact rational PSD.

## 8. Helper usage for Phase 1 candidates

`scripts/verify_phase1.py`: `--candidate candidate.json` (delegates to copied Phase-0
filter: C5≥√5, G27≤7, W32.3 window/sign triple, monotonicity/submultiplicativity,
plus rho_2 table checks), `--rho2-table values.json`, `--recheck pair.json` (independent
rho_2 + hom + exact α for a reported counterexample), `--selftest` (passes 7 cases).
All exact/numerical labels and tolerances are recorded in outputs.
