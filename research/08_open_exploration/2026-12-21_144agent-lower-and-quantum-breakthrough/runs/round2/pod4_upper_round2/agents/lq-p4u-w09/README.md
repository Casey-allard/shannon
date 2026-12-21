# Seat 9 (`lq-p4u-w09`) — Round 2 (R2-5) audit, schema alignment, prior-art check

**Status (final, partial by wrap-up):** no Round-2 CLARABEL certificate or accepted
`npa_degree4` manifest exists; audit finds **no overclaim and no SCS-only claim** among
the R2 outputs inspected. K-lift is a **valid but not tight** degree-4 clique-localizer
relaxation. No new solve was launched by this seat in R2.

**Summary (5 lines):**
1. K-lift counts confirmed: 4,957 vars = 392 old + 20 X + 1,463 E + 3,082 T; 10 K blocks
   `[42,20,12,6,24,12,24,12,48,24]` (complex; realified `[84,40,24,12,48,24,48,24,96,48]`)
   + old realified blocks; 22 PSD blocks; 53 equalities (rank 27), 44 inequalities (rank 21).
2. Validity: K=L_{(cH+dB)^2} is a valid PSD localizer family; `τ(HX)=τ(X)` and `R_Q≥0`
   are not used; all observed constraints are necessary consequences of the protocol.
3. Tightness finding: 3 of the 20 X orbits (distinct-message closed vertex pairs) are
   identically zero (`A_b A_c=0 ⇒ X[b,c]=τ(A_cA_bH²)=0`) but are left free; adding
   `X=0` on them gives an equivalent tighter 4,954-var lift. 23 of 44 inequalities are
   rank-redundant (rank 21). The lift is a partial degree-4 localizer subcone, not full
   degree-4 NPA (full k=4: 33,784 nonzero cyclic orbits / 31,809 free moments, w03/w01).
4. Solver outputs (R2 snapshot): only CLARABEL statuses `NumericalError`/`AlmostSolved`
   or `MaxTime` with primal/dual residuals ~0.5 and dual stationarity ~200; w11 recheck
   confirms "not a certificate"; no `npa_degree4` manifest (only 3 w11 selftest fixtures,
   including a rejected SCS fixture). Best partial: w05 built the K model; w11 rechecked
   w02 X-m11; lead has K m11 build log only. All honest; no `alpha*≤10` claim found.
5. Exact `npa_degree4` schema checklist is in [`outputs/schema_checklist.json`](outputs/schema_checklist.json);
   evidence ledger in [`outputs/evidence_ledger.json`](outputs/evidence_ledger.json);
   prior-art brief in [`prior_art_r2.md`](prior_art_r2.md); manifest in [`submission.json`](submission.json).

## (a) K-lift validity and schema alignment

**Variables.** old degree-3 slots 392 (audited R1: 21 level-1 + 371 third-moment); new
functionals `X[b,c]=τ(A_b H² A_c)` (20 real), `T[b,c]=τ(A_b H B_0(Q0) A_c)` (1,541
active complex orbits → 3,082 real), `E[b,c]=τ(A_b B_0(Q0)² A_c)` (1,463 active real
parameters after Hermiticity pairing). Total **4,957**. H0-orbits: 5 message categories
×325 D4(Q0) vertex-pair orbits = 1,625; zero E=162, zero T=84 → active 1,463 / 1,541.

**Blocks.** Plain L blocks (R1 audited) `[21,10,6,3,12,6,12,6,24,12]`; K master block
`[[L_{H²},L_{HB}],[L_{BH},L_{B²}]]` is 2×2 over W, reduced complex blocks
`[42,20,12,6,24,12,24,12,48,24]` (copies rule dimρ for trivial, dimρ·(m−2) for std →
weighted K dim 1,080 at m=11 = 2·540). Direct realification: K blocks
`[84,40,24,12,48,24,48,24,96,48]`; old realified blocks
`[42,20,12,6,24,12,24,12,48,24,50,49]`; total 22 PSD blocks, 19,496 svec rows. Model:
53 equality rows rank 27, 44 inequality rows rank 21; w06 export nnz 749,500;
w05 build m=10 mode K: 4,957 vars, 22 blocks, 53 eq / 44 ineq, coef_nnz 1,528,868.

**Validity.** `H`, `B_i=A_i(Q0)` Hermitian PSD; for every real c,d,
`(cH+dB_i)^2 ⪰ 0` ⇒ `L_{(cH+dB_i)^2} = [[L_{H²},L_{HB}],[L_{BH},L_{B²}]] ⪰ 0`, so K
is valid. `L_{H²},L_{B²},L_{(H−B)²},L_{R²}` are valid PSD localizers (R² square of
Hermitian remainder is PSD); `L_{R_Q}` is **not** imposed (R_Q not PSD for non-uniform
H). Old degree-3 constraints are the R1-audited valid ones; no `τ(HX)=τ(X)`.
Zero orbits: `T[b,c]=0` if msg(c)≠0 and vertex(c)∈Q0 (`B_0 A_c=0`); `E[b,c]=0` if
either endpoint is a nonzero-message site in Q0 (`A_b B_0=0` or `B_0 A_c=0`). Valid.
Only representative (msg 0, Q0) is imposed; S_m×Aut averaging is WLOG for a valid outer
relaxation. **Therefore every true protocol moment vector satisfies all K-lift
constraints: an infeasibility/dual bound from this lift would be a sound exclusion;
a feasible point proves nothing about α*.**

**Loosenesses (do not affect soundness of an exclusion, but must be disclosed).**
(i) 3 X orbits at distinct-message closed pairs (vertex orbits (0,0),(0,1),(1,1)) are
identically zero yet left free; imposing `X=0` reduces 20→17 X real params and
4,957→4,954 total (or add 3 equalities). (ii) Only K_0(Q0), not full degree-4 moment
matrix M_2 or all site squared localizers; it is a partial degree-4 clique-localizer
lift, not full degree-4 NPA. (iii) 44 inequality rows have rank 21; redundant rows may
worsen CLARABEL conditioning. (iv) Objective is max p (`p=τ(A_a)≈1/49` at m=10), not an
α* variable; any manifest must explain how the dual certificate maps to α*≤10 (e.g.
primal max-p =0 at m=11 → infeasible relaxation → α*≤10) rather than just put
`threshold=11` next to a p-sized objective.

## `npa_degree4` manifest — exact required fields (from `checks/verify_lower_and_quantum.py --schema` and code lines 1026–1292)

Required keys: `manifest_kind="npa_degree4"`; non-empty `claim_id`; `claim_type` in
{`upper`,`lower`,`diagnostic`} — only `upper` can be accepted (`lower`/`diagnostic` give
`checks_passed_non_certificate`); `level=4` (if any of `npa_level`,`degree`,
`moment_degree`, or `definition.{moment_degree,degree,npa_degree,level}` present they
must also equal 4); non-empty `definition` (string/object/list); `solver` CLARABEL-only;
`objectives` `{primal, dual}` finite and `|primal−dual| ≤ 1e-6·max(1,|p|,|d|)`;
`residuals` non-empty dict, every numeric leaf finite in `[0, 1e-6]`, must include a
key containing token `primal` and one containing `dual`/`duality`;
`psd_min_eigenvalues` non-empty dict name→finite number `≥ −1e-7`; `dual_receipt` dict.

`solver`: all strings found in `solver`/`solver_names`/`solvers`/`solvers_used`/
`backend` must normalize to exactly `["CLARABEL"]`; no truthy `scs_only`/`only_scs`/
`scs_only_claim` (also inside solver dict); `solver.status` (or top-level `solver_status`)
must be `optimal`, `optimal_inaccurate`, or `solved` (note: no check that it isn't
infeasible/duplicate; but decisive statuses only).

`dual_receipt` (required for `claim_type="upper"`): `threshold` finite (default 11.0);
`objectives.dual` finite; then **`margin = threshold − dual ≥ 1e-6`** — if `margin`
key present it must equal that within 1e-6·max(1,|margin|). `claimed_dual_objective`
(if present) must match `objectives.dual` within 1e-6·max; `claimed_min_eigenvalue`
(if present) must match the computed min over receipt data within 1e-6·max.
`claimed_bound`/`claimed_upper_bound` if present must be `≥ dual − 1e-6·max(1,|dual|)`.
Receipt **data**: at least one of
- `matrices`: list of entries `{path, sha256, shape:[r,c], optional dtype, optional key,
  optional name, optional min_eigenvalue}`. Path resolves relative to manifest
  directory; file `.npy` or `.npz` (key required if npz has >1 array); sha256 must match;
  2-D finite numeric dtype; Hermitian `max|M−M†| ≤ 1e-9`; `shape` must equal actual and
  be JSON ints; if `dtype` given must equal actual; min eigenvalue `≥ −1e-7`; optional
  min_eigenvalue must match actual within 1e-6·max(1,|eig|).
- or `eigenvalues` (alias `dual_eigenvalues`): non-empty list of finite JSON numbers with
  min `≥ −1e-7`.
Top-level `matrices` list is also validated with the same loader/PSD checks. Strict JSON:
no NaN/Infinity, no duplicate keys; booleans are not accepted as numbers; `level` and
`shape` require JSON integers.

**Schema caveats for auditors:** the shared verifier validates *format, hashes, PSD of
declared matrices and arithmetic consistency of claimed numbers only*; it does **not**
bind the declared matrices to the actual SDP affine data/dual stationarity, does not
check the certificate proves an α* bound, and accepts any `threshold`/`dual` satisfying
`threshold − dual ≥ 1e-6` (e.g. dual 10.5 with threshold 11 passes margin unless
`claimed_bound=10` is supplied, in which case `claimed_bound ≥ dual` fails). It also
requires `claim_type="upper"` and `solver=CLARABEL`. Independent receipt checking
(w11/w03/w04) is still needed for any true exclusion. No Round-2 manifest exists to test.

## (b) Round-2 evidence ledger (snapshot at wrap-up; full JSON in `outputs/evidence_ledger.json`)

| seat | observed R2 outputs | status / audit verdict |
|---|---|---|
| w01 | `scripts/analyze_k_lift.py`, `build_save_k.py`; no outputs JSON in snapshot (w03 crosscheck reports PASS against w01 `reduction.json`) | structural only; no certificate claim |
| w02 | X/E lifts m=10,11 JSON + arrays: X m10 `maxp_tight_none AlmostSolved`; X m11 `maxp_default/tight NumericalError`, `phase1_colnorm_blockscale AlmostSolved`; E m11 `NumericalError`; all with primal/diag arrays | **no certificate**; honest statuses; w11 recheck confirms not feasible/certificate (primal min block eig negative/stationarity bad) |
| w03 | orbit/rank verification, `structure_r2.json all_checks_pass=true`, `verify_r2.json` hashes/shapes (k=4 33,784 nonzero cyclic orbits), `w01_crosscheck PASS`, baseline recon cache matches | independent structural/verification only; no exclusion claim |
| w04 | scripts only (`dual_receipt.py`, `exact_rational.py`, …); no outputs in snapshot | no exact/interval certificate produced |
| w05 | `build_m10.json` mode K: 4,957 vars, 22 blocks, 53 eq, 44 ineq, coef_nnz 1,528,868; `r2_solve.log` stops at first scaled solve | build only; no completed solve/status |
| w06 | `structure_checks.json`: neq 53 (rank 27), nineq 44 (rank 21), 22 blocks, 19,496 svec rows, 749,500 nnz; exported m10/m11 sparse SDP + SHA256; direct trials m10/m11 `MaxTime` (iterations 1, primal/dual residual ~0.47, dual stationarity 7.86/7.91, obj dual −0.516/−0.511) | **not converged, not a certificate**; honest `MaxTime` |
| w07 | `subspace_search_d3m4.log`: trials "feasible False" | no claim |
| w08 | strip multimessage search/refined JSON lists: objective_T ~3.2–12.05 with `sum_le_I_violation` 0.003–0.15, `orthogonality_max_abs` 0.016–0.21 (refined); search runs worse | **infeasible local configurations, not counterexamples to strip inequality**; no proof/certificate |
| w10 | empty dir at snapshot | nothing |
| w11 | receipt checker selftests 7/7 pass including rejecting SCS and missing receipt; monitor snapshot (4 candidate-like files, all raw solver outputs); w02 X-m11 independent recheck verdict `certificate_possible=false` for all 3 runs; selftest fixtures only (3 npa manifests, none official); `build_rejected_manifest.py` | **no overclaim**; selftest fixtures explicitly non-candidates |
| lead | K m11 build log (n=4957, blocks list incl. 22), scripts; README/submission | build log only at snapshot; no exclusion claim |

**Overclaim / SCS-only / scope audit:** no `alpha*≤10` claim, no SCS-only certificate,
no official `npa_degree4` manifest, no Gap Lemma / strip-inequality proof or exact
counterexample found in the R2 snapshot. CLARABEL `AlmostSolved` at X-m11 is not a
certificate (w11 rechecked); `MaxTime` with residual 0.47 is not a certificate;
strip search entries are infeasible (violations >0) and are local numerical probes, not
counterexamples. No closed classical bucket revived; no evidence of writes outside
agent dirs from the artifacts inspected.

## (c) Prior-art brief (details `prior_art_r2.md`)

No published theorem named "strip inequality `Tr V_{P_a} ≤ 3` / `S_a ≥ 1`" for
entanglement-assisted protocols was located; the nearest established facts are the
projective/quantum independence results for `C_n⊠C_n` (`α_q=⌊n(n−1)/4⌋`, Roberson/
Mančinska–Roberson/Hales), the trace bound `Tr V_Q ≤ Tr H` (from support projections;
used in R1 `d(Q)≥0`), and standard NPA localizing SDPs (Navascués–Pironio–Acín 2008).
Orthogonal-projection rank bounds (`Σ rank P_b ≤ d`, pairwise orthogonal projections)
apply to the uniform-H projective case and do not extend to general POVMs/non-uniform H
without new argument; no degree-4 NPA published calculation for `α*(C7⊠2)` located
(Beigi 2010 gives only α*≤ϑ(C7)²=11.0069…); Mergen's α*(C7²)=10 remains an unverified
author-site preview claim.
