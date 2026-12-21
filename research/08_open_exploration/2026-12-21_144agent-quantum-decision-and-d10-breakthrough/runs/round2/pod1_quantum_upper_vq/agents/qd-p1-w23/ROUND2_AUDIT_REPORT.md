# ROUND2_AUDIT_REPORT — independent Round-2 audit (Pod 1 V_Q track)

**Auditor:** `qd-p1-w23` · **tree** `tree-a7e8c2de89848c9d` · **task** `task-41`  
**Generated:** 2026-12-21 12:05:14 · **write scope:** `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w23/` only

## 0. Bottom line

- **Identities unchanged and exact:** S_a=7-2Tr V_{P_a}, D=49-4m≡1 (mod4), S_a>=1 ∀a ⇒ D>=9 ⇒ m<=10. At m=11 average Tr V_{P_a}=22/7>3.
- **V_Q Gram localizer K_V is valid and independently audited:** PSD on explicit valid protocols (m=10 Hales; 5 random noncommuting valid POVM tuples) and violated at the Round-1 SCS candidate by −0.042622297525739636 exactly as Round-1 reported. **This is a constraint violation of that candidate, not a certificate against m=11.**
- **Sign erratum:** initial export enforced K_V≤0; corrected to −R ~11:23 ET; pre-erratum runs withdrawn; corrected hashes/interface verified 21/21; corrected-sign SCS p≈0.0204074 gives no exclusion; stronger channel Gram and M3 probes are violated at that candidate (M3 worst −2.48e−4), but no M3 solve and no certificate.
- **Round-2 Gap workers:** w19 proved sharp f(d)=⌊7d/2⌋ (exact upper bound + exact integer constructions; base blocks re-verified by w23); w18 proved scalar K_V consequences + exact m=11 scalar obstruction; w22 proved CTI equivalence, Lemma 3/4 and exact rational operator counterexamples; w20/w21 numerical negative (no feasible strip-local T>3).
- **General strip inequality Tr V_{P_a}≤3 remains OPEN; no strip counterexample; alpha*(C7⊠²)∈{10,11} unchanged; no alpha*≤10 claim.**
- **24/24 deliverables NOT met at latest finalize snapshot (12:05:01):** README 22/24, submission 21/24, both 21/24; pending: qd-p1-w05 (README present, submission missing), qd-p1-w06, qd-p1-w16. Hygiene clean; kill-list hits are disclaimer text only; protected paths untouched (mtime scan).

## 1. VQ export sign erratum (recorded + corrected verification)

- Initial Round-2 VQ export (~11:11 ET) stacked the 10 VQ blocks as +R in Apsd, which under the conic convention A x + s = b enforced -K_V(x) >= 0 (K_V <= 0) — invalid. Caught independently by Pod2/Pod4 and fixed ~11:23 ET. Pre-fix runs are invalid and withdrawn: Round-1 scs_vq_probe p≈1.70e-4 WITHDRAWN; Round-2 pre-11:24 outputs moved to agents/qd-pod1/outputs/WITHDRAWN_prerratum/.
- Corrected export verified by w23: 21/21 model files match VQ_MODEL_SHA256.json (exported_utc 2026-12-21T16:23:35Z) and the corrected interface table; interface sha256 6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef; VQ tail = -R0..R9 maxdiff 0.0; slack b-Ax = +svec(K_V); corrected hashes include full rowmajor 51caee1a..., full colmajor cd68fa43..., red4208 rowmajor 3d1a3a2d..., colmajor 5fcc30dc....
- Corrected-sign SCS (lead): scs_corrF1 full 4957 model p=0.020407402617231993, dual obj -0.020407391963149463, status time-limited inaccurate, min PSD eig -6.72e-5 → NO exclusion, NO certificate. long1/longF1 time-limited runs gave negative pobj ~ -3.9e-4/-1.85e-4 with inaccurate status; diagnostics only, not certificates. channel_gram_probe at scs_corrF1: channel Gram G violated (schur min eig -14742.7) — a stronger valid localizer is violated there.
- M3={H,B0,VQ} Gram strengthening: valid Gram localizer built in model/VQM3_* (10 blocks, dims 126..72, total rows 30324) at 11:56; probe at corrected scs_corrF1 point gives worst min eig -2.4804666579e-4 (M3:B1_triv); VQM3_validation_at_corrF1 confirms. NO SCS solve on M3 before wrap-up → no certificate, no exclusion claim. m3_gram_probe.json values recorded from lead; w23 did not hash-audit VQM3 files.

## 2. Independent V_Q / K_V verification

### 2.1 Hashes and sign convention

- **21 / 21** model files match the SHA-256 manifest and the corrected interface table (bytes + sha256). Interface sha256 `6b2f83ff697a5f9ee0372bd6035da4db4939bec3808d5685687b9d1c917470ef` (matches lead erratum `6b2f83ff…`). Unexpected files: [].
- Round-1 `vq_blocks.npz` equals Round-2 `VQ_blocks_rowmajor.npz` exactly (maxdiff 0.0); meta equal: True.
- Corrected sign: VQ tail in `Apsd_rowmajor` equals `-R0..R9` with maxdiff **0.0** (A=-R convention; slack b-Ax = +svec(K_V)).

### 2.2 Structural / interface checks

- PSD labels: 32 blocks, dims match: True; computed svec rows total 33048 = old 19496 + VQ 13552 (33,048 / 19,496 / 13,552: True, True, True).
- VQ block rows [3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176] match interface: True.
- `Apsd_rowmajor` shape [33048, 4957], nnz 3463538 = old 268671 + VQ 3194867.
- colmajor row permutation is a permutation: True; nnz pattern relabels: True; sample rows equal under perm: True.
- `T_4208` (csr) shape [4957, 4208], nnz 18745; `Apsd_red_rowmajor = Apsd_rowmajor @ T` max abs diff 0.0; reduced colmajor equals rowmajor-permuted: True.
- `Aineq44` nnz 251 (red 202); `Aineq_red = Aineq @ T` max abs diff 0.0.
- `Aeq749` shape [749, 4957], nnz 12864; equals `Aeq793[idx]`: True; rank (numeric SVD) **749**; `Aeq793 @ T` max abs 0.0; `Aeq749 @ T` max abs 0.0.
- `b_psd` nonzeros [3444]=[1.0]; `b_ineq` nonzeros [1]=[1.0]; b vectors unchanged under reduction: True, True.
- `q_full` nonzeros [[0, -1.0]]; `q_red = T^T q_full`: True (max abs 0.0).

### 2.3 K_V at the Round-1 SCS candidate (reduced 10 blocks + full Apsd path)

- Reconstructed `x_full = T_round1 x_red` (p = 0.020405447160986); evaluated all 10 VQ blocks `R_k x_full`, reconstructed realified symmetric matrices (`svec` inverse: diag / offdiag ÷√2).
- **Union min eigenvalue = -0.0426222975257396**; Round-1 saved value = -0.0426222975257396; abs diff = 0.00e+00.
- Per-block min eigs: [-0.0426222975, 0.0074141973, -0.0092400435, 0.0028069845, -0.00089442, 0.006530237, -0.0009780975, 0.0018953668, -0.0011953473, 0.0041638963]. Round-1 `vq_block_probe` full 1080×1080 value = -0.042622297477 (difference from reduced union ~4.84e-11, consistent with interface's ~5e-11).
- Through the full `Apsd_rowmajor` matrix: `b - A x` VQ rows equal `R x` max abs 2.220446049250313e-16; reconstructed block min-eigs agree with reduced to 1.39e-16.
- **Verification PASS:** K_V is violated at the Round-1 SCS point by a negative eigenvalue ≈ −0.0426223, so that point is not a true protocol moment vector; **the diagnostic is a violation, not a certificate against m=11**.

### 2.4 K_V PSD on explicit valid protocols (built from first principles)

- **m=10 Hales classical protocol** (d=1, independent set size 10, protocol axioms valid = True): W dim 491, K_V shape [982, 982], **(min eig, max eig) = (-5.555e-15, 22.000000)**, PSD = True. Trace normalization: Tr V_Q = 1.0.
- **Random valid POVM tuples** (non-scalar random H with Tr H=1; message i uses a distinct row at cyclic row distance ≥2 so all cross-message sites are non-confusable; random complex POVMs summing to H):

| seed | m | d | W dim | K_V shape | protocol valid | min eig | max eig | H non-scalar |
|---:|---:|---:|---:|---|---:|---:|---:|---|
| 11 | 3 | 2 | 148 | [296, 296] | True | -2.670e-17 | 0.3594 | True |
| 12 | 3 | 3 | 148 | [296, 296] | True | -1.621e-17 | 0.2905 | True |
| 13 | 2 | 2 | 99 | [198, 198] | True | -2.371e-17 | 0.4893 | True |
| 14 | 3 | 4 | 148 | [296, 296] | True | -7.862e-18 | 0.1446 | True |
| 15 | 2 | 3 | 99 | [198, 198] | True | -1.446e-17 | 0.2129 | True |

- All five random tuples satisfy the protocol axioms (True) and K_V is PSD up to numerical precision (min eig >= -2.67e-17); Hales min eig -5.6e-15. Gram construction: K_V = [[L_H2, L_HVQ],[L_VQH, L_VQ2]] as the Gram matrix of {H w} and {V_Q w} in the tau inner product, W = {1} U {A_i^u}.

## 3. Round-2 gap workers — claims vs evidence

### qd-p1-w18 — V_Q Gram localizer K_V and Gap strip inequality (Round 2 continuation)

**Overall audit verdict:** PARTIAL / proved reductions + exact scalar obstruction: K_V and all scalar trace consequences do NOT imply Tr V_{P_a}<=3; no counterexample to strip inequality; general Gap statement OPEN. Deliverables complete (README/submission present).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W18R-1 | K_V>=0 compression at w=1 gives [[a,b],[b,c]]>=0 i.e. ac>=b^2 (a=tau(H^2), b=tau(H V_Q), c=tau(V_Q^2)); Schur complement; protocol gives c<=b<=a; summing gives Tr(H V_{P_a})<=(7/2)Tr(H^2) (uniform H: trivial Tr V_P<=7/2). | proved | **PROVED** |
| W18R-2 | Exact m=11 symmetric-average scalar replica d=4,H=I_4/4,V_Q=(11/49)I_4 has a=1/16,b=11/196,c=121/2401, ac=b^2 exactly, c<=b<=a, replicated strip trace 22/7>3; therefore no scalar trace consequence of K_V can imply Tr V_P<=3. | proved obstruction | **PROVED (exact obstruction)** |
| W18R-3 | Numerical tests: Hales n=7 saturated (D=9); w20 d=7 witness scalar K_V margin positive, strip mass 1; w19 d=4 sum13 converted to PSD effects gives max strip-local objective 2.013682376<3. | numerical tests | **NUMERICAL (negative; one discrepancy)** |
| W18R-4 | General Gap strip inequality Tr V_{P_a}<=3 open; K_V provides no standalone analytic strip bound. | open | **OPEN** |

- **W18R-1** — Arguments checked: c<=b via B_i<=H and V_Q^2=sum B_i^2 (B_i orthogonal); b<=a via b^2<=ac<=ab; Gram compression/Schur standard. Strip-sum bound correct but no better than trivial 7/2. 125 random checks consistent (not proof).  
  Evidence: `qd-p1-w18/GAP_STRIP_VQ.md`, `qd-p1-w18/submission.json`, `qd-p1-w18/outputs/kv_lemma_checks.json`
- **W18R-2** — Arithmetic checked exactly (44/49=V_Q/H; ac=(44/49)^2 a^2=b^2). It is an abstract scalar point satisfying scalar necessary conditions, not a full protocol; correctly used only to show scalar consequences insufficient.  
  Evidence: `qd-p1-w18/submission.json:obstruction`, `qd-p1-w18/GAP_STRIP_VQ.md`
- **W18R-3** — All cases <3 / consistent. DISCREPANCY: w18 reports normalized max 2.013682 for the w19 ray construction; w21/w22/w20 report 9.316058 unnormalized H=I_4 = 2.3290145 normalized H=I_4/4. Both <3 so no counterexample; the 16% gap indicates a different SDP/restriction and should be reconciled. w23 confirmed w22/w21 CLARABEL+SCS 9.316058.  
  Evidence: `qd-p1-w18/outputs/vq_config_tests.json`
- **W18R-4** — Honest; no alpha*<=10 claim.  
  Evidence: `qd-p1-w18/submission.json`
- Deliverables: README.md, submission.json, GAP_STRIP_VQ.md, scripts/{analyze_vq_configs,verify_kv_lemmas}.py, outputs/{vq_config_tests,kv_lemma_checks}.json present.

### qd-p1-w19 — Sharp C7 subspace-dimension constant

**Overall audit verdict:** MAJOR PROVED RESULT: f(d)=floor(7d/2) for all d>=1 (matching upper bound via dual cycle inequality + exact integer constructions/direct sums). Round-1 3d+1 lower bound was not sharp. Exact integer sum-13 and sum-14 d=4 witnesses verified by w23. Deliverables complete.

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W19R-1 | Lemma 1: for subspaces K_1..K_n with trivial total intersection, sum_i dim(K_i cap K_{i+1}) <= (n-2) dim U; Corollary dim W <= 1/2 sum_b dim(R_b+R_{b+1}); hence sum_i dim V_i <= floor(7d/2). | proved | **PROVED** |
| W19R-2 | Exact integer constructions: d=1 sum3, d=2 sum7, d=3 sum10, d=4 sum14 (all dims 2, 32 edges); orthogonal direct sums attain floor(7d/2) for all d>=1; exact sum13 d=4 counterexample to 3d bound also lifted to integers. | verified exact over Q | **PROVED / VERIFIED EXACT** |
| W19R-3 | d=4 extremal arrangement graph H14 has 14 vertices, 32 edges, omega=chi=4; equality forces saturation of both upper-bound inequalities. | exact combinatorics/proof | **PARTIAL (edge count checked; omega/chi cited)** |
| W19R-4 | Round-1 sum-13 pattern has exact integer vectors; no claim on general strip inequality or alpha*(C7^2)<=10. | honest caveat | **PROVED / scoped** |

- **W19R-1** — Proof checked line by line by w23: base n=3 directness; induction case L=K1cap..capK_{n-1} nonzero quotient preserves total trivial intersection and S=Sbar+(n-2)ell; ell=0 case S<=S'-c+dimU+c. Corollary via K_b=R_b^perp cap W; orthogonality of S_i^b across messages gives sum_i dim S_i^b<=d per edge; sum over 7 edges gives 7d/2; integer => floor. Valid.  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT_R2.md:Lemma 1 + upper bound`
- **W19R-2** — w23 independently checked integer vectors: sum13 dims (1,2,2,2,2,2,2) sum13, 31 forbidden pairs all integer inner product 0; sum14 dims all 2 sum14, 32 pairs all 0; base blocks d=1..4 of exact_verify_all verified exactly with Fraction rank; direct-sum argument d=4q+r checked. Hence f(d)=floor(7d/2) all d>=1.  
  Evidence: `qd-p1-w19/outputs/exact_verify_all.json`, `qd-p1-w19/outputs/exact_d4_sum13.json`, `qd-p1-w19/outputs/exact_d4_sum14.json`, `qd-p1-w23/outputs/round2_claim_checks.json`
- **W19R-3** — w23 computed 32 forbidden cross-message pairs from the vectors; omega=4/chi=4 from w19's exact DSATUR not independently re-run by w23; equality characterization plausible (equality in both bounds forces it) but not independently checked in detail; not load-bearing for f(d).  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT_R2.md sec.3`, `qd-p1-w19/scripts/analyze_H4.py`
- **W19R-4** — Honest; no overclaim; no Lean formalization claimed.  
  Evidence: `qd-p1-w19/submission.json:honest_caveats`
- Deliverables: README.md, submission.json, SUBSPACE_REPORT_R2.md, scripts/exact_verify_all.py etc., outputs/exact_verify_all.json, exact_d4_sum13/sum14.json present.

### qd-p1-w20 — Rank theorem / operator counterexample / strip PSD and line search (Round 2)

**Overall audit verdict:** PARTIAL + numerical negative: exact charpoly/inertia re-verification and exact operator counterexample strengthening; heuristic strip line search found no orthogonal-decomposition packing; PSD-effect search found no feasible T>3. Deliverables README/submission were NOT present at the 12:00:37 finalize snapshot (scripts/outputs only).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W20R-1 | Rank theorem sum_b rank P_b<=3d for all d>=1 re-proved via exact inertia (tensor scaling inertia(W (x) I_d)=d*inertia(W)); operator bound sum P_b<=3I false; exact rational charpoly of S has 22/7 as exact eigenvalue. | proved | **PROVED** |
| W20R-2 | Heuristic complex line search for orthogonal-decomposition projection packings of strip graph G_m: best loss ~0.33-0.34 for d=4..8, found=false. | heuristic positive loss not proof | **NUMERICAL (negative/inconclusive)** |
| W20R-3 | Optimal line-supported PSD effects on w19 d=4 rays give max total trace T=2.3290145144 normalized (unnormalized 9.3160580576) <3; w19 refutes R2-B subspace lemma but is not a strip-local PSD counterexample. | numerical SDP result | **NUMERICAL (consistent with w21/w22/w23)** |
| W20R-4 | PSD-effect penalized search: no feasible T>3; high-T points carry orthogonality penalties ~1. | heuristic; not proof | **NUMERICAL (negative)** |

- **W20R-1** — Extends Round-1 result: exact rational congruence/charpoly verified in output; w23 Round-1 check already verified inertia arithmetic and 22/7 Rayleigh; output lists several other rational witnesses with ratio>3. Valid.  
  Evidence: `qd-p1-w20/outputs/rank_theorem_r2.json`, `qd-p1-w20/outputs/operator_counterexample_r2.json`
- **W20R-2** — w20 states positive loss is not proof; no counterexample; budget 60s.  
  Evidence: `qd-p1-w20/outputs/strip_line_search.json`
- **W20R-3** — Matches w21 seed_analysis 9.316058057 and w22 CLARABEL/SCS 9.316058045 (differences ~1e-8..1e-5); w23 check of w22 output passed. w18's different normalized 2.01368 is the discrepancy noted.  
  Evidence: `qd-p1-w20/outputs/strip_psd_effects_r2.json`
- **W20R-4** — Examples: T=6.65 with orth_max=0.107/penalty 1.13; not feasible. Honest.  
  Evidence: `qd-p1-w20/outputs/strip_psd_effects_r2.json:psd_search`
- Deliverables: scripts/{rank_theorem_r2,operator_counterexample_r2,strip_line_search,strip_psd_effects_r2}.py and 7 outputs present; README.md/submission.json absent at audit snapshot.

### qd-p1-w21 — Seeds / ratio / projected-gradient and multistart strip PSD counterexample search (Round 2)

**Overall audit verdict:** NUMERICAL NEGATIVE only: no feasible general-PSD strip-local point with T>3 found across seeds, ratio, projected-gradient, curves and multistart; T=3 attained by exact classical/projection points; high-T points all infeasible. Deliverables README/submission were NOT present at the 12:00:37 finalize snapshot (scripts/outputs only).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W21R-1 | Seed analysis (w19 lines, embeddings d=5..8, w20 d=7 lines): T values all <3 (max 2.4632). | numerical | **NUMERICAL (negative)** |
| W21R-2 | r2_ratio: scale-invariant search over 28 starts; feasible points (g<1e-6) have max f=3.0; high-f (up to 7.88) only at large g. | numerical negative | **NUMERICAL (negative)** |
| W21R-3 | r2_pg / r2_pg_test / r2_pg_curve / r2_multistart: low-penalty points have T<=3; high-T points have orthogonality penalty >>0.1 (e.g. r2_pg_test best_high_T P=0.164..6.19; r2_multistart no low-penalty points). | numerical negative | **NUMERICAL (negative; infeasible high-T)** |
| W21R-4 | Exact rational T=3 witnesses (classical / projection equality points). | exact T=3 | **NUMERICAL/EXACT SUPPORT** |

- **W21R-1** — w23 checked all T<3 (max 2.4632116 at w19_embed_d5).  
  Evidence: `qd-p1-w21/outputs/seed_analysis.json`, `qd-p1-w23/outputs/round2_claim_checks.json`
- **W21R-2** — w23 check: max feasible f (g<1e-6) = 3.0; all high-f>3 have g>1e-4.  
  Evidence: `qd-p1-w21/outputs/r2_ratio.json`
- **W21R-3** — w23 checks: r2_pg_test low-penalty T<=3 and all T>3 have P>0.1 (passed); r2_pg: 18 low-penalty points max T=3.0, 5 T>3 have min P=6.12; r2_pg_curve: 40 low-penalty max T=3.0; r2_multistart: no point with P<1e-6, 26 with T>3 min P=0.091. None feasible counterexample.  
  Evidence: `qd-p1-w21/outputs/r2_pg*.json`, `qd-p1-w21/outputs/r2_multistart.json`, `qd-p1-w23/outputs/round2_claim_checks.json`
- **W21R-4** — Round-1 exact rational T=3 classical point already checked; low-penalty equality points T=3.0; no T>3.  
  Evidence: `qd-p1-w21/scripts/exact_T3_witnesses.py`, `qd-p1-w21/outputs/r2_pg_curve.json`
- Deliverables: 17-18 files scripts/outputs incl. seeds_r2.npz, r2_ratio.json, r2_pg.json, r2_pg_curve.json, r2_multistart.json, r2_pg_test.json; README.md/submission.json absent at audit snapshot.

### qd-p1-w22 — Corrected trace inequalities / operator obstructions / CTI (Round 2)

**Overall audit verdict:** PARTIAL: corrected trace reformulation CTI proved equivalent to Local-S (open); new proved adjacent-overlap inequality Lemma 4; exact rational d=2 counterexample to operator strengthenings; theta obstruction; K_V analysis; tiny CTI search non-finding. General strip inequality OPEN. Deliverables complete.

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W22R-1 | w19 d=4 sum13 rechecked; exact ray SDP at H=I_4 gives T=9.316058045<12=3d (CLARABEL, SCS agree), not a strip counterexample. | numerical SDP | **NUMERICAL (verified)** |
| W22R-2 | CTI: Local-S iff sum_i f_i(H;R_i)<=3TrH with f_i=max{sum_b Tr X_i^b: 0<=X_i^b supported R_i^b, sum_b X_i^b<=H}=min{Tr(Y_iH): Y_i>=0, P_b Y_i P_b>=P_b}; f_i<=min{Tr(HP_{V_i}), sum_b Tr(HP_b)}. | proved equivalence; CTI open | **PROVED (equivalence/bounds); CTI OPEN** |
| W22R-3 | Lemma 3 Tr S^b+Tr S^{b+1}<=TrH (T<=7/2 TrH); Lemma 4 0<=Tr(S^b S^{b+1})<=(1/4)Tr(H^2). | proved (Lemma 4 new) | **PROVED** |
| W22R-4 | Exact rational d=2 counterexample to S^b<=H and V_Q<=H: H=[[1,-1/2],[-1/2,1]], X1=(3/4)|e1><e1|, X2=(3/4)|e2><e2|; H-(X1+X2) eig -1/4 (det -3/16); K_V scalar block PSD. | exact rational | **PROVED / EXACT** |
| W22R-5 | Theta(C7) obstruction (d=3 top eig 3.3177>3 while trace 7<=9); linear PSD dual impossible for m>=4; K_V Gram PSD tautological, no standalone strip bound. | proved/obstruction | **PROVED (theta/K_V); PARTIAL (linear dual claim not independently formalized)** |
| W22R-6 | search_CTI: 32 random patterns, 1 feasible (d=5,m=8) with sum f_i=10.6423<15 (ratio 2.128<3); tiny inconclusive non-finding. | numerical non-finding | **NUMERICAL (negative/inconclusive)** |

- **W22R-1** — w23 passed check: CLARABEL=9.316058045410733, SCS=9.316058354592391, diff 3.1e-7; T=2.32901<3 normalized H=I_4/4.  
  Evidence: `qd-p1-w22/outputs/check_w19_and_strip_sdp.json`, `qd-p1-w23/outputs/round2_claim_checks.json`
- **W22R-2** — Proof checked: SDP dual derived correctly; equivalence uses orthogonal ranges to kill cross-message products; epsilon-maximizer handles attainment. Bounds plausible; CTI unproved (correctly stated).  
  Evidence: `qd-p1-w22/OPERATOR_PROOF_R2.md:Theorem 1, Prop 2`
- **W22R-3** — w23 checked both proofs step by step: Y_i<=Q_iHQ_i; pairwise orthogonal ranges; 0<=A<=B => Tr A^2<=Tr B^2; A_i=H^{1/2}Q_iH^{1/2} with sum A_i<=H; cross terms >=0. Valid.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF_R2.md:Lemmas 3-4`, `qd-p1-w22/outputs/r2_trace_inequalities.json`
- **W22R-4** — Arithmetic checked from JSON: H positive (det 3/4), X1,X2 PSD, X1X2=0, H-S det -3/16, K_V block eigenvalues 0.16245,3.46255 positive. Valid obstruction to operator-order proof steps.  
  Evidence: `qd-p1-w22/outputs/r2_operator_counterexample.json`, `qd-p1-w22/scripts/r2_operator_counterexample.py`
- **W22R-5** — Theta witness already verified by w23 Round-1. K_V tautology correct. Linear PSD dual impossibility argument reviewed qualitatively but not independently re-derived line by line; not load-bearing.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF_R2.md sec.4-5`
- **W22R-6** — w23 inspected: best feasible ratio 2.1285<3; honest non-finding.  
  Evidence: `qd-p1-w22/outputs/search_CTI.json`
- Deliverables: README.md, submission.json, OPERATOR_PROOF_R2.md and 4 scripts/outputs present.

## 4. Independent Round-2 claim checks (w23)

`scripts/audit_round2_claims.py` → 8/8 passed.

- **w19 exact witnesses:** integer vectors; sum13 dims {'0': 1, '1': 2, '2': 2, '3': 2, '4': 2, '5': 2, '6': 2} sum 13 (31 forbidden pairs, all exactly 0); sum14 dims {'0': 2, '1': 2, '2': 2, '3': 2, '4': 2, '5': 2, '6': 2} sum 14 (32 pairs, all 0, equals 7d/2).
- **w22 strip-local SDP on w19 rays:** CLARABEL `optimal` value T = 2.329014511 (9.316058045 vs SCS 9.316058355) < target 12; **no T>3** on these rays.
- **w21 seeds:** max T 2.463212 < 3; **r2 ratio:** max feasible f 3.0, high-f points infeasible (min g 2.18e-02); **r2 projected gradient:** low-penalty T ≤3, T>3 points have penalty >0.1.

## 5. Inventory / hygiene / kill-list / protected-path audit

- **24-agent roster deliverable check at 2026-12-21 12:05:01:** README 22/24, submission 21/24, both 21/24; complete_24_of_24 = **False**.
  - Pending/missing at last scan: ['qd-p1-w05', 'qd-p1-w06', 'qd-p1-w16']
- Hygiene: 0 `__pycache__`/`.pyc`/binary issues across all 24 agent dirs at last scan.
- Kill-list keyword scan (w18–w22 + lead): 12 hits; patterns {'circulant_bragg': 3, 'git_in_report': 9}. Manual: no kill-list re-run observed; keyword hits are explanatory/prior-art mentions only.
- Protected-path mtime scan (no git):
  - `ShannonC7`: files newer than Round-2 start = 0, newest 2026-12-14 16:16:50
  - `papers`: files newer than Round-2 start = 0, newest 2026-12-18 00:14:47
  - `RESULTS.md`: files newer than Round-2 start = 0, newest 1969-12-31 19:00:00
  - `research/02_discovery_stages`: files newer than Round-2 start = 0, newest 2026-12-20 23:45:18
  - `research/05_exact_theta_stages`: files newer than Round-2 start = 0, newest 2026-12-20 23:45:18
  - `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament`: files newer than Round-2 start = 0, newest 2026-12-21 03:18:44
  - `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough`: files newer than Round-2 start = 0, newest 2026-12-20 23:32:59
  - method: filesystem mtime scan only (no git commands)

## 6. Prior Round-1 ledger (carried, corrected status)

| id | statement | current verdict |
|---|---|---|
| PRIOR-IDENT | S_a=7-2Tr V_{P_a}, D=49-4m==1 mod4, S_a>=1 => D>=9 => m<=10 | PROVED (Round 1, independently re-derived) |
| PRIOR-COMMUTE | Strip inequality for commuting/diagonal protocols | PROVED (prior R2-A + w18/w22 re-proofs) |
| PRIOR-R2B-RED | Uniform H reduction Tr V_{P_a}<=(1/d) sum_i dim V_i | PROVED (w18 Lemma A / w22 sec.3.2) |
| PRIOR-SDL | Subspace-dimension lemma sum_i dim V_i<=3d | REFUTED; sharp constant now PROVED: f(d)=floor(7d/2) for all d>=1 (w19 Round 2, verified w23) |
| PRIOR-PROJ | Projection rank bound sum_b rank P_b<=3d all d>=1 | PROVED (w20 Round-1 inertia; w18 literature) |
| PRIOR-OPBOUND | sum_b P_b<=3I | REFUTED (w20 exact rational d=7; w22 d=3 theta) |
| PRIOR-STRIP | General strip inequality Tr V_{P_a}<=3 / alpha*(C7^2)<=10 | OPEN; no proof, no counterexample; alpha*(C7^2) in {10,11} unchanged |

## 7. Limitations

- All worker artifacts read-only; their optimizers/SDPs were not re-run by w23 (light audit); independent checks are in scripts/audit_vq_model.py and scripts/audit_round2_claims.py.
- w23 evaluated K_V at the SCS candidate via the 10 exported symmetry-reduced blocks (and through the full Apsd rows); the full 1080×1080 direct build was not re-implemented from scratch — the Round-1 saved direct-full value (-0.0426222974773) is recorded and the reduced-block union matches it to ~5e-11 as in the interface.
- The VQM3/M3 strengthening was not hash-audited or independently evaluated by w23; only lead-provided probe/validation JSONs are recorded.
- Protected-path check is mtime-only (no git permitted); 24-agent deliverables snapshot taken at 12:05:01 and incomplete (21/24 both) because finalization was still in progress.
- w19 exact_verify_all d=5..12 witnesses were not individually re-verified by w23 beyond base blocks d=1..4 + direct-sum argument (which establishes the formula for all d).
- w20/w21 README/submission absent at snapshot; their scripts/outputs were inspected and are consistent with numerical negative claims.

## 8. Files

- `outputs/audit.json` — machine-readable Round-2 audit ledger
- `outputs/vq_model_audit.json` — hash/structure/candidate/explicit-protocol evidence
- `outputs/round2_claim_checks.json` — independent worker claim rechecks
- `outputs/round2_inventory.json` — 24-agent deliverables/hygiene/kill-list/protected scan
- `scripts/audit_vq_model.py`, `scripts/audit_round2_claims.py`, `scripts/audit_round2_inventory.py`, `scripts/build_round2_audit.py`, `scripts/round2_ledger.json`
- `outputs/*.log` — captured logs

