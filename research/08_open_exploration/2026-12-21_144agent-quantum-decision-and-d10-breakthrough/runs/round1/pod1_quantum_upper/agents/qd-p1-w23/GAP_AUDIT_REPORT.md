# GAP_AUDIT_REPORT — independent Gap-track audit and evidence ledger

**Auditor:** `qd-p1-w23` (Pod 1 Gap Lemma sub-track) · **tree** `tree-a7e8c2de89848c9d` · **shared task** `task-35`

**Generated:** 2026-12-21 10:35:44 · **scope:** read-only audit of `runs/round1/pod1_quantum_upper/agents/qd-p1-w18..w22` plus from-scratch identity re-derivation.

## 0. Bottom line

- **Exact identities re-derived and machine-checked (24/24 checks):** `S_a = sum_b d(Q_{a,b}) = 7 - 2 Tr V_{P_a}`, `D = sum_a S_a = 49 - 4m ≡ 1 (mod 4)`, and `S_a >= 1` for all a `=> D >= 9 => m <= 10`. At m=11, average `Tr V_{P_a}=22/7>3`.

- **General strip inequality `Tr V_{P_a} <= 3`: OPEN.** No proof, no counterexample; `alpha*(C7⊠²) ∈ {10,11}` unchanged; no `alpha*<=10` claim from any worker or this audit.

- **New refutations:** (i) the R2-B sufficient subspace lemma `sum_i dim V_i <= 3d` is **REFUTED** for d>=4 by w19's verified d=4 configuration (7 messages, 14 lines, sum dims 13>12); (ii) `sum_b P_b <= 3I` is **REFUTED** by w20's exact rational d=7 witness (Rayleigh 22/7>3) and w22's d=3 theta(C7) witness; (iii) operator strengthening `sum X <= 3H` and projection-sum `sum Q_i^b <= 3I` are **REFUTED** by w22.

- **New proved results:** projection rank bound `sum_b rank P_b <= 3d` for **all d>=1** (w20 self-contained inertia proof, w18 literature proof); w18 Lemma A/B reductions; w22 C7-covariant symmetrization and range-projection reduction; sharpness `T=3 Tr H` for all d.

- **No material overclaim found.** Minor issues are listed in §5 (stale 'SDL open' statements; w21 README tangent bound understatement; w21 projected T>3 points infeasible; w19 numerical-not-exact caveat; etc.).

## 1. Identity re-derivation (from scratch, independent of worker code)

Definitions verified from prior read-only sources (`ROUPER_REPORT_R2.md` §4; round-1/round-2 `lq-p4u-w07` README and `gap_operator.py`; `lq-p4u-w08/w10` reports).
- Protocol on `C7 ⊠²`: `H>=0`, `Tr H=1`; `A_i^u>=0`; `sum_u A_i^u = H`; `A_i^u A_j^v =0` for `i!=j`, `u ≃ v` (cyclic coordinate distances <=1).
- `Q_{a,b} = {a,a+1}×{b,b+1}` are exactly the 49 maximal 2×2 cliques; `V_Q = sum_i sum_{u∈Q} A_i^u`; `d(Q) = Tr(H−V_Q) = 1−Tr V_Q`; `P_a = {a,a+1}×Z7`; `V_{P_a}=sum_i sum_{u∈P_a} A_i^u`; `S_a=sum_b d(Q_{a,b})`.
- Incidence facts checked exhaustively for n=7 (and n=5; counts for n=9,11): every vertex in 4 squares; each strip vertex lies in exactly 2 of `Q_{a,0..6}`; every vertex in 2 strips; `Σ_b 1_{Q_{a,b}} = 2·1_{P_a}`.
- Therefore `Σ_b V_{Q_{a,b}} = 2 V_{P_a}` (operators), giving `S_a = 7 − 2 Tr V_{P_a}`; `Σ_a Tr V_{P_a} = 2 Σ_i Tr H = 2m`, giving `D = 49 − 4m ≡ 1 (mod 4)`.
- Implication: `S_a>=1` ∀a ⇒ `D>=7`; with `D≡1 (mod4)` ⇒ `D>=9` ⇒ `49−4m>=9` ⇒ `m<=10`. At m=11, `D=5` and some strip has `Tr V_{P_a} > 3`.
- Explicit protocol checks (all pass): Hales7 `T_a=[3,3,3,3,3,2,3]`, `S_a=[1,1,1,1,1,3,1]`, `D=9`; direct-sum two Hales `D=9`; fractional uniform m=1 `T_a=2/7`, `S_a=45/7`, `D=45`; noncommuting m=1 d=2 `D=45`; Hales5 `D=5`; strip-local d=3 attainment `Tr V_P=3`.
- Source citations present: **True**; pinned verifier sha256 matches prior state: **True**.
- Machine output: `outputs/gap_identity_checks.json` (24/24 passed).

## 2. Worker claim ledger (proved / partial / numerical / refuted)

### qd-p1-w18 — Gap strip inequality proof

**Overall audit verdict:** partial: rigorous reductions + literature-based all-d projection subcase; general strip OPEN; numerical search negative and interrupted. Its statement that SDL/SD is open is superseded by w19's verified d=4 counterexample.

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W18-1 | Exact incidence identities S_a=7-2Tr V_{P_a}, D=49-4m==1 mod 4 and S_a>=1=>D>=9=>m<=10. | proved & exact-checked | **PROVED** |
| W18-2 | Strip-local reformulation SL is equivalent to aggregating the two strip rows into C_i^b with sum_b C_i^b<=H and cross-message adjacent products zero. | proved | **PROVED** |
| W18-3 | Lemma A (range reduction): sum_{i,b} Tr C_i^b <= sum_i Tr(H P_{V_i}) <= sum_i dim V_i; for uniform H=I_d/d <= (1/d) sum_i dim V_i. | proved (new) | **PROVED** |
| W18-4 | Lemma B: SDL is equivalent to a direct-sum subspace arrangement; proved bound sum dim V_i <= 7d/2. | proved | **PROVED (partial bound)** |
| W18-5 | alpha_p(C7)=3, hence sum_b rank P_b <= 3d for all d>=1 (cyclic orthogonal projections); proved via Gribling-de Laat-Laurent / tracial inertia literature. | proved via published results | **PROVED** |
| W18-6 | Per-message mutually orthogonal piece decompositions and uniform-H PVM/orthogonal-decomposition protocols obey Tr V_P<=3. | proved | **PROVED (subcase)** |
| W18-7 | Commuting/diagonal protocols obey Tr V_P<=3 (re-proof of prior R2-A). | proved | **PROVED** |
| W18-8 | SDL sum_i dim V_i<=3d (and WSSI) remain open; no counterexample found. | open | **SUPERSEDED: SDL REFUTED by w19; WSSI still open** |
| W18-9 | Numerical search d=3,m=4 (18 zero-penalty events, actual span sum <=9=3d) found no >3d; interrupted at t=95/120. | negative partial numerical | **NUMERICAL (negative, partial)** |

- **W18-1** — Reproduced independently by w23 (24/24 identity checks; exhaustive clique/incidence enumeration n=5,7; exact Fraction mass identities).  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.1`, `qd-p1-w18/scripts/finalize_outputs.py`, `qd-p1-w18/outputs/strip_identities.json`
- **W18-2** — Elementary; converse realizes only a strip-local configuration (not a full 49-site protocol), correctly stated as a caveat by w18.  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.2`
- **W18-3** — Argument checked: M_i=P_i M_i P_i <= P_i H P_i, trace; H<=I since Tr H=1. Same as prior R2-B in the uniform case. Sound.  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.3`
- **W18-4** — Basis-selection equivalence and the T_b=oplus_i S_i^b argument checked (T_b cap T_{b+1}=0 via norm/Cauchy-Schwarz equality and directness; sum gives 7d/2). Valid but far from sharp (w19 has 3d+1).  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.4`
- **W18-5** — Conclusion independently supported by w20's self-contained inertia proof (checked: charpoly, inertia (3,0,4), tensor form (3d,0,4d)). Literature citations were not re-downloaded by w23; w20's proof removes dependence on them.  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.5.1-5.2`, `qd-p1-w18/outputs/strip_identities.json`
- **W18-6** — Checked: within-message orthogonality makes T_b pairwise orthogonal, rank theorem gives sum dims <=3d; in the PVM case score is m<=3. Valid subcase only.  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.5.3`
- **W18-7** — Scalar support argument on C7 (alpha(C7)=3) checked; valid.  
  Evidence: `qd-p1-w18/GAP_STRIP_REPORT.md sec.5.4`
- **W18-8** — w19 (same pod, written slightly later) gives an explicitly verified d=4 counterexample (7 messages, 14 lines, sum dims 13>12). w18's 'open' status is stale, not an overclaim of proof.  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT.md`, `qd-p1-w19/outputs/d4_sum13_real_construction.json`, `qd-p1-w23/outputs/worker_claim_checks.json:A`
- **W18-9** — Summary consistent with log; check HIJ passed. Does not cover d=4 and hence missed w19's counterexample; w18 states its non-probative nature honestly.  
  Evidence: `qd-p1-w18/outputs/search_sdl_d3m4.log`, `qd-p1-w18/outputs/search_sdl_summary.json`

### qd-p1-w19 — Subspace-dimension lemma

**Overall audit verdict:** VERIFIED NUMERICAL COUNTEREXAMPLE refuting the R2-B sufficient subspace lemma for d>=4; exact maximum f(d) open; honest caveats (not exact rational; does not refute strip inequality or alpha*<=10).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W19-C1 | Explicit 7-message, 14-line C7-cyclic cross-orthogonal configuration in R^4 with dim V_i=(1,2,2,2,2,2,2), sum=13>12=3d. | complete_counterexample; verified numeric 1e-15 | **REFUTED (SDL) / verified numerical witness** |
| W19-C2 | f(d):=max sum_i dim V_i satisfies f(d)>=3d+1 for all d>=4 (direct sum with (d-4) 1-D blocks contributing 3 each). | proved_from_C1 | **PROVED conditional on C1** |
| W19-C3 | Graph H4 has 14 vertices, 31 edges, clique number 4, chromatic number 4. | exact_combinatorics | **PARTIAL (edge count checked; omega/chi cited from w19's exact script)** |
| W19-C4 | Trivial f(d)<=7d; exact maximum/matching upper bound open. | proved_upper_trivial_open_sharp | **PROVED (upper bound); exact f(d) OPEN** |
| W19-C5 | Exact rational/Q(zeta7) lift. | not obtained | **NOT DONE (honest)** |

- **W19-C1** — Independent w23 check: 14 unit real vectors; 31 forbidden pairs; max |inner product| 1.05e-15; SVD ranks [1,2,2,2,2,2,2]=13>3*4=12. All 14 (message,column) slots distinct. Robust; high-precision real not exact rational (w19 discloses). This refutes prior R2-B/ w18 SDL/ w22 SD.  
  Evidence: `qd-p1-w19/outputs/d4_sum13_real_construction.json`, `qd-p1-w19/scripts/verify_construction.py`, `qd-p1-w23/outputs/worker_claim_checks.json:A`
- **W19-C2** — Direct-sum construction checked: extra 1-D blocks on columns {0,2,4} have pairwise cyclic distance >=2 and are mutually orthogonal; adds 3 each. Formally depends on C1 being exact; C1 is numerical to 1e-15.  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT.md sec.'Lower bound'`
- **W19-C3** — w23 recomputed 31 cross-message forbidden pairs from the slot list. omega=4 and chi=4 not independently re-run by w23 (w19 reports exact DSATUR). Not load-bearing for the counterexample.  
  Evidence: `qd-p1-w19/scripts/analyze_H4.py`, `qd-p1-w23/outputs/worker_claim_checks.json:A (31 forbidden pairs)`
- **W19-C4** — f(d)<=sum_b d=7d since same-column ranges from different messages are pairwise orthogonal. Valid.  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT.md sec.'Search evidence and bounds'`
- **W19-C5** — Disclosed; no overclaim. For a formal exact refutation one should rationalize the vectors or use interval arithmetic.  
  Evidence: `qd-p1-w19/SUBSPACE_REPORT.md sec.'Exact arithmetic status'`

### qd-p1-w20 — Projection rank theorem

**Overall audit verdict:** Rank bound PROVED for all d>=1 (inertia bound) with a minor tensor-inertia exposition clarification; operator bound sum P_b<=3I REFUTED by exact rational d=7 witness; projection-subfamily uniform-H result proved; general multi-message SDL listed open is superseded (refuted by w19).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W20-RANK | For orthogonal projections P_0..P_6 on C^d with cyclic P_b P_{b+1}=0, sum_b rank P_b <= 3d for all d>=1; equality attained for every d. | proved | **PROVED** |
| W20-OPERATOR-FALSE | sum_b P_b <= 3I is FALSE; exact rational d=7 witness w=(4,15,-5,15,0,5,10), P_b=U^b|w><w|U^-b/616, top Rayleigh 22/7>3. | proved_false | **REFUTED (verified exact rational arithmetic)** |
| W20-UNIFORM-H | Uniform-H projection subfamily (7 messages, one per column): R2-B + rank theorem gives Tr V_P<=3. General multi-message SDL / non-uniform H / PSD reduction remain open per w20. | proved for projection subfamily; general open | **PROVED (projection subfamily conditional); 'general SDL open' SUPERSEDED (refuted by w19)** |

- **W20-RANK** — Wocjan-Elphick inertia bound via W=adj(A(C7)), charpoly (x-2)(x^3+x^2-2x-1)^2, inertia (3,0,4). Tensor form W (x) I_d has inertia (3d,0,4d), so dim S<=3d (report wording gives (n+,n0,n-) without the factor d - clarification needed, conclusion unchanged). Charpoly/inertia re-verified exactly by w23. Equality: P0=P2=P4=1 direct-summed.  
  Evidence: `qd-p1-w20/PROJECTION_REPORT.md sec.1`, `qd-p1-w20/scripts/projection_theorem.py`, `qd-p1-w23/outputs/worker_claim_checks.json:C`
- **W20-OPERATOR-FALSE** — w23 exact check: w^T U w = w^T U^-1 w = 0, sum w=44, ||w||^2=616, <e,S e>=44^2/616=22/7>3, adjacent products vanish, trace 7<=21. d=3 algebraic remark not independently verified but d=7 witness suffices; also embeds in any d>=3. Refutes prior R2 w08/w10 conjecture sum P_b<=3I.  
  Evidence: `qd-p1-w20/PROJECTION_REPORT.md sec.2`, `qd-p1-w20/outputs/projection_theorem.json`, `qd-p1-w23/outputs/worker_claim_checks.json:B`
- **W20-UNIFORM-H** — Projection subfamily argument is valid. w20's remark that the multi-message sufficient lemma is open is stale: w19's d=4 counterexample refutes it. w20 correctly makes no alpha*<=10 claim.  
  Evidence: `qd-p1-w20/PROJECTION_REPORT.md sec.3`, `qd-p1-w19/SUBSPACE_REPORT.md`

### qd-p1-w21 — PSD-effect counterexample search

**Overall audit verdict:** NUMERICAL negative search for general-PSD strip-local counterexamples (d=4..8); no T>3 feasible point; exact rational T=3 sharpness; tangent SDP values numerical only. No overclaim of proof; minor README numeric understatement (says tangent max <=1.4e-8, actual max 1.36e-7).

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W21-N1 | Prior R2 w08 Adam numbers reproduced; all T>3 points infeasible (sum/orth violations). | numerical reproduction | **NUMERICAL (negative)** |
| W21-N2 | Scale-invariant ratio search d=4: best rescaled T=2.597 <3. | numerical negative | **NUMERICAL (negative)** |
| W21-N3 | Projected-gradient search gives T=3.0195>3 but infeasible (orthogonality penalty P=0.41..6.13). | infeasible; not counterexample | **NUMERICAL (infeasible; NOT a counterexample)** |
| W21-N4 | Tangent-cone SDP at T=3 boundary points gives numerically zero first-order trace increase. | numerical; not proof | **NUMERICAL (relaxation; not proof of maximality)** |
| W21-N5 | Numerical cyclic equality projection configurations with sum ranks=3d for d=4..8; exact rational T=3 classical point X_0^0=X_1^2=X_2^4=I_4. | numerical equality points + exact rational T=3 | **NUMERICAL (projection points; not exact certificates) + exact rational T=3 check** |

- **W21-N1** — Counts/magnitudes consistent with prior R2 report; violations >=1e-2; not counterexamples.  
  Evidence: `qd-p1-w21/outputs/prior_repro_refined.json`, `qd-p1-w21/outputs/prior_repro_weak.json`
- **W21-N2** — w23 check: max rescaled_T 2.597<3. Note psd_lib 'orthogonality_max_eig' symmetrizes a non-Hermitian product and is not a valid orthogonality measure; use Frobenius/trace diagnostics. Does not affect the negative conclusion.  
  Evidence: `qd-p1-w21/outputs/ratio_test.json`
- **W21-N3** — w23 check: all T>3 points have orthogonality_trace_sum>=0.4098 (and max product ~0.03), so they are far outside the feasible set. Must never be quoted as strip counterexamples; w21's own submission states infeasible.  
  Evidence: `qd-p1-w21/outputs/projected_test.json`
- **W21-N4** — Values 2.3e-10..1.36e-7 (equality_d4 optimal_inaccurate 1.364e-7; d8 1.397e-8). w21 README says max <=1.4e-8, which understates its own 1.36e-7 entry (submission lists it correctly). The SDP linearises orthogonality only by scalar trace equalities (weaker than the true tangent cone) and is nonconvex-local; numerical evidence only.  
  Evidence: `qd-p1-w21/outputs/tangent_check.json`, `qd-p1-w21/outputs/tangent_equality.json`, `qd-p1-w21/outputs/tangent_equality_d78.json`
- **W21-N5** — Floating projection matrices with residuals up to 6.5e-10; not exact certificates. T=3 rational classical point checked exactly (three I_4 on columns 0,2,4; pairwise distances >=2; trace 12; T=3). Consistent with sharpness proved by w20/w22.  
  Evidence: `qd-p1-w21/outputs/equality_points.json`, `qd-p1-w21/outputs/equality_projections.npz`, `qd-p1-w21/outputs/exact_evidence.json`

### qd-p1-w22 — Operator proof attempt

**Overall audit verdict:** PARTIAL: rigorous reductions (strip-local aggregation, range-projection trace bound, C7-covariant symmetrization), exact sharpness all d, exact refutations of three attempted strengthenings; general strip inequality OPEN; numerical probe tiny/inconclusive. Its statement that SD is open is superseded by w19's refutation.

| id | claim | claimed | audit verdict |
|---|---|---|---|
| W22-1 | Strip-local aggregation X_i^b=A_i^(a,b)+A_i^(a+1,b), budgets and cross-message adjacent zero products. | proved | **PROVED** |
| W22-2 | Range-projection trace reduction T <= Tr(H sum_{i,b} Q_i^b), Q_i^b projection onto ran X_i^b. | proved | **PROVED** |
| W22-3 | C7-covariant symmetrization on C^d (x) C^7: tilde X=(1/7) sum_t X_i^{b+t} (x) |t><t|, tilde H=H (x) I_7/7 preserves T, Tr H, budgets, orthogonality and is shift-covariant. | proved (new) | **PROVED (checked numerically on a valid diagonal seed as well)** |
| W22-4 | Uniform-H reduction T <= (1/d) sum_i dim V_i; SD sum_i dim V_i<=3d sufficient; listed OPEN. | reduction proved; SD open | **PROVED (reduction); SD REFUTED by w19** |
| W22-5 | Sharp equality T=3 Tr H for every d: C^d=U+Uperp, three messages at columns {0,3},{1,2},{4,6}. | proved, verified d=1..6 | **PROVED** |
| W22-6 | Operator strengthening sum X <= 3H is FALSE: d=3 C7 orthogonal-representation projections have top eigenvalue theta(C7)=3.317667>3 while trace 7<=9. | refuted | **REFUTED (exact trigonometric identity; numeric check)** |
| W22-7 | Projection-sum operator bound sum_{i,b} Q_i^b <=3I is FALSE: d=2 four-message family sum Q=4I_2; spans dims [2,1,2,1], sum 6=3d. | refuted | **REFUTED (exact check)** |
| W22-8 | Range-projection trace bound RP is too weak for general H: same d=2 family gives T <= Tr(H sum Q)=4 >3 for H=I_2/2. | refuted (strengthening too weak) | **PROVED (obstruction to that proof route)** |
| W22-9 | Numerical SD probe (d=3,m=4, 12 patterns) found no feasible >3d; follow-up feasible sum 7<=9; d=3,m=5 and d=4,m=4 untried. | numerical non-finding only | **NUMERICAL (negative/inconclusive)** |

- **W22-1** — Elementary and checked.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.2`
- **W22-2** — X_i^b = Q X Q <= Q H Q, trace gives Tr X <= Tr(HQ); valid for all H.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.2.1`
- **W22-3** — Algebra checked: budgets M_i/7<=H/7 blockwise; orthogonality preserved since differences b-b' invariant; trace preserved. Does not make operators commute or close the inequality; w22 says so.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.3.1`, `qd-p1-w23/outputs/worker_claim_checks.json:G`
- **W22-4** — Reduction argument valid (same as prior R2-B). SD status is stale: w19's d=4 configuration has sum dims 13>12, so SD is false. w22 does not claim SD.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.3.2`, `qd-p1-w19/outputs/d4_sum13_real_construction.json`
- **W22-5** — w23 rechecked d=1..6: zero cross errors, budgets exact, T=3d. Valid sharpness construction; constant 3 cannot be improved for general d (matches prior d=3 attainment).  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.4.1`, `qd-p1-w22/outputs/obstructions_check.json:C`, `qd-p1-w23/outputs/worker_claim_checks.json:DEF`
- **W22-6** — u_b formula gives <u_b,u_{b+1}>=a^2 cos(6pi/7)+c^2=0; sum P_b=diag(7a^2/2,7a^2/2,7c^2); 7c^2=7cos(pi/7)/(1+cos(pi/7))=theta(C7)>3. w23 check: adjacent dots <=1e-15, top eig 3.317667, trace 7. Valid.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.4.2`, `qd-p1-w22/outputs/obstructions_check.json:B`, `qd-p1-w23/outputs/worker_claim_checks.json:DEF`
- **W22-7** — w23 rechecked all cross-message adjacent products zero, sum Q=diag(4,4), span dims [2,1,2,1] sum 6=3d. Note this Q-family is not itself a feasible X-family for H=I_2/2 (budgets fail); it refutes the projection-sum bound as a proof route, not the strip inequality.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.4.3`, `qd-p1-w22/outputs/obstructions_check.json:A`, `qd-p1-w23/outputs/worker_claim_checks.json:DEF`
- **W22-8** — Arithmetic checked: Tr((I_2/2)(4I_2))=4>3. Valid obstruction to the naive weighted projection-sum route; no strip counterexample.  
  Evidence: `qd-p1-w22/OPERATOR_PROOF.md sec.4.4`
- **W22-9** — Captured JSON shows 12 trials d3m4, 0 feasible, min loss 4.64e-9; d3m5/d4m4 zero trials. Tiny probe; not proof; w22 labels it honestly. Did not cover d=4 where w19 found the counterexample.  
  Evidence: `qd-p1-w22/outputs/probe_subspaces.json`, `qd-p1-w22/outputs/probe_followup.json`, `qd-p1-w22/submission.json`

## 3. Prior-baseline status changes (read-only context)

| id | statement | current verdict |
|---|---|---|
| PRIOR-IDENT | S_a=7-2Tr V_{P_a}, D=49-4m==1 mod4, S_a>=1 all a => D>=9 => m<=10 | PROVED (prior + independently re-derived by w23) |
| PRIOR-R2A | Strip inequality holds for commuting/diagonal protocols (prior R2 w07/w08). | PROVED (prior; re-proved by w18/w22, argument checked) |
| PRIOR-R2B-RED | Uniform H reduction Tr V_{P_a} <= (1/d) sum_i dim V_i. | PROVED (prior + w18 Lemma A / w22 sec.3.2) |
| PRIOR-R2B-SDL | Sufficient subspace-dimension lemma sum_i dim V_i<=3d for cyclic cross-orthogonal ranges. | REFUTED at d=4 by w19 (verified); false for all d>=4 via direct sums |
| PRIOR-PROJ-D<=3 | Projection rank bound sum_b rank P_b<=3d proved for d<=3 (prior R2 w08/w10); all-d open. | SUPERSEDED: PROVED for all d by w20 (inertia) and w18 (literature) |
| PRIOR-OPBOUND | Conjecture sum_b P_b<=3I for cyclic projections (prior R2 w08/w10). | REFUTED by w20 (exact rational d=7) and w22 (d=3 theta(C7) witness) |
| PRIOR-STRIP | General strip inequality Tr V_{P_a}<=3 / S_a>=1 for general PSD protocols, and alpha*(C7^2)<=10. | OPEN; not proved, no counterexample; alpha*(C7^2) in {10,11} unchanged |

## 4. Independent re-checks performed by w23

`scripts/check_worker_claims.py` → `outputs/worker_claim_checks.json` (6/6 section groups passed):

- **A w19 counterexample:** 14 slots, max unit-norm error 4.44e-16, 31 forbidden pairs, max |<u,v>| 1.05e-15, dims [1, 2, 2, 2, 2, 2, 2], sum 13 > 12.
- **B w20 operator counterexample:** `wᵀUw = 0`, `wᵀU⁻¹w = 0`, `<e,Se> = 22/7` > 3, top eig (float) 3.142857142857, trace 7.000000.
- **C w20 rank arithmetic:** charpoly matches at x=0..7: True; inertia float [3, 0, 4]; cubic sign changes give 2 negative + 1 positive root: True; tensor form inertia (3d,0,4d) yields `Σrank<=3d`.
- **D–F w22:** theta(C7) top eig 3.317667207394 > 3 with trace 7.000000; projection family max orth norm 0.00e+00, sum Q eigs [4.0, 4.0], span sum 6; sharpness d=1..6 all ok: True.
- **G w22 symmetrization:** budget violation 0.00e+00, max orthogonality product 0.00e+00, trace preserved True, shift covariance True.
- **H–J w21/w18:** projected search max T = 3.019533 with min orthogonality trace sum 0.4098 (infeasible, not counterexamples); ratio search max rescaled T = 2.597056 < 3; tangent SDP max value 1.364e-07 (numerical zero, NOT a proof); w18 search max actual feasible dim 9 = 3d, events above 3d: 0.

## 5. Overclaim, hygiene and forbidden-path audit

- **Material overclaims found:** False. **alpha* claims:** none: no worker or this audit claims alpha*(C7^2)<=10 or resolves {10,11}.
- Minor issues (details in `outputs/gap_audit.json`):
  - w19 labels C1 'verified numeric 1e-15' and entry point status 'complete_counterexample'/'proved_from_C1'; it discloses no exact rational lift. Treat the SDL refutation as a robust high-precision numerical counterexample, not a formal exact certificate (recommend rationalization/interval before citing as exact).
  - w18 (GAP_STRIP_REPORT/submission), w20 (PROJECTION_REPORT sec.3) and w22 (OPERATOR_PROOF sec.3.2/submission) still list SDL/SD as open. This is stale/superseded by w19's verified d=4 counterexample; none of them claims to have proved it.
  - w21 README says tangent-SDP max first-order trace increase <=1.4e-8, but its own outputs have equality_d4 = 1.364e-7 (optimal_inaccurate) and d8 = 1.397e-8; submission.json lists 1.36e-7 correctly. Numerical summary understatement only; still numerical zero at solver tolerance.
  - w21 projected_test.json has T=3.0195>3 with orthogonality penalty P=0.41..6.13 and max product ~0.03; these are infeasible, NOT strip counterexamples (w21's own submission says so).
  - w21 psd_lib.diagnostics orthogonality_max_eig is the top eigenvalue of the symmetrised non-Hermitian product (P+P^dag)/2; it is not a valid orthogonality measure. Use orthogonality_trace_sum / orthogonality_max_fro (both reported).
  - w19 scripts/lines.py has a conjugation slip in the gradient for the second endpoint of an edge (should be a*ip, code uses a*conj(ip)); the final real witness was produced by scripts/save_real_construction.py with a separate correct real gradient and was re-verified here, so the counterexample is unaffected.
  - w20 sec.1.1 states the inertia bound using inertia (n+,n0,n-)=(3,0,4) of A(C7); for the form A(C7) (x) I_d on C^7 (x) C^d the inertia is (3d,0,4d), which is what yields dim S<=3d. Conclusion (rank bound) is correct; wording needs the tensor factor d.
  - w18 finalize_outputs.py key 'strip_bound_implies_m_le_10' stores a tautological boolean equality (D>=7)==(m<=10) for every m in 0..12; harmless display artifact, not a claim.
  - w22 obstruction 2 Q-family is an abstract projection family, not a feasible X-family for H=I_2/2 (message A budget eigenvalue 2>1/2); it refutes the projection-sum proof route, not the strip inequality (w22 states this).
- **Hygiene:** final scan shows all five workers have README.md, submission.json, scripts and outputs; no `__pycache__`, `.pyc`, ELF/Mach-O binaries in any gap dir (w18–w23). w18 deleted its downloaded literature tarballs. w20 was empty at the first mid-run scan (00:15) and complete at final scan (10:30), consistent with the harness restart.
- **Protected paths (mtime scan only; no git):** `ShannonC7`, `papers`, `RESULTS.md`, prior 2026-12-21 campaign — 0 files newer than launch window. `research/02_discovery_stages/README.md` and `research/05_exact_theta_stages/README.md` — each mtime 2026-12-20 23:45:18 (campaign launch window; before gap workers wrote; not attributable). Concurrent read-only `2026-12-20_..._global-tournament` — 334 files newer than launch, newest 2026-12-21 03:18:44: external concurrent activity, not attributable to this pod. This is mtime evidence only, not authorship proof.
- **Own scope:** all w23 writes are under `agents/qd-p1-w23/` only.

## 6. Honest gaps / limitations

- All worker artifacts were read read-only; w23 did not re-run their optimizers/scripts (light audit only), except independent re-checks coded in scripts/check_worker_claims.py.
- Protected-path check is mtime-based only; no git commands permitted. External concurrent modifications in the read-only 2026-12-20 tournament directory were observed and are not attributable to this pod.
- w19's counterexample and w21's equality points are floating point; exact rational lifts were not performed by w23.
- w18's literature citations (arXiv:1708.09696, 2107.02567, PSSTW16) were not re-downloaded; the projection conclusion is independently proved by w20's inertia argument, which w23 checked.

## 7. Files

- `outputs/gap_audit.json` — machine-readable audit ledger (this report's source)
- `outputs/gap_identity_checks.json` — 24/24 identity checks (w23 script)
- `outputs/worker_claim_checks.json` — independent checks of worker load-bearing claims
- `outputs/gap_track_inventory.json` — hashes/files/protected-path scan snapshot
- `scripts/verify_gap_identities.py`, `scripts/check_worker_claims.py`, `scripts/audit_gap_track.py`, `scripts/build_gap_audit.py`
- `outputs/*.log` — captured console outputs

