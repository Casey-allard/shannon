# Pod 1 — Quantum upper `alpha*(C7⊠²) ≤ 10` via symmetry-reduced degree-4 Farkas certificate (Round 1)

| Field | Value |
| :--- | :--- |
| Tree / shared task | `tree-a7e8c2de89848c9d` / `task-35` |
| Pod | `pod1_quantum_upper` |
| Round | 1 (2026-12-21 campaign) |
| Lead | `qd-pod1` |
| Roster | **24** = 1 lead + 23 direct workers `qd-p1-w01..w23` (`ROSTER.json`) |
| Write scope | only `runs/round1/pod1_quantum_upper/`; no git; no installs; no protected paths |
| Solver discipline | pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`; zero SCS-only or float-only claims |

## 0. Bottom line (honest outcome)

**No verified `alpha*(C7⊠²) ≤ 10` certificate was obtained. `alpha*(C7⊠²) ∈ {10,11}` remains open.**

- **No exact/rational Farkas dual `Y⪰0`**; no accepted `npa_degree4` manifest; no CLARABEL or exact primal/dual solution of the m=11 degree-4 clique-localizer K-lift.
- **All four SYNC_02 blockers were addressed**: explicit-zero bloat removed; the 552 structural zero variables identified and eliminated; the rank-21 inequality redundancy claim corrected (19 essential rows / 25 implied modulo equalities with exact rational witnesses); max-p replaced by the direct homogeneous-cone m=11 feasibility/Farkas formulation (t=τ(1) free; exclusion iff C ∩ {p=1} = ∅).
- **Why no certificate**: SCS diagnostics on the cleaned reduced (4,378-var) and tightened (746-eq, 4,211-var) models reach p ≈ 0.020405–0.020408 with matching duals and PSD min eig ≈ −5…−6×10⁻⁵. The d=1 normalization cap is p=1/49=0.02040816; the m=11 K-lift saturates at that cap, i.e. it is **numerically feasible at m=11** and does not distinguish m=11 from m=10. Degree-3 calibration also gives p=1/49 for m=3,4,5,10 and ~1/49 at m=11. The exact diagonal-dual LP optimum is trivially 1/49 (only `49p≤1` active). Hence no dual bound D≤0 exists for this relaxation.
- **New Round-2 lead (lead probe)**: the valid but omitted optional V_Q Gram localizer `K_V = [[L_{H²}, L_{H V_Q}],[L_{H V_Q}^*, L_{V_Q²}]]` (V_Q=Σ_i B_i(Q0)) is strongly violated at the SCS candidate (full-space min eig −0.042622) while K_0 is PSD (~−1.6×10⁻¹⁷). It is a concrete stronger valid constraint; symmetry-reduced V_Q blocks are saved (`agents/qd-pod1/outputs/vq_blocks.npz`, 13,552 svec rows).
- **Gap sub-track**: general strip inequality `Tr V_{P_a} ≤ 3` remains open. New rigorous results: subspace-dimension lemma `Σ dim V_i ≤ 3d` **refuted** for d≥4 (w19, explicit d=4 sum=13>12); projection rank bound `Σ rank P_b ≤ 3d` **proved** for all d via α_p(C7)=3 (w20); operator bound `Σ P_b ≤ 3I` **refuted** by an exact rational d=7 witness (Rayleigh 22/7>3) (w20).

## 1. Four blockers — status

| Blocker | Status | Evidence |
|---|---|---|
| (1) explicit-zero bloat | **FIXED**: stored 749,500 nnz → true 269,877 (479,623 explicit zeros; A_eq 262,721→955; A_ineq 218,108→251); cleaned Aord_clean 269,877 nnz, Ared 276,629 nnz, 0 explicit zeros | w04, w16, lead `Aord_clean` |
| (2) 552 missing zero rows | **FIXED** (interpreted as 552 structural zero variables fixed by missing orbit-zero identities): X 3 cols [392,393,396] + E 177 + T 372; eliminated with 27 equality pivots → 4,957→4,378 free; augmented 746 eq → 4,211 free (749/4,208 with 3 cross rules) | w01,w04,w07,w11,w14,w16; lead `reduction_map.npz` |
| (3) 23 redundant inequalities | **CORRECTED**: rank_Q(A_ineq)=21 does NOT imply 23 removable. 12 inequality-only implied (32 essential); modulo equalities 25 implied by 19 essential rows with exact rational nonnegative witnesses; model keeps all 44 rows | w05, w16 |
| (4) max-p objective | **REPLACED** by direct homogeneous-cone feasibility/Farkas (t=τ(1) free, C∩{p=1}=∅). No certificate follows: C∩{p=1} numerically appears feasible (p≈1/49); max-p p=τ(A)=1/(49d) is not α* | w06, w13, lead `homog_feas_probe.py` |

## 2. Model geometry (verified)

- As-built m=11 K-lift: 4,957 vars = old 392 + X 20 + E 1,463 + T 3,082; 22 realified PSD blocks `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`; 19,496 PSD svec rows; A 19,593×4,957; 53 eq rows (exact Q-rank 27) + 44 ineq rows (exact Q-rank 21) + 19,496 PSD rows; stored nnz 749,500 / true 269,877 (exact svec support 268,671; w11 retracts 1,523,393 as non-structural).
- Cleaned reduced: 4,957 → 4,378 free variables (552 zero columns + 27 pivots); Ared 19,593×4,378, 276,629 nnz, 0 explicit zeros.
- Tightened augmented: 746 full-rank equality rows (old 53 + 552 zeros + 167 independent sum-rule rows: SX 1, SE 54, ST 60, ST2 52), two-prime rank 746; nullspace 4,211; exact rational T_aug 4,957×4,211 (denoms {1,2,4,8}); 3 additional cross rules give rank 749 / free 4,208.
- Facial reduction (numerical): 53 real block dims removed 771→718 (19,496→17,449 svec rows); modest.
- Exact diagonal-dual optimum = 1/49 trivially (all PSD dual blocks 0, only `Np≤1` active λ=1/49).

## 3. Solver receipts (all diagnostics; none is a certificate)

| Solver / model | Result | Verdict |
|---|---|---|
| SCS 3.4.0, cleaned reduced max-p (lead) | p=0.020405447, dual bound +0.020402964, min PSD eig −5.306e−5, 8,828 it/200 s, raw eq 7.4e−18, ineq 0 | not a certificate |
| SCS 3.4.0, cleaned reduced max-p (w17 independent) | p=0.020405946, dual bound +0.020403919, min eig −5.261e−5, 6,324 it/180.5 s | not a certificate |
| SCS 3.4.0, fixed cap p=1/49 (w17) | p=0.020408163261 (=1/49−4e−12), raw eq 8.2e−18, ineq 0, min eig −5.016e−5 | not a certificate |
| SCS 3.4.0, tightened 746-eq augmented, max-p (lead) | p=0.020407797, dual bound +0.020407202, aug eq 1.24e−8, ineq 3.7e−9, min eig −6.025e−5, 2,861 it/181.8 s | not a certificate |
| SCS 3.4.0, homogeneous C∩{p=1} (lead) | p fixed 1, t≈505.94, min eig −6.34e−4, pres 5.2e−3 (inaccurate) | not a certificate |
| SCS 3.4.0, old degree-3 calibration (w12) | m=3,4,5,10 max p=1/49 (1e−11); m=11 max p=0.0204027 inaccurate / fixed 1/49 near-feasible (−5.7e−5); fixed 0.0005 accurate | diagnostic; degree-3 already admits p≈1/49 at m=11 |
| CLARABEL 0.11.1 direct, cleaned 4,378-var (lead) | setup 15.5 s, **no iteration completed in 75–90 s**; internal 7,386 vars/22,221 constraints/282,645 nnz; chordal 22→40 PSD cones; prior unreduced 577/589 s per iter (1 iter, garbage) | not usable here |
| CLARABEL elastic phase-I (w17) | NumericalError iter 1, 83.1 s, x=0 p=0 eq residual 0.020408, r_prim 0.965, r_dual 363.7 | no certificate |
| SCS, tightened + valid V_Q Gram blocks (13,552 svec rows) | see `agents/qd-pod1/outputs/scs_vq_probe.json` | diagnostic only |

**V_Q test result (lead):** SCS status `solved (inaccurate - reached time_limit_secs)`, p=`0.00016973879645575465` (vs ~0.020408 without V_Q: ~120x drop, still decreasing), dual(min form)=`-8.491002575205157e-05` => dual bound `8.491003e-05`, aug eq `4.964807400579717e-08`, ineq `1.6244348823765635e-08`, min PSD eig=`-1.2767528853957488e-05`, iters=`3875`, elapsed=`158.2333869934082` s. Diagnostic only, NOT converged, not a certificate; strong evidence the strengthened model is (near-)infeasible at m=11 and the omitted V_Q Gram localizer is the missing valid constraint.

**Exact certificate status:** NO valid dual `Y⪰0`; SCS duals have min PSD eig ~−1e−17 at machine precision and stationarity 5–7.5e−5, dual bound +0.0204 (not ≤0), so cannot prove exclusion. No `rational_farkas` exclusion manifest. Tooling selftests only: w09 pipeline 9/9, w15 exact PSD 47/47, w06 Farkas 7/7, w10 format tests 12/12 on synthetic toy. Pod-6 `verify_rational_farkas.py` v1.0.1 available. No accepted `npa_degree4` manifest.

## 4. Gap Lemma sub-track

- **identities**: S_a = 7 - 2 Tr V_{P_a}; D = sum_a S_a = 49 - 4m = 1 mod 4; S_a>=1 all a => D>=9 => m<=10; at m=11 average Tr V_{P_a}=22/7>3 (w23 exact 24/24)
- **w18**: Lemma A range reduction, Lemma B SDL equivalence + partial bound 7d/2, commuting/orthogonal-decomposition subcases, all-d projection rank via literature; general strip OPEN; search negative/partial
- **w19**: subspace-dimension lemma sum dim V_i <= 3d REFUTED for d>=4: explicit d=4 real 14-line 7-message configuration dims (1,2,2,2,2,2,2) sum=13>12; f(d)>=3d+1, f(d)<=7d; numerical vectors not exact rational; max forbidden inner product 1.05e-15
- **w20**: sum_b rank P_b <= 3d PROVED for all d>=1 via alpha_p(C7)=3 (adjacency inertia (3,0,4)); equality 3d attained; operator bound sum_b P_b <= 3I REFUTED by exact rational d=7 witness w=(4,15,-5,15,0,5,10), Rayleigh 22/7>3, rank-1 projections P_bP_{b+1}=0, sum rank 7<=21; uniform-H one-projection-per-column subfamily proved
- **w21**: no general-PSD strip-local T>3 for d=4..8 (numerical; ratio max 2.597; projected T=3.0195 infeasible orth penalty 0.41-6.13); tangent SDP numerical zeros; exact rational classical T=3 certificate d=4
- **w22**: aggregation, range-projection trace bound, C7-covariant normal form, sharp T=3TrH equality all d; refuted sum X_i <= 3H (d=3 theta=3.3177), sum Q_i <= 3I (d=2 4I), range-projection sharpness for general H; general strip OPEN
- **w23**: 24/24 identity checks; per-worker ledger; no material overclaims; minor stale statements documented
- **Status**: general strip inequality `Tr V_{P_a} ≤ 3` for d≥4 OPEN (no proof, no counterexample); no `alpha*≤10` claim.

## 5. Retractions / caveats

- Prior claim '23 of 44 inequalities rank-redundant hence removable' RETRACTED: rank 21 does not imply semantic redundancy; 19 essential rows, 25 implied modulo equalities with exact rational witnesses; model keeps 44 rows.
- Prior w04 exact_certificate shift-not-propagated bug + stationarity/pairing-sign gaps (w09 audit).
- Prior w06 PSD svec rows are ROW-major while CLARABEL PSDTriangleConeT expects COLUMN-major; prior full-K direct CLARABEL runs passed a permuted cone for blocks >=3. SCS runs are row-major and unaffected. Our CLARABEL bench likewise used row-major and did not complete an iteration; timing only.
- Correction: the '552 missing zero rows' are 552 zero parameter columns/variables fixed by missing orbit-zero identities (3 X + 177 E + 372 T), not zero rows of A; correct counts 4,405 active = 389 old +17 X +1286 E +2710 T, 4,378 free after 27 pivots.
- w11 discrepancy D1: conic svec nnz 1,523,393 is NOT structural (includes float roundoff); exact exported PSD-svec nonzero support is 268,671. Do not cite 1,523,393 as exact nnz. D2: w03 E fixed/pair split superseded (105 fixed + 679 pairs).
- SCS is a first-order diagnostic, never a certificate; its min PSD eig ~ -5e-5..-6e-5 means the K-lift is neither certified feasible nor certified infeasible. The conclusion 'appears feasible near p=1/49' is numerical only but robust (objective at the d=1 cap, dual matching).
- p=tau(A_a) is not alpha*; fixing p=p0 for one d0 or Np=1 only excludes that d; raw x=0 (p=0) is always feasible. Homogeneous cone C cap {p=1} is the direct formulation.
- alpha*(C7⊠2) in {10,11} remains open; no corridor movement.

## 6. Round-2 priorities

- Add valid optional localizers omitted from K-lift: V_Q Gram block K_V=[[L_H2,L_HVQ],[L_HVQ*,L_VQ2]], L_{(H-V_Q)^2}, L_{V_Q^2}. Lead full-space check: at SCS candidate K_0 PSD (~-1.6e-17) while K_V min eig -0.042622 (6 negative eigs in A1_triv; also A2_triv -0.00924, B1_triv -8.9e-4, B2_triv -9.8e-4, E_triv -1.2e-3). Symmetry-reduced V_Q blocks saved: outputs/vq_blocks.npz (10 blocks, 13,552 svec rows); SCS test with V_Q blocks added: see solver receipts.
- Full degree-4 moment matrix M4 (31,809 free params; 20 blocks up to 1592) not solved; may be needed if K-lift+V_Q still feasible.
- Any Round-2 CLARABEL run must use COLUMN-major upper-triangle svec for PSDTriangleConeT (prior w06 row-major bug); SCS uses ROW-major.
- If numeric dual found: rationalize via w09/w15 exact pipeline into Pod-6 rational_farkas; no accepted npa_degree4 manifest without actual matrix files and exact certificate.
- Gap: general strip inequality open after refuting subspace-dim lemma and operator bound; need trace-based certificate; projection rank bound is a real proved result.

## 7. Seats / deliverables (24)

| seat | agent | assignment | status | dir |
|---:|---|---|---|---|
| 0 | `qd-pod1` | Lead: integration, cleaned reduced SDP + augmented equalities + SCS diagnostics + V_Q probe + reports | complete_honest_negative | `agents/qd-pod1/` |
| 1 | `qd-p1-w01` | Clean-room degree-4 clique-localizer/NPA reduced formulation spec; Aut(C7⊠2)=D7 wr S2 order-392 orbit enumeration | complete | `agents/qd-p1-w01/` |
| 2 | `qd-p1-w02` | S11 measurement-permutation symmetry analysis; fixed-site vs message-label readings; isotypic dimensions | proved (exact finite-group computation) + written verdict; no alpha* bound | `agents/qd-p1-w02/` |
| 3 | `qd-p1-w03` | Symmetry-reduced SDP builder; D4/S_m-isotypic bases; m=2 full-vs-reduced exact check; 19 clean inequalities | computer-assisted (exact integer/rational structural work); no conic solve and n | `agents/qd-p1-w03/` |
| 4 | `qd-p1-w04` | Blocker 1 cleanup: explicit-zero elimination (749,500->269,877), 552 structural zero columns, sum-rule rows, reduced systems | computer-assisted (exact arithmetic) | `agents/qd-p1-w04/` |
| 5 | `qd-p1-w05` | Blocker 3 exact rational analysis: inequality rank 21 vs semantics; 19 essential rows, 25 implied (mod eq) witnesses | computer-assisted exact rational | `agents/qd-p1-w05/` |
| 6 | `qd-p1-w06` | Blocker 4 direct m=11 feasibility / homogeneous-cone Farkas formulation + exact selftests | formulation_harness_validated_no_certificate | `agents/qd-p1-w06/` |
| 7 | `qd-p1-w07` | CLARABEL cleaned reduced model builder + timing diagnosis; honest negative status | numerical-honest-negative | `agents/qd-p1-w07/` |
| 8 | `qd-p1-w08` | Export structure/scaling/conditioning diagnostics; independent sum-rule derivation validation | diagnostics_only_no_certificate | `agents/qd-p1-w08/` |
| 9 | `qd-p1-w09` | Rational/interval dual certification pipeline (exact Fraction LDL^T, selftests) + audit of prior w04 | pipeline_implemented_and_selftested_no_exact_m11_certificate | `agents/qd-p1-w09/` |
| 10 | `qd-p1-w10` | Pod-6 rational_farkas / npa_degree4 interface checklist + manifest packaging helper + format tests | numerical | `agents/qd-p1-w10/` |
| 11 | `qd-p1-w11` | Independent K-block rebuild and export-structure verification (57/57 checks; discrepancies D1-D3) | computer-assisted exact rebuild + tight-tolerance export audit (PASS 57/57 check | `agents/qd-p1-w11/` |
| 12 | `qd-p1-w12` | Small-m / degree-3 max-p calibration; svec convention audit; classical alpha(C7^2)=10 MILP | numerical | `agents/qd-p1-w12/` |
| 13 | `qd-p1-w13` | Rigorous semantics proof note: homogeneous cone C, Farkas/weak-duality sign conventions, symmetry pullback | proved (written mathematical proof note + exact-rational toy/sign checks + exact | `agents/qd-p1-w13/` |
| 14 | `qd-p1-w14` | Augmented equality rows (746 full rank, 4211 nullspace), exact T_aug, facial reduction, exact diagonal dual 1/49 | computer-assisted exact structural results + numerical facial reduction + exact  | `agents/qd-p1-w14/` |
| 15 | `qd-p1-w15` | Exact rational PSD factorization/LDL^T tool with comprehensive selftests (no dual to certify) | tooling_verified_no_dual_certificate | `agents/qd-p1-w15/` |
| 16 | `qd-p1-w16` | Independent blocker audit/red team: 4-blocker pass/fail, inequality correction, hygiene/kill-list scan | complete_honest_negative | `agents/qd-p1-w16/` |
| 17 | `qd-p1-w17` | Independent SCS cross-solver / dual-feasibility diagnostics (max-p, fixed-cap, phase-I, Farkas toy tests) | numerical_diagnostic | `agents/qd-p1-w17/` |
| 18 | `qd-p1-w18` | Gap sub-track: strip inequality reductions, Lemma A/B, negative search; general inequality open | partial: general strip inequality remains OPEN (no proof, no counterexample); ne | `agents/qd-p1-w18/` |
| 19 | `qd-p1-w19` | Gap sub-track: subspace-dimension lemma REFUTED for d>=4 (d=4 sum dim 13>12; f(d)>=3d+1) | complete_counterexample | `agents/qd-p1-w19/` |
| 20 | `qd-p1-w20` | Gap sub-track: rank bound sum rank P_b<=3d PROVED all d via alpha_p(C7)=3; sum P_b<=3I REFUTED (exact d=7) | rank bound PROVED for all d>=1; operator bound sum_b P_b<=3I REFUTED by exact ra | `agents/qd-p1-w20/` |
| 21 | `qd-p1-w21` | Gap sub-track: PSD-effect numerical counterexample search d=4..8; no T>3; exact rational T=3 certificate d=4 | negative numerical counterexample search + exact rational T=3 evidence; no strip | `agents/qd-p1-w21/` |
| 22 | `qd-p1-w22` | Gap sub-track: operator-algebraic proof attempt; C7-covariant normal form; sharp T=3d equality all d; open | partial: rigorous reductions + new C7-covariant normal form + sharpness all d +  | `agents/qd-p1-w22/` |
| 23 | `qd-p1-w23` | Gap sub-track auditor / evidence ledger; identity checks (24/24); per-worker claim ledger; overclaim audit | complete_audit: identities re-derived 24/24; per-worker ledger delivered; no mat | `agents/qd-p1-w23/` |

## 8. Reproduction

All scripts run from repo root with `CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Lead pipeline: `agents/qd-pod1/scripts/{inspect_export,clean_build,zeros_and_elim,build_augmented,scs_probe,scs_aug_probe,homog_feas_probe,clarabel_bench,verify_scs_candidate,test_vq_block,build_vq_blocks,scs_vq_probe,assemble_pod_report}.py`. Per-seat reproduction commands are in each `agents/<agent>/README.md`.

_Generated by `agents/qd-pod1/scripts/assemble_pod_report.py`; all numerical claims are labeled diagnostic unless exact-arithmetic verified._
