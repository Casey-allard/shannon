# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T18:08:28+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
- **Complete solution claims accepted: 0** (unless explicitly listed in summary; see `solution_claims` field).

## 0. What Pod V checks (the five gates)

| Gate | Requirement for an upper-bound functional/tensor point | Typical failure caught |
| :--- | :--- | :--- |
| V1 well-defined + normalization | Total, finite, deterministic object on its stated domain; F(G) >= alpha(G) (or H(<m>)>=m) | undefined on non-diagonal tensors; normalization off by log/root |
| V2 monotonicity | graph homomorphism / tensor restriction monotone in the correct direction | reversed inequality; monotone only at one level |
| V3 multiplicativity | F(G boxtimes H) <= F(G)F(H) (or H(X otimes Y) <= H(X)H(Y)) | only submultiplicative at fixed d; product norm not multiplicative |
| V4 C7 evaluation | rigorous F(C7) < vartheta(C7) (or H(T) < vartheta) with exact/interval certificate | float-only, one-level SDP, rounding at equality |
| V5 calibration + prior art | C5 (sqrt5), G27 (Theta in [6,7], vartheta=9), alpha(C7^2)=10 respected; finite-level-only overclaim flagged; reduction to closed families flagged | over-kills C5 (F(C5)<sqrt5), under-kills G27 (F(G27)<6), duplicates prior closed mechanism |

### Calibration anchors (lead harness `lead/scripts/pod_v_harness.py`, exact stdlib arithmetic)

- `alpha(C5)=2`, `alpha(C7)=3`, `alpha(C7bar)=2`, `alpha(C7 boxtimes C7bar)=7` (exact branch-and-bound), `alpha(C7^2)=10` (exact, rate 3.16227766).
- `vartheta(C5)=sqrt(5)=2.23606797749979`; `vartheta(C7)=3.3176672073940954` is the exact root of `x^3+7x^2-49x+49` (200-bit rational bracket).
- `G27 = SRG(27,10,1,5)`: alpha=6, omega=3, rank_Q(I-A)=7 -> `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`.
- Harness receipt: `lead/outputs/calibration_receipt.json`, status `ALL_EXACT_SELFTESTS_PASSED`, script sha256 `b245681341537dc2...`.

## 1. Candidate ledger

Total entries: **100**. Canonical verdict classes: `CONDITIONAL`=20, `MIXED`=2, `OVERCLAIM`=8, `PRIOR_ART`=15, `PROVED_FRAGMENT`=18, `REFUTED`=14, `VALID_FRAGMENT`=23.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### PV-CAL-01 — Exact calibration anchors for Pod V

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Exact stdlib re-derivation of the calibration quartet: alpha(C5)=2, alpha(C7)=3, alpha(C7bar)=2, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; alpha(G27)=6, omega(G27)=3, rank_Q(I-A)=7 hence 6<=Theta(G27)<=7<9=vartheta(G27); sqrt(5) and vartheta(C7) as rigorous rational brackets of exact defining polynomials; C5^2 and C5^4 nonlinear codes size 5 and 25 zero-conflict.
- **Evidence files:**
  - runs/phase0/pod_v_verify/lead/scripts/pod_v_harness.py
  - runs/phase0/pod_v_verify/lead/outputs/calibration_receipt.json
- **Exact checks / receipts:**
  - python3 -B -W error pod_v_harness.py -> ALL_EXACT_SELFTESTS_PASSED (script sha256 b245681341537dc2..., receipt 200-bit brackets)
  - vartheta(C7) exact root of x^3+7x^2-49x+49 in (3,4); float64 formula differs by 4.44e-16 (last-ulp only)
  - G27 alpha=6, omega=3, rank_Q(I-A)=7 (exact Fraction Gaussian elimination)
- **Proof gaps:**
  - Certified lower corridor 3.2588407547461085 is imported from prior audited C23/d700 records, not re-verified here.
- **Prior-art note:**
  - scripts/calibration_suite.py (read-only); values independently re-derived.

### E-CONST-01 — Pod E lead exact constants: m1(3/5)=31/101 on C7, weighted-C5 alpha_w=367, alpha_w^2=134753

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Exact small calibration: m1(3/5)=31/101 with support {0,1,2,3,5} and p=(25,10,10,25,0,31,0)/101; weighted C5 q=(359,19,8,8,348) has alpha_w=367 and diagonal alpha_w^2=134753.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/scripts/lead_constants.py
  - runs/phase0/pod_e_entropy/members/c7-pod-e/outputs/lead_constants.json
- **Exact checks / receipts:**
  - c7-v-w4 independently re-derived m1(3/5)=31/101 by exhaustive 127-support Fraction KKT enumeration and confirmed weighted-C5 alpha_w=367, alpha_w^2=134753.
- **Proof gaps:**
  - Finite calibration only; not an all-n mechanism or Theta bound.
- **Notes:**
  - Also independently reproduced by c7-v-w2 exact enumeration.

### L-DISSOC-01 — Dissociated/edge-free linear codes in F_7^m as lower-bound family

- **Pod/source:** L  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** lead
- **Claim:** Worker c7-l-w2 searches edge-free linear codes (dissociated sets) in F_7^m and their small-size densities.
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w2/scripts/dissoc_small.py
  - runs/phase0/pod_l_lower/members/c7-l-w2/outputs/dissoc_m3_n7.json
- **Exact checks / receipts:**
  - Prior art located by c7-v-w4: memory/WORKING_STATE_HISTORY lines 290-295, edge-free linear codes = dissociated/+-1-zero-sum-free columns, Theta_lin(C7)=7^{1-1/delta}; D_pm(Z_7^r) known for r=1,2,3,4,6,8.
- **Proof gaps:**
  - Reaching Theta(C7)=3.317667... needs density delta >= 1/(1-ln(theta)/ln 7) = 2.60655...; observed d=2.5 gives 7^{3/5}=3.2141 < theta.
  - No new asymptotic density theorem in the pod evidence.
- **Notes:**
  - Not a refutation of the family, but it is a known linear-code family and cannot be sold as a new route to theta without the density bound.

### T-COVER-01 — Cover tensor T_cover = direct sum of clique-supported blocks (all flattening ranks 4)

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** For the partition {0,1},{2,3},{4,5},{6} of V(C7), the cover tensor is C7-fitting, has all three flattening ranks 4 for every tested order, and is a direct sum of 4 simple nonzero tensors; any additive spectral point evaluates it at 4, which cannot beat theta(C7).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/lead_checks.py
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/lead_checks.json
- **Exact checks / receipts:**
  - Lead Pod T computed flattening ranks 7 for T_clique and 4 for T_cover at orders 2,3,5,7,11,13,1000003,1000033.
  - c7-v-w3 independently inspected the support: {0,1}^3 u {2,3}^3 u {4,5}^3 u {6}^3 (nnz=25) and agrees with direct-sum reading.
- **Proof gaps:**
  - This is a no-go/screen for cover-type tensors only; tuned/generic fitting tensors remain the live space.

### PV-EXACT-MSQUAD47 — MS-QUAD-47 / phi_{4/7} exact refutation on strong-product submultiplicativity (L3)

- **Pod/source:** V (lead exact check, relevant to Pod S S8 and prior PO-2)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** lead
- **Claim:** phi_t(G)=1/min_{x in Delta} x^T(I+tA_G)x. At t=4/7: phi(C5)=7/3, phi(C7)=201/61=3.2950819672..., phi(C7bar)=140/61; but strong-product submultiplicativity fails exactly: G=C5[Kbar_2] has q(G)=1/4 (exhaustive 1023-support Fraction KKT enumeration, 0 singular), phi(G)=4, and the 20-point set {((t,f),(2t,g)): t in Z5, f,g in {0,1}} is independent in G boxtimes G, so x uniform gives q(G^2)<=1/20 and phi(G^2)>=20>16=phi(G)^2 (violation factor >=5/4).
- **Evidence files:**
  - runs/phase0/pod_v_verify/lead/scripts/check_msquad47.py
  - runs/phase0/pod_v_verify/lead/outputs/msquad47_counterexample.json
- **Laws checked:**
  - normalization phi>=alpha: holds for all t>=0 (uniform on an independent set gives m<=1/alpha) — so the failure is NOT normalization
  - strong-product submultiplicativity (L3): FAILS exactly at t=4/7 (counterexample above)
  - cohomomorphism monotonicity: fails at P6 vs Kbar_3 (prior PO-2); not needed for the Theta implication but confirms non-spectral-point status
- **Exact checks / receipts:**
  - exact rational KKT support enumeration: phi(C5)=7/3, phi(C7)=201/61, phi(C7bar)=140/61, q(C5[Kbar2])=1/4
  - exact zero-conflict independent set of size 20 in G boxtimes G; q(G^2)<=1/20<1/16=q(G)^2
  - script sha256 recorded in output JSON
- **Prior-art note:**
  - Prior PO-2 refutation (2026-12-20 tournament SYNC_02) used only co-hom monotonicity; partial_counterexample.json in runs/round2/po2_msquad/contrib/p1a-w1 already noted this L3 failure. Lead re-derived both q(G)=1/4 and the 20-set independently.
- **Notes:**
  - Resolves the w2 nuance: although L2 is not needed for Theta<=F(C7), L3 also fails, so phi_{4/7} is not a valid all-n Theta bound.

### PV-SYN-S — Pod S headline: weighted-C5 type-adaptive spectral point open; all new probe corners killed; Lasserre-2 closure conditional

- **Pod/source:** S (synthesis)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** lead
- **Claim:** Pod S defines/audits: (S0) RECORDED STRICT-BRANCH REDUCTION IS REVERSED / NOT ESTABLISHED per Pod S w1 and lead audit PV-CORR-WC5-01: the primary Step-19 inequality is Theta(C7)^5 >= Theta_w(H6) (lower bound) and D2 is Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q) (weighted-pentagon objects only). A strict gap C(C5,P)<lambda(C5,P) yields a spectral point separating the weighted blow-up C5[q] from theta but no Theta(C7)<theta bound without a NEW reduction; weighted-pentagon gap remains an independent open question (possible lower-bound/C23 route only). (S8) phi_t quadratic probe killed (exactly refuted on L3 at t=4/7 by PV-EXACT-MSQUAD47). (S9) leaky theta corner killed (over-kills C5: f(C5)<sqrt5 for eps>0). (w2) F_2(G)=lim_n rho_2(G^n)^{1/n} with rho_2 level-2 Lasserre: generic closure theorem valid, but H3 constant-C submultiplicativity + H2 cohom-monotonicity of rho_2 are open; C>=sqrt5/rho_2(C5)=1.118 (stronger >=5/4 from C5^2) vs n=4 requirement C<1.0569. Angle-threshold corner C_t and power-projection corner killed. (w4) noncommutative Haemers collapses to H_f=7/2; unitary-invariant norm fitting = |V|; box-secant non-submultiplicative finite beat only. No strict sub-theta all-n candidate survived.
- **Minimal remaining proof obligation:** Either (i) prove a NEW upper-bound reduction from weighted C5 to C7 (the recorded Step-19/Step-21 implication is reversed; not a proof route as written), or (ii) prove H2+H3 for rho_2 and a bound rho_2(C7^n)^{1/n}<theta*(rho_2(C5)/sqrt5)^{1/n}, or (iii) any new multiplicative functional with F(C5)>=sqrt5 and F(C7)<theta.
- **Minimal obstruction / root failure:** Window: any F with F(C5)=sqrt5 and F(C7)<theta must satisfy F(C7bar) in (7/F(C7), sqrt5], theta(C7bar)=2.109916...; all known spectral points (theta, chi_bar_f=3.5, fractional Haemers 3.5, O_p, etc.) have F(C7)>=theta. Finite-level beats (sqrt10, sqrt11 for box/secant at n=2) are not multiplicative.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
  - runs/phase0/pod_s_spectral/CALIBRATION.md
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
- **Exact checks / receipts:**
  - Lead exact MS-QUAD-47 refutation (L3) recorded in PV-EXACT-MSQUAD47
  - w2 independently verified rank-10 PSD sign witness for Phi_box(C7^2)<=11: sqrt11<theta gap 1.0424e-3 finite only
  - w2 reports exact calibration defects in Pod S CALIBRATION.md (lambda label swaps etc.) — see w2 submission
- **Proof gaps:**
  - No full all-n candidate with F(C7)<theta
  - Weighted-pentagon field itself not refuted; S0 remains an open reduction
- **Notes:**
  - CORRECTION 13:07: S0 weighted-C5 reduction relabelled NOT A PROOF ROUTE (see PV-CORR-WC5-01). Pod S LEDGER.md:12 and CALIBRATION.md:52-54 stale at 13:06; campaign PLAN.md:33-35,49-52 to be relabelled. Pod E weighted-C5 corner entropy track also not-a-proof-route; TRMI/EOH unaffected.

### PV-SYN-T — Pod T headline: sound pattern-fitting tensors (P3-star 63, maximal sound 77) and asymptotic subrank Q~ as only escape; no winning H

- **Pod/source:** T (synthesis)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** lead
- **Claim:** Clique-fitting (49) is sealed: T_clique >=4 by prior monomial degeneration; T_cover GL-equivalent to <4> so every spectral point gives 4. Live class: sound pattern-fitting tensors for connected pattern T (P3-star 63 = 49 + 14 non-clique triples; P4 189; P5 567), sound because connectedness forces T^{otimes n}|_{S^s} diagonal on independent sets. Capacity implication Theta(C7)<=H(T) valid for every sound tensor and every restriction-monotone multiplicative normalised H. All standard H (cut ranks, cut integral, slice/partition/Strassen/CVZ, integer-valued) are >=3.5 or >=4 on sound C7-fitting tensors; only asymptotic subrank Q~ (non-additive, degeneration-monotone) remains. Structural narrowing: every P3-fitting 3-tensor with >=21 nonzero off-diagonal triples (<=35 zero off-diagonals) admits a coordinate-weight monomial <4> degeneration; escape locus needs >=36 zero off-diagonal triples (<=20 nonzero off-diagonals); explicit sparse escape example has ranks (7,7,7), no Q~ bound. No H(T)<theta constructed.
- **Minimal remaining proof obligation:** Missing Lemma (ML): exhibit a sound (e.g. sparse P3-star-fitting) C7-fitting tensor T with Q~(T)<theta(C7) (equivalently an explicit restriction-monotone multiplicative normalised non-integer H with H(T) in (3.2588407547, 3.3176672074)); or prove ML': H(T)>=7/2 (or >=theta) for every sound C7-fitting tensor.
- **Minimal obstruction / root failure:** Facts A/B: integer-valued H>=4>theta; every flattening cut rank>=minrank_F(C7)=4; cut integral is a weighted geometric mean of cut ranks >=4; prior Stage-34 seals slice/partition/quantum functionals >=H_f(C7)=7/2=3.5>theta on every sound family. A winning H must be non-additive, non-integer-valued, non-cut-rank based (only Q~ candidate, currently undefined on sparse tensors).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/ADDENDUM_T_FITTING.md
- **Exact checks / receipts:**
  - w3 independently verified soundness implication on random 63-support P3 tensor; T_cover flattening ranks 4; T_clique sealed by S30-3C.1; minrank_F(C7)=4 via explicit block-diag matrix
  - w3 found 3 inclusion-maximal 77-support sound families at s=3 (K3 plus two P3 masks), so ADDENDUM's 'P3-star unique maximal' is overstated (unique only among single-connected-pattern classes)
- **Proof gaps:**
  - No constructed T with Q~(T)<theta; Q~ not evaluated on any sparse escape tensor
  - Governance: sound pattern-fitting (63/77 support) is larger than the literal zero-outside-cliques definition in DIAGNOSIS.md — root should ratify the class; the capacity implication is nonetheless valid

### PV-SYN-L — Pod L headline: versioned block products, renormalization no-free-tower, Perron obstruction, theta-tight block-system lemma L* (open, equality-branch restatement)

- **Pod/source:** L (synthesis)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** lead
- **Claim:** A width-m block system A=(A_1,...,A_s) of pairwise disjoint independent sets in C7^m yields row codes C_W(A) with exact weight formula and rate R_m(A). sup_{m,A} R_m(A)=Theta(C7); renormalization monotonicity R_{mN}(B)<=R_m(A) (iterated row-dependent substitution cannot exceed its base rate); row-budget ceiling; theta is not a Perron number (Galois conjugate -11.5918 of modulus>theta), so no finite-state nonnegative-integer linear transfer tower attains theta; theta^d irrational for all d, exact floors floor(theta^d) for d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557. Missing lemma L*: existence of m,A with R_m(A)=theta. No theta-tight system found; best constructions remain below prior baseline.
- **Minimal remaining proof obligation:** Prove Lemma L*: exhibit width-m block system A and independent sets W_N in H_A^{boxtimes N} with (sum_{w in W_N} prod_j |A_{w_j}|)^{1/(mN)} -> theta(C7); or the analytic uniform Fourier-defect/Booleanity gap forcing Theta=theta => delta_n->0, phi_n->0.
- **Minimal obstruction / root failure:** At m=1 singleton A_a={a} gives R_1=Theta(C7) tautologically; hence existence of a theta-tight block system (with m or sequence allowed to grow) is equivalent to Theta(C7)=theta (equality branch). Fixed-m existence is strictly stronger and no such system is known. All finite-layout row-dependent gains are O(1e-8) in rate vs theta-B=0.0588; paper layout row-budget ceiling 3.305468<theta unless N_min~289955 rows (13x).
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md
  - runs/phase0/pod_l_lower/BLOCKER.md
  - runs/phase0/pod_l_lower/POD_REPORT.md
  - runs/phase0/pod_l_lower/CALIBRATION.md
- **Exact checks / receipts:**
  - Lead independently verified p irreducible (rational-root test), 3 real roots isolated (-11.5918,1.2741,3.31767), discriminant 153664=392^2, floor(theta^d) table d<=10, theta>7/3, 60-digit truncation consistency: outputs/pod_l_constants_audit.json
  - w4 exact re-audit flagged fixable defects: Def 1.5 theta-body missing 0<=x<=1 (theta_w=+inf as written, screen vacuous); Lemma 3.4 floor(theta^d)<=theta^d-1 false at d=1 (should be <theta^d); L* sequence-form wording; w3 exponent slips; w5 transfer-law direction — none affects main no-free-tower/Perron conclusions
- **Proof gaps:**
  - No theta-tight block system / no equality proof
  - Several definitional/inequality typos to fix (listed in w4 submission L-05/L-04/L-06/L-12)

### PV-SYN-E — Pod E headline: entropy/global-minimizer inequalities and mixed-LM envelope — conditional only, no strict upper bound

- **Pod/source:** E (synthesis)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** lead
- **Claim:** (A) C1/SP/G2 architecture: exact n=1,2,3 constants confirmed (m1(3/5)=31/101, n=3 p* support 87, m*=2218112/77998197); new candidates TRMI(1/8) and EOH(9/20,1/2) are global-minimizer inequalities verified only at finite calibration points: EOH holds at global n=1,2,3 points by 0.00216 margin but fails at exact strict local KKT minimizers S62/S65 (0.3405/0.3584<0.45); TRMI min ratio 0.14529 at beta=1/7 margin only 0.00243; both fail outside their windows. Their all-n global-minimizer versions are open; conditional radius 3.3165802608 for EOH on [14/25,3/5] (if M-EOH* holds plus non-crystallinity) is unproved. (B) weighted-C5 corner entropy: RELABELLED NOT-A-PROOF-ROUTE for Theta(C7)<theta by PV-CORR-WC5-01 — even a strict C(C5,P)<lambda(C5,P) gives only Theta_w(C5[q])<theta_w(C5[q]); the recorded Step-19/Step-21 implication to Theta(C7)<theta is reversed. No strict C<lambda constructed either. TRMI(1/8) and EOH(9/20,1/2) C1/SP/G2 candidates are unaffected. (C) mixed-Lovasz-Motzkin envelope Theta_mix(theta)=sup_d Psi_{d,theta d}^{1/d}: supermultiplicativity via product distributions and concavity f=log Theta_mix valid; endpoints f(0)=log theta, f(1)=log Theta; conditional affineness under discrete convexity of k->log Psi_{d,k} (verified numerically only d=2,3,4) gives Theta_mix(theta)=theta^{1-theta}Theta^theta, an equivalent reformulation with no strict gap lever.
- **Minimal remaining proof obligation:** (A) Prove an all-n global-minimizer entropy/overlap floor (EOH or TRMI version) on an interval [s1,s2] subset (u1,1) plus non-crystallinity, or prove C1 at all global minimizers for all n. (B) NOT A PROOF ROUTE for C7 as written: weighted C5 needs a new upper-bound reduction to C7; gap existence alone insufficient. (C) Prove or refute discrete convexity of k->log Psi_{d,k} for all d; even if proved it yields an equivalent reformulation, not a strict bound.
- **Minimal obstruction / root failure:** Finite-level/numerical calibration points are not an all-n theorem; EOH is explicitly false for non-global KKT points, so any proof must use global minimality (G2) for all n, currently open. Mixed-LM DNN dual is theta^d-tight and tensor floor Psi_{d,k}>=theta^{d-k} alpha_k only gives f(theta)>=...; no gap lever.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/submission.json
  - runs/phase0/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase0/pod_e_entropy/members/c7-e-w5/README.md
- **Exact checks / receipts:**
  - w4 independently re-derived m1(3/5)=31/101 over 127 supports and confirmed weighted-C5 alpha_w=367, alpha_w^2=134753
  - w4 verified EOH local-KKT counterexamples and TRMI small margins from Pod E outputs
  - w4 verified d=2 slopes of k->log Psi_{d,k} (-0.053435,-0.042503) increasing; d=3,4 finite only
- **Proof gaps:**
  - All-n global-minimizer floor unproved; weighted-C5 strict gap not constructed; no strict sub-theta upper bound
- **Notes:**
  - CORRECTION 13:07: Pod E weighted-C5 track relabelled not-a-proof-route per root + PV-CORR-WC5-01; TRMI/EOH unaffected.

### PV-SYN-A — Pod A headline: box-secant capacity closure (conditional), Schatten-p block functional G_p (new live candidate, no beat), integer/collapse obstructions

- **Pod/source:** A (synthesis)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** lead
- **Claim:** (L1) Box-secant: r_+(G)=min rank X, X PSD, X_ii>0, X_ij<0 on nonedges; Phi_box=1+r_+; alpha<=Phi_box proved (Perron-Frobenius). r_+(C5)=r_+(C7)=2 -> Phi_box(C5)=Phi_box(C7)=3; non-submultiplicative: 1+r_+(C7^2)>=alpha(C7^2)=10>3^2. Capacity closure Theta_box(G)=liminf_n (1+r_+(G^n))^{1/n} >= Theta(G); finite n=2 rank-10 PSD sign witness gives Phi_box(C7^2)<=11 -> sqrt11=3.3166247904<theta gap 1.0424e-3, prior Track H finite-level only. Target conditional: r_+(C7^{2k})<=11^k-1 for infinitely many k (open). (G_p) New candidate: G_p(G)=inf_{d>=1,M d-representation} ||M||_p^p/d with M_vv=I_d, M_uv=0 on nonedges. Proved alpha<=G_p (Fan interlacing), strong-product submultiplicativity via Kronecker (singular values multiply), G_p=n for p>=1, G_p->H_f as p->0+ (2.5 C5, 3.5 C7). Best explicit C7 upper bounds (w5 final clique-partition matrix d=2, all singular values 2, U=3.5*2^p): 3.5489 at p=.02, 3.6234 p=.05, 3.7512 p=.1, 3.8835 p=.15, 4.0204 p=.2, 4.1622 p=.25, 4.9497 p=.5, 5.8863 p=.75, exact 7 p>=1 — all >theta; p->0+ limit 3.5; earlier w2 block gave 3.5680 at p=.02. C5 intervals [sqrt5,U_p] with U_p=2.5*2^p: .02 2.5349, .05 2.5882, .1 2.6794, .2 2.8717, .25 2.9730, .5 3.5355, .75 [3.3437,4.2045], p>=1 exact 5; C5^2 [5,(2.5*2^p)^2] passes 5<=G_p(C5^2)<=G_p(C5)^2; C5 intervals satisfy G_p(C5)>=sqrt5 and G_p(C5^2)<=G_p(C5)^2. No strict beat. Other: R_PSD integer submultiplicative with values 3(C5),4(C7), >=4>theta; sign-restricted theta (X_ij>=0 on nonedges) numerically unchanged theta on C5,C7,G27 (X_ij<=0 collapses to 1, invalid); Q-valuation rank barrier (q-2)^d rate>=5(C7),3(C5); free-skew-field Haemers collapses to H_f=7/2; no exact archive duplicate for G_p found.
- **Minimal remaining proof obligation:** (L1) prove the power law r_+(C7^{2k})<=11^k-1 along a subsequence (or any c<theta with 1+r_+(C7^n)<=c^n infinitely often). (G_p) find explicit d-representation M with ||M||_p^p/d<theta(C7) at some p in (0,1), or prove inf>=theta; prove limit interchange G_p->H_f. (R_PSD/sign theta/Q-valuation are closed barriers.)
- **Minimal obstruction / root failure:** Box-secant: naive Kronecker product fails because negative*negative>0 on a double nonedge; no tensor product construction of sign matrices; n=3 witness root 3.476>theta. G_p: d=1 is prior killed Schatten-psi_p family; block dimension d>=2 evades trace obstruction ||M||_*>=Tr M>=nd only down to ~3.5489 currently (3.5*2^p at p=.02); p->0 gives H_f=3.5; no known duality lower bound or optimizer proving >=theta.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md
  - runs/phase0/pod_a_algebraic/CALIBRATION.md
  - runs/phase0/pod_v_verify/c7-v-w5/submission.json
  - runs/phase0/pod_v_verify/c7-v-w5/outputs/gp_c5_table.json
- **Exact checks / receipts:**
  - w5 independently reproduced: alpha/theta calibration, rank_Q(I-A_G27)=7, rank-10 PSD sign witness (max nonedge -0.0163486, lambda_min -2.6e-15), F_p/w4 probes, G_p block matrix singular values and C5/C5^2 interval table
  - w5 flagged definitional error in Pod A OBJECT §0: covariant homomorphism monotonicity G->H => F(G)<=F(H) is false for upper bounds (C5->K3 gives 2<=1); induced-subgraph monotonicity L1.2 is the correct law actually verified. Also flagged lead README integer-obstruction shorthand; OBJECT Lemma A final wording correct.
- **Proof gaps:**
  - No strict sub-theta value from any Pod A candidate; G_p novelty plausible but not externally certified; no all-n power law for box-secant
- **Notes:**
  - w5 final submission (23 candidates) audited Pod A root POD_REPORT too; remaining Pod A doc defects: OBJECT §0 hom-direction law still wrong; POD_REPORT repeats integer-obstruction shorthand, coherent-config scope overclaim, W1-D 'proved' and 'minrank(G27)=7' (only rank(I-A)=7 gives <=7). G_p prior-art: no archive duplicate found; novelty plausible not externally certified.

### PV-CORR-WC5-01 — Inherited weighted-C5 -> Theta(C7) strict-branch implication is reversed / not established

- **Pod/source:** programme-level diagnosis correction (S w1 finding, audited by V)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (INHERITED IMPLICATION REVERSED AND FIFTH POWER DROPPED; PROGRAMME-LEVEL DIAGNOSIS ERROR)  |  **Auditor:** lead
- **Claim:** The inherited Step-19/Step-21 claim 'a strict full-support weighted-C5 gap C(C5,P)<lambda(C5,P) implies Theta(C7)<theta(C7)' is NOT established as written. Primary proved lines: Step-19 STEP19_BLACKBOARD_SYNTHESIS.md:56 gives the letter inequality Theta(C7)^5 >= Theta_w(H6) (a LOWER bound on Theta(C7), with fifth power); :132-133 (and r3_dual_prover.md:53-54) gives Thm D2 Theta_w(P*) <= Theta_w(H6) <= 322+Theta_w(Q), an upper bound on the weighted-pentagon objects only. No recorded inequality bounds Theta(C7) above by Theta_w(P*) or Theta_w(H6).
- **Minimal remaining proof obligation:** If a C7 upper bound is ever to be derived from weighted C5, a NEW upper-bound reduction linking Theta(C7) to Theta_w(P*)/Theta_w(H6) (or a new spectral point whose C7 value is controlled) must be proved; the existing D2/letter inequalities do not supply one. The weighted-pentagon gap C(C5,P*)<lambda(C5,P*) remains an independent open question (possible lower-bound/C23 route via sealing).
- **Minimal obstruction / root failure:** The only H6-C7 link is the lower-bound direction Theta(C7)^5>=Theta_w(H6); D2 bounds weighted pentagon quantities above, not Theta(C7). Zuiddam duality cannot produce a C7-window point from a weighted-blow-up gap unless Theta(C7)<theta is already known. W32.3: theta-strengthenings pointwise <=theta give exactly theta on C7.
- **Evidence files:**
  - runs/phase0/pod_v_verify/lead/outputs/weighted_c5_reduction_audit.md
  - runs/phase0/pod_v_verify/lead/outputs/weighted_c5_reduction_audit.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/submission.md
  - runs/phase0/pod_s_spectral/w1_weighted_c5/README.md
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/summary.json
- **Laws checked:**
  - direction of Step-19 letter inequality verified: Theta(C7)^5 >= Theta_w(H6) is lower bound; D2 is upper bound on P*/H6/Q only
  - W32.3 obstruction independently checked: any spectral point f<=theta pointwise has f(C7)=theta(C7); strict point must exceed theta on C7bar
  - exact alpha(C7 boxtimes C7bar)=7 witness confirms f(C7)f(C7bar)>=7
- **Exact checks / receipts:**
  - lead read-only audit outputs/weighted_c5_reduction_audit.md/json (sha256 recorded) quotes exact repo lines
  - Pod S w1 derived same result independently from primary sources (w1_weighted_c5/submission.md §2.3, README §Reduction audit, outputs/summary.json lines 166-168)
  - DIAGNOSIS.md was corrected by root at 13:06:11; campaign PLAN.md and Pod S LEDGER/CALIBRATION/Pod E weighted-C5 track require relabelling 'not-a-proof-route'
- **Prior-art note:**
  - Step-19 primary synthesis; Step-21 Bridge A error; W-01 README error; corrected campaign DIAGNOSIS 13:06.
- **Notes:**
  - Pod E TRMI(1/8) and EOH(9/20,1/2) C1/SP/G2 candidates are unaffected; Pod E weighted-C5 corner entropy track and Pod S S0 are relabelled not-a-proof-route for the strict C7 upper bound.
  - Final relabel status 13:08: Pod S LEDGER/OBJECT/BLOCKER/POD_REPORT corrected (13:06-13:07); Pod S CALIBRATION.md:52-54 still stale; Pod E OBJECT/POD_REPORT corrected; campaign DIAGNOSIS corrected 13:06:11; campaign PLAN lines 33-35,49-52 still need relabel.

### S0-WEIGHTED-C5-REDUCTION — Recorded weighted-C5 / type-adaptive strict-branch reduction (S0)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** There is a full-support P with C(C5,P) < lambda(C5,P); equivalently Theta_w(C5,P*)<vartheta_w(C5,P*). By Step-19 Thm D2 and Vrana's G-join formula this implies Theta(C7)<vartheta(C7).
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
  - runs/phase0/pod_s_spectral/CALIBRATION.md
  - runs/phase0/pod_s_spectral/w3_entropy_type/outputs/01_marton_lambda.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/02_weighted_theta.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/03_exact_weighted_alpha.json
- **Laws checked:**
  - REDUCTION IMPLICATION (recorded): C(C5,P)<lambda(C5,P) => Theta_w(C5,P)<vartheta_w(C5,P) => Theta(C7)<theta(C7)
  - constants: alpha_w=367, alpha_w^2=134753, alpha_w^3=49475407, theta_w=367.5885577389, lambda(C5,p*)=0.1417522471, H(p*)=0.7460183049
  - definition/convention of lambda(C5,P): orthonormal reps orthogonal on NONadjacent pairs; lambda = H(P)+max_{x in TH_edges(C5)} sum P_i log x_i
- **Exact checks / receipts:**
  - my 00/01: alpha(C5[q])=367 (maximizers {0,2},{0,3},{1,4}), diagonal alpha_w^2=134753, MILP alpha_w^2=134753, alpha_w^3=49475407 optimal, max(alpha_w,|q|/2)=371; theta_w=367.5885577937 in recorded bracket [367.588537328,367.589300180]; H(p*)=0.746018304489, lambda(C5,p*)=0.141752247364 (record 0.141752247105)
  - my 05 independent SDP: lambda(C5,U)=0.8047189531=log sqrt5, P2=0.7599959542, p*=0.1417522466, q/742=0.1935231812; identity lambda(C5,P)+lambda(C5bar,P)=H(P) residual <=6.4e-9; Vrana G-join lambda(p*)+p*.log q=log theta_w residual 5.7e-10
  - w3 01_marton_lambda matches record (U 0.8047189562, P2 0.7599959553, p* 0.1417522586; weighted theta identity residual 8.9e-16)
  - w1 03 MILP: alpha_w^2=134753 optimal, alpha_w^3=49475407 optimal with verified witnesses (agrees with my independent HiGHS runs)
- **Proof gaps:**
  - The strict gap C(C5,P)<lambda(C5,P) for ONE non-uniform full-support P is OPEN for every P (Tuncel et al. 2009; Charpenay-Le Treust-Roumy 2023/25). Pod S does not close it.
  - All finite-level n<=4 screens (w1 explore_theta_prime / explore_lasserre2, not yet reported) are laboratory data only per Vrana Prop 3.4 and W-01.
- **Prior-art note:**
  - Step 19 Thm D2 pentagon sandwich; Step 21 spectral_synth S1 Bridge A (research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md:110-130); W-01 README research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md
- **Notes:**
  - This entry is the recorded open core, not a new object. Pod S correctly labels it OPEN-REDUCED.
  - Doc defects in Pod S CALIBRATION.md table: P2 lambda listed 0.7898300906 ('matches record .78983') is WRONG: it is H(P2)-lambda = lambda(C5bar,P2); recorded lambda(C5,(2,2,1,1,1)/7)=0.759996 (memory/WORKING_STATE.md:25) and w3's correct value is 0.7599959553. Also 'P*=q/742=(0.7009...)' mislabels the vector: q/742=(0.483827,0.025606,0.010782,0.010782,0.469003), p* is the theta gradient type. Chain 'y<=f(C5)<=7/3' is wrong in the middle (c can be 5/2). See README doc_issues.

### S1-TYPE-FRACTIONAL-HAEMERS — Type-refined fractional Haemers b_n^F(P) (T1a) as gap candidate

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** b_n^F(P)=(1/n)log H_f^F(C5^{boxtimes n}[T_P^n]) could dip below lambda(C5,P) at a type near p*.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - normalization: H_f^F(G)>=alpha(G) (valid upper bound); strong-product submultiplicative; uniform-C5 calibration H_f(C5)=5/2 vs sqrt5
- **Exact checks / receipts:**
  - prior record re-read: W-01 all 15 n=2 types H_f^F=alpha; nearest type equality 0=0; 5 strict deficits are finite-level only (edgeless pair types, C=H=log2)
  - H_f(C5)=5/2>sqrt5 (Lean fracHaemers_oddCycle k=2); H_f(C5^2)>=21/4>5; fractional clique cover surrogate 25/4; H_f^F(P*)=371=max(367,371)>theta_w
  - Vrana G-join check: log 371 - p*.log q = 5.916202-5.765212 = 0.150990 > lambda(p*)=0.141752 (computed from my 05 p*.log q)
- **Proof gaps:**
  - Relaxation fails the mandatory exact uniform-C5 calibration (G1): H_f(C5)=5/2 != sqrt5; logical kill recorded in W-01.
- **Prior-art note:**
  - research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md (closed; logical kill); H22-001; Step-21 S1 T1a
- **Notes:**
  - Pod S LEDGER S1 correctly records PRIOR-CLOSED / KILLED. No new claim.

### S2-FIXED-TYPE-THETA-DELSARTE — Ordinary fixed-type theta / Delsarte type-LP / weighted HTS / theta* / minrank*

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Fixed-type LP/SDP or weighted HTS/theta*/minrank* could separate below lambda at a type near p*.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
  - runs/phase0/pod_s_spectral/w1_weighted_c5/scripts/explore_theta_prime.py
  - runs/phase0/pod_s_spectral/w1_weighted_c5/scripts/explore_lasserre2.py
- **Laws checked:**
  - theta_w-tightness of ordinary Delsarte type-LP; fixed-type theta limit via Vrana Prop 3.4 = e^lambda; finite-level dips are not asymptotic gaps
- **Exact checks / receipts:**
  - prior record: unweighted C5 Delsarte type-LP = sqrt5^n for n<=7; P=(2,1,1,1,1)/6 lambda=.780355, e^{6lambda}=108, theta_n=45.0003; P=(2,2,1,1,1)/7 lambda=.759996, e^{7lambda}=204.3781, theta_n=104.9995; ratio .51 at n=2; nth-root limit e^lambda
  - w1 explore_theta_prime.py enumerates n<=4 exact-type graphs computing theta and theta' (no output/claim file yet); explore_lasserre2.py is a finite-level Lasserre-2 probe (no output/claim file yet)
- **Proof gaps:**
  - All theta_w-tight (Step 19 Prop H; spectral_synth S1); finite-type LP cannot see p* (first positive-lambda rational type n=23, WORKING_STATE:24).
- **Prior-art note:**
  - memory/WORKING_STATE.md:24-25; research/08_open_exploration/2026-12-18_trackw-smalltype-lp; Step-21 spectral_synth; H22-001
- **Notes:**
  - If w1's n<=4 theta'/Lasserre-2 scripts are later reported, any finite-level dip must NOT be quoted as a Theta bound: the nth-root limit for fixed-type theta is e^{lambda} (Vrana Prop 3.4), equal to Marton, not below.

### S3-OP-TRACIAL-QUANTUM-RENYI — O_p / tracial / quantum / Renyi / Petz-Renyi functionals

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** A quantum/tracial/Renyi entropy point could lie below theta(C7).
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - admissibility window L6; known-point list all f(C7)>=theta(C7)
- **Exact checks / receipts:**
  - prior screens (Step-21 spectral_synth Sec.2): O_p locks at chibar_f=3.5; tracial Schatten-Lp>=theta; tracial Haemers=3.5; Petz-Renyi theta_alpha>=theta (nondecreasing, theta_0=theta); tensor pullbacks>=H_f=3.5
- **Proof gaps:**
  - No known quantum/Renyi point enters the window (all >=theta).
- **Prior-art note:**
  - research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md Sec.2; WORKING_STATE.md:17
- **Notes:**
  - Pod S correctly does not retry these. No new claim.

### S4-VRANA-CORNER-FRAMEWORK — Vrana convex-corner framework (C1-C4); crossed corner TH-target

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** A tensor-compatible corner functor C_f with C_f(C7) strictly larger than TH and C_f(C7bar) strictly smaller would give a new window point.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
- **Laws checked:**
  - C1 C_f(K1)=[0,1]; C2 tensor inclusions; C3 disjoint-union direct sum; C4 hom pullback; f(G)>=alpha(G); G1 C5 gate
- **Exact checks / receipts:**
  - framework reorganization only: no concrete crossed corner constructed by Pod S; prior FRAC/QSTAB/C_loc/F_t candidates all fail exact axioms as recorded
- **Proof gaps:**
  - No concrete new corner exists yet; (C2) right inclusion and tensor compatibility are the missing lemmas.
- **Prior-art note:**
  - Vrana arXiv:1903.01857 Thm 5.10; Step-21 spectral_synth S4; curvature-asymmetry notes research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/notes/theory_convex_corner.md
- **Notes:**
  - Framework is standard/prior; an open search target, not a candidate object.

### S5-FT-COMPLEMENT-REFLECTION — Complement-reflection refinement F_t=(1-t)F_theta(G)+tF_theta(Gbar)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** A complement-reflection entropy could enter the window.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - P3 normalization on Kbar_2; universal perfect-graph value
- **Exact checks / receipts:**
  - prior refutation: f_t(Kbar_2)=2^{1-t}!=2; f_t(P6)=2^t 3^{1-t}<3=alpha(P6) for t>0
- **Proof gaps:**
  - Refuted prior; not a spectral point for t>0.
- **Prior-art note:**
  - theory_convex_corner.md:15 (curvature-asymmetry)
- **Notes:**
  - Pod S correctly records killed.

### S6-CLOC-SATURATION — Induced-perfect-subgraph saturation corner C_loc

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** C_loc could be a new corner.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - normalization f(C5)>=sqrt5; C2 product condition on C5^2
- **Exact checks / receipts:**
  - prior refutation: f(C5)=2<sqrt5; f(C7)=3<Theta_lo; (1/2 1)o(1/2 1)=1/4 1_25 not in C_loc(C5^2)
- **Proof gaps:**
  - Refuted prior.
- **Prior-art note:**
  - theory_convex_corner.md:19
- **Notes:**
  - Correctly recorded killed.

### S7-FRAC-QSTAB-CORNERS — FRAC(G) / QSTAB(G) as convex corners

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Fractional stable-set polytope corners give an entropy functional.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - normalization f(C7)>=alpha(C7)=3; C2/C4
- **Exact checks / receipts:**
  - prior: uniform entropy gives f(C7)=2<3; violates C2/C4
- **Proof gaps:**
  - Refuted prior.
- **Prior-art note:**
  - Step-21 spectral_synth S4 calibration trap
- **Notes:**
  - Correctly recorded killed.

### S8-PHI-T-QUADRATIC — Lead quadratic functional phi_t(G)=1/min_{x in simplex} x^T(I+tA_G)x

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** phi_t(G) with t=4/7 gives phi(C7)=3.29508<theta and could be a monotone multiplicative graph parameter / Theta upper bound.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/lead/scripts/test_qt.py
  - runs/phase0/pod_s_spectral/lead/outputs/test_qt_outputs.json
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - L0 well-defined (t>=0: Q=I+tA; q in (0,1]); L1 F>=alpha: PROVED for all t>=0 (uniform x on max independent set gives q<=1/alpha)
  - L2 cohomomorphism monotonicity: FAILS for every t!=1
  - L3 strong-product submultiplicativity: FAILS at t=0.75 (C5^2); logically FALSE at t=0.6 (value below certified Theta_lo); NOT refuted at t=4/7 on any tested pair
  - L6 window: at t=4/7 x=201/61, y=140/61, c=7/3: c in [sqrt5,5/2], xy=7.562>7 passes scalar window but L2 fails
  - L7 G27: not needed after L2 failure
- **Exact checks / receipts:**
  - exact support-enumeration (n<=14) by my 06/09: phi_{4/7}(C7)=201/61=3.295081967213 (support {0,1,2,3,5}, x=(49,21,21,49,0,61,0)/201); phi_{4/7}(C5)=7/3; phi_{4/7}(C7bar)=140/61; phi_{4/7}(K3)=7/5; phi_{0.6}(C7)=101/31=3.258064516129 < Theta_lo=3.2588407547461085; phi_{0.75}(C5)=15/7, phi_{0.75}(C7)=22/7
  - L2 counterexamples: K3 and K1 are cohomomorphism-equivalent (K3 has no nonadjacent pair so K3->K1 cohom is vacuous; K1->K3 exists) hence any spectral point has f(K3)=f(K1)=1, but phi_{4/7}(K3)=7/5=1.4; also cohom P6->E3 exists (P6bar has 2-colouring {0,2,4},{1,3,5} -> hom P6bar->K2->K3) but phi_{4/7}(P6)=201/61=3.295>3=phi(E3) (lead's own P6 witness reproduced)
  - L3 at t=0.75: phi(C5^2)=5 > (15/7)^2=225/49=4.5918 (exact; lead's witness reproduced)
  - L3 at t=4/7 RESOLVED by Pod V lead's exact counterexample (lead/scripts/check_msquad47.py -> lead/outputs/msquad47_counterexample.json; prior p1a-w1 partial_counterexample), independently re-verified by me in outputs/11_S8_L3_counterexample_check.txt with Fraction arithmetic: G=C5[Kbar_2] (10 vertices, 20 edges) has q_{4/7}(G)=1/4 exactly (exhaustive 1023-support KKT enumeration, 368 interior candidates, 0 singular; witness support {0,1,4,5} uniform x=1/4), so phi(G)=4; the 20-point set {((t,f),(2t,g)): t in Z5, f,g in{0,1}} is exactly independent in G boxtimes G (0 edges among it), so uniform x gives q(G boxtimes G)<=1/20 and phi(G boxtimes G)>=20>16=phi(G)^2 (violation factor >=5/4). Hence L3 FAILS at t=4/7 too.
  - My earlier 07/08 search (140+373 random graph pairs |V|<=5, structured C5xC5,C5xC7,C7xC7,C5xK3/K4/K5,C7xK3/K5,C7^2xK2,C5^2xC5,C5^3) found no violation because it did not include the blow-up C5[Kbar_2] and its square; recorded here as a false-negative of random small-graph screening.
- **Proof gaps:**
  - Not a spectral point (L2 fails for every t!=1); naive n=1 value is not an all-n Theta bound: L3 fails at t=0.75 (C5^2), at t=0.6 (value 101/31<Theta_lo, so L3 must fail somewhere), and at t=4/7 explicitly via G=C5[Kbar_2]: phi(G)=4 but phi(G^2)>=20>16=phi(G)^2 (lead receipt, independently re-verified).
  - Minor precision note in LEDGER S8: phi_t is the n=1 member only of the Track-33 m_n(t)=min p^T(I+tA)^{tensor n}p family; phi_t(G^n) != m_n(t) for n>=2 since I+tA_{G^n}=(1-t)I+t(I+A)^{tensor n}.
- **Prior-art note:**
  - Motzkin-Straus (t=1 gives phi_1=alpha exactly; alpha(C5^2)=5>4 so alpha itself fails L3); Track-33 m_n(s)/theta_COP(s) family (Pod E/C1); no prior sub-theta bound from this quadratic.
- **Notes:**
  - At t=1, phi_1=alpha (exact via Motzkin-Straus): L1/L2 hold, L3 fails on C5^2. At t=0 phi_0=|V| (fails L2).
  - FULLY REFUTED: L2 (all t!=1) and L3 at t=4/7 via C5[Kbar_2] -> G^2 exact counterexample (5/4 violation); no residual doubt.

### S9-LEAKY-THETA-CORNER — Lead leaky theta corner C_eps (allow non-edge Gram overlaps <= eps)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** A small symmetric leak eps>0 in the orthonormal-representation corner could enlarge TH just enough to lower f(C7) below theta without over-killing C5.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/lead/scripts/leak_corner.py
  - runs/phase0/pod_s_spectral/LEDGER.md
- **Laws checked:**
  - G1 C5 gate: f(C5)>=sqrt5; spectral-point axiom C2/C4
- **Exact checks / receipts:**
  - lead's exact symmetric analysis: on C5 symmetric circulant Gram with edge entries a, non-edge overlaps eps, PSD iff 1+0.618a-1.618eps>=0 and 1-1.618a+0.618eps>=0; maximizing symmetric point gives radius=(sqrt5+2.764 eps)/5 so f(C5)=5/(sqrt5+2.764 eps)<sqrt5 for every eps>0
  - for eps=0, f(C5)=sqrt5 (theta corner); qualitative direction verified: enlarging the corner lowers f below Theta(C5), impossible for a spectral point
- **Proof gaps:**
  - Any eps>0 over-kills C5 (violates f(C5)>=Theta(C5)=sqrt5); graph-dependent leak has no defined multiplicative rule.
- **Prior-art note:**
  - Same G1 gate as Step-21 calibration quartet; no prior leaky-corner sub-theta point.
- **Notes:**
  - Sound kill; I did not re-solve the leaky SDP myself (formula is lead's); the qualitative G1 violation is the decisive axiom check.

### S10A-NCRANK-FIT-COLLAPSE — Free-skew-field (noncommutative) Haemers fitting rank H_nc^F

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Allowing free-algebra polynomial fitting matrices and inner rank over the universal skew field could beat classical minrank on C7.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/ledger.json
- **Laws checked:**
  - validity alpha<=H_nc^F; submultiplicativity; normalization H_nc(K_n)=1,H_nc(Kbar_n)=n
- **Exact checks / receipts:**
  - Theorem 2.1 (w4): H_nc^F(G)=H^F(G) by generic scalar specialization of a fitting free-algebra matrix (valid proof: constant matrices give >=, generic point of M=BC gives <=); fractional/blowup version = H_f^F; C7 integer 4, fractional 7/2>theta(C7)
  - prior H_f^F(C7)=7/2 all fields (cycle21 A21.1)
- **Proof gaps:**
  - Collapses exactly to ordinary/fractional Haemers; value 7/2>theta on C7.
- **Prior-art note:**
  - Classical Haemers minrank; prior cycle21 A21.1; Cycle 28 linear-pencil analysis; w4's collapse theorem is a valid extension (not a new point).
- **Notes:**
  - w4's collapse proof is correct; candidate killed.

### S10B-UNITARY-NORM-FITTING — Unitary-invariant / absolute / Frobenius / classical operator norm fitting

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** A multiplicative matrix norm ||.|| with fitting parameter F(G)=inf{||M||: diag1, zero on nonedges} could bound Theta below theta.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/matrix_norm_fitting.json
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/norm_multiplicativity.json
- **Laws checked:**
  - normalization/validity F(G)>=alpha(G) forces ||I_n||>=n; Kronecker multiplicativity of the norm; strong-product submultiplicativity of F
- **Exact checks / receipts:**
  - w4 Thm 3.1 (valid): unitary invariant multiplicative norm => F_||.||(G)=||I_n||=c_n for every n-vertex graph; validity requires c_n>=n; normalized Schatten p gives c_n=n^{1/p}, valid power form min||M||_{S_p}^p = n (graph-independent n)
  - nuclear-norm SDP on C5/C7 = n (5.0, 7.0) CLARABEL/SCS; identity attains n
  - l_inf->2 fitting F=min||M||^2 = n (C5=5, C7=7) via E_sign||Mx||_2^2=||M||_F^2>=n and identity
  - exact nonmultiplicativity witnesses verified by me: ||A||_{2->1}^2=11, ||B||^2=11, ||A(x)B||^2=129>121 (ratio 1.03253); ||H2||_{inf->1}=2, ||H2(x)H2||=8>4
- **Proof gaps:**
  - Fitting values are graph-independent n>=5 (C5) / n=7 (C7) — trivial, above theta; remaining norms not multiplicative.
- **Prior-art note:**
  - Prior map: Schatten/operator/factorization norm fitting bounds mostly trivial (=|V| or >=theta); no new point.
- **Notes:**
  - NORMALIZATION TRAP in w4 outputs: F_root=sqrt(F) is NOT an alpha/Theta upper bound: F_root(C7)=sqrt7=2.64575<alpha(C7)=3. Only squared F (=7) is valid and trivial. w4 README correctly labels F_root only as a root of the squared parameter; do not quote sqrt7 as Theta bound.

### S10C-LPQ-NORM-FITTING — l_p->l_q operator norms with non-unitary norm fitting

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Classical l_p->l_q norms could be Kronecker multiplicative and give a sub-theta fitting bound.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/norm_multiplicativity.json
  - runs/phase0/pod_s_spectral/w4_beyond_closed/scripts/_explore_norms_more.py
- **Laws checked:**
  - Kronecker multiplicativity ||A(x)B||=||A||||B||; normalization ||I_k|| growth; F>=alpha
- **Exact checks / receipts:**
  - identity norms for p,q in {1,2,inf}: only (inf,1) grows as k, (2,1),(inf,2) as sqrt(k), rest 1; hence cannot bound alpha (w4)
  - exact nonmultiplicativity: l_inf->1 Hadamard ratio 2; l_2->1 and l_inf->2 ratio sqrt(129/121); my independent recomputation confirms all three
  - l_inf->2 and l_2->1 fitting F=min||M||^2=n (moment bound/Frobenius)
- **Proof gaps:**
  - All candidate norms either have F=n (trivial) or are exactly nonmultiplicative; none yields a sub-theta all-n bound.
- **Prior-art note:**
  - Standard operator-norm nonmultiplicativity; prior record: factorization/operator norms either >=theta or trivial.
- **Notes:**
  - Exact integer counterexamples make this a clean kill (verified by my 09).

### S10D-PSD-BOX-SPECTRAL — PSD sign-rank / box parameter Phi_Box(G)=1+r_+(G) as spectral point

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Phi_Box(C5)=Phi_Box(C7)=3 and Phi_Box(C7^2) in [10,11] below theta^2; maybe Phi_Box is a multiplicative spectral point.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/psd_signrank_box.json
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/signrank_r10_integer_certificate.json
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
- **Laws checked:**
  - normalization alpha<=Phi_Box; strong-product submultiplicativity; G27 gate (<=7 useful)
- **Exact checks / receipts:**
  - Phi_Box(C5)=Phi_Box(C7)=3: rank-2 polygon Gram with cos(4pi/5)=-0.809, cos(4pi/7)=-0.2225, cos(6pi/7)=-0.90097 on nonedges (verified); lower bound from alpha and r_+>=2
  - Phi_Box(C7^2) in [10,11]: alpha(C7^2)=10; I independently verified w4's exact integer Vint(49x10) Gram: all nonedges strictly negative (max -16348207668), diag positive, exact rank over Q = 10 => r_+<=10 => Phi_Box<=11
  - EXACT nonmultiplicativity: Phi_Box(C7^2)>=10 > 9=Phi_Box(C7)^2
  - G27 probe numerical: r_+(G27)>=8 => Phi_Box(G27)~9>7 (not certified; fails useful gate anyway)
- **Proof gaps:**
  - Fails strong-product submultiplicativity at C7->C7^2; finite-level sqrt(11)<theta is NOT a Theta bound.
- **Prior-art note:**
  - Prior Track H (PLAN.md:85): r_+(C7^2)=10, Phi_Box(C7^2)=11<theta^2, n=3 far above; WORKING_STATE.md:29,54-55. The rank-10 witness and even-power finite beat are prior art; w4 adds exact integer certificate.
- **Notes:**
  - w4 correctly labels Phi_Box dead as spectral point; only conditional CB survives.

### S10E-CB-CONDITIONAL — Even-power box-rank conditional lead (CB): 1+r_+(C7^{boxtimes 2k})<=11^k for all k

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** If 1+r_+(C7^{2k})<=11^k for every k>=1 then alpha(C7^{2k})<=11^k hence Theta(C7)<=sqrt(11)=3.3166247904<theta(C7).
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/psd_signrank_box.json
- **Laws checked:**
  - implication logic: alpha(G)<=Phi_Box(G); alpha(C7^{2k})^{1/(2k)}->Theta(C7) along even subsequence (Fekete); sqrt(11)<theta(C7)
  - k=1 verified exactly by rank-10 integer Gram; k>=2 OPEN
- **Exact checks / receipts:**
  - k=1: 1+r_+(C7^2)<=11 verified by my independent rank-10 integer Gram check; lower alpha=10; sqrt(11)=3.3166247903554 < theta=3.3176672073940954; gap theta^2/11=1.0006288
  - falsifier: any k>=2 with 1+r_+(C7^{2k})>11^k (first at C7^4, 2401 vertices, bound <=121 required)
- **Proof gaps:**
  - All-n inequality (CB) is OPEN; only k=1 verified. No product/submultiplicativity law; Phi_Box nonmultiplicative at k=1 (10>9).
  - Even if CB holds, it is a finite-level-family assumption, not a proved monotone/multiplicative functional.
- **Prior-art note:**
  - Prior Track H (PLAN.md:85; WORKING_STATE.md:29,54-55): PSD sign-rank finite n=2 beat, n=3 far above, no all-n engine. CB is the same open finite-beat lead restated.
- **Notes:**
  - Valid conditional implication (CONDITIONAL); fragile gap 0.06%; prior-art duplication risk high.

### S10F-INTEGER-DICHOTOMY — Integer/half-integer dichotomy meta-obstruction for multiplicative upper bounds

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Any integer-valued submultiplicative upper bound phi with phi(C7)^2>=phi(C7^2)>=alpha(C7^2)=10 has phi(C7)>=4>theta; half-integer-valued gives >=7/2>theta.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w4_beyond_closed/README.md
  - runs/phase0/pod_s_spectral/w4_beyond_closed/outputs/ledger.json
- **Laws checked:**
  - strong-product submultiplicativity + integrality + normalization alpha=10 at C7^2
- **Exact checks / receipts:**
  - proof: phi(C7)^2>=phi(C7 boxtimes C7)=phi(C7^2)>=alpha(C7^2)=10 -> phi(C7)>=sqrt10; integer -> >=4>theta; half-integer -> >=3.5>theta
  - explains plain Haemers minrank 4, Boolean/tropical/slice/partition/orthogonal ranks (all integer-valued multiplicative) cannot be below 4 on C7
- **Proof gaps:**
  - Meta-obstruction only; does not rule out real-valued or non-submultiplicative parameters (e.g. fractional Haemers 3.5, theta 3.3177).
- **Prior-art note:**
  - Prior record already notes rank/partition-rank floors >=3.5; integer floor follows immediately from alpha(C7^2)=10; w4 states it cleanly.
- **Notes:**
  - Correct elementary lemma; useful as a kill filter.

### S11A-W2-LASSERRE2-CLOSURE — Tensor-power closure F_rho(G)=lim rho(G^n)^{1/n} (Lasserre-2 rho_2)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** If rho is normalized, cohom-monotone, rho>=alpha and rho(G boxtimes H)<=C rho(G)rho(H) for a constant C>=1, then F_rho(G)=lim rho(G^n)^{1/n} exists, is cohom-monotone, submultiplicative, F_rho>=Theta, and F_rho(C7)<=C^{1/n}rho(C7^n)^{1/n} for every n. Missing lemma: constant-C submultiplicativity and cohom-monotonicity for rho_2.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/scripts/01_framework_window.py
- **Laws checked:**
  - Fekete submultiplicativity of b_n=C rho(G^n); L1 F_rho>=Theta; L2 cohom-monotone (strong product preserves cohom order, Lemma 3.2 valid); L3 submultiplicative; normalization F_rho(Kbar_m)=m, F_rho(K_n)=1
- **Exact checks / receipts:**
  - closure theorem proof checked line by line: b_{n+m}=C rho(G^n boxtimes G^m)<=C^2 rho_n rho_m=(C rho_n)(C rho_m)=b_n b_m; F_rho=lim=r-inf; F_rho>=Theta from rho>=alpha and lim alpha^{1/n}=Theta; submultiplicativity via rho((G boxtimes H)^n)<=C rho(G^n)rho(H^n); Lemma 3.2 valid (complement strong product adjacency)
  - rho_2 calibration (w2 02): rho_2(C5)=2.00000002, rho_2(C7)=2.999999996 (alpha-exact); rho_2 is NOT a spectral point (2<sqrt5 at C5)
  - quantitative obstruction: C>=sqrt5/rho_2(C5)=1.1180339887 forced by C5, and C>=rho_2(C5^2)/rho_2(C5)^2>=alpha(C5^2)/4=5/4=1.25 forced by C5^2 (my addendum; rho_2(C5)=2, alpha(C5^2)=5); n=1 needs C<theta/3=1.105889 (incompatible); recorded level-2 '+' C7^4 root 3.272087 needs C<(theta/3.272087)^4=1.0569 (incompatible even with C>=1.25) => only asymptotic rho_2(C7^n)^{1/n}<theta*(rho_2(C5)/sqrt5)^{1/n} can work
- **Proof gaps:**
  - H2 (cohom-monotonicity of Lasserre-2 rho_2) and H3 (constant-C submultiplicativity with a workable C) are OPEN; no proof supplied.
  - Prior record: constant-degree positivity/SOS relaxations converge to theta (or stay >=3.2721); if lim rho_2(C7^n)^{1/n}=theta then F_2(C7)=theta and no strict bound follows even with finite C.
- **Prior-art note:**
  - Generic Fekete closure is standard; theta split closure (VSC) was a non-submultiplicative finite-level relaxation; constant-degree SOS theta-tightness recorded WORKING_STATE.md:17.
- **Notes:**
  - Closure theorem is a VALID generic implication; candidate itself is CONDITIONAL/OPEN and theta-tight expected.

### S11B-W2-ANGLE-THETA-CORNER — Angle-threshold theta corner C_t (non-edge Gram overlaps <=t)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Relaxing non-edge orthogonality to inner product <=t gives a new convex-corner functor C_t with C_t(C7) larger than TH, lowering f(C7) below theta.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/outputs/02_candidate_corners.json
- **Laws checked:**
  - C1; C4 all t; C2-left t in[0,1]; C3 disjoint-union direct sum; G1 C5 gate f(C5)>=sqrt5
- **Exact checks / receipts:**
  - C3 failure for every t>0: on K1+K1, C_t(Kbar_2) contains (x1,x2)=((1+t)/2,(1+t)/2) with x1+x2=1+t>1 (Gram of u1,u2,c with <u1,u2>=t, <ui,c>^2=(1+t)/2 PSD), while C_t(K1)(+)C_t(K1) is the simplex x1+x2<=1; t=0 gives theta corner
  - C5 gate numeric (w2 02; CLARABEL+SCS): t=0 -> 2.236068=sqrt5; t=0.001 -> 2.2333075<sqrt5; t=0.01 -> 2.2087661<sqrt5; t<0 gives >sqrt5; C7 t=0.001 -> 3.3099958, t=0.01 -> 3.2425165
  - any t>0 over-kills C5 (f(C5)<Theta(C5)=sqrt5), so violates spectral-point normalization
- **Proof gaps:**
  - C3 fails for all t>0 and G1 over-kill for all t>0; t=0 is the known theta corner; t<0 above theta.
- **Prior-art note:**
  - Theta corner TH(Gbar); calibration quartet G1; no prior leaky corner point.
- **Notes:**
  - Kill sound. Minor typos in w2 text: 'choosing u1=u2' for the Kbar_2 witness should be u1,u2 with <u1,u2>=t; c=sqrt5 over-kill conclusion unaffected.

### S11C-W2-POWER-PROJECTION-CORNER — Power-projection corner P_k(G)=proj_1 VP(G^k)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Projecting the stable-set polytope of G^k to one coordinate could define a new corner.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
- **Laws checked:**
  - normalization f(G)>=alpha(G) on C5
- **Exact checks / receipts:**
  - C5^2 independent code S={(t,2t):t in Z5} (verified independent) projects to all-ones (1,1,1,1,1); max geo over corner >=1 => f(C5)<=1 < 2=alpha(C5); also fails C3
- **Proof gaps:**
  - Over-kills C5 exactly; corner too large / C3 fails.
- **Prior-art note:**
  - Standard trap; no prior benefit.
- **Notes:**
  - Clean exact kill.

### S11D-W2-RENYI-CORNER — Renyi-entropy deformation of convex-corner entropy

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Replacing CKLMS entropy H_A(P)=min -sum P log a by alpha-Renyi entropy could yield a multiplicative functional.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
- **Laws checked:**
  - P3/C3 disjoint-union mixing identity H(p delta1+(1-p)delta2)=h(p)
- **Exact checks / receipts:**
  - on unit corner [0,1]^n Renyi entropy is 0, while on S(+)S the mixed distribution has (1/(1-alpha))log(p^alpha+(1-p)^alpha) != h(p) for alpha!=1; fails P3/C3; alpha=1 is Shannon
- **Proof gaps:**
  - Axiom P3/C3 fails for any alpha!=1; no spectral point.
- **Prior-art note:**
  - CKLMS/Vrana convex-corner entropy axioms; prior Renyi/quantum screens.
- **Notes:**
  - Axiom-level kill; not numerically re-checked beyond the elementary identity.

### S12A-W3-MARTON-LAMBDA-CERT — Marton lambda(C5,P) via theta-body SDP + explicit rank-3 orthonormal reps (w3)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Two-sided computations of lambda(C5,P) for U, P2, p*, q/742 with primal/dual certificates.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w3_entropy_type/outputs/01_marton_lambda.json
  - runs/phase0/pod_s_spectral/w3_entropy_type/scripts/01_marton_lambda.py
- **Laws checked:**
  - convention: lambda(C5,P)=min over orthonormal reps (u_i perp u_j for NONadjacent pairs) sum P_i log 1/<u_i,c>^2 = H(P)+max_{x in TH_edges(C5)} sum P_i log x_i
  - splitting identity lambda(C5,P)+lambda(C5bar,P)=H(P); uniform lambda(C5,U)=log sqrt5
- **Exact checks / receipts:**
  - my 05 independent SDP: U 0.8047189531 (= log sqrt5=0.8047189562), P2 0.7599959542, p* 0.1417522466, q/742 0.1935231812; identity residuals <=6.4e-9; Vrana G-join residual 5.7e-10
  - w3 01_marton_lambda.json: U lambda_via_TH_C5=0.804718956217; P2=0.759995955302; pstar=0.141752258574; weighted-theta identity residual 8.9e-16; matches record (lambda(p*)=0.141752247105)
- **Proof gaps:**
  - lambda values are numerical SDP (CLARABEL/SCS) + numerical explicit-rep brackets; no rational dual certificate of lambda is given (not claimed as new theorem).
  - No new upper bound on C(C5,P) below lambda; this is an anchor computation only.
- **Prior-art note:**
  - Marton 1993; Vrana 2019/2021 Prop 3.4; W-01 README anchors; H22-001; record WORKING_STATE.md:25.
- **Notes:**
  - Convention is the correct one (matches record); no overclaim.

### S12B-W1-WEIGHTED-ANCHORS — w1 weighted-pentagon constants: lambda anchors, weighted theta, alpha_w ladder

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Reproduce alpha_w(C5[q])=367, alpha_w^2=134753, alpha_w^3=49475407, theta_w=367.5885577389, p*, lambda(C5,p*) and type-adaptive anchors.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/01_lambda_c5.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/02_weighted_theta.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/03_exact_weighted_alpha.json
- **Laws checked:**
  - convention of lambda; weighted theta SDP; exact weighted alpha witnesses
- **Exact checks / receipts:**
  - w1 03: MILP exact alpha_w^2=134753 optimal, alpha_w^3=49475407 optimal (matches my independent HiGHS: 134753, 49475407); alpha_w=367
  - w1 02: theta_w=367.5885577388696 in recorded bracket; p from SDP differs from record p* by 9.44e-9 (w1) / 1.92e-5 (my CLARABEL, gradient accuracy only); exp(lambda+plogq)=367.58855773887 identity to 1e-13
  - w1 01 convention_check: edge-zero H+val gives P2 0.7599959553, p* 0.1417522467, q/742 0.1935231817 = correct lambda(C5,P); nonedge-zero H+val gives H-lambda: P2 .78983009, p* .60426606, qnorm .70437781
- **Proof gaps:**
  - Constants valid; theta_w/lambda are numerical SDP values (inside recorded exact rational bracket for theta_w).
- **Prior-art note:**
  - W-01 README Sec.1.2 anchors; Step-19 Thm D1; my independent 00/01/05/09 agree.
- **Notes:**
  - DEFECT: in 01_lambda_c5.json the summary field results[name]['lambda'] is set to the NONEDGE-zero H+val value = H(P)-lambda(C5,P) = lambda(C5bar,P) for non-uniform P: P2 .789830091 (correct lambda .759995955), pstar .604266058 (correct .141752247), q/742 .704377806 (correct .193523182); only U coincides (.804718956). The correct value is present under lambda_H22_edge_zero. This defect propagated into Pod S CALIBRATION.md Sec.1 table (P2 row .7898300906 'matches record .78983' -- record is .759996 per memory/WORKING_STATE.md:25). Must be fixed in Pod S docs; does not change any candidate verdict.

### S12C-W1-EXACT-CERT-LABEL — w1 'exact_certificates' in 02_weighted_theta.json

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM  |  **Auditor:** c7-v-w2
- **Claim:** Field named exact_certificates lists lo_fraction/hi_fraction for theta_w, theta_uniform, theta_Q_core.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/02_weighted_theta.json
- **Laws checked:**
  - L4 rigor: exact certificate must be a rational dual/PSD witness or rigorous interval from exact arithmetic, not a decimal rounding of a float solve
- **Exact checks / receipts:**
  - lo_fraction q_Pstar = 220553120194686517/600000000000000 = 367.5885336578; hi = 1148716563/3125000 = 367.58930016; these are rounded decimals of SDP values; true theta_w=367.58855779 lies inside only as a wide numeric bracket; no rational PSD dual/primal is stored in this file
  - same for q_uniform bracket [2.2360678597, 2.23606858] and q_Q_core [45.8177515, 45.8177642]
- **Proof gaps:**
  - Not exact certificates; should be labelled numerical brackets. theta_w is separately inside the prior verified exact rational bracket [367.588537328,367.589300180].
- **Prior-art note:**
  - w5 exact certificates are the genuine exact ones (Q(sqrt5)/Q(cos pi/7)).
- **Notes:**
  - Minor labelling defect; no mathematical value is wrong (both brackets contain the true values).

### S13A-W5-EXACT-CALIBRATION — w5 exact calibration suite: theta(C5)=sqrt5, G27 7 vs 9, theta(C7) cubic bracket, alpha ladder, W32.3

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Exact rational/Q(sqrt5)/Q(cos pi/7) certificates for the calibration quartet and window.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w5_calibration/outputs/exact_calibration.json
  - runs/phase0/pod_s_spectral/w5_calibration/outputs/certificates.md
  - runs/phase0/pod_s_spectral/w5_calibration/scripts/exact_calibration.py
  - runs/phase0/pod_s_spectral/w5_calibration/outputs/prior_art.md
- **Laws checked:**
  - exact primal/dual theta certificates; exact Haemers rank-7 fitting matrix; exact alpha witnesses; rational cubic root isolation; W32.3 window rational inequalities
- **Exact checks / receipts:**
  - my independent 00/09: theta(C7) bracket fractions satisfy p(lo)<0<p(hi) to ~1e-54 and midpoint matches 3.3176672073940954 to <1e-15; theta(C7bar)=7/theta(C7); 49<5 Theta_lo^2; Theta_lo^2>49/5
  - theta(C5): primal X*=(1/5)I+((sqrt5-1)/10)A' has tr=1, zero on C5 edges, J.X=sqrt5, PSD (min eig ~-5e-17) (my check agrees with w5 exact LDL)
  - G27: SRG(27,10,1,5), alpha=6, spectrum 10^1,1^20,(-5)^6, rank_Q(I-A)=7, theta=9 via X=(1/54)(I+J-A) (tr=1, J.X=9, PSD; my check) and dual Z=9I+(9/5)A-J eigen 0^7,54/5^20 (w5 exact)
  - alpha(C5)=2, C5^2=5, C5^3=10 (my HiGHS recheck optimal 10), C5^4=25; alpha(C7)=3, C7^2=10 (my exact B&B and MILP), C7^3=33 (record/Lean; my MILP time-limited incumbent 32/33 not a proof)
- **Proof gaps:**
  - Some values are numerical/cited (theta SDP cross-checks; alpha(C7^3)=33 cited prior Lean; alpha(C5^4)=25 keyed-flat + theta^4). All exact parts check out.
- **Prior-art note:**
  - Calibration compass scripts/calibration_suite.py; HANDOFF Sec.6; my 00/01.
- **Notes:**
  - Independent reproduction agrees; genuine exact certificates, VALID.

### S13B-W2-WINDOW-ARITHMETIC — w2 exact rational W32.3 window arithmetic

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** pi/theta/sqrt5 rational intervals; window nonempty for every x in [Theta_lo,theta); exact cubic root isolation.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/scripts/01_framework_window.py
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/outputs/01_framework_window.json
- **Laws checked:**
  - rational interval enclosures of pi (Machin), cos(pi/7) (Taylor remainder), sqrt5 (isqrt); monotone theta=7c/(1+c); cubic sign-change + derivative certificates
- **Exact checks / receipts:**
  - values agree with my independent Fraction bisection of 8c^3-4c^2-4c+1=0: theta in [3.3176672073940953,3.3176672073940955]; theta(C7bar) in (2.109916,2.109917); sqrt5 in [2.2360679774997896...,2.23606798...]; window lower endpoints 7/x match; 49<5*Theta_lo^2 (53.1002)
  - minor typo: submission says '5*Theta_lo^2=52.6...' but actual 5*Theta_lo^2=53.1002153 (inequality 49<53.1 still true); cohom order sentence in w2 submission heading is reversed (correct: G<=_c H iff hom(Gbar->Hbar); their derivations use the correct direction)
- **Proof gaps:**
  - Framework/window arithmetic only; not a candidate functional.
- **Prior-art note:**
  - Step-21 spectral_synth window table; W32.3; my 00/09.
- **Notes:**
  - Window constants reproduced.

### S10G-W1-DUAL-LAMBDA-CERT — w1 04_lambda_dual_cert: Legendre dual formula for lambda(C5,P) + convention/splitting checks

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** lambda(C5,P)=inf_s[log theta_w(e^s)-P.s] with gradient P_i=sqrt(w_i)(X sqrt(w))_i/theta_w(w); primal/dual agreement for U, P2, p*, q-type; complement-convention and splitting identity checks.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/04_lambda_dual_cert.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/scripts/04_lambda_dual_cert.py
- **Laws checked:**
  - lambda convention: edge-zero theta body H(P)+max sum P log x; dual Legendre identity; lambda(C5,P)+lambda(C5bar,P)=H(P)
- **Exact checks / receipts:**
  - U: lambda_exact=log sqrt5=0.8047189562, primal SDP=0.8047189562, dual_w=1,s=0 gives 0.8047189562
  - p*: primal SDP 0.1417522467; dual at q=(359,19,8,8,348) gives 0.1417522472; record 0.1417522471; gradient_p at q differs from P* by 9.44e-9
  - P2=(2,1,1,1,2)/7: primal SDP lambda=0.7599959553 -- matches record .759996, w3 and my 05 independent value; contradicts Pod S CALIBRATION.md table .7898300906 (which is H-lambda=lambda(C5bar,P2)). w1's own 04 output is correct and should replace the 01 summary field.
- **Proof gaps:**
  - SDP/dual values numerical (CLARABEL); no exact rational dual certificate of lambda.
- **Prior-art note:**
  - Marton/Vrana; record W-01 anchors; my independent 05 SDP.
- **Notes:**
  - Confirms the mislabel defect in 01_lambda_c5.json results[*].lambda and CALIBRATION.md; no new mathematical claim beyond anchors.

### S10H-W2-H2H3-EMPIRICAL — w2 04: empirical screen of H2 (cohom-monotonicity) and H3 (constant-C submultiplicativity) for rho_2

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** rho_2 satisfies H2 on all tested graphs <=4 vertices (201 hom pairs) and H3 with ratio ~1 on a few small products (K2xK3, K2xP3, K2xC4, K2xC5, P3xP3, K3xP3).
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/outputs/04_monotonicity_submult.json
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/scripts/04_monotonicity_submult_test.py
- **Laws checked:**
  - H2 cohom-monotonicity; H3 rho_2(G boxtimes H)<=C rho_2(G)rho_2(H); normalization H4 rho_2>=alpha
- **Exact checks / receipts:**
  - w2 json: n_graphs_le4=18, H2_pairs_tested=201, H2_violations=[], ratios ~0.99999999-1.00000002 (SDP tol 1e-5)
  - AUDIT ADDENDUM: C5xC5 is absent from the H3 product list; it forces C>=rho_2(C5^2)/(rho_2(C5)^2)>=alpha(C5^2)/rho_2(C5)^2=5/4=1.25 (alpha(C5^2)=5; rho_2(C5)=2.00000002), stronger than the w2 submission's C>=sqrt5/2=1.118 from C5 alone. With C>=1.25 the n=4 requirement C<(theta/3.272087)^4=1.0569 is still violated, so the obstruction stands.
- **Proof gaps:**
  - Finite numerical screen only (SDP tolerance, graphs <=4 vertices, 6 products); NOT a proof of H2 or H3 for all graphs. H2/H3 remain the open hypotheses of S11A.
- **Prior-art note:**
  - Lasserre-2 theta-tightness; WORKING_STATE.md:17.
- **Notes:**
  - Useful empirical support for H2; H3 clearly cannot hold with C=1 for all G,H because Theta(C5)=sqrt5>2=rho_2(C5).

### S12D-W3-ENTANGLED-TESTSTATE — w3 Candidate A: entangled/mixed test-state overlap bound B_n(P,U) (Renyi-infinity two-replica)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** For an orthonormal rep U of C5 and type class T_P^n, tau_n=max_{rho psd tr1} min_{x in T_P} <v_x,rho v_x> with v_x=tensor u_{x_t}; B_n=-(1/n)log tau_n is a valid finite-level upper bound on (1/n)log alpha(C5^n[T_P]); claimed Theorem lim_n B_n(P_n,U)=lambda_U(P)=min_c sum P_i log(1/<u_i,c>^2), hence min_U lambda_U=Marton lambda(C5,P).
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w3_entropy_type/scripts/02_candidates_calibration.py
  - runs/phase0/pod_s_spectral/w3_entropy_type/outputs/02_candidates_calibration.json
- **Laws checked:**
  - validity B_n >= (1/n)log alpha(T_P^n): product vectors of an independent set are orthonormal (independence in strong product gives a distinct nonadjacent coordinate, hence orthogonal u-factors), trace bound gives tau_n<=1/alpha
  - asymptotic upper bound limsup B_n <= lambda_U(P): explicit rank-1 product test state rho=|c><c|^{tensor n} gives <v_x,rho v_x>=prod_t <u_{x_t},c>^2=exp(-n lambda_U(P)) for exact type P
  - claimed collapse theorem: lim_n B_n(P_n,U)=lambda_U(P) (equivalently liminf B_n>=lambda_U(P))
- **Exact checks / receipts:**
  - script docstring + partial output at read time: variational identity lambda_U = -min_p[log||sum p_i |u_i><u_i|| + D(P||p)] checked on 6 random trials with residual ~1e-15 (outputs/02_candidates_calibration.json 1185 bytes, finite_type_calibrations incomplete at read)
  - my own derivation of the upper bound B_n<=lambda_U(P) for exact types confirms that side; the matching lower bound/equality is the unproved step
- **Proof gaps:**
  - COLLAPSE TO MARTON IS NOT PROVED at snapshot. Only B_n<=lambda_U(P) (product test state) and B_n>=(1/n)log alpha are immediate. The equality lim B_n=lambda_U(P) needs a lower bound on tau_n (product states asymptotically optimal / conditional-product-Gibbs minimax), which is asserted in the script docstring but not supplied as proof or completed numerics.
  - If the collapse theorem is false, min_U B_n could be strictly between C(C5,P) and lambda(C5,P) (an open candidate needing all-n limit; finite-level B_n values alone are NOT Theta bounds). If true, it merely recovers Marton lambda (prior art) and gives no strict gap.
  - No all-n limit theorem for B_n; finite-level numbers are laboratory data only.
- **Prior-art note:**
  - Marton 1993; Vrana probabilistic refinement; Rényi-infinity/entangled-test-state ideas; prior quantum/tracial entropy screens (spectral_synth §2).
- **Notes:**
  - Partial output at 12:56 EST; pending completion. Worth auditing the collapse proof when w3 finishes.

### S12E-W3-RENYI-PURITY — w3 Candidate B: Renyi-k purity family B_{n,k}(P,U)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** B_{n,k}=-(1/n)log(min_{mu on T_P} Tr(rho_mu^k))^{1/(k-1)} with rho_mu=sum_x mu_x|v_x><v_x|; since Tr(rho^k)^{1/(k-1)}<=||rho||, B_{n,k}>=B_n=B_{n,inf}; k=inf is the strongest member and collapses to lambda_U; k=2 is the purity/two-replica functional.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w3_entropy_type/scripts/02_candidates_calibration.py
- **Laws checked:**
  - norm monotonicity Tr(rho^k)^{1/(k-1)}<=||rho||; validity as upper bound would follow from norm<=||rho|| and B_n validity; all-n collapse open
- **Exact checks / receipts:**
  - no output rows for B_{n,k} found at snapshot (script only; output partial/incomplete); inequality checked trivially from Schatten norm monotonicity
- **Proof gaps:**
  - Only k=inf inherits B_n's validity directly; whether B_{n,k} is a valid upper bound on (1/n)log alpha for finite k needs Tr(rho_mu^k)^{1/(k-1)} <= tau_n-type relation (from the min over mu), not proved; no all-n limit; no numerics at snapshot.
- **Prior-art note:**
  - Rényi entropy screens (spectral_synth §2: Rényi continuum >=theta); no known below-lambda point.
- **Notes:**
  - Derived from Candidate A; same collapse caveat.

### S12F-W1-TYPECLASS-TABLE — w1 06: exact type-class calibration theta(H_n(P))=alpha(H_n(P)) for all 120 types n<=4

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** theta of every exact type-class graph H_n(P) (n<=4) equals alpha; lambda and e^{n lambda} reported per type.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/06_type_class_calibration.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/scripts/06_type_class_calibration.py
- **Laws checked:**
  - theta>=alpha>=...; type-class theta as upper bound; Vrana Prop 3.4 fixed-type limit e^lambda
- **Exact checks / receipts:**
  - my reading: 120 types checked, max(theta-alpha)=7.04e-11; all theta<=e^{n lambda}; conforms to prior H22-001/W-01 (all n<=3 exact type graphs Haemers-tight)
  - note: 'theta==alpha on n<=4 types' is a finite-level table, NOT evidence that C(C5,P)=lambda(C5,P); the limit of (1/n)log theta_n is e^lambda by Vrana Prop 3.4
- **Proof gaps:**
  - Numerical SDP values (tolerance ~1e-10); finite n<=4 only; no asymptotic statement.
- **Prior-art note:**
  - H22-001 (n=2,3 all 50 types H_f=alpha); W-01 15 n=2 types; WORKING_STATE.md:24-25 (fixed-type theta limit e^lambda).
- **Notes:**
  - Laboratory data; any future finite-type theta dip below e^{n lambda} must not be quoted as a Theta bound.

### S12G-W1-PINNED-THETA-HAEMERS — w1 05: pinned theta/Haemers refinement F_pin(G,P)=min(F_theta(G,P), F_{H_f^F2}(G,P))

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Pointwise min of the theta refinement and the F2 fractional-Haemers refinement could define a new type-adaptive functional; calibrate on C5 uniform, G27, Schrijver theta', W32.3.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w1_weighted_c5/outputs/05_calibration.json
  - runs/phase0/pod_s_spectral/w1_weighted_c5/scripts/05_calibration.py
- **Laws checked:**
  - L1 F_pin>=alpha: min of two valid upper bounds (if both valid for weighted types); L3 strong-product submultiplicativity: min of two submultiplicative functions is NOT automatically submultiplicative; Vrana refinement axioms P1-P4 (concavity/mixing) not preserved by pointwise min in general
  - W32.3 complement obstruction: for any submultiplicative upper-bound functional f (L1+L3) one has f(C7)f(C7bar)>=f(C7 boxtimes C7bar)>=alpha(C7 boxtimes C7bar)>=7; if f(G)<=theta(G) pointwise then f(C7bar)<=theta(C7bar)=7/theta(C7), forcing f(C7)>=theta(C7). So f_pin(C7)<theta(C7) is impossible for a spectral/submultiplicative f_pin<=theta.
- **Exact checks / receipts:**
  - w1 05: F_pin(C5,U)=log sqrt5 (exact/limit reason); f_pin(C5)=sqrt5; G27: alpha=6, theta=9, theta'=9, rank(I-A)=7 so H_f^F2<=7 (passes <=7); Schrijver theta'=theta on C5,C5bar,C7,C7bar,G27 (differences <=7.2e-10)
  - w1 05 finite weighted: alpha_w=367,134753,49475407; theta_w=367.58855773887; C23 fifth power 367.5493801; needed rate share 0.9998934; finite C5: alpha=2,5,10 vs theta^m
  - obstruction text checked: f(C7)f(C7bar)>=alpha(C7 boxtimes C7bar)>=7 uses only L1+L3; C7 boxtimes C7bar contains independent diagonal of size 7; theta(C7)theta(C7bar)=7
- **Proof gaps:**
  - As a C7 strict-bound candidate it is excluded by the valid W32.3-style obstruction: any submultiplicative f<=theta pointwise cannot beat theta on C7. Its own status as a spectral point / Vrana refinement is unproved (pointwise min of two refinements need not satisfy concavity/mixing P1-P4 or L3).
  - It could only address the weighted-C5 fixed-type gap; there one needs F_Hf(C5,p*)<lambda(C5,p*) with margin >=log(theta_w/367.54938)=1.066e-4 in the max rate; prior W-01 uniform-C5 calibration failure makes this route unpromising and no value is exhibited.
- **Prior-art note:**
  - Known spectral points theta, H_f^F2; Vrana refinement framework; my rubric L6 consequence; W-01 kill of fractional-Haemers type refinement.
- **Notes:**
  - The general lemma (submultiplicative f<=theta pointwise => f(C7)>=theta) is a useful valid fragment; the pinned candidate itself is dead for the C7 strict branch.

### S11E-W2-PULLBACK-LP — w2 06: C5 pullbacks alone cannot obstruct a below-theta spectral point on C7

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** LP over C5-cohomomorphism pullback constraints (910 homomorphisms C5->C7bar cycles) maximises geometric mean of a corner point x on C7; compare to 1/theta=0.30142 needed for f(C7)<theta.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/outputs/06_pullback_lp.json
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/scripts/06_pullback_lp.py
- **Laws checked:**
  - entropy max at uniform for vertex-transitive G: f(G)=1/max geo; pullback constraints from C5->C7bar cohomomorphisms
- **Exact checks / receipts:**
  - LP optimum max_geo=1/sqrt5=0.4472135955 at uniform x=(1/sqrt5,...,1/sqrt5); needed below-theta geo =1/theta(C7)=0.3014166092; 0.4472>0.3014 => pullbacks alone do not obstruct
  - consistent with theta(C7bar)=7/theta(C7) and W32.3: C5 pullbacks enforce f(C7)>=? They give f(C7?) bound 1/0.4472=sqrt5=2.236 only, far below theta
- **Proof gaps:**
  - Negative screen only: shows C5 pullback constraints (C4) alone are insufficient; genuinely new C2/C4 constraints needed. No candidate.
- **Prior-art note:**
  - Vrana corner axioms; W32.3; my rubric L6/L7.
- **Notes:**
  - Useful exact LP screen: any new corner must enlarge beyond pullbacks of TH(C5) to reach the window.

### T-A1 / T-C1 / T-C2 — Clique-fitting (49-support K3) is the closed sub-case: T_clique is sealed at >=4 by prior S30-3C.1; T_cover is GL-equivalent to <4>, so every semiring spectral point gives phi(T_cover)=4 exactly, pinning the prior [3.396,4] interval to 4.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (WITH PRECISION ERRATUM BELOW)  |  **Auditor:** c7-v-w3
- **Claim:** Clique-fitting (49-support K3) is the closed sub-case: T_clique is sealed at >=4 by prior S30-3C.1; T_cover is GL-equivalent to <4>, so every semiring spectral point gives phi(T_cover)=4 exactly, pinning the prior [3.396,4] interval to 4.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md
- **Laws checked:**
  - fitting/support
  - GL-equivalence/direct sum
  - monomial border degeneration
  - exact subrank F2 certificate
- **Proof gaps:**
  - S30-3C.1 proves <4> <=_deg for the all-ones closed-neighbourhood clique tensor T_G^{(k)}, not literally for every sparse clique-fitting T: 3 of its 4 selected diagonal tuples (1,2,2),(6,6,5),(4,5,4) are not true diagonal, so a clique-fitting tensor with those allowed entries zero does not get the limiting diagonal from this certificate. OBJECT.md s3.4 wording 'for every clique-fitting T' should be restricted to T_clique (all-ones)/dense tensors satisfying the selected entries, or supported by another argument. w5 independently flags the same triple.
- **Prior-art note:**
  - Prior S30-3C.1; T_cover exact value 4 supersedes prior numerical interval [3.3960,4].

### T-A2 / ADDENDUM — The live fitting class is the larger sound pattern-fitting class (connected pattern graph T on modes; P3-star 63 support = 49 clique + 14 extra triples (u,u+-1,u-+1)). This supersedes the zero-outside-cliques wording of DIAGNOSIS.md.

- **Pod/source:** T  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID FRAGMENT (SOUNDNESS/CAPACITY) + QUALIFIED/OVERCLAIM ON MAXIMALITY + SCOPE DEVIATION REQUIRING ROOT RATIFICATION  |  **Auditor:** c7-v-w3
- **Claim:** The live fitting class is the larger sound pattern-fitting class (connected pattern graph T on modes; P3-star 63 support = 49 clique + 14 extra triples (u,u+-1,u-+1)). This supersedes the zero-outside-cliques wording of DIAGNOSIS.md.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/ADDENDUM_T_FITTING.md
  - runs/phase0/pod_t_tensor/COMMON_BRIEF.md
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_proposal.md
- **Laws checked:**
  - soundness (diagonal restriction on independent sets of C7^{boxtimes n})
  - capacity implication
  - strong-product closure
  - maximality of support class
- **Proof gaps:**
  - DIAGNOSIS.md line 23-28 and the w3 assignment literally require zero outside cliques; P3-fitting allows nonzero on the 14 non-clique triples.
  - Open frontier is larger than P3-star: 3 maximal 77-support graph-universal sound families.
- **Prior-art note:**
  - gen1 Thm 3(3) maximality is among entrywise-relation support classes closed under strong products (bitwise AND); Stage-34 Thm T2.1 handles the broader graph-universal sound notion.

### T-A3 / T-A4 / T-A5 — (A3) Capacity implication: for a sound C7-fitting T and any monotone multiplicative/submultiplicative H with H(<m>)>=m, |S|<=H(T^{otimes n})<=H(T)^n, hence Theta(C7)<=H(T). (A4) integer-valued monotone multiplicative invariants are >=4 on every sound T. (A5) any winner is a non-integer in (3.2588407547,3.3176672074).

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** (A3) Capacity implication: for a sound C7-fitting T and any monotone multiplicative/submultiplicative H with H(<m>)>=m, |S|<=H(T^{otimes n})<=H(T)^n, hence Theta(C7)<=H(T). (A4) integer-valued monotone multiplicative invariants are >=4 on every sound T. (A5) any winner is a non-integer in (3.2588407547,3.3176672074).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
  - runs/phase0/pod_t_tensor/LEDGER.md
- **Laws checked:**
  - M1 restriction monotonicity
  - M2 submultiplicativity
  - M3 normalization on unit/diagonal tensors
  - integrality
- **Proof gaps:**
  - Theta(C7)>=3.2588407547461085 is an imported prior-audited record, not re-proved here; the argument only needs Theta(C7)>3, which follows already from alpha(C7^n)^{1/n}->Theta>=alpha(C7)=3 and non-attainment? purely integer-valued H>=3.2588 uses the imported lower bound; exact alpha(C7)=3 alone gives H>=3 and integrality does not exclude H=3, so the imported strict lower bound is needed for the rounding to >=4.
- **Prior-art note:**
  - Standard; consistent with prior Fact A.

### T-B1 / T-B2 — Every nontrivial cut flattening rank R_S(T) of a sound C7-fitting tensor is >=4 (prior Stage-34 Thm T2.3 / integer + Theta>3). The arithmetic-geometry Gaussian cut integral I(T;x)=exp((sqrt(2pi)/2) E_g int log r_T({i:g.x_i>t}) dt), normalized phi_cut=I^{1/Delta}, is restriction-monotone and multiplicative, and equals a weighted geometric mean of cut ranks R_1^{w_1}R_2^{w_2}R_3^{w_3} (w_i>0, sum=1; equilateral w_i=1/3), hence >=4 on every sound T; it cannot beat theta.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (WITH PRECISION CAVEATS)  |  **Auditor:** c7-v-w3
- **Claim:** Every nontrivial cut flattening rank R_S(T) of a sound C7-fitting tensor is >=4 (prior Stage-34 Thm T2.3 / integer + Theta>3). The arithmetic-geometry Gaussian cut integral I(T;x)=exp((sqrt(2pi)/2) E_g int log r_T({i:g.x_i>t}) dt), normalized phi_cut=I^{1/Delta}, is restriction-monotone and multiplicative, and equals a weighted geometric mean of cut ranks R_1^{w_1}R_2^{w_2}R_3^{w_3} (w_i>0, sum=1; equilateral w_i=1/3), hence >=4 on every sound T; it cannot beat theta.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/candidates.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/candidates.log
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/verify_core.log
- **Laws checked:**
  - flattening rank monotonicity/multiplicativity/normalization
  - cut integral monotonicity/multiplicativity/normalization
  - additivity failure
- **Proof gaps:**
  - Thm A.1 exactness for general fitting tensors is not proved (only for code tensors); not needed for >=4 but must not be quoted as exact for arbitrary T.
  - w_i>0 needs non-collinearity/general position; w_i>=0 always.
- **Prior-art note:**
  - Prior Stage-34 Thm 34-T2.2/34-T2.3 rank floor; Arithmetic tensor geometry s2 Theorem A.1.

### T-B3 / T-B4 / T-B9 — (B3) arithmetic-paper compatible spectral systems are genuine ordinary spectral points but not evaluable below the cut integral; (B4) scored exterior powers give no C7-fitting determinant tensor; (B9) there exists a monotone multiplicative normalized H with H(T)<theta iff Q~(T)<theta, via connectedness of the tensor asymptotic spectrum (Vrana-Zuiddam 2026, external) and the set of values being [Q~(T),R~(T)].

- **Pod/source:** T  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** B9: VALID FRAGMENT (DUALITY PART) / CONDITIONAL (INTERVAL-CONNECTEDNESS PART); B3/B4: DORMANT/UNSUPPORTED AS POSITIVE ROUTES  |  **Auditor:** c7-v-w3
- **Claim:** (B3) arithmetic-paper compatible spectral systems are genuine ordinary spectral points but not evaluable below the cut integral; (B4) scored exterior powers give no C7-fitting determinant tensor; (B9) there exists a monotone multiplicative normalized H with H(T)<theta iff Q~(T)<theta, via connectedness of the tensor asymptotic spectrum (Vrana-Zuiddam 2026, external) and the set of values being [Q~(T),R~(T)].
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
- **Laws checked:**
  - spectral-point axioms
  - Strassen duality min_phi phi(T)=Q~(T)
  - external connectedness theorem
- **Proof gaps:**
  - External Vrana-Zuiddam 2026 connectedness theorem is not independently checked in this audit.
  - No explicit arithmetic-geometry system evaluated below theta.
- **Prior-art note:**
  - Strassen asymptotic spectrum; external Vrana-Zuiddam 2026 cited by lead.

### T-B5 / T-B6 / T-B7 / T-D8 — Stage-34 Thm 34-T2.2 applies to every order s>=2 and every graph-universal boxtimes-sound support family (connected or disconnected), every field and blowup: H_f^{Fbar}(G) <= sr_F(T)/b <= sr~_F(T)/b <= rho^theta_F(T)/b; over C H_f^C(G) <= F_theta(T)/b for all theta. On C7 H_f=7/2=3.5 in every field, so F_theta, rho^theta, asymptotic slice rank >=3.5; slice/partition/tensor/flattening ranks >=4. External Mergen collapse preprint is consistent and superseded by the in-repo theorem.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (PRIOR THEOREM APPLICATION; NUMERICAL DIAGNOSTICS CORRECTLY LABELLED)  |  **Auditor:** c7-v-w3
- **Claim:** Stage-34 Thm 34-T2.2 applies to every order s>=2 and every graph-universal boxtimes-sound support family (connected or disconnected), every field and blowup: H_f^{Fbar}(G) <= sr_F(T)/b <= sr~_F(T)/b <= rho^theta_F(T)/b; over C H_f^C(G) <= F_theta(T)/b for all theta. On C7 H_f=7/2=3.5 in every field, so F_theta, rho^theta, asymptotic slice rank >=3.5; slice/partition/tensor/flattening ranks >=4. External Mergen collapse preprint is consistent and superseded by the in-repo theorem.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.json
  - research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md
- **Laws checked:**
  - prior theorem scope
  - numerical entropy lower bounds
  - exact T_cover pinning
- **Proof gaps:**
  - F_theta/slice/support values are inherited from Stage-34; not re-proved here.
  - Mergen preprint external/unverified; unnecessary given Stage-34.
- **Prior-art note:**
  - Stage-34 Thm 34-T2.2; gen1 Thm 9 (Beat-1 claim repaired at s=4 by Stage-34 Beat-2; the all-order Beat-2 theorem is the one relied on).

### T-C5 / T-D5 / T-D6 (main new structural claim) — Every P3-fitting 3-tensor with at least 21 nonzero off-diagonal triples (at most 35 zero off-diagonal triples) admits a coordinate-weight monomial degeneration <4> <=_deg T, hence H(T)>=4 for every degeneration-monotone spectral point. Evidence: 8470 feasible monomial 4-matchings D; E_D=D\diag; minimum hitting set of the 7952 distinct hyperedges E_D has size 36 of 56. Also the simple certificate alpha=(0,-2,-4,-6,2,10,10), beta=gamma=(0,1,2,3,4,4,5) indexed (6,0,1,2,3,4,5) has unique minimisers D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)} and nonnegative exponents on all 63 P3 triples, >=1 off D.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT PROVED FRAGMENT (UNDER THE STATED COORDINATE-WEIGHT MONOMIAL DEGENERATION AND ORDINARY SPECTRAL POINT CLASS)  |  **Auditor:** c7-v-w3
- **Claim:** Every P3-fitting 3-tensor with at least 21 nonzero off-diagonal triples (at most 35 zero off-diagonal triples) admits a coordinate-weight monomial degeneration <4> <=_deg T, hence H(T)>=4 for every degeneration-monotone spectral point. Evidence: 8470 feasible monomial 4-matchings D; E_D=D\diag; minimum hitting set of the 7952 distinct hyperedges E_D has size 36 of 56. Also the simple certificate alpha=(0,-2,-4,-6,2,10,10), beta=gamma=(0,1,2,3,4,4,5) indexed (6,0,1,2,3,4,5) has unique minimisers D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)} and nonnegative exponents on all 63 P3 triples, >=1 off D.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/scripts/p3_degeneration_matchings.py
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/outputs/p3_degeneration_matchings.json
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/minimal_hitting.py
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/minimal_hitting.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.json
- **Laws checked:**
  - completeness of 4-matching enumeration
  - tiling of supports by E_D
  - exact weights/nonnegativity
  - degeneration => H(T)>=4
  - hitting-set optimality
- **Proof gaps:**
  - Enumeration completeness relies on every 4-minimizer coordinate weight factoring as a graph over a 4-subset of centres; checked by reading w4/w5 scripts and independent re-enumeration, not a formal proof.
  - No extension to >4-minimizer weighted leading tensors or non-monomial degenerations.
  - Applies to P3-star support only, not to the 3 maximal 77-support sound families or P4.
- **Prior-art note:**
  - Extends S30-3C.1 beyond the all-ones clique tensor to dense P3-fitting tensors; W1-TENSOR-03 P3 border-subrank frontier narrowed to sparse supports.

### T-D7 / T-C7 (escape locus) — Only sparse supports with >=36 zero off-diagonal triples (<=20 nonzero off-diagonal) can escape the monomial <4> seal. Lead constructed a minimal-escape support O of 20 off-diagonal triples + 7 true diagonal triples whose all-ones tensor has flattening ranks (7,7,7) over all tested fields; Q~ unknown; no H below theta certified.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NARROWING FRAGMENT (NEGATIVE/ESCAPE-LOCUS; NO POSITIVE BOUND BELOW THETA)  |  **Auditor:** c7-v-w3
- **Claim:** Only sparse supports with >=36 zero off-diagonal triples (<=20 nonzero off-diagonal) can escape the monomial <4> seal. Lead constructed a minimal-escape support O of 20 off-diagonal triples + 7 true diagonal triples whose all-ones tensor has flattening ranks (7,7,7) over all tested fields; Q~ unknown; no H below theta certified.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/minimal_hitting.json
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/minimal_hitting.py
- **Laws checked:**
  - hitting set size
  - fitting
  - flattening ranks
  - absence of monomial matching
- **Proof gaps:**
  - Q~ of sparse escape supports is unknown; no certified lower bound beyond Theta(C7) (or 3) and no certified upper below theta.
  - Higher-order P4/P5 patterns not enumerated.
  - 77-support sound families not covered.
- **Prior-art note:**
  - W1-TENSOR-03 / Stage-41 sub-partition-rank gap; consistent with prior frontier.

### T-D3 / S30-certificate-gap — The prior Stage-30 clique certificate fails on general P3-star-fitting tensors: among the 64 selected triples, the non-diagonal triples with exponent sum <=0 that are P3-star-fitting are exactly ONE: (i,j,l)=(3,3,2), tuple (4,5,3), exponent -1 (non-clique); its D7 orbit gives the 14 extra triples. Also 3 of the 4 diagonal selected tuples (1,2,2),(6,6,5),(4,5,4) are not true diagonal.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** The prior Stage-30 clique certificate fails on general P3-star-fitting tensors: among the 64 selected triples, the non-diagonal triples with exponent sum <=0 that are P3-star-fitting are exactly ONE: (i,j,l)=(3,3,2), tuple (4,5,3), exponent -1 (non-clique); its D7 orbit gives the 14 extra triples. Also 3 of the 4 diagonal selected tuples (1,2,2),(6,6,5),(4,5,4) are not true diagonal.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/ADDENDUM_T_FITTING.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.json
- **Laws checked:**
  - exact exponent arithmetic
  - clique vs P3 support membership
  - unique non-clique bad triple
- **Prior-art note:**
  - S30-3C.1 repaired; first explicit failure on P3.

### T-D4 / no universal monomial degeneration — No coordinate-weight monomial <4> <=_deg certificate valid for ALL P3-fitting tensors exists using only the 7 true diagonal triples: exhaustive 2401/2401 vertex 4-tuples LP infeasible; equivalently no D in the 8470 list has 4 true diagonal triples.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (WITHIN THE 4-TERM COORDINATE-WEIGHT DIAGONAL MONOMIAL CLASS)  |  **Auditor:** c7-v-w3
- **Claim:** No coordinate-weight monomial <4> <=_deg certificate valid for ALL P3-fitting tensors exists using only the 7 true diagonal triples: exhaustive 2401/2401 vertex 4-tuples LP infeasible; equivalently no D in the 8470 list has 4 true diagonal triples.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/OBJECT.md
  - runs/phase0/pod_t_tensor/CALIBRATION.md
  - runs/phase0/pod_t_tensor/BLOCKER.md
  - runs/phase0/pod_t_tensor/LEDGER.md
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/find_degen2.py
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/find_degen2.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_adapted_certificates.log
- **Laws checked:**
  - analytic obstruction for true diagonal tuples
  - exhaustive LP infeasibility
  - matching histogram
- **Proof gaps:**
  - Only the 4-term coordinate-weight class is excluded; no general no-go for all border degenerations on P3.
- **Prior-art note:**
  - Strengthens T-D4/T-D5; explains why the escape locus is sparse.

### w4-numerical-rank4 / probe_subrank — Numerical diagnostics: least-squares D4-restriction residuals for T_cover 5.3e-15 and random clique-fitting dense tensors ~1e-9..7e-8 (inconclusive); symmetric rank<=4 fitting search found 'sols 0'; rank4 probes have nonzero diag only at 2 of 7 vertices (not fitting).

- **Pod/source:** T (w4 / lead)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / DIAGNOSTIC FRAGMENTS (NOT PROOFS)  |  **Auditor:** c7-v-w3
- **Claim:** Numerical diagnostics: least-squares D4-restriction residuals for T_cover 5.3e-15 and random clique-fitting dense tensors ~1e-9..7e-8 (inconclusive); symmetric rank<=4 fitting search found 'sols 0'; rank4 probes have nonzero diag only at 2 of 7 vertices (not fitting).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/probe_subrank.py
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/probe_subrank.json
  - runs/phase0/pod_t_tensor/agents/c7-pod-t/scripts/probe_subrank_sparse.py
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/scripts/search_rank4_sym3.py
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/scripts/probe_rank4_sym3.py
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/outputs/rank4_sym3_search.log
  - runs/phase0/pod_t_tensor/agents/c7-t-w4/outputs/_probe_rank4_*.npz
  - runs/phase0/pod_t_tensor/CALIBRATION.md
- **Laws checked:**
  - numerical-only status
  - fitting predicate on saved probes
  - exact rank-444 classification over F2
- **Proof gaps:**
  - No certified Q(T)=3 witness and no certified Q(T)>=4 for all fitting tensors.
- **Prior-art note:**
  - Generic subrank heuristics; w1 found P3 examples with one flattening rank 6 (6-7-7) but no all-mode rank drop; consistent with floor >=4.

### w1-candidates / envelope / entropy — Candidate functionals from arithmetic geometry: cut integral I (>=4 on sound tensors), directional chain, convex-envelope U (phi_U values 4.96 on T_cover, 8.9 on T_star_677, 9.46 on T_clique), entropy identity filter; profile test shows U is strictly supermultiplicative in the model (M2 fails); entropy increases under restriction X<=Y (monotonicity violated).

- **Pod/source:** T (w1)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE DIAGNOSTICS / NO POSITIVE CANDIDATE; ENVELOPE U NOT A VALID SPECTRAL POINT  |  **Auditor:** c7-v-w3
- **Claim:** Candidate functionals from arithmetic geometry: cut integral I (>=4 on sound tensors), directional chain, convex-envelope U (phi_U values 4.96 on T_cover, 8.9 on T_star_677, 9.46 on T_clique), entropy identity filter; profile test shows U is strictly supermultiplicative in the model (M2 fails); entropy increases under restriction X<=Y (monotonicity violated).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/scripts/candidates.py
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/candidates.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/candidates.log
  - runs/phase0/pod_t_tensor/agents/c7-t-w1/outputs/verify_core.log
- **Laws checked:**
  - normalization
  - multiplicativity
  - restriction monotonicity
  - calibration
- **Proof gaps:**
  - phi_U / directional chain / entropy values are floating diagnostics; not used as proofs. Geometric-vs-CVZ code calculation uses floating cut integral but exact ranks/entropies support equality 2.
- **Prior-art note:**
  - Arithmetic tensor geometry s2/A.1; CVZ F_theta; prior entropy-filter diagnostics.

### w5-subrank-F2 / adapted certs / T_cover pinned — w5 verifies: T_clique exact F2 subrank certificate D4<=T_clique (only mod 2); T_cover pinned to value 4 for every spectral point; CVZ entropy lower bounds; adapted P3/K3 monomial certificates valid; S30 P3 gap; no universal monomial degeneration; T_P3_ones F2 certificate found; alpha(C7^2)=10 witness independent (upper bound from clique cover only 14).

- **Pod/source:** T (w5)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED FRAGMENTS  |  **Auditor:** c7-v-w3
- **Claim:** w5 verifies: T_clique exact F2 subrank certificate D4<=T_clique (only mod 2); T_cover pinned to value 4 for every spectral point; CVZ entropy lower bounds; adapted P3/K3 monomial certificates valid; S30 P3 gap; no universal monomial degeneration; T_P3_ones F2 certificate found; alpha(C7^2)=10 witness independent (upper bound from clique cover only 14).
- **Evidence files:**
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_obstruction.log
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/adapted_certificates.json
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/verify_adapted_certificates.log
  - runs/phase0/pod_t_tensor/agents/c7-t-w5/outputs/certificate_supports_audit.json
- **Laws checked:**
  - exact restriction mod2
  - exact GL-equivalence
  - monomial certificate validity
  - witness independence
- **Proof gaps:**
  - P3_ones F2 subrank certificate reported in log but matrices not independently re-verified here; dense monomial certificate already seals T_P3_ones at >=4, so immaterial.
- **Prior-art note:**
  - T_cover pinning supersedes prior [3.396,4]; exact F2 subranks new diagnostic.

### L-01 — Versioned block products: if W is independent in the looped conflict graph strong power H_A^{box N}, then C_W(A) is a code in C7^{box mN} and |C_W(A)| = sum_{w in W} prod_j |A_{w_j}|.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w4
- **Claim:** Versioned block products: if W is independent in the looped conflict graph strong power H_A^{box N}, then C_W(A) is a code in C7^{box mN} and |C_W(A)| = sum_{w in W} prod_j |A_{w_j}|.
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Def 1.1-1.3, Lemma 1.3)
  - runs/phase0/pod_l_lower/BLOCKER.md
- **Laws checked:**
  - independent-set separation: same-word coordinate -> version independent; different words -> a coordinate with A_a perp A_b
  - size: distinct rows give disjoint Cartesian products; formula is preprint eq.(2)
- **Exact checks / receipts:**
  - read proof; definitions and direction checked. Matches rowdep preprint Lemma 2.1 / eq.(2); no arithmetic claim.
- **Proof gaps:**
  - none for Lemma 1.3. Note A_a perp A_a is false for nonempty independent A_a because x~x; the paper convention is handled correctly by W independent distinct rows.
- **Prior-art note:**
  - Abdul-Hadi preprint Lemma 2.1/eq.(2); the VBP abstraction is a repackaging, not a new construction.

### L-02 — Renormalization monotonicity: if B is built from A-row codes at width mN, then R_{mN}(B) <= R_m(A).

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID / PROVED FRAGMENT (WITH MINOR OVERCLAIM IN ITS STATED EQUALITY CONSEQUENCE)  |  **Auditor:** c7-v-w4
- **Claim:** Renormalization monotonicity: if B is built from A-row codes at width mN, then R_{mN}(B) <= R_m(A).
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Lemma 2.1)
  - runs/phase0/pod_l_lower/members/c7-pod-l/README.md
- **Laws checked:**
  - expansion of C_W(B) into concatenations of rows of A
  - independence of concatenated rows follows from outer independence and each W_b independent
  - weight product sums match; root/sup bookkeeping
- **Exact checks / receipts:**
  - proof checked line by line; valid. Consequence 'iterated re-encoding cannot increase rate' valid (only <=).
- **Proof gaps:**
  - The text also asserts 'lim_k R^(k) = R_m0(A0)'. Only R^(k+1) <= R^(k) <= R_m0(A0) is proved; equality needs the (unproved) equality case at every step. 'Renormalization invariance' should read non-increase. No numerical test needed.
- **Prior-art note:**
  - Elementary consequence of the rowdep union-of-products grammar; not a new mechanism.

### L-03 — Row-multiplicity ceiling: if all |A_a| <= rho^m then rate <= rho*|W_N|^{1/(mN)}. For the 700-coordinate 22001-row layout with largest block rate rho_side=3.2585882880711665 the ceiling is 3.305468184792 < theta; reaching theta needs >= (theta/rho_side)^700 ~ 289954 rows (13.18x the actual 22001).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT  |  **Auditor:** c7-v-w4
- **Claim:** Row-multiplicity ceiling: if all |A_a| <= rho^m then rate <= rho*|W_N|^{1/(mN)}. For the 700-coordinate 22001-row layout with largest block rate rho_side=3.2585882880711665 the ceiling is 3.305468184792 < theta; reaching theta needs >= (theta/rho_side)^700 ~ 289954 rows (13.18x the actual 22001).
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Lemma 2.2)
  - runs/phase0/pod_l_lower/members/c7-l-w1/outputs/rate_ceiling.txt
  - runs/phase0/pod_l_lower/members/c7-l-w1/outputs/ordinary_width_bound.txt
- **Laws checked:**
  - elementary bound sum_w prod |A| <= |W| rho^{mN}
  - mN=700, |W|<=22001
  - root arithmetic
- **Exact checks / receipts:**
  - Independently recomputed: exp(ln(22001)/700)=1.014386566; rho_side*that=3.305468185 < theta=3.317667207; (theta/rho_side)^700=289954.28; with 367^{1/5}=3.2578659668 ceiling 3.304735472 and threshold 338629.7. All match w1 output. theta^700/M=274642.39 consistent.
- **Proof gaps:**
  - The ceiling is a true bound on any layout with that row budget and max block rate; it is NOT a proof that no other growing-row/layout family reaches theta. The actual top-level tokens of the preprint layout include non-ordinary mixed tokens; w1 explicitly says the finite mixed-token verification needs the absent ancillary nodes/representations table, so the strict ceiling for the actual published layout is conditional on that finite check.
- **Prior-art note:**
  - Row-budget inequality is elementary; numerical layout values are read from the external rowdep report/scratch/rowdep.txt (not independently re-certified).

### L-04 — theta(C7) = 7cos(pi/7)/(1+cos(pi/7)) is the unique root >7/3 of p(x)=x^3+7x^2-49x+49; it has a real conjugate in (-12,-11) with modulus >11>theta, hence is not a Perron number and is not the spectral radius of any nonnegative integer/rational matrix. No finite-state linear integer transfer tower can have rate theta. Also theta^d irrational for all d; floor(theta^d) for d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (WITH A MINOR FALSE INEQUALITY AND SCOPE CAVEAT)  |  **Auditor:** c7-v-w4
- **Claim:** theta(C7) = 7cos(pi/7)/(1+cos(pi/7)) is the unique root >7/3 of p(x)=x^3+7x^2-49x+49; it has a real conjugate in (-12,-11) with modulus >11>theta, hence is not a Perron number and is not the spectral radius of any nonnegative integer/rational matrix. No finite-state linear integer transfer tower can have rate theta. Also theta^d irrational for all d; floor(theta^d) for d<=10 = 3,11,36,121,401,1333,4424,14677,48696,161557.
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Prop 3.3, Lemma 3.4)
  - runs/phase0/pod_l_lower/members/c7-l-w3/README.md
  - runs/phase0/pod_l_lower/members/c7-l-w4/outputs/theta_exact_brackets.json
- **Laws checked:**
  - p irreducible over Q (no rational roots +-1,+-7,+-49)
  - root intervals: p(-12)<0<p(-11), p(1)>0>p(2)
  - Perron number definition (algebraic integer dominating all conjugates in modulus)
  - floor theta^d computed by exact integer comparison
  - irrationality -> alpha_d <= floor(theta^d) < theta^d
- **Exact checks / receipts:**
  - Independently confirmed: Decimal theta=3.317667207394095392733208298072381371461931021996677379180551322...; floor(theta^d), d=1..10, reproduced exactly [3,11,36,121,401,1333,4424,14677,48696,161557]; p(3.317667...)=0 to 90 digits; cubic has no rational root; roots sum -7, product -49.
- **Proof gaps:**
  - Lemma 3.4 writes 'floor(theta^d) <= theta^d - 1'; this is FALSE (d=1: 3 > 2.317...). Correct: floor(theta^d) < theta^d (since irrational). The Perron argument rules out finite-state nonnegative integer/rational LINEAR transfer towers only; growing-state, nonlinear or non-integer-weight recursions are not excluded (the text says so).
- **Prior-art note:**
  - theta multiplicativity/irrationality and theta-tight dual structure are in the prior record; Perron obstruction to finite-state integer towers appears to be a new elementary observation, not a capacity result.

### L-05 — Definition 1.5: TH(H)={x>=0: exists M>=0, M_aa=x_a, M_ab=0 for ab in E(H)}; theta_w(H)=max{sum w_a x_a : x in TH(H)}; R_m(A) <= theta_w(H_A)^{1/m}; if theta_w(H_A)^{1/m}<theta then A is ruled out.

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** UNSUPPORTED / OVERCLAIM AS WRITTEN (FIXABLE DEFINITIONAL DEFECT)  |  **Auditor:** c7-v-w4
- **Claim:** Definition 1.5: TH(H)={x>=0: exists M>=0, M_aa=x_a, M_ab=0 for ab in E(H)}; theta_w(H)=max{sum w_a x_a : x in TH(H)}; R_m(A) <= theta_w(H_A)^{1/m}; if theta_w(H_A)^{1/m}<theta then A is ruled out.
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Def 1.5, B7)
  - runs/phase0/pod_l_lower/CALIBRATION.md (B7 note)
- **Laws checked:**
  - boundedness/normalization of a theta body
  - weighted theta inequality R(H,w) <= theta_w(H)
  - monotonicity of theta body under inclusion
- **Exact checks / receipts:**
  - As written TH(H) is a cone: if (M,x) is feasible then (lambda M, lambda x) is feasible for every lambda>0. With positive weights w_a, max sum w_a x_a = +infinity. For example H=C7: x=(1,1,...,1) is feasible via M=J PSD with diag 1 and edge entries 1 (not zero)...; more directly scale any feasible M. Therefore theta_w as defined is not finite and B7's screen is vacuous.
- **Proof gaps:**
  - Missing normalization 0<=x_a<=1 (equivalently M_aa<=1 / the standard theta body with orthogonality on edges of H). With x in [0,1]^s the standard weighted theta body bound is valid (integer weights = blow-up with stable sets; theta multiplicative under strong powers), so B7 is repairable. No weighted-theta SDP value is used in any positive proof in Pod L; only the screen is affected.
- **Prior-art note:**
  - Standard Lovasz theta body/weighted theta; the omission is a definitional bug, not a mathematical obstruction.

### L-06 — Single missing lemma L*: exists m>=1 and a width-m block system A with R_m(A)=theta; 'or, equivalently, a sequence A^(k) at widths m_k with R_{m_k}(A^(k))->theta'. Claimed equivalence with the equality branch Theta(C7)=theta.

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL / OPEN (DEFINITIONAL QUANTIFIER OVERCLAIM)  |  **Auditor:** c7-v-w4
- **Claim:** Single missing lemma L*: exists m>=1 and a width-m block system A with R_m(A)=theta; 'or, equivalently, a sequence A^(k) at widths m_k with R_{m_k}(A^(k))->theta'. Claimed equivalence with the equality branch Theta(C7)=theta.
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md (Lemma L*, Sec 4)
  - runs/phase0/pod_l_lower/BLOCKER.md
- **Laws checked:**
  - R_m(A) <= Theta(C7) (every C_W(A) is a code in C7^{mN})
  - sup_{m,A} R_m(A)=Theta(C7) via singleton-symbol system m=1,s=7,A_a={a}
  - quantifier check: fixed m vs growing m_k
- **Exact checks / receipts:**
  - sup_{m,A} R_m(A)=Theta(C7) is correct (m=1 singletons give R_1=Theta; all R_m<=Theta). The 'sequence at widths m_k' form is immediate from any sequence of codes with |C_k|^{1/n_k}->theta; it is literally equivalent to Theta=theta and adds no lemma. Fixed-m existence is strictly stronger and not implied by Theta=theta.
- **Proof gaps:**
  - The main 'equivalence' is not an equivalence: the sequence form is tautological, the fixed-m form is an extra strong compactness/attainment conjecture. No candidate (m,A) with R_m(A)=theta is exhibited; no finite code is claimed as a capacity proof (honest). Rephrase: either find a fixed-m block system with R_m(A)=theta (strong), or prove Theta=theta (equivalent to the sequence form).
- **Prior-art note:**
  - Reformulates the row-dependent-substitution architecture (Abdul-Hadi); no new all-n construction.

### L-07 — Exact calibration: theta bracket/floors; alpha(C7)=3, alpha(C7^2)=10 (MILP), alpha(C7^3)>=33 witness; C5 pentagon alpha(C5^2)=5=theta(C5)^2; known lower records table; theta/B etc.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID (CALIBRATION; MINOR ERRATA ONLY)  |  **Auditor:** c7-v-w4
- **Claim:** Exact calibration: theta bracket/floors; alpha(C7)=3, alpha(C7^2)=10 (MILP), alpha(C7^3)>=33 witness; C5 pentagon alpha(C5^2)=5=theta(C5)^2; known lower records table; theta/B etc.
- **Evidence files:**
  - runs/phase0/pod_l_lower/CALIBRATION.md
  - runs/phase0/pod_l_lower/members/c7-pod-l/outputs/lead_analysis.json
  - runs/phase0/pod_l_lower/members/c7-l-w4/outputs/exact_small_powers.json
- **Laws checked:**
  - exact zero-conflict test for every displayed witness
  - independent exact alpha values
- **Exact checks / receipts:**
  - Independently verified: theta 90-digit value; floor table; C7^2 witness (10 words, 0 conflicts, exact MILP optimum 10 by HiGHS); C7^3 33-word witness (528 pairs, 0 conflicts, rate 3.20753433<theta; upper bound <=33 cited from read-only Lean/Cited literature, not re-run); alpha(C5)=2, alpha(C5^2)=5, alpha(C5^3)=10 by MILP; C5 pentagon witness; C5^4=25 by product witness + theta(C5)^4=25 (not MILP).
- **Proof gaps:**
  - Minor errata found: BLOCKER/CALIBRATION say the d=10 deficit is 26794; correct 161557-134753=26804. CALIBRATION renders the 30-digit bracket interval as ...0953744..0953745; the exact integers give ...095392733208298072..073. Neither affects any result. alpha(C7^3) upper bound is cited (Lean), not independently recomputed here or by w4; our MILP for C7^3 was killed after >5 min.
- **Prior-art note:**
  - All small alpha values and theta are prior record (Baumert et al., Lean SmallPowers/AlphaC7Cube); no corridor change.

### L-08 — Structural constraints P1-P13: separation-pair bound w_a+w_b<=alpha_m; no single-version tightness; edgeless conflict graph reduces to union code; row-multiplicity ceiling; Perron obstruction; weighted theta screen; homomorphism non-monotonicity examples (C5->C3, K2->C5).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (ONE NON-REFUTING EXAMPLE; MINOR TYPOS)  |  **Auditor:** c7-v-w4
- **Claim:** Structural constraints P1-P13: separation-pair bound w_a+w_b<=alpha_m; no single-version tightness; edgeless conflict graph reduces to union code; row-multiplicity ceiling; Perron obstruction; weighted theta screen; homomorphism non-monotonicity examples (C5->C3, K2->C5).
- **Evidence files:**
  - runs/phase0/pod_l_lower/BLOCKER.md (P1-P13, Sec 3)
  - runs/phase0/pod_l_lower/CALIBRATION.md
- **Laws checked:**
  - T=P2: A_a,A_b disjoint independent and separated -> union is independent -> w_a+w_b<=alpha_m
  - P1,P3: valid
  - hom-monotonicity: tested claimed counterexamples
- **Exact checks / receipts:**
  - P2/P1/P3 valid. C5->C3: Theta(C5)=sqrt5>1=Theta(C3) is a genuine refutation of homomorphism monotonicity. K2->C5 is NOT a counterexample: Theta(K2)=1<sqrt5=Theta(C5) (consistent). All stated record numbers checked where reproduced above.
- **Proof gaps:**
  - Only C5->C3 refutes homomorphism monotonicity; drop or replace K2->C5. No proof of any strict bound below theta; status open is honest.
- **Prior-art note:**
  - Homomorphism non-monotonicity of Shannon capacity is standard; P2-P13 assemble known facts.

### L-09 — Row-budget theorem and strict ceilings for fixed-row-budget/fixed-layout iteration classes; ordinary (seed+flip) algebra: |N|=E_k=(367^k+277^k)/2, |A|+|D|=R_k=(367^k-277^k)/2; balanced-doubling rate 3.2586275363; universal bound 3.2923503905; exact componentwise DP upper bound 3.2613769999 for widths k<=35; iterated ceilings 3.3050750939 (from 367^{1/5}) and 3.2591757598 (from rowdep rate).

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID FRAGMENT / CONDITIONAL FOR THE ACTUAL PAPER LAYOUT  |  **Auditor:** c7-v-w4
- **Claim:** Row-budget theorem and strict ceilings for fixed-row-budget/fixed-layout iteration classes; ordinary (seed+flip) algebra: |N|=E_k=(367^k+277^k)/2, |A|+|D|=R_k=(367^k-277^k)/2; balanced-doubling rate 3.2586275363; universal bound 3.2923503905; exact componentwise DP upper bound 3.2613769999 for widths k<=35; iterated ceilings 3.3050750939 (from 367^{1/5}) and 3.2591757598 (from rowdep rate).
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase0/pod_l_lower/members/c7-l-w1/outputs/{rate_ceiling,ordinary_B_rate,ordinary_width_bound,tropical_perron,algebra_check}.txt
- **Laws checked:**
  - row-budget inequality |C|<=N rho^L valid
  - recurrence limsup R_t<=R_0 M^{1/(L0(k-1))} valid
  - ordinary recursion checked against algebra_check for k=1..12
  - universal scalar recursion c->c^2+4/45: log(c_t)/2^t converges even though c_t diverges, giving a valid loose upper rate 3.29235
  - componentwise max DP: F monotone, so MV[k] upper bounds every ordinary tree at width k
- **Exact checks / receipts:**
  - Verified ordinary formulas N=E_k, A+D=R_k against table k=1..12; verified all quoted ceilings arithmetically (22001^{1/700}=1.014386566; 3.258588288*that=3.305468185; 3.2613769999*1.014386566=3.308297; iterated numbers match). mincut/price values k=3..9 recomputed exactly: lambda_k=(R_k-Q_k)/(J_k-367^k)=18.874600933, 15.878019254, 13.653242003, 11.988526214, 10.784139859, 9.878355681, 9.145763892 (paper values match to printed digits).
- **Proof gaps:**
  - No positive all-n rate result. The strict ceiling for the actual 700-code layout needs the top-level mixed-token block-rate verification against rho_theta=3.2706142977; w1 says the ancillary nodes/representations tables were not supplied, so that finite check is NOT done. The row-budget ceiling applies only to fixed row budget/fixed grammar towers. 'limsup R_t<=...' fine; 'no fixed-layout tower reaches theta' true under the stated fixed-M, fixed k assumptions.
- **Prior-art note:**
  - Ordinary algebra/side tables and row-dependent substitution are from the external rowdep preprint; w1 only re-derives and adds a simple row-budget ceiling.

### L-10 — Linear/dissociated arithmetic family: L_n=max dim F7-subspace avoiding {-1,0,1}^n minus {0} = n - min{m: D_7(m)>=n}; D_7(m)>=floor(5m/2) all m; D_7(m)<=floor(2.606193906...m) via Lovasz theta; exact values 2,5,7,10,(12..13),15,17..18,20; 3/5<=R_lin<=log_7 theta=0.6162986961; n=5 kernel code 343 words; Conjecture C D_7(m)=floor(5m/2) => rate 7^{3/5}=3.21409585.

- **Pod/source:** L  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID / PROVED FRAGMENT; PRIOR-ART DUPLICATE  |  **Auditor:** c7-v-w4
- **Claim:** Linear/dissociated arithmetic family: L_n=max dim F7-subspace avoiding {-1,0,1}^n minus {0} = n - min{m: D_7(m)>=n}; D_7(m)>=floor(5m/2) all m; D_7(m)<=floor(2.606193906...m) via Lovasz theta; exact values 2,5,7,10,(12..13),15,17..18,20; 3/5<=R_lin<=log_7 theta=0.6162986961; n=5 kernel code 343 words; Conjecture C D_7(m)=floor(5m/2) => rate 7^{3/5}=3.21409585.
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase0/pod_l_lower/members/c7-l-w2/outputs/verification.json
- **Laws checked:**
  - dissociated <-> no nonzero {-1,0,1} relation
  - ker parity-check dimension n-m and H cap B={0}
  - counting 2^n<=7^m
  - Lovasz bound 7^{n-m}<=alpha(C7^n)<=theta^n gives D_7(m)<=m/(1-log_7 theta)
- **Exact checks / receipts:**
  - Independently verified: [1,7,9,11,22] is a dissociated 5-set in F7^2; bitset DFS finds no 6-set containing e0,e1 (consistent with D_7(2)=5, since any spanning dissociated set has a basis; D_7(1)=2 by brute force); M=[[1,0,2,4,1],[0,1,1,1,3]] columns dissociated, kernel has 343 words, 0 box hits, 58653/58653 pairs 0 conflicts; 7^{3/5}=3.2140958497; log_7 theta=0.6162986960946102; threshold coefficient 1/(1-log_7 theta)=2.606193906097782; lower density floor(5m/2)/m -> 2.5.
- **Proof gaps:**
  - Conjecture C (D_7(m)=floor(5m/2)) is open; first open D_7(5) in {12,13} (= edge-free [13,8]_7 question). Reaching theta requires density delta>=2.606193906 (not 2.60655 as in lead relay); the proved construction reaches only 2.5, gap 0.10619; counting alone gives 2.807. No route to theta is new or proved. Note the lead's 2.60655 is a numerical slip; use 2.606193906.
- **Prior-art note:**
  - Essentially identical to the 2026-12-16 Socratic Step-19 linear thread (research/06_socratic_steps/socratic_step19_blackboard/blackboard/L1_linear_state.md, WORKING_STATE_HISTORY lines 290-295): D_pm(Z7^r)=floor(5r/2)+1 iff max dissociated size floor(5r/2) for r=1,2,3,4,6,8; theta upper 2.606r; Conjecture L; [13,8]_7 open; Theta_lin=7^{3/5}. w2's README does not cite this prior art. Not a refutation, but not new.

### L-11 — Exact n=1 theta primal/dual; Theorem 2.1 explicit extremal dual M_n for all strong powers with kernel {0} union {a: some |a_i|=3} (dim 7^n-5^n+1); Theorem 3.1 defect identity (1/7^n) sum_{a in B0 minus {0}} muhat_n(a)|hat 1_S(a)|^2 = |S|(theta^n-|S|) and star-bounds; equality architecture corollaries (a),(c).

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID / PROVED FRAGMENT FOR THETA STRUCTURE + DEFECT IDENTITY; UNSUPPORTED / OVERCLAIM FOR COROLLARIES (A) AND (C) AS STATED  |  **Auditor:** c7-v-w4
- **Claim:** Exact n=1 theta primal/dual; Theorem 2.1 explicit extremal dual M_n for all strong powers with kernel {0} union {a: some |a_i|=3} (dim 7^n-5^n+1); Theorem 3.1 defect identity (1/7^n) sum_{a in B0 minus {0}} muhat_n(a)|hat 1_S(a)|^2 = |S|(theta^n-|S|) and star-bounds; equality architecture corollaries (a),(c).
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w3/README.md
  - runs/phase0/pod_l_lower/members/c7-l-w3/outputs/{theta_exact,dual_spectrum,dual_structure_theorem,calibration,face_rigidity,mechanism_lp}.json
- **Laws checked:**
  - dual feasibility M_n=theta^n I-J+Y_n, Y_n zero-diag edge-supported, eigenvalues prod w(a_i)-7^n delta_{a,0}
  - alpha, beta eigenvalues of M*
  - X* circulant first row f, eigenvalues theta/7, 1/2-theta/14, 0
  - defect identity via 1_S^T M_n 1_S=theta^n|S|-|S|^2 (independence kills Y_n)
  - monotone/concave inequality manipulations for (a),(c)
- **Exact checks / receipts:**
  - Formulas independently checked: M*=theta I-J+yA(C7), y=(7-theta)/2; eigenvalues alpha=theta+(7-theta)cos(2pi/7)=5.613564..., beta=theta+(7-theta)cos(4pi/7)=2.498271..., zeros on modes {0,+-3}; X* row sums theta/7, circulant eigenvalues match. M_n eigenvalues prod_i w(a_i)-7^n delta_{a,0}, w=(7,alpha,beta,0); zero set and min positive beta^n, max 7^{n-1}alpha verified. Defect identity algebra valid; resulting bounds (theta/alpha)(theta/7)^{n-1} delta_n <= phi_n <= (theta/beta)^n delta_n verified. Numeric calibrations phi_1=0.09058, phi_2=0.06746 consistent with bounds 0.05659/0.12715 and 0.02562/0.16133.
- **Proof gaps:**
  - (a) writes phi_n(S_n) <= (theta/beta)^n delta_n -> 0 from delta_n->0; false without exponential rate on delta_n (theta/beta=1.328>1). A correct converse needs phi_n=o((theta/7)^n) (theta/7=0.47395), not o((theta/alpha)^n) (theta/alpha=0.59099) as written. (c) needs a uniform lower bound decaying slower than (theta/beta)^n to contradict near-extremal sets; c decaying like (theta/alpha)^n is insufficient. (d) frac(theta^n) tiny examples not recomputed; (e) theta multiplicative statement is standard. No strict bound proved.
- **Prior-art note:**
  - theta dual kernel/dim 7^n-5^n+1 (u1 face), DNN dual theta^d-tight, and defect/Fourier identities are prior record (2026-12-18 u1 Rényi-2/stress tests, A41 etc.). No new mechanism.

### L-12 — Transfer laws: (1) subgraph (not necessarily induced) H subset G => alpha(H^{box m})<=alpha(G^{box m}), Theta(H)<=Theta(G); (2) surjective homomorphism quotient transfer; (3) strong product supermultiplicativity. Quotient/gauge results; Appendix-A 362 sharp for prescribed phases; phase-averaged rounding bound (N-E)^{1/d} (table max 3.225373); Delsarte LP=theta^n.

- **Pod/source:** L  |  **Verdict class:** **MIXED**  |  **Raw verdict:** MIXED: REFUTED FOR TRANSFER LAW (1) AND FOR 'ANY SUBGRAPH TRANSFER NEVER EXCEEDS THETA(C7)'; VALID FRAGMENT FOR SURJECTIVE QUOTIENT, STRONG PRODUCT, QUOTIENT COMPUTATIONS, 362/105 WITNESSES, AVERAGING THEOREM; UNSUPPORTED MINOR OVERCLAIM ON 'MAXIMUM TRANSLATION-INVARIANT CODE'.  |  **Auditor:** c7-v-w4
- **Claim:** Transfer laws: (1) subgraph (not necessarily induced) H subset G => alpha(H^{box m})<=alpha(G^{box m}), Theta(H)<=Theta(G); (2) surjective homomorphism quotient transfer; (3) strong product supermultiplicativity. Quotient/gauge results; Appendix-A 362 sharp for prescribed phases; phase-averaged rounding bound (N-E)^{1/d} (table max 3.225373); Delsarte LP=theta^n.
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w5/README.md (Sec 1-3)
  - runs/phase0/pod_l_lower/members/c7-l-w5/scripts/{quotient_codes,circular_rounding,averaging_scan,lp_delsarte}.py
- **Laws checked:**
  - non-induced subgraph direction
  - surjective homomorphism preimage of independent set is independent and >=|I|
  - averaging probability formula p_i(t) and E(d,N)=sum_{t=1}^{N-1}(N-t) prod p_i(t)
  - exact zero-conflict for listed codes
- **Exact checks / receipts:**
  - Independently verified with check_witness: 105-word union-of-cosets code in C7^4 (0 conflicts, rate 3.201085873) and 362-word code in C7^5 (0 conflicts, rate 3.248940172<367^{1/5}); Delsarte LP values at n=1..5 from w5 output are theta^n to solver precision (no independent LP rerun). Averaging formula derived and checked logically; reported values not rerun.
- **Proof gaps:**
  - Law (1) is false as stated: non-induced subgraph has fewer edges, so independent sets of H need not be independent in G. Exact counterexample: H=two isolated vertices (edgeless on 2 vertices) is a non-induced subgraph of K2; alpha(H)=2>1=alpha(K2), Theta(H)=2>1=Theta(K2). It is true only for INDUCED subgraphs. Also the claimed general 'f monotone decreasing under graph homomorphisms' is false: K2->C5 is a homomorphism, f(K2)=1<sqrt5=f(C5) for the Lovasz point (and Theta(K2)=1<Theta(C5)). The W32.3 window is a recorded prior fact, but its one-line derivation in w5 via hom-monotonicity is not valid and should be replaced. 'Maximum translation-invariant code in C7^4 is 105' is false if H={0} is allowed (any 108-code is translation-invariant); should say maximum over NONTRIVIAL subgroups H with H cap B={0}.
- **Prior-art note:**
  - Appendix A/circular rounding is the external rowdep preprint; quotient/Delsarte/gauge negative results align with prior record; the averaging bound (max 3.225) is elementary and weaker than certified 3.25884.

### L-13 — Exact calibration lab: alpha(C7)=3 (7 max sets, 0 of size 4), alpha(C7^2)=10 (1061-node max-clique and Bron-Kerbosch 980 max sets), alpha(C7^3)>=33 explicit witness with 528 pairs 0 conflicts (upper <=33 cited Lean/literature), C5 exact, theta brackets 90d, weight-rule toy checks (784 products etc.).

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (CALIBRATION)  |  **Auditor:** c7-v-w4
- **Claim:** Exact calibration lab: alpha(C7)=3 (7 max sets, 0 of size 4), alpha(C7^2)=10 (1061-node max-clique and Bron-Kerbosch 980 max sets), alpha(C7^3)>=33 explicit witness with 528 pairs 0 conflicts (upper <=33 cited Lean/literature), C5 exact, theta brackets 90d, weight-rule toy checks (784 products etc.).
- **Evidence files:**
  - runs/phase0/pod_l_lower/members/c7-l-w4/README.md
  - runs/phase0/pod_l_lower/members/c7-l-w4/outputs/exact_small_powers.json
  - runs/phase0/pod_l_lower/members/c7-l-w4/outputs/theta_exact_brackets.json
- **Laws checked:**
  - exact zero-conflict on witness words
  - bracket arithmetic
  - weight rule 2 toy identity
- **Exact checks / receipts:**
  - Independently ran my exact checker on the C7^2 witnesses and the C7^3 33-word witness: 0 conflicts (45/45 pairs and 528/528 pairs), alpha(C7^2)=10 also confirmed by my HiGHS MILP; floors/theta confirmed; C7^3 rate 3.20753433<theta. C7^3 upper bound only cited (Lean theorem present read-only).
- **Proof gaps:**
  - C7^3 upper bound not recomputed by w4 nor by me; no new all-n claim. Weight-rule toy checks are reported from their script, not rerun by me.
- **Prior-art note:**
  - alpha(C7^n) n<=3 = 3,10,33 are classical (Baumert et al. 1971) and Lean-proved in repo; no new result.

### E-01 — Calibration constants: theta(C7)=7cos/(1+cos)=3.3176672073940954...; u1=1/(2cos(pi/7)); m1(3/5)=31/101 on support {0,1,2,3,5}; weighted C5 q=(359,19,8,8,348): alpha_w=367, alpha_w^2=134753, theta_w=367.5885577389; G27 alpha=6, theta(G27)=9, Theta(G27)<=7; alpha(C7)=3, alpha(C7^2)=10; W32.3 window.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / CALIBRATION (SDP VALUES NUMERICAL)  |  **Auditor:** c7-v-w4
- **Claim:** Calibration constants: theta(C7)=7cos/(1+cos)=3.3176672073940954...; u1=1/(2cos(pi/7)); m1(3/5)=31/101 on support {0,1,2,3,5}; weighted C5 q=(359,19,8,8,348): alpha_w=367, alpha_w^2=134753, theta_w=367.5885577389; G27 alpha=6, theta(G27)=9, Theta(G27)<=7; alpha(C7)=3, alpha(C7^2)=10; W32.3 window.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/README.md
  - runs/phase0/pod_e_entropy/members/c7-pod-e/scripts/lead_constants.py
  - runs/phase0/pod_e_entropy/members/c7-e-w5/outputs/calibration_report.txt
- **Laws checked:**
  - exact support enumeration KKT
  - exact integer/weighted MIS arithmetic
  - G27 SRG(27,10,1,5) identities and exact alpha by two solvers
  - SDP theta values
- **Exact checks / receipts:**
  - Independently re-derived m1(3/5)=31/101 over all 127 supports with Fractions: unique min, support {0,1,2,3,5}, p=(25,10,10,25,0,31,0)/101, all 15 stationary supports enumerated; matches exactly. alpha_w=367, alpha_w^2=134753, sum(q)=742, best affine pair weight 250474 confirmed. theta 90-digit value and polynomial sign confirmed. alpha(C7)=3, alpha(C7^2)=10, alpha(C5)=2, alpha(C5^2)=5, alpha(G27)=6 by my MILP; theta SDP: C7 3.31766720742, G27 9.0000000009. theta_w/λ(C5,p*) are w5 SDP numerics (residuals recorded; reproduced to 3e-11 vs record), not exact arithmetic. G27 alpha=6 is correct (task prompt's 7 is a typo).
- **Proof gaps:**
  - theta_w and lambda(C5,p*) are floating SDP values, not certified exact; they match prior record brackets. No strict bound claimed.
- **Prior-art note:**
  - All constants are prior record (W-01 weighted C5, grand-blackboard calibration suite, ROUND4_FOLLOWUP); independent recheck adds no new theorem.

### E-02 — Mixed-LM superadditive envelope: M_{d,k}=L_{u1}^{tensor(d-k)} tensor Q_{C7}^{tensor k}, Psi_{d,k}=1/min_p p^T M_{d,k}p. Then Psi_{d1+d2,k1+k2} >= Psi_{d1,k1}Psi_{d2,k2}; Theta_mix(theta)=lim_{k/d->theta} Psi_{d,k}^{1/d}=sup_d Psi_{d,theta d}^{1/d} for rational theta; f(theta)=log Theta_mix is concave on [0,1], f(0)=log theta, f(1)=log Theta; tensor floor Psi_{d,k}>=theta^{d-k} alpha_k gives f(theta)>=(1-theta)log theta + theta log Theta.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PROOF FRAGMENT  |  **Auditor:** c7-v-w4
- **Claim:** Mixed-LM superadditive envelope: M_{d,k}=L_{u1}^{tensor(d-k)} tensor Q_{C7}^{tensor k}, Psi_{d,k}=1/min_p p^T M_{d,k}p. Then Psi_{d1+d2,k1+k2} >= Psi_{d1,k1}Psi_{d2,k2}; Theta_mix(theta)=lim_{k/d->theta} Psi_{d,k}^{1/d}=sup_d Psi_{d,theta d}^{1/d} for rational theta; f(theta)=log Theta_mix is concave on [0,1], f(0)=log theta, f(1)=log Theta; tensor floor Psi_{d,k}>=theta^{d-k} alpha_k gives f(theta)>=(1-theta)log theta + theta log Theta.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/README.md (Lead-level structural findings)
  - runs/phase0/pod_e_entropy/members/c7-pod-e/submission.json
- **Laws checked:**
  - product-distribution test p=q tensor r: p^T(M1 tensor M2)p=(q^T M1 q)(r^T M2 r) => min<=product => Psi>=product
  - Fekete superadditive limit along a ray
  - concavity of f via combining sequences (d1,k1)+(d2,k2)
  - tensor floor from separate minima
  - endpoint values Psi_{d,0}=theta^d, Psi_{d,d}=alpha_d
- **Exact checks / receipts:**
  - Algebra and directions verified: supermultiplicativity correct; f concave and endpoint values correct; chord lower bound correct. Psi_{2,0}=theta^2=11.0069157, Psi_{2,2}=alpha_2=10, and the two recorded slopes -0.053435,-0.042503 match ln(Psi_{2,1}/Psi_{2,0}), ln(Psi_{2,2}/Psi_{2,1}); Psi_{3,2}=30+theta=33.317667 and Psi_{3,3}=33 are consistent with d=3 slopes. No strict bound on Theta(C7) obtained.
- **Proof gaps:**
  - The equality 'lim_{k/d->theta} Psi^{1/d}=sup_d along the exact ray' needs monotonicity of k->Psi_{d,k} (or a definition restricting the limit to the ray); supermultiplicativity alone proves Fekete along rational rays, not along arbitrary k/d->theta. Also f is a log of a limit; no strict-gap lever: it is a reformulation, not an upper bound below theta. Endpoint f(1)=log Theta uses the unknown Theta; so not computable.
- **Prior-art note:**
  - Mixed Lovasz-Motzkin family and Psi_{d,k} values (Psi_{2,1}=10.4341959791, Psi^infty=7+theta, etc.) are prior cycle20/21 record; superadditivity/concavity is a clean reformulation, not a new bound.

### E-03 — Conditional affineness obstruction for Track M: if k->log Psi_{d,k} is discretely convex for every d, then log Psi_{d,k}<=(d-k)log theta+(k/d)log alpha_d, hence f(theta)<=(1-theta)log theta+theta log Theta, so Theta_mix(theta)=theta^{1-theta}Theta(C7)^theta (Track M gives no strict-gap lever beyond Theta itself). Numerics d=2,3,4 slopes increasing.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL (FINITE-LEVEL NUMERICS ONLY; NO STRICT UPPER BOUND)  |  **Auditor:** c7-v-w4
- **Claim:** Conditional affineness obstruction for Track M: if k->log Psi_{d,k} is discretely convex for every d, then log Psi_{d,k}<=(d-k)log theta+(k/d)log alpha_d, hence f(theta)<=(1-theta)log theta+theta log Theta, so Theta_mix(theta)=theta^{1-theta}Theta(C7)^theta (Track M gives no strict-gap lever beyond Theta itself). Numerics d=2,3,4 slopes increasing.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/README.md
  - runs/phase0/pod_e_entropy/members/c7-pod-e/submission.json
- **Laws checked:**
  - discrete convex sequence lies below its endpoint chord
  - divide by d and take k/d->theta
  - combine with tensor-floor chord lower bound
- **Exact checks / receipts:**
  - Logic valid. Numerics: d=2 slopes verified from record values (-0.053435,-0.042503); d=3,4 slope lists from record are finite data only and not independently recomputed (d=3 endpoints consistent with known Psi_{3,2}=30+theta, Psi_{3,3}=33). No all-d proof.
- **Proof gaps:**
  - Discrete convexity of k->log Psi_{d,k} is unproved for any d>4 and for all d. Even if true, conclusion is an identity Theta_mix(theta)=theta^{1-theta}Theta^theta, not a value of Theta and not a strict bound below theta; it only says Track M is equivalent to the original problem. Do not present as progress on strict branch.
- **Prior-art note:**
  - Track M was previously reduced/ stress-tested (DNN theta^d-tight, transfer matrix, etc.); this is a conditional affine reformulation.

### E-04 — C1/SP/G2 architecture and exact minimizer data at s=3/5: n=1 m1=31/101, H=1.5116641, Delta=0.3305308, E=0.2299585, Vh=0.0565348, Iq=1.0636646; n=2 H=2.7354658, Delta=0.1815352, C1=0.2606271, Theta_n=-0.1288041, Gamma=0.0448112; n=3 exact p* support 87, m*=2218112/77998197, H=4.0483999, Delta=0.1627902, Lambda=0.1296204, E=0.3888611, VarA=0.4467795, Vh=0.1671534, Vr=0.3272502, C1=0.3959177, Theta_n=0.2763885, Gamma=0.0597646, qx=0.7056065, Iq=3.3613891, H(Y|X)=0.6870108. Also Delta_n=(H-H2)/n + log(1/qx)/n >=0. Scaling Delta/Iq=0.311,0.0818,0.0484.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (EXACT FINITE DATA); ALL-N SP/G2 OPEN  |  **Auditor:** c7-v-w4
- **Claim:** C1/SP/G2 architecture and exact minimizer data at s=3/5: n=1 m1=31/101, H=1.5116641, Delta=0.3305308, E=0.2299585, Vh=0.0565348, Iq=1.0636646; n=2 H=2.7354658, Delta=0.1815352, C1=0.2606271, Theta_n=-0.1288041, Gamma=0.0448112; n=3 exact p* support 87, m*=2218112/77998197, H=4.0483999, Delta=0.1627902, Lambda=0.1296204, E=0.3888611, VarA=0.4467795, Vh=0.1671534, Vr=0.3272502, C1=0.3959177, Theta_n=0.2763885, Gamma=0.0597646, qx=0.7056065, Iq=3.3613891, H(Y|X)=0.6870108. Also Delta_n=(H-H2)/n + log(1/qx)/n >=0. Scaling Delta/Iq=0.311,0.0818,0.0484.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-e-w4/outputs/{n1_exact,n2_exact,n3_pstar_exact,c5_calibration}.json
  - runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/{n1_exact,n2_minimizers,n3_minimizers}.json
  - runs/phase0/pod_e_entropy/members/c7-pod-e/README.md
- **Laws checked:**
  - exact KKT: W p = m on support, off-support slack >0
  - exact definitions E,VarA,Vh,Vr,C1,Theta,Gamma
  - identity Delta=(H-H2)/n+log(1/qx)/n
  - C1=Theta+2 Gamma
- **Exact checks / receipts:**
  - Independently re-derived n=1 exact minimum (31/101) and n=1 features (match to displayed digits); n=3 p* parsed from prior exact file: m=2218112/77998197, C1=0.3959177195645597 matches prior record 0.3959177; Delta=0.1627902029, H=4.0483999361, E etc. read from exact output and algebraically consistent (Theta=0.2763884852, Gamma=0.0597646172, qx=0.7056065226, Iq=3.3613891099). n=2 values read from w4 exact JSON (not separately recomputed); n=1 matches our enumeration. Ratios 0.3305308/1.0636646=0.31075, 0.1815352/2.2192454=0.08180, 0.1627902/3.3613891=0.04843 consistent.
- **Proof gaps:**
  - No all-n entropy floor SP, no global-minimizer C1>=0 proof, no G2; finite n<=3 data only. Constant-beta two-replica incompatibility is only a scaling diagnostic (depends on assumed asymptotic positivity of Delta floor and linear growth of Iq).
- **Prior-art note:**
  - p* and C1 data are prior record (2026-12-18 m3-low-branch-search / c1-sp stress test); w4 reruns exact KKT checks. No new theorem about Theta.

### E-05 — Candidate TRMI(1/8): Delta_n(s) >= (1/8) * I_q(X;Y)/n for all n, all s in [u1,3/5], all global minimisers p. README states status=candidate, one missing all-n lemma, no Theta(C7) bound claimed; unscaled constant-beta form refuted by scaling (I_q=Theta(n)); fails outside window at s=1 (Delta=0, I_q=ln alpha_n>0); exact n=1 interval certificate on [277479/500000,3/5] (100 cells) and finite exact point checks n=2,3; min ratio 0.1452883 at n=3 p*, s=3/5 (beta=1/7 also passes finite window data by 0.00243).

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED CANDIDATE (HONESTLY LABELLED CANDIDATE; FINITE VERIFICATION ONLY)  |  **Auditor:** c7-v-w4
- **Claim:** Candidate TRMI(1/8): Delta_n(s) >= (1/8) * I_q(X;Y)/n for all n, all s in [u1,3/5], all global minimisers p. README states status=candidate, one missing all-n lemma, no Theta(C7) bound claimed; unscaled constant-beta form refuted by scaling (I_q=Theta(n)); fails outside window at s=1 (Delta=0, I_q=ln alpha_n>0); exact n=1 interval certificate on [277479/500000,3/5] (100 cells) and finite exact point checks n=2,3; min ratio 0.1452883 at n=3 p*, s=3/5 (beta=1/7 also passes finite window data by 0.00243).
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-e-w1/README.md (appeared ~12:55, 813 lines, status candidate)
  - runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/{exact_ineq,inequality_tests}.json
  - runs/phase0/pod_e_entropy/members/c7-e-w1/scripts/{exact_ineq_check,inequality_analysis}.py
- **Laws checked:**
  - n=1 exact support analytic formulas / interval arithmetic (reported certified)
  - finite point values for n=2 (exact rational KKT) and n=3 (p* and grid)
  - attempted all-n proof: none
- **Exact checks / receipts:**
  - Finite data consistent: at n=3, Delta/(Iq/n)=3*0.1627902/3.3613891=0.14529>1/7=0.142857 (margin 0.00243), >1/8; at n=2 2*0.1815352/2.2192454=0.16364; n=1 0.31075. Ratios n*Delta/Iq decrease with n; no proof they stay >=beta for all n. n=1 interval certificate and n=2,3 checks are from w1 scripts (not independently rerun by me beyond the numbers above).
- **Proof gaps:**
  - Inequality is unproved for all n and all global minimizers; β=1/7 passes at n=3 by only 0.0024 and the observed ratio is decreasing, so an all-n proof needs a new argument; no all-n implication to Theta<theta is supplied. n=1 exact interval check does not establish n>=4. Treat as laboratory inequality, not a theorem.
- **Prior-art note:**
  - Related to prior C1/SP/two-replica inequalities (W6_C1/W6_SP, 2026-12-18 stress tests); not a new all-n mechanism.

### E-06 — Candidate EOH: Delta_n(s) >= c * Lambda_n(s)^{1/2}, c=9/20, on interval [0.56,0.6]; all checked global minimizer points pass (min ratio 0.452159 at n=3 p*, s=3/5); if proved for all n on the interval, conditional integral floor 0.000327677 and conditional Theta bound 3.31658026 < theta=3.31766721.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED CANDIDATE; LOCAL-KKT COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Candidate EOH: Delta_n(s) >= c * Lambda_n(s)^{1/2}, c=9/20, on interval [0.56,0.6]; all checked global minimizer points pass (min ratio 0.452159 at n=3 p*, s=3/5); if proved for all n on the interval, conditional integral floor 0.000327677 and conditional Theta bound 3.31658026 < theta=3.31766721.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-e-w4/outputs/{eoh_calibration,structural_lemmas,kkt_counterexample_eoh}.json
  - runs/phase0/pod_e_entropy/members/c7-e-w4/scripts/06_structural_lemmas.py
- **Laws checked:**
  - finite point ratio checks
  - integral-floor implication (R30-1) conditional on EOH
  - KKT points outside global minimizers
- **Exact checks / receipts:**
  - Ratios at n=3 p*, s=3/5: Delta/sqrt(Lambda)=0.1627902/sqrt(0.12962037)=0.452159>0.45 (tight margin 0.00216). KKT counterexamples S62/S65 (local, non-global, m>global min): ratios 0.34054 and 0.35836 < 0.45, so EOH_c=0.45 is FALSE for all KKT stationary points. It may only be a statement about global minimizers. Conditional bound arithmetic from their JSON: Theta bound 3.31658026<theta.
- **Proof gaps:**
  - EOH unproved for all n; it already fails at non-global KKT points. Even granted, the resulting Theta improvement is tiny (3.31658 vs 3.31767) and requires establishing a uniform positive interval floor and all-n global minimizer classification (SP/G2-level difficulty). No theorem yet.
- **Prior-art note:**
  - Delta_n(s) floor programme is the prior C1/SP interval entropy-floor architecture; this is a numerical candidate inequality, not a proof.

### E-07 — Vrana convex-corner analysis: radius lemma f_C(G)=max_P exp H_C(P)=1/m(C), m(C)=max{a in C} min_v a_v; known corner table (VP, QSTAB, FRAC, VP(Gbar), TH, C_theta); obstructions: VP(C7) subset C subset TH(C7) => f in [7/theta,7/3] < alpha=3; VP(C7) not subset C_theta(C7); restrictions of C_theta can only increase f; four parametric families F1-F4 all fail calibration/axioms; no new strict-gap corner.

- **Pod/source:** E  |  **Verdict class:** **MIXED**  |  **Raw verdict:** VALID FRAGMENT FOR RADIUS LEMMA/OBSTRUCTIONS ON TESTED CORNER FAMILIES; REFUTED SUB-CLAIM ON HOMOMORPHISM MONOTONICITY OF F  |  **Auditor:** c7-v-w4
- **Claim:** Vrana convex-corner analysis: radius lemma f_C(G)=max_P exp H_C(P)=1/m(C), m(C)=max{a in C} min_v a_v; known corner table (VP, QSTAB, FRAC, VP(Gbar), TH, C_theta); obstructions: VP(C7) subset C subset TH(C7) => f in [7/theta,7/3] < alpha=3; VP(C7) not subset C_theta(C7); restrictions of C_theta can only increase f; four parametric families F1-F4 all fail calibration/axioms; no new strict-gap corner.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase0/pod_e_entropy/members/c7-e-w5/outputs/{calibration_report,corner_obstruction}.txt
  - runs/phase0/pod_e_entropy/members/c7-e-w5/scripts/corner_obstruction.py
- **Laws checked:**
  - Sion minimax / radius lemma
  - inclusion monotonicity of m(C)
  - corner radius computations for vertex-transitive graphs
  - F1-F4 interval arithmetic
  - axiom diagnostics C1-C4
- **Exact checks / receipts:**
  - Radius lemma proof checked (H_C(P)=min_a -sum P log a is concave in P, convex in a; Sion gives max_P min_a = min_a max_P and max_P -sum P log a = -log min a; Aut averaging gives m=max{t:t1 in C}). Table values checked against theta/alpha/omega: TH(C7) m=theta/7, f=7/theta=2.109916<3; C_theta(C7)=TH(C7bar) m=1/theta, f=theta; VP m=3/7, f=7/3; G27 alpha=6, theta=9. F1 window lambda<=0.0315353 and G27 lambda>=1/7 disjoint (recomputed lambda*=0.03153533, 1/7=0.142857). Numeric SDP values referenced match our independent checks (theta C7/G27, alpha G27=6). Obstruction VP subset C subset TH is valid conditional on definitions.
- **Proof gaps:**
  - The README claims 'f is monotone decreasing under graph homomorphisms'. FALSE: K2->C5 is a homomorphism, f(K2)=1 (for C_theta=TH(Gbar): TH(edgeless2)=[0,1]^2, m=1) < sqrt5=f(C5). The listed 'K2->C5' elsewhere as a falsity example is also not a refuter of G->H => Theta(G)<=Theta(H) (Theta(K2)=1<sqrt5). Only C5->C3 is a refuter. The W32.3 window is a recorded prior fact; its derivation by hom-monotonicity in w5 is invalid. The obstructions cover only corners inside TH/inside C_theta or four parametric families; not arbitrary functors. Numeric SDP inputs are not exact certificates (residuals reported). No strict bound below theta.
- **Prior-art note:**
  - Vrana convex-corner/entropy framework and FRAC/QSTAB traps are prior Step-21 S4 material; theta/VP/TH corner table is standard; the obstruction family analysis is a negative screen, not a new bound.

### E-08 — Weighted-C5 landscape: C(C5,U)=lambda(C5,U)=log sqrt5 is the unique known equality case of C<=lambda; lambda(C5,P)+lambda(C5,sigma_*P)=H(P); W-01 killed relaxation H_f(C5)=5/2!=sqrt5; status of F_{H_f}(C5,P) vs lambda for non-uniform P is open; weighted pentagon C(C5,P)<lambda(C5,P) for one full-support P would imply Theta(C7)<theta.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNVERIFIED (PRIOR-RECORD CONTEXT; NO NEW THEOREM)  |  **Auditor:** c7-v-w4
- **Claim:** Weighted-C5 landscape: C(C5,U)=lambda(C5,U)=log sqrt5 is the unique known equality case of C<=lambda; lambda(C5,P)+lambda(C5,sigma_*P)=H(P); W-01 killed relaxation H_f(C5)=5/2!=sqrt5; status of F_{H_f}(C5,P) vs lambda for non-uniform P is open; weighted pentagon C(C5,P)<lambda(C5,P) for one full-support P would imply Theta(C7)<theta.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/members/c7-pod-e/README.md Sec 4
  - runs/phase0/pod_e_entropy/members/c7-e-w2/scripts/explore_*.py
  - runs/phase0/pod_e_entropy/members/c7-e-w4/outputs/c5_calibration.json
- **Laws checked:**
  - recorded weighted-pentagon reduction direction (C<lambda strict for full-support P => Theta<theta)
  - uniform C5 calibration C=U=lambda=log sqrt5
  - lambda identity
- **Exact checks / receipts:**
  - C5 uniform equality log sqrt5=0.804718956 and alpha_w constants verified. The identity lambda(C5,P)+lambda(C5,sigma_*P)=H(P) and the non-uniform F_Hf statements had no completed proof/README from w2 at audit time (only scripts, no outputs/README); not independently verified. No strict inequality C<lambda was established.
- **Proof gaps:**
  - Strict C(C5,P)<lambda(C5,P) for a full-support P remains open; no numeric minimizer counts as proof. The stated identity needs a proof and definition of sigma_*; w2's work at audit time is exploratory scripts only. Do not cite as proved without w2 report.
- **Prior-art note:**
  - Weighted C5 reduction, P*=C5[359,19,8,8,348], lambda=0.1417522471, theta_w=367.5885577 and W-01 kill are prior record; nothing new proved.

### A-LEAD-01 — theta SDP with entrywise sign constraint on nonedges: nonneg variant gives ~theta on C5/C7/G27 (2.2360679775, 3.3176672081, 9.0000000002); nonpos variant gives 1.0000000000.

- **Pod/source:** pod_a_algebraic/lead  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (NONPOS VARIANT AS A BOUND; NORMALIZATION VIOLATION) / NONNEG IS VALID CALIBRATION ONLY (NOT NEW LEAD)  |  **Auditor:** c7-v-w5
- **Claim:** theta SDP with entrywise sign constraint on nonedges: nonneg variant gives ~theta on C5/C7/G27 (2.2360679775, 3.3176672081, 9.0000000002); nonpos variant gives 1.0000000000.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/lead/scripts/probe_theta_sign_variants.py
  - runs/phase0/pod_a_algebraic/agents/lead/outputs/probe_theta_sign_variants.json
  - runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_calibration.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - independent CLARABEL rerun: nonneg-theta diff 2.75e-11 (C5), 6.35e-12 (C7), 1.57e-10 (G27); nonpos = 1.0000000000 within 1e-11
  - analytic proof nonpos optimum identically 1 for every graph: <J,X>=Tr X + sum_nonedges X_ij <=1, X=I attains
  - explicit C5 theta circulant has x_{+-2}=(sqrt5-1)/10>0: nonneg constraint not binding
- **Proof gaps:**
  - none for the refutation; nonneg not equal to a new invariant
- **Prior-art note:**
  - Track H report records entrywise sign variants collapsed/weakened; matrix-Delsarte seat same. Not new.
- **Notes:**
  - nonneg nonedges = theta to 1e-10: calibration only, not a new bound
  - nonpos nonedges identically 1 for every graph: normalization refuted

### A-W4-01 — F_p(G)=inf{||M||_p^p: M_ii=1, M_ij=0 nonedges}, ||M||_p^p=sum sigma_i(M)^p; docstring claims alpha<=F_p (compression/weak majorization), F_p(G box H)<=F_p(G)F_p(H), F_p->minrank_C as p->0+.

- **Pod/source:** pod_a_algebraic/c7-a-w4  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID / PROVED FRAGMENT BUT PRIOR-ART DUPLICATE OF RECORDED KILLED FAMILY; UNSUPPORTED / OVERCLAIM IF PRESENTED AS NEW STRICT-BOUND LEAD  |  **Auditor:** c7-v-w5
- **Claim:** F_p(G)=inf{||M||_p^p: M_ii=1, M_ij=0 nonedges}, ||M||_p^p=sum sigma_i(M)^p; docstring claims alpha<=F_p (compression/weak majorization), F_p(G box H)<=F_p(G)F_p(H), F_p->minrank_C as p->0+.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/schatten_minrank_explore.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/schatten_probe_v1.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/lowrank_fitting_probe.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - all_n_closure
  - endpoints
- **Exact checks / receipts:**
  - reproduced w4 schatten_probe_v1.json exactly via read-only rerun (outputs/w4_schatten_rerun.txt): C5 best 3.99968 at p=.5, 4.11-4.49 other p<1, 5 at p=1; C7 best 5.908 at p=.4, 5.95-6.35 p<1, 7 at p=1
  - independent multi-start L-BFGS: C5 best 4.0804/4.2787/4.3946 (p=.25/.5/.75); C7 best 6.0232/5.9089/6.2252; all >theta
  - random feasible matrices (400 per graph): sum sigma^p >= alpha for p=.1,.25,.5,.75,1,2; min product top-alpha sigma >=1.02
  - explicit upper construction from prior record: psi_p(C7)<=3*2^p+1 (4.2153 at p=.1, 5.243 at p=.5, 7 at p=1) -- w4 values are suboptimal
  - relaxation from sum sigma>=n and sigma_i>=1 (i<=alpha): C7 min 3.1746 at p=.1 (<theta, too weak), 3.355 at p=.25, 3.765 at p=.5, 6.046 at p=.9
- **Proof gaps:**
  - replace 'weak majorization' wording by interlacing; need actual evaluation of F_p(C7) (not done; prior record says 4.2153-7); w4 domination_test (10 small graphs) found no F_p estimate undercutting minrank at p=.2/.5 (e.g. C5 4.03>=3, P3 2.15>=2, W5 4.03>=2), supporting the conjecture F_p>=minrank which if proved closes d=1 (F_p(C7)>=4>theta)
- **Prior-art note:**
  - gen17 Thm W25.3 exact same psi_p definition/laws/P>=1 barrier/H27 separation; W1_SPEC KT-SPEC-03 records family killed (Cycle15 values 4.2153-7 >theta).
- **Notes:**
  - laws true (with proof repair)
  - no strict improvement; family closed above theta at all known values
  - w4 numbers are local-optimizer outputs far above the best known upper bound 3*2^p+1

### A-W4-02 — G_p(G)=inf_{d>=1,M d-representation} ||M||_p^p/d, M blocks M_vv=I_d, M_uv=0 on nonedges; docstring: G_p>=alpha, submultiplicative, G_p->H_f, G_p=|V| for p>=1.

- **Pod/source:** pod_a_algebraic/c7-a-w4  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / VALID FRAGMENT (NEW LIVE CANDIDATE): LAWS HOLD; EVALUATION OPEN; NO SUB-THETA VALUE YET  |  **Auditor:** c7-v-w5
- **Claim:** G_p(G)=inf_{d>=1,M d-representation} ||M||_p^p/d, M blocks M_vv=I_d, M_uv=0 on nonedges; docstring: G_p>=alpha, submultiplicative, G_p->H_f, G_p=|V| for p>=1.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/block_representation_probe.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/schatten_grad_opt.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/block_representation_probe_C5_d2_r5_M.npy
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/block_representation_probe_C7_d2_r7_M.npy
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - endpoints
  - all_n_closure
- **Exact checks / receipts:**
  - outputs/gp_c5_table.txt/json: G_p(C5) intervals [lower, best explicit upper U_p=min(w2 block, w4 clique 2.5*2^p)]: .02 [2.2361,2.5349], .05 [2.2361,2.5882], .1 [2.2361,2.6794], .2 [2.2361,2.8717], .25 [2.2361,2.9730], .5 [2.2361,3.5355], .75 [3.3437,4.2045], p=1 exact 5; G_p(C5)>=sqrt5 proved for ALL p>0; explicit U_p >= sqrt5 for all tested p
  - outputs/gp_c5_table.txt/json: G_p(C5^2) intervals [5, best explicit upper = (2.5*2^p)^2 via clique tensor (4-representation)]: .02 [5,6.4257], .05 [5,6.6986], .1 [5,7.1794], .2 [5,8.2469], .25 [5,8.8388], .5 [5,12.5], .75 [5,17.6777], p=1 exact 25; explicit tensor identity U_p(C5^2)=U_p(C5)^2 exact (sanity 5<=G_p(C5^2)<=G_p(C5)^2 holds for all tested p)
  - G_p(C7) best explicit upper = w4 clique-partition N=sum_i 1_{P_i}1_{P_i}^T (d=2, rank 7, singular values all 2; independently verified feasible: diag I2, nonedges 0) giving 3.5*2^p: 3.5489(.02), 3.6234(.05), 3.7512(.1), 3.8835(.15), 4.0204(.2), 4.1622(.25), 4.9497(.5), 5.8863(.75), exact 7 at p>=1; all > theta=3.317667; no tested p in [.02,2] gives <theta; p->0 limit 3.5. w2 block values 3.5680/3.8538/5.6707 are slightly worse.
  - w4's optimizer upper bounds (README 3.2/3.3): F_p(C7) 5.76-6.16, G_p(C7) 5.97-6.55 -- all worse than our w2-block explicit values; w4 C5 G_p d=2 4.18-4.52 also worse than 2.75 at p=.1
  - w4 gp_focus.json (12:53): generic-start d=2 profiles C5 4.24-4.48, C7 5.13-6.22 (p=.02-.5) are much worse than the clique-partition basin 2.5*2^p / 3.5*2^p; w4 itself now reports the clique bound. All explicit feasible matrices checked exactly for diag I_d and zero nonedge blocks; clique N verified independently by me (rank q, sigma all 2, diag I2, nonedges 0)
- **Proof gaps:**
  - compute/optimize G_p(C7) over d>=2 with certified upper bound; prove d->infty limit or a lower bound; G_p->H_f limit interchange not proved
- **Prior-art note:**
  - No exact archive duplicate found. Nearest prior: W25.3 single-matrix psi_p (d=1 case, killed), cycle15 Schatten-p quasi-norm fitting, and Li O_p (quantum spectral-mass, 2.5/3.5 on C5/C7, numerically closed); fractional Haemers is the p->0 limit of G_p. Novelty plausible but not externally certified. Lead's FTS 'Schatten p norm fitting matrix' likewise found no inf-over-d block representation.
- **Notes:**
  - valid new multiplicative family; no strict bound found
  - best explicit C7 upper bound 3.7512 at p=.1 (3.5*2^p; 3.5489 at p=.02; p->0 limit 3.5) > theta

### A-W4-03 — Alternating-projection low-rank fitting matrices: C5 r=3 feasible (tail 5.6e-14), C7 r=4 feasible (tail 6.8e-14); r=2 C5 fails, r=3 C7 fails; Schatten profiles; compression check for p<1.

- **Pod/source:** pod_a_algebraic/c7-a-w4  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CALIBRATION DATA (NOT A CANDIDATE); COMPRESSION WORRY RESOLVED  |  **Auditor:** c7-v-w5
- **Claim:** Alternating-projection low-rank fitting matrices: C5 r=3 feasible (tail 5.6e-14), C7 r=4 feasible (tail 6.8e-14); r=2 C5 fails, r=3 C7 fails; Schatten profiles; compression check for p<1.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/lowrank_fitting_probe.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/lowrank_fitting_probe.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/compression_check.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - independently loaded saved .npy: C5_r3 exact feasible rank 3 profile min 3.6567 (p=.1); C7_r4 exact feasible rank 4 profile min 4.8919 (p=.1); C7_r3 numeric rank 7 (not rank3) feasible but worse
  - compression_check read-only rerun: max submatrix Schatten-p ratio <1 (0.86-0.98 p=.1-1.5); Fan interlacing proves sigma_i(B)<=sigma_i(A) so monotonicity holds
- **Proof gaps:**
  - none
- **Prior-art note:**
  - minrank values prior all-field record (cycle21/Stage38); duplicate calibration.
- **Notes:**
  - corroborates minrank_C(C5)=3, minrank_C(C7)=4
  - profiles far above theta; no new bound

### A-W1-01 — Recalibration of PSD sign-rank/Box secant Phi_Box=1+r_+ on C5,C7,C5^2,C7^2,G27; exact alpha; rank-2 polygon witnesses; r_+ search; verification of prior rank-10 C7^2 witness and G27_r8/C5sq_r6.

- **Pod/source:** pod_a_algebraic/c7-a-w1  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID CALIBRATION / PRIOR-ART DUPLICATE (TRACK H CLOSED) ; 02 SCRIPT HAS AN UNRESOLVED CRASH  |  **Auditor:** c7-v-w5
- **Claim:** Recalibration of PSD sign-rank/Box secant Phi_Box=1+r_+ on C5,C7,C5^2,C7^2,G27; exact alpha; rank-2 polygon witnesses; r_+ search; verification of prior rank-10 C7^2 witness and G27_r8/C5sq_r6.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/01_box_calibration.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/01_box_calibration.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/02_verify_witnesses_and_obstructions.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/02_obstructions.log
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - log: alpha C5=2,C7=3,C5^2=5,C7^2=10,G27=6; theta C5/C7/G27; C5^2 r=6 negative (-0.11855), r=4,5 positive; G27 r=8,9 negative (~-0.125), r<=7 positive
  - prior C7^2 rank-10 witness re-verified: rank 10, lambda_min -2.66e-15, max nonedge dot -0.01634858; integer-rounded rounding certificate -15539
  - C7^2 r=10 local search in 01_box_calibration returned +0.00352 (failed); this is optimizer failure, not refutation (prior witness verified)
  - 02_obstructions crashed: ValueError inhomogeneous rows in kernel_lift_lp(D=1..4) -- incomplete
- **Proof gaps:**
  - no all-n power law
  - kernel_lift_lp script bug unfixed
- **Prior-art note:**
  - 2026-12-19_psd-signrank-and-trackm-nondnn README; PLAN.md Track H; AG-2 Box-theta; F09-C1/C2.
- **Notes:**
  - all values match prior Track H report; finite n=2 beat only
  - no all-n engine; no new candidate

### A-W2-01 — odd-cycle 2-block fitting (det(zI+Az^2+B)==0) gives H_f(C_q)<=q/2; wreath Delsarte LP=theta^n; arithmetic Fourier lemma 7∤|I| => all nontrivial Fourier coeffs nonzero => Lambda_n=floor(theta^n); cyclotomic integrality MILP: M=11,12 infeasible, M=10 feasible.

- **Pod/source:** pod_a_algebraic/c7-a-w2  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID / PROVED FRAGMENTS (FINITE-LEVEL CALIBRATION; PRIOR-ART DUPLICATES) ; NO NEW LEAD FOR THETA; CYCLOTOMIC MILP ONLY FINITE N=2  |  **Auditor:** c7-v-w5
- **Claim:** odd-cycle 2-block fitting (det(zI+Az^2+B)==0) gives H_f(C_q)<=q/2; wreath Delsarte LP=theta^n; arithmetic Fourier lemma 7∤|I| => all nontrivial Fourier coeffs nonzero => Lambda_n=floor(theta^n); cyclotomic integrality MILP: M=11,12 infeasible, M=10 feasible.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/calibration_anchors.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/module_rank_collapse.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/delsarte_collapse.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/arithmetic_fourier_refinement.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/cyclotomic_integrality_probe.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - independent exact arithmetic: det(zI+Az^2+B) coefficients [0,0,0,0,0] (identically zero); rank_Q = q (5 for C5, 7 for C7); H_f <= q/2 exact = cycle21 A21.1 value 2.5/3.5
  - delsarte log n=1..8 wreath LP = theta^n to <=3e-11
  - arithmetic Fourier refinement log: Lambda_n = floor(theta^n) = 3,11,36,121,401,1333 for n=1..6; weaker than known alpha n=2..5 (10,33,108,367)
  - cyclotomic log current: M=10 divFalse optimal success, M=10 divTrue time limit, M=11/M=12 infeasible; earlier 12:47 snapshot had M=10 infeasible (inconsistent with verified 10-code [0,2,12,15,17,26,29,31,41,46]), fixed by 12:48:45
  - exhaustive F2 minrank C5=3, C7=4 agrees with my exact F2/F3/F5 probes; cyclotomic_integrality_n3.log: M=30 div=False HiGHS time limit (no result yet)
- **Proof gaps:**
  - Lambda_n not a Theta bound
  - cyclotomic MILP infeasibility numerical HiGHS status only; finite-level
- **Prior-art note:**
  - cycle21 A21.1 H_f all fields; F03-C1 Schur-ring Delsarte theta^n; char7_d1 circulant study.
- **Notes:**
  - all are calibration / finite-level fragments; H_f exact values are prior-art duplicate; no strict Theta improvement

### A-W3-01 — Q-valuation translate rank: for every d, weight w, nonzero P in fitting support, dim(in_w(G_P)) >= (q-2)^d; tau_d >= (q-2)^d attained by product polynomial; q=5 floor 3^d, q=7 floor 5^d. Hypergraph: chi_f(C5)=5/2,C7=7/2; kappa(G)=alpha(G) hence not submultiplicative.

- **Pod/source:** pod_a_algebraic/c7-a-w3  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT AS NEGATIVE BARRIER (NO SUB-THETA ROUTE); NOT A SOLUTION / NOT A STRICT-IMPROVEMENT CANDIDATE  |  **Auditor:** c7-v-w5
- **Claim:** Q-valuation translate rank: for every d, weight w, nonzero P in fitting support, dim(in_w(G_P)) >= (q-2)^d; tau_d >= (q-2)^d attained by product polynomial; q=5 floor 3^d, q=7 floor 5^d. Hypergraph: chi_f(C5)=5/2,C7=7/2; kappa(G)=alpha(G) hence not submultiplicative.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/q_valuation_translate.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/outputs/q_valuation_translate.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/hypergraph_conflict_valuations.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - my independent d=1 F7 enumeration over c0!=0,c1,c_{-1}: rank hist {5:6,6:36,7:252}, min 5=q-2; F5 hist {3:4,4:16,5:80}, min 3
  - my exact modular rank of product polynomial d=2: C5 rank 9=(5-2)^2, C7 rank 25=(7-2)^2; w3 logs product d=3 C7 rank 125
  - hypergraph kappa LP dual C5=2, C7=3 equals alpha
  - prior char7_d1 README claim 'n=1 F7 circulant min=3' conflicts with exact min=5 (our enumeration + w3)
- **Proof gaps:**
  - finite-d random sampling is not a proof of barrier; w3 README (12:55) proof of floor checked: V=span{1,y,y^2 u(y)} (u unit) => lowest-weight initial form h in span{y^alpha: alpha in {0,1,2}^d}; leading monomial y^beta times y^gamma (gamma in {0..q-3}^d) gives (q-2)^d linearly independent monomials => tau_w(P)>=(q-2)^d, tau(P)>=tau_w(P) by degeneration; sound. Attainment by product P*=q0 tensor (q0=t^4+t^2+1 for q=7, t^2+1 for q=5); d=1,2 verified by me, d>=3 computer-assisted/random only. Barrier rate q-2 far above theta anyway
- **Prior-art note:**
  - char7_d1 group-ring/circulant fittings (with apparent n=1 error); R5 group-algebra autocorrelation; fractional clique cover=cycle21 A21.1; zero-support/slice rank dead ends.
- **Notes:**
  - negative barrier: valuation lane rate q-2=5 > theta(C7)=3.3177 (and 3>sqrt5 for C5); no strict improvement
  - chi_f = fractional clique cover = fractional Haemers 3.5 closed above theta; kappa=alpha nonmultiplicative

### A-W5-01 — MILP alpha for C5^n, C7^n n<=3 as calibration data.

- **Pod/source:** pod_a_algebraic/c7-a-w5  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CALIBRATION DATA (NOT A CANDIDATE)  |  **Auditor:** c7-v-w5
- **Claim:** MILP alpha for C5^n, C7^n n<=3 as calibration data.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_explore_mis.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_states.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/_explore_c73b.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - my independent MILP alpha(C5)=2,C5^2=5,C7=3,C7^2=10 optimal; C7^3=33 not re-run (slow); prior record 33
- **Proof gaps:**
  - none
- **Prior-art note:**
  - known alpha records; finite-n data only, never a Theta bound.
- **Notes:**
  - only calibration; no invariant or all-n claim

### A-LEAD-02 — r_+(C5)=r_+(C7)=2, Phi_box=1+r_+, alpha<=1+r_+, non-submultiplicative (1+r_+(C7^2)>=10>3^2); new asymptotic closure Theta_box(G)=liminf_n(1+r_+(G^{box n}))^{1/n} >= Theta(G); finite beat Phi_box(C7^2)<=11 => sqrt11<theta gap 1.0424e-3; target r_+(C7^{2k})<=11^k-1 along subsequence (open).

- **Pod/source:** pod_a_algebraic/lead  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / VALID FRAGMENT (THETA_BOX CAPACITY-CLOSURE; MISSING ALL-N POWER LAW); FINITE BEAT NOT A THETA PROOF  |  **Auditor:** c7-v-w5
- **Claim:** r_+(C5)=r_+(C7)=2, Phi_box=1+r_+, alpha<=1+r_+, non-submultiplicative (1+r_+(C7^2)>=10>3^2); new asymptotic closure Theta_box(G)=liminf_n(1+r_+(G^{box n}))^{1/n} >= Theta(G); finite beat Phi_box(C7^2)<=11 => sqrt11<theta gap 1.0424e-3; target r_+(C7^{2k})<=11^k-1 along subsequence (open).
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/lead/README.md
  - runs/phase0/pod_a_algebraic/agents/lead/submission.json
  - runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_boxsecant.py
  - runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_boxsecant.json
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - finite_level
- **Exact checks / receipts:**
  - my MILP alpha(C7^2)=10; 1+r_+>=10>9=Phi_box(C7)^2
  - independent load of prior rank-10 witness: sqrt11=3.3166247903554 < theta=3.317667207394096 gap=1.042417e-3
  - sign variant nonneg=theta, nonpos=1; R_PSD rank-4 Gram saved residual 1.5e-8 (numerical)
- **Proof gaps:**
  - prove r_+(C7^{2k})<=11^k-1 for all k (or any c<theta along a subsequence); no tensor product construction (naive product fails: negative*negative>0)
- **Prior-art note:**
  - Track H PSD sign-rank report; AG-2 Box-theta; F09-C1/C2; finite n=2 beat prior; Theta_box restatement is new packaging only.
- **Notes:**
  - Thetas_box finite n=2 beat is exactly prior Track H data; no all-n power-law; conditional open
  - non-submultiplicativity of Phi_box is a valid exact obstruction

### A-LEAD-03 — R_PSD(G)=min{rank X: X PSD, X_ii>0, X_ij=0 on all nonedges}; alpha<=R_PSD; submultiplicative via Kronecker; numerical R_PSD(C5)=3, R_PSD(C7)=4; integer and >=4>theta so cannot beat theta.

- **Pod/source:** pod_a_algebraic/lead  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (CLOSED INTEGER INVARIANT)  |  **Auditor:** c7-v-w5
- **Claim:** R_PSD(G)=min{rank X: X PSD, X_ii>0, X_ij=0 on all nonedges}; alpha<=R_PSD; submultiplicative via Kronecker; numerical R_PSD(C5)=3, R_PSD(C7)=4; integer and >=4>theta so cannot beat theta.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_psd_minrank.py
  - runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_psd_minrank.json
  - runs/phase0/pod_a_algebraic/agents/lead/outputs/R_PSD_C7_rank4_Gram.npy
  - runs/phase0/pod_a_algebraic/OBJECT.md
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - R_PSD is integer; alpha(C7)=3; certified corridor Theta(C7)>=3.2588407547461085>3 => any valid normalized multiplicative integer bound >=4>theta
  - rank-4 C7 Gram saved; numerical residual 1.5e-8; rank-3 best 0.2525 (local search, not infeasibility proof; exact R_PSD(C7)>=4 already follows from Theta>3.2588)
- **Proof gaps:**
  - if asserting exact R_PSD(C7)=4 certification of rank-4 witness (residual 1.5e-8) still needed; lower bound 4 follows from Theta corridor
- **Prior-art note:**
  - PSD minrank/orthogonal-representation type; Haemers minrank vicinity; closed by integer obstruction.
- **Notes:**
  - valid closed integer invariant; no strict improvement possible

### A-LEAD-04 — README: 'Any integer-valued invariant F with F>=alpha satisfies F(C7)>=4>theta(C7) (since alpha(C7)=3).' OBJECT Lemma A: correct version using F(C7^2)<=F(C7)^2 and alpha(C7^2)=10 or Theta corridor.

- **Pod/source:** pod_a_algebraic/lead  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / PROOF GAP IN README SHORTHAND (FIXABLE; OBJECT.MD CORRECT)  |  **Auditor:** c7-v-w5
- **Claim:** README: 'Any integer-valued invariant F with F>=alpha satisfies F(C7)>=4>theta(C7) (since alpha(C7)=3).' OBJECT Lemma A: correct version using F(C7^2)<=F(C7)^2 and alpha(C7^2)=10 or Theta corridor.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/lead/README.md
  - runs/phase0/pod_a_algebraic/OBJECT.md
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - alpha(C7^2)=10 verified; floor: 3.2588407547461085>3; 4>3.317667207394096
- **Proof gaps:**
  - replace 'since alpha(C7)=3' with 'since Theta(C7)>3.25884' or F multiplicative + alpha(C7^2)=10
- **Prior-art note:**
  - na; standard observation.
- **Notes:**
  - correction needed in README wording; OBJECT.md already states the correct proof

### A-LEAD-05 — calibration MILP alpha C5=2,C5^2=5,C7=3,C7^2=10,C7^3=33; theta SDP; sign variants; G27 rank.

- **Pod/source:** pod_a_algebraic/lead  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CALIBRATION DATA WITH C7^3 CAVEAT (ALREADY ACKNOWLEDGED IN LEAD README)  |  **Auditor:** c7-v-w5
- **Claim:** calibration MILP alpha C5=2,C5^2=5,C7=3,C7^2=10,C7^3=33; theta SDP; sign variants; G27 rank.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/lead/scripts/lead_calibration.py
  - runs/phase0/pod_a_algebraic/agents/lead/outputs/lead_calibration.json
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - lead_calibration.json: C7^3 status 'Time limit reached (HiGHS Status 13)', witness_size 30 independent, value 33 (incumbent/objective not certified); README acknowledges prior 33 not reproved
  - lead_calibration theta values match my independent SDP; g27 rank_I_minus_A=7; rank mod2=7
- **Proof gaps:**
  - no 33-vertex witness in this run
- **Prior-art note:**
  - prior alpha(C7^3)=33 record; finite-n calibration only.
- **Notes:**
  - valid for small graphs; C7^3=33 must be cited prior record, not this run

### A-OBJ-01 — Pod-level admissibility laws (N/M/S), calibration quartet, Lemma A integer obstruction, lead L1 box-secant, sign theta, R_PSD; worker portfolio placeholder.

- **Pod/source:** pod_a_algebraic  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (DEFINITION-FIRST SYNTHESIS; SOME CITATIONS/PRIOR-ONLY VALUES AND G27 MINRANK WORDING FLAGGED)  |  **Auditor:** c7-v-w5
- **Claim:** Pod-level admissibility laws (N/M/S), calibration quartet, Lemma A integer obstruction, lead L1 box-secant, sign theta, R_PSD; worker portfolio placeholder.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - alpha/theta/corridor values consistent with my independent calibration; C7^3=33 prior exact only; G27 alpha=6 theta=9 rank(I-A)=7; C5^3=10 prior not rechecked
- **Proof gaps:**
  - G27 'minrank=7' should be '<=7' unless source given
  - C5^3=10 not re-verified
- **Prior-art note:**
  - synthesis of recorded PSD sign-rank, R_PSD/orthogonal rank, integrality obstruction; no new all-n mechanism.
- **Notes:**
  - OBJECT.md is a sound definition-first synthesis after README fix; worker portfolio placeholder <!-- WORKER_PORTFOLIO --> to be filled

### A-W1-02 — Phi_op(G)=sup_H Phi_Box(G box H)/Phi_Box(H) is submultiplicative, induced-subgraph monotone, normalized (Phi_op>=alpha via H=E_n); evaluations Phi_op(C5)>=7/3>sqrt5 and Phi_op(C7)>=alpha(C7^2)/Phi_Box(C7)=10/3>theta; hence valid all-n upper bound but provably overkill.

- **Pod/source:** pod_a_algebraic/c7-a-w1  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (CLOSED OVERKILL CLOSURE)  |  **Auditor:** c7-v-w5
- **Claim:** Phi_op(G)=sup_H Phi_Box(G box H)/Phi_Box(H) is submultiplicative, induced-subgraph monotone, normalized (Phi_op>=alpha via H=E_n); evaluations Phi_op(C5)>=7/3>sqrt5 and Phi_op(C7)>=alpha(C7^2)/Phi_Box(C7)=10/3>theta; hence valid all-n upper bound but provably overkill.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/01_box_calibration.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - evaluation
- **Exact checks / receipts:**
  - checked lemma 4.1 proof: normalization via empty graphs, monotonicity, submultiplicativity all valid
  - 10/3 > theta 3.317667
  - prior Stage18 Thm 3B.1 already recorded 10/3 obstruction
- **Proof gaps:**
  - none for laws; phi_op(C7) value only lower bounded >=10/3, enough to kill route
- **Prior-art note:**
  - Stage 18 Thm 3B.1 recorded 10/3 ratio; semiring/operator-norm closure is prior semi-ring/spectral-point style; no new strict lead.
- **Notes:**
  - valid multiplicative upper bound but provably cannot beat theta (10/3>theta at C7; 7/3>sqrt5 at C5)

### A-W1-03 — R(G)=limsup_n Phi_Box(G^{box n})^{1/n} (>=Theta, induced-subgraph monotone; submultiplicativity open iff constant-factor product inequality); entrywise polynomial/Schur lift no-go Lemma 4.3 (nonnegative-coefficient f cannot satisfy sign pattern); band/near-flat lifts collapse to theta (prior); PSD contraction lift: C5^2 strict (-0.25, rank8), C7^2 +0.0495 not strict at eta=.2,.8,2.0.

- **Pod/source:** pod_a_algebraic/c7-a-w1  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL (R OPEN; ENTRYWISE-KERNEL LEMMA PROOF GAP, NO COUNTEREXAMPLE FOUND; CONTRACTION LIFT NEGATIVE FINITE EXPERIMENT) / CALIBRATION  |  **Auditor:** c7-v-w5
- **Claim:** R(G)=limsup_n Phi_Box(G^{box n})^{1/n} (>=Theta, induced-subgraph monotone; submultiplicativity open iff constant-factor product inequality); entrywise polynomial/Schur lift no-go Lemma 4.3 (nonnegative-coefficient f cannot satisfy sign pattern); band/near-flat lifts collapse to theta (prior); PSD contraction lift: C5^2 strict (-0.25, rank8), C7^2 +0.0495 not strict at eta=.2,.8,2.0.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/scripts/03_psd_contraction_lift.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w1/outputs/03_psd_contraction_lift.log
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - Lemma_4_3
- **Exact checks / receipts:**
  - R(C7)>=Theta>=3.2588407547461085 and >=sqrt10=3.1623 (lower bounds only; trivial R<=7 upper)
  - PSD contraction lift log: C5^2 strict max nonedge dot -0.25 rank 8; C7^2 max nonedge dot +0.0495156 (not strict) for all eta tested; w1 05_verify_dual.log gives explicit dual certificate y,lam (sum_lam=1, lam>=0, S>=0) proving no strict contraction Q for C7^2 (certifies_no_strict_Q=true), exact value -0.0495155660488 equals half(1-cos(pi/7))
  - LP grid test of Lemma 4.3: infeasible D=2..7, no counterexample; abstract proof step unverified
- **Proof gaps:**
  - R all-n upper bound / submultiplicativity
  - Lemma 4.3 proof needs repair (c_{i0,j0}>0 not established)
  - no all-n product inequality for Phi_Box
- **Prior-art note:**
  - Track H PSD sign-rank; Stage19 flat band collapse prior; entrywise polynomial no-go appears new but unproven as written.
- **Notes:**
  - R is a capacity-type upper bound with no all-n evaluation; entrywise kernel class plausibly blocked (proof gap); contraction lift fails on C7^2; no strict bound

### A-W2-02 — Object B algebraic inner-rank H_A(G)=inf rk_A(M) over semisimple C-algebra A; laws normalization alpha<=H_A, submultiplicativity via tensor, collapse H_A(G)=max_i h_{d_i}(G), H_A>=H_f^C(G); for A=C[H] finite group trivial rep gives >=minrank_C(G). In particular H_A(C7)>=7/2>theta; universal envelope H=inf_A H_A=H_f.

- **Pod/source:** pod_a_algebraic/c7-a-w2  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID / PROVED FRAGMENT (COLLAPSE TO FRACTIONAL HAEMERS/MINRANK; PRIOR-ART CLOSURE) WITH MINOR DEFINITIONAL-DIRECTION TYPO  |  **Auditor:** c7-v-w5
- **Claim:** Object B algebraic inner-rank H_A(G)=inf rk_A(M) over semisimple C-algebra A; laws normalization alpha<=H_A, submultiplicativity via tensor, collapse H_A(G)=max_i h_{d_i}(G), H_A>=H_f^C(G); for A=C[H] finite group trivial rep gives >=minrank_C(G). In particular H_A(C7)>=7/2>theta; universal envelope H=inf_A H_A=H_f.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/module_rank_collapse.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/outputs/module_rank_collapse.json
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - collapse
- **Exact checks / receipts:**
  - proof checked line by line: h_d(G)=inf rank/d over d-representations = H_f-level; max_i h_{d_i}>=inf_d h_d=H_f(C7)=7/2; A=C[H] has trivial 1-dim block => >=h_1=minrank_C(C7)=4
  - numerical calibration minrank_F2 C5=3,C7=4 from exhaustive 2^10/2^14 patterns; my exact F2/F3/F5 probes agree C5=3, C7=4
  - w2 README states 'H_A(G) <= H_A(G[U])' for induced subgraphs: DIRECTION ERROR; correct is H_A(G[U])<=H_A(G) (principal submatrix restricts, inf over smaller feasible set)
- **Proof gaps:**
  - fix README monotonicity inequality direction; Theorem A general non-translation scope not proved (see A-W2-03)
- **Prior-art note:**
  - fractional Haemers H_f(C_{2m+1})=(2m+1)/2 all fields (cycle21 A21.1); noncommutative/inner rank envelope equals H_f; closed above theta.
- **Notes:**
  - clean general collapse theorem; all values >=H_f(C7)=3.5>theta and for group algebras >=minrank_C=4>theta; no strict improvement
  - two wording errors: induced-subgraph inequality reversed in README; Theorem A scope overclaim (below)

### A-W2-03 — Theorem A: for ANY symmetric association scheme (or coherent configuration) C on Z7^n with adjacency a union of basis relations, LP_C(n)>=LP_disc(n)=theta'(C7^n)>=theta(C7)^n; 'non-translation/noncommutative schemes cannot help because discrete scheme is finest coherent configuration'.

- **Pod/source:** pod_a_algebraic/c7-a-w2  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL / SCOPE OVERCLAIM BEYOND TRANSLATION SCHUR RINGS; TRANSLATION CASE VALID CALIBRATION (PRIOR F03-C1)  |  **Auditor:** c7-v-w5
- **Claim:** Theorem A: for ANY symmetric association scheme (or coherent configuration) C on Z7^n with adjacency a union of basis relations, LP_C(n)>=LP_disc(n)=theta'(C7^n)>=theta(C7)^n; 'non-translation/noncommutative schemes cannot help because discrete scheme is finest coherent configuration'.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/scripts/delsarte_collapse.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w2/outputs/delsarte_collapse.log
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - delsarte_collapse log n=1..8 wreath LP=theta^n to <=3e-11; discrete LP n=1: theta, n=2: theta^2
  - prior F03-C1 explicitly says: 'Non-translation association schemes are not covered: D_n is not their refinement'
- **Proof gaps:**
  - prove or restrict Theorem A to translation-invariant schemes/Schur rings; general coherent configuration Delsarte LP has no established theta' collapse
- **Prior-art note:**
  - F03-C1 theta-prime sandwich for symmetric Schur rings over Z7^n; matrix-Delsarte no-go; prior explicitly excludes non-translation schemes.
- **Notes:**
  - translation / wreath case is valid prior-art calibration
  - Theorem A's extension to all non-translation/noncommutative coherent configurations is UNSUPPORTED/OVERCLAIM: 'discrete scheme finest' does not make theta' LP monotonicity/duality go through for arbitrary coherent configurations

### A-OBJ-02 — OBJECT.md §0 admissible laws: '(M) monotonicity: G→H homomorphism => F(G) ≤ F(H)'; also 'induced-subgraph monotonicity suffices'.

- **Pod/source:** pod_a_algebraic  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED AS STATED (DEFINITIONAL ERROR) / FIXABLE; OBJECTS' L1.2 INDUCED-SUBGRAPH VERSION IS THE CORRECT SUFFICIENT LAW  |  **Auditor:** c7-v-w5
- **Claim:** OBJECT.md §0 admissible laws: '(M) monotonicity: G→H homomorphism => F(G) ≤ F(H)'; also 'induced-subgraph monotonicity suffices'.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - counterexample C5→K3: chi(C5)=3 so homomorphism exists; alpha(C5)=2>alpha(K3)=1
- **Proof gaps:**
  - replace with: F monotone under induced subgraphs (or subgraph inclusion), not general homomorphisms
- **Prior-art note:**
  - na; standard graph-parameter order direction.
- **Notes:**
  - definitional error in OBJECT §0 (M); does not refute any object (objects use L1.2 induced-subgraph monotonicity); must be fixed before submission

### A-W4-04 — Variants O3 anisotropic orthogonal representations (xi_F>=minrank_F => on C7^2 >=sqrt12=3.464>theta), O4 noncommutative rank >= commutative rank, O5 stable/effective rank multiplicative but fails compression (explicit C7 counterexample), O6 simultaneous/field-adaptive minrank collapses.

- **Pod/source:** pod_a_algebraic/c7-a-w4  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID COLLAPSES (O3,O4,O6) + REFUTED SURROGATE (O5 STABLE/EFFECTIVE RANK); NO STRICT IMPROVEMENT  |  **Auditor:** c7-v-w5
- **Claim:** Variants O3 anisotropic orthogonal representations (xi_F>=minrank_F => on C7^2 >=sqrt12=3.464>theta), O4 noncommutative rank >= commutative rank, O5 stable/effective rank multiplicative but fails compression (explicit C7 counterexample), O6 simultaneous/field-adaptive minrank collapses.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/outputs/stablerank_counterexample.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/stablerank_probe.py
- **Laws checked:**
  - O3
  - O4
  - O5
  - O6
- **Exact checks / receipts:**
  - stablerank_counterexample.json: diagonal 1, nonedges 0, srank=1.000000000018, erank=1.0000000005, singular values [859109.8,2.71,1.64,1.33,1.02,0.79,0.167]; <alpha=3
  - xi_F(C7^2)>=minrank(C7^2)>=12 => 12^{1/2}=3.4641>theta 3.3177
  - O3/O4/O6 proofs checked at statement level; no new strict lead
- **Proof gaps:**
  - w4 README text quotes different sigma for O5 than saved JSON but conclusion (srank<alpha) same
- **Prior-art note:**
  - orthogonal representation rank, noncommutative rank, stable rank all recorded/standard rank-algebraic closures; prior-art scan finds no sub-theta route.
- **Notes:**
  - O3/O4/O6 valid collapses (closed); O5 explicit normalization-failure refutation

### A-W4-05 — Hermitian spectral Schatten-p fitting H_p(G)=inf_{M=M* fitting over C} sum_i |lambda_i(M)|^p; laws alpha<=H_p (Cauchy interlacing on I_m), submultiplicative (Hermitian tensor, eigenvalues multiply), H_p=n for p>=1, H_p>=F_p, p->0 Hermitian minrank >=minrank_C=4; numerical C5 4.00-4.41, C7 5.88-6.40 for p=.05-.75.

- **Pod/source:** pod_a_algebraic/c7-a-w4  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / VALID FRAGMENT (NEW FAMILY; NO SUB-THETA VALUE; CLOSED IF F_P>=MINRANK PROVED)  |  **Auditor:** c7-v-w5
- **Claim:** Hermitian spectral Schatten-p fitting H_p(G)=inf_{M=M* fitting over C} sum_i |lambda_i(M)|^p; laws alpha<=H_p (Cauchy interlacing on I_m), submultiplicative (Hermitian tensor, eigenvalues multiply), H_p=n for p>=1, H_p>=F_p, p->0 Hermitian minrank >=minrank_C=4; numerical C5 4.00-4.41, C7 5.88-6.40 for p=.05-.75.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/hermitian_p_probe.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
  - collapse
- **Exact checks / receipts:**
  - proof of laws checked; H_p>=F_p since Hermitian matrices subset of all fitting matrices
  - README numeric H_p(C7) 5.88-6.40 above theta; H_p(C5) 4.00-4.41 above sqrt5
- **Proof gaps:**
  - evaluate inf over Hermitian p in (0,1); F_p>=minrank conjecture would imply H_p>=F_p>=4>theta
- **Prior-art note:**
  - Hermitian/PSD Schatten variants of minrank; d=1 Schatten-p prior W25.3; no archive exact H_p duplicate found, but same closed behaviour.
- **Notes:**
  - valid new multiplicative family but no strict improvement; H_p>=F_p means only chance if F_p dips; values far above theta

### A-W5-02 — Fractional packing/clique cover theta_f=chi_f(complement) valid multiplicative upper bound: C5 5/2, C7 7/2, G27 9; chi_f (fractional chromatic) submultiplicative but fails F>=alpha (C7 7/3<3, G27 9/2<6); Marton lambda max=log theta; Korner uniform entropy log(n/alpha), complement gives theta_f wall; FI-4 Shearer/block-Marton theta-strength only; N1 Shearerized clique cover collapses to theta_f; N2 hard-core partition function supermultiplicative (C5^2 lambda^2 coefficient 200>35) refuted as upper bound.

- **Pod/source:** pod_a_algebraic/c7-a-w5  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENTS & REFUTATIONS, ALL COLLAPSED/THETA-TIGHT; NO NEW LEAD FOR STRICT BRANCH  |  **Auditor:** c7-v-w5
- **Claim:** Fractional packing/clique cover theta_f=chi_f(complement) valid multiplicative upper bound: C5 5/2, C7 7/2, G27 9; chi_f (fractional chromatic) submultiplicative but fails F>=alpha (C7 7/3<3, G27 9/2<6); Marton lambda max=log theta; Korner uniform entropy log(n/alpha), complement gives theta_f wall; FI-4 Shearer/block-Marton theta-strength only; N1 Shearerized clique cover collapses to theta_f; N2 hard-core partition function supermultiplicative (C5^2 lambda^2 coefficient 200>35) refuted as upper bound.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/scripts/calibrate_fractional.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/submission.json
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - calibrate_fractional.json: theta_f LP primal=dual=2.5,3.5,9; chi_f 2.5,2.3333,4.5; vartheta matches closed forms
  - C5^2 hard-core coefficient check: independent pairs 200 > 35 = [lambda^2] Z_C5^2 => supermultiplicative
  - N1/N2 laws checked at statement level; FI-4 at best Theta<=theta (prior record consistent)
- **Proof gaps:**
  - FI-4 missing code-aware Shearer defect charge; N1 collapse; N2 refuted
- **Prior-art note:**
  - Shannon fractional packing = fractional Haemers on odd cycles; Marton/Korner graph entropy known theta/theta_f bounds; FI-4 prior open card; thread duplicates existing fractional-cover closures.
- **Notes:**
  - fractional clique cover = 3.5 wall (equals fractional Haemers/H_f(C7)=7/2; prior cycle21 A21.1); all entropy invariants theta-tight or lower-side; no strict improvement

### A-W3-02 — O3 Gowers/analytic-rank screen: U^2 LP equals Delsarte theta^d exactly (C5 sqrt5, C7 theta, C5^2 5, C7^2 11.0069157); higher U^k do not vanish on max codes; level-1 analytic-rank bound C7 ~9.22 loose; not a spectral point (prior P4-10/W2-13). O4 tropical rank: C5 closed-neighborhood 0/inf rank 3, C7 5; random integer C5 min 4, C7 min 5; submultiplicativity tested on random 2x2 only (no violation), general proof open; integer >=5>theta.

- **Pod/source:** pod_a_algebraic/c7-a-w3  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SCREENS / CALIBRATION; NO SUB-THETA INVARIANT  |  **Auditor:** c7-v-w5
- **Claim:** O3 Gowers/analytic-rank screen: U^2 LP equals Delsarte theta^d exactly (C5 sqrt5, C7 theta, C5^2 5, C7^2 11.0069157); higher U^k do not vanish on max codes; level-1 analytic-rank bound C7 ~9.22 loose; not a spectral point (prior P4-10/W2-13). O4 tropical rank: C5 closed-neighborhood 0/inf rank 3, C7 5; random integer C5 min 4, C7 min 5; submultiplicativity tested on random 2x2 only (no violation), general proof open; integer >=5>theta.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/gowers_analytic_screen.py
  - runs/phase0/pod_a_algebraic/agents/c7-a-w3/scripts/tropical_valuation_rank.py
- **Laws checked:**
  - domain
  - normalization
  - multiplicativity
- **Exact checks / receipts:**
  - Gowers U^2 table values match Delsarte theta^d to 1e-12
  - max codes have nonzero 3-APs (C7 {0,2,4} 3-AP; C5^2 code 25 ordered 3-APs vs random 9); no independence=>small U^k implication
  - tropical ranks 3 (C5),5 (C7); both >=theta; no sub-theta even granting submultiplicativity
- **Proof gaps:**
  - tropical rank submultiplicativity general proof missing (not needed: value >=5>theta anyway)
- **Prior-art note:**
  - U^2 = Delsarte/theta; analytic rank of fitting tensor non-spectral (P4-10/W2-13); tropical rank prior exploratory; all closed/coarse.
- **Notes:**
  - all screens collapse to theta or are coarse integer >=5; no strict improvement

### A-ROOT-01 — Root LEDGER/BLOCKER synthesize pod results: no strict sub-theta invariant; strongest finite datum box-secant sqrt11<theta (not liftable); open directions box-secant power law, cyclotomic Fourier support, Schatten infimum, non-fitting tensor, entropy defect. OBJECT §0 still states homomorphism monotonicity law (M).

- **Pod/source:** pod_a_algebraic (root LEDGER/BLOCKER/OBJECT)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / VALID SYNTHESIS WITH LISTED DEFINITIONAL/SCOPE CORRECTIONS REQUIRED; POD_REPORT BOTTOM LINE ACCURATE, FOUR ERRATA REPEATED THERE  |  **Auditor:** c7-v-w5
- **Claim:** Root LEDGER/BLOCKER synthesize pod results: no strict sub-theta invariant; strongest finite datum box-secant sqrt11<theta (not liftable); open directions box-secant power law, cyclotomic Fourier support, Schatten infimum, non-fitting tensor, entropy defect. OBJECT §0 still states homomorphism monotonicity law (M).
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/LEDGER.md
  - runs/phase0/pod_a_algebraic/BLOCKER.md
  - runs/phase0/pod_a_algebraic/OBJECT.md
  - runs/phase0/pod_a_algebraic/POD_REPORT.md
  - runs/phase0/pod_a_algebraic/POD_REPORT.json
  - runs/phase0/pod_a_algebraic/agents/c7-a-w5/outputs/part_b_verification.json
- **Laws checked:**
  - synthesis
  - OBJECT_law_M
  - LEDGER_A0
  - LEDGER_W1-D_BLOCKER
  - LEDGER_W2-A
- **Exact checks / receipts:**
  - LEDGER/BLOCKER values match my calibration and audit on all closed objects
  - POD_REPORT.md/json appeared 13:07:38 ET; bottom line matches (no breakthrough; exact collapses; finite box beat only)
  - OBJECT.md 13:07 update STILL contains (M) homomorphism wording at line 19 and G27 minrank=7 wording
  - POD_REPORT point 4 repeats incorrect shorthand 'integer F>=alpha => F(C7)>=4>theta (since alpha=3)' (needs Lemma A route); point 5 repeats coherent-configuration Delsarte scope overclaim and calls Schur-polynomial no-go proved despite Lemma 4.3 proof gap
  - POD_REPORT claims 'Haemers minrank(G27)=7' from w5 part_b_verification: w5 JSON ranks the witness M=I-A (rank 7 over Q and mod 2,3,5,7,11) but this proves only minrank<=7; with alpha=6 lower bound is 6; equality not established by that certificate
  - w5 part_b_verification.json C7^3 size-33 witness independently checked by me with own C7^3 adjacency builder: 33 coords, is_independent True, conflicts 0; w5's upper bound <=33 (slice trap 60760-vertex graph + transfer profiles) is a claimed exhaustive combinatorial certificate, not re-proved by me
- **Proof gaps:**
  - fix OBJECT §0 (M); replace A0 shorthand; soften W1-D proof claim; restrict W2-A to translation schemes
- **Prior-art note:**
  - LEDGER prior-art section says none repeats killed mechanism; my scan agrees except w1-audit's w4 d=1 re-derivation (prior killed) and w1/W2 calibration duplicates, all recorded.
- **Notes:**
  - root synthesis accurate on bottom line (no strict bound); needs four wording/scope fixes before final submission: OBJECT law M, A0 integer argument, W1-D lemma proof status, W2-A non-translation scope

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (29 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/CALIBRATION.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/OBJECT.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_weighted_c5/README.md`, `pod_s_spectral/w1_weighted_c5/outputs/05_calibration.json`, `pod_s_spectral/w1_weighted_c5/outputs/06_type_class_calibration.json`, `pod_s_spectral/w1_weighted_c5/outputs/summary.json`, `pod_s_spectral/w1_weighted_c5/submission.md`, `pod_s_spectral/w2_graphlimit_corner/README.md`, `pod_s_spectral/w2_graphlimit_corner/outputs/02_candidate_corners.json`, `pod_s_spectral/w2_graphlimit_corner/outputs/03_calibration_exact.json`, `pod_s_spectral/w2_graphlimit_corner/submission.md`, `pod_s_spectral/w3_entropy_type/README.md`, `pod_s_spectral/w3_entropy_type/outputs/02_candidates_calibration.json`, `pod_s_spectral/w3_entropy_type/submission.md`, `pod_s_spectral/w4_beyond_closed/README.md`, `pod_s_spectral/w4_beyond_closed/outputs/calibration.json`, `pod_s_spectral/w4_beyond_closed/outputs/ledger.json`, `pod_s_spectral/w4_beyond_closed/submission.md` ...
- **pod_t_tensor** (23 candidate-bearing docs): `pod_t_tensor/BLOCKER.md`, `pod_t_tensor/CALIBRATION.md`, `pod_t_tensor/COMMON_BRIEF.md`, `pod_t_tensor/LEDGER.md`, `pod_t_tensor/OBJECT.md`, `pod_t_tensor/POD_REPORT.json`, `pod_t_tensor/POD_REPORT.md`, `pod_t_tensor/agents/c7-pod-t/README.md`, `pod_t_tensor/agents/c7-pod-t/submission.json`, `pod_t_tensor/agents/c7-t-w1/README.md`, `pod_t_tensor/agents/c7-t-w1/outputs/candidates.json`, `pod_t_tensor/agents/c7-t-w1/submission.json`, `pod_t_tensor/agents/c7-t-w2/README.md`, `pod_t_tensor/agents/c7-t-w2/submission.json`, `pod_t_tensor/agents/c7-t-w3/README.md`, `pod_t_tensor/agents/c7-t-w3/outputs/results_summary.json`, `pod_t_tensor/agents/c7-t-w3/submission.json`, `pod_t_tensor/agents/c7-t-w4/README.md`, `pod_t_tensor/agents/c7-t-w4/submission.json`, `pod_t_tensor/agents/c7-t-w5/CLAIM_LEDGER.md`, `pod_t_tensor/agents/c7-t-w5/README.md`, `pod_t_tensor/agents/c7-t-w5/outputs/calibration.json`, `pod_t_tensor/agents/c7-t-w5/submission.json`
- **pod_l_lower** (20 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/CALIBRATION.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/OBJECT.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/outputs/calibration.json`, `pod_l_lower/members/c7-l-w3/outputs/calibration_stdout.txt`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (25 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/CALIBRATION.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/OBJECT.md`, `pod_e_entropy/POD_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/outputs/02_exact_calibration.json`, `pod_e_entropy/members/c7-e-w2/outputs/04_scalar_calibration.json`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/outputs/c5_calibration.json`, `pod_e_entropy/members/c7-e-w4/outputs/eoh_calibration.json`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/calibration_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/calibration_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (22 candidate-bearing docs): `pod_a_algebraic/BLOCKER.md`, `pod_a_algebraic/CALIBRATION.md`, `pod_a_algebraic/LEDGER.md`, `pod_a_algebraic/OBJECT.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/outputs/01_box_calibration.json`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/outputs/calibration_anchors.json`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/outputs/entropy_calibration.json`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/outputs/lead_calibration.json`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.

