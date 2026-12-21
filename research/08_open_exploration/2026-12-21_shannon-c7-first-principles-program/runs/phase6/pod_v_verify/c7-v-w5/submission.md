# c7-v-w5 Phase-6 submission — Pod T audit + Pod E boundary check + spot checks

**No complete proof; no Q(T)=3; no Q~<theta.** NO complete proof; corridor unchanged. Pod T phase6: E77_0,E77_10,E77_11,E77_24 newly sealed Q(T)>=4 by exact symmetric Krawczyk40 (w5+w1 exact-rational audits for 0,10,11; w1 exact audit for 24, w5 pending at poll); E77_10 also explicit rational symmetric M,M,C verified exact. Remaining certificate-less hard set now 5: E77_6,E77_13,E77_16,E77_28,F567_O34_allones — symmetric rank40 exact points not found (best high residuals 1e-6..1e-5; converged sym ranks ≤39), numeric only; no Q(T)=3 witness, no Q~<theta/H<theta. w4 full 594 extended screen:57 provisional flags all refined down (55→≤2.2e-8, outlier2.85e-16) => false alarms, no Q=3. F2 slice: valid F2-only Q_F2>=4 on size21 strata; no C/R/H implication. Pod E boundary counterexample independently verified at s=u1,n=3: exact Wp=theta^-3 1 in Q(u) all343, W1 PSD with zero eig ⇒ KKT global minimizer, TRMI ratio .093411<1/8 fails, RENI32 .71845<1 fails, qx/Δ/H floors fail; s=u1 boundary only, no s>u1 counterexample yet; no strict Theta(C7) bound. G_p block lemma proof valid; B(p) carried p*=.1238182; top-k product conjecture numerically no violation (minP=1) but open. alpha(Q_H^2)[21,22] carried; H3 prior C≤5/4 not rigorous, universal H3 open. No new all-T beyond ≤6 offdiag; no complete proof.


## P6-PODT-SYM-SEALS — VALID computer-assisted exact seals (symmetric Krawczyk40 + exact-rational audits) for E77_0,10,11,24 ⇒ Q(T)>=4/all admissible H>=4>theta; E77_10 additionally explicit rational map

**Pod:** Pod T phase6 c7-t-w3/c7-t-w1/c7-t-w5/c7-t-w2 + my verification  
**Claim:** Symmetric ansatz (swap-invariant support): remaining hard 77 tensors E77_0,E77_10,E77_11,E77_24 have exact symmetric Krawczyk40 certificates (40 distinct equations cover all64 rows) and/or explicit rational symmetric maps ⇒ Q(T)>=4.

**Checks:**
- `symmetry`: w5 reproduce_symmetries + w4 symmetry_check: E77_0,6,10,11,13,16,24,28 invariant swap01; F567 swap12; S3 mode autos identity+transposition; 64 rows collapse to 40 equation orbits (16 fixed+24 pairs; 24 duplicates). I checked logic: if support invariant under swapping modes a,b and (M,M,C)T=D4, all64 target entries covered; solving 40 distinct symmetric equations with full rank40 in56 vars + exact interval inclusion yields real symmetric solution, hence valid full maps (A,B,C)=(M,M,C).
- `E77_0`: w3 p6_krawczyk40_all: PASS margin9.993839e-11 r1e-10. w5 exact audit exact_audit_sym40_E77_0: exact rank J40/J56/Jsel[40,40], r1e-10 inclusion all40, margin9.99991200956174e-11 ACCEPT. w1 audit ACCEPT margin9.999910681917e-11. w1 README: exact full64x84 maps rank64 at persisted center, so general submersion too.
- `E77_10`: w3 PASS margin9.8886166684e-11. w5 exact ACCEPT margin9.998524162627578e-11; w1 ACCEPT 9.998524162628312e-11. w2 symmetric_signed_search: explicit rational symmetric M,M,C; I independently verified over Q exact D4 (outputs/w2_symmetric_E77_10_verify.txt): M rows [[0,0,0,0,0,0,1],[0,1,1,0,1,0,0],[0,1,1,1,1,0,0],[0,1,0,0,0,1,-1]]; C rows [[1,1,-1/2,0,-1/2,0,0],[0,-1,-1/2,1,-1/2,1,0],[0,-2,-1,1,1,2,0],[0,1,-1/2,0,-1/2,0,0]]; support E77_10 canonical O34 swap01 invariant. So explicit map + audit double.
- `E77_11`: w3 PASS margin9.995604344226194e-11. w5 exact ACCEPT margin9.999934214022232e-11; w1 ACCEPT 9.999931378503973e-11.
- `E77_24`: w3 fast_rem trial1 residual3.78197024400281e-16 KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS margin9.975826414931888e-11; p6_krawczyk40_all.json status PASS. w1 audit_krawczyk40_w3_E77_24.log/json: exact-rational ACCEPT margin9.999801810966952e-11. w5 exact audit E77_24 not present at final poll (w5 README finalized earlier at remaining6 pending); w1 exact audit + w3 certificate sufficient; pending w5 confirmation.

**Exact checks/outcomes:**
- E77_0,E77_10,E77_11 exact w5+w1 audits ACCEPT; E77_24 w1 exact audit ACCEPT; all margins ~9.99e-11; exact rank40 for distinct symmetric Jacobian
- E77_10 explicit rational symmetric maps verified independently over Q exact D4
- w1 README: persisted centers E77_0/10/11 have full64x84 maps rank64 too (generic submersion); symmetric40 alone would only give existence, full rank64 gives Zariski-open dense generic stratum for these centers
- new remaining certificate-less set 5: E77_6,E77_13,E77_16,E77_28,F567_O34_allones. No Q=3/no Q~<theta

**Verdict:** VALID computer-assisted exact seals (symmetric Krawczyk40 + exact-rational audits) for E77_0,10,11,24 ⇒ Q(T)>=4/all admissible H>=4>theta; E77_10 additionally explicit rational map
**Proof gaps:** finite-tensor only; does not prove all-T Q>=4 or all remaining5; no Theta(C7) bound
**Prior art:** prior programme W1-TENSOR-03; new finite seals
**Receipts:** outputs/w2_symmetric_E77_10_verify.txt; .../c7-t-w1/outputs/audit_krawczyk40_w3.log; .../c7-t-w5/outputs/exact_audit_sym40_E77_0.json

## P6-PODT-REMAINING — OPEN/NUMERIC ONLY for remaining5; E77_24 sealed via w1 audit; no complete all-hard proof

**Pod:** Pod T phase6 c7-t-w3/c7-t-w1 + lead sym probes  
**Claim:** Remaining certificate-less hard candidates after E77_0,10,11,24 seals: E77_6, E77_13, E77_16, E77_28, F567_O34_allones. Any symmetric rank40/Krawczyk or general rank64?

**Checks:**
- `E77_6`: w3 all: RANK40_FOUND_HIGH_RESIDUAL_NO_PASS / NO_RANK40_SYMMETRIC_POINT; p6_refine_rank40: NO PASS best rank40 residual8.829206109084005e-06 (rank40 hits5); w1 sym scan converged max rank39 (9/12 converged); lead sym maxrank39 at exact residual. No symmetric rank40 exact point found.
- `E77_13`: w3: RANK40_FOUND_HIGH_RESIDUAL_NO_PASS; refine NO PASS best rank40 residual8.380097853243471e-07 (rank40 hits8); w1 converged max39; lead rankhist had rank40 but high residual; no exact pass.
- `E77_16`: w3 fast best maxrank40 res1.027776123848275e-05; refine running at poll; w1 converged max39; lead max39. No pass.
- `E77_28`: w3 fast best maxrank40 res2.0908480263593116e-05; RANK40_FOUND_HIGH_RESIDUAL_NO_PASS; w1 converged max39. No pass.
- `F567_O34_allones`: w3 fast best maxrank40 res2.090848026347038e-05 (identical residual to E77_28? w3 refine says F567_O34 == E77_28 tensor? False); RANK40_FOUND_HIGH_RESIDUAL_NO_PASS; w1 converged max39 (6/10). No exact pass; general numeric ranks max58-59 still.
- `general rank64`: no new general 84-var rank64; symmetric40 nonexistence not proven (randomized searches only); rectangular r<64 cert not produced; no Q=3 witness; no Q~<theta

**Exact checks/outcomes:**
- remaining5 E77_6,13,16,28,F567: no symmetric rank40 exact pass; best symmetric rank40 residuals 8.8e-6,8.4e-7,~1e-5,2.1e-5,2.1e-5; converged sym rank≤39 (w1); numeric only
- no Q(T)=3 witness; no Q~<theta; no H<theta; no exact rank40 nonexistence proof; w5 README remaining set includes these6 before E77_24? see w5 final

**Verdict:** OPEN/NUMERIC ONLY for remaining5; E77_24 sealed via w1 audit; no complete all-hard proof
**Proof gaps:** Q(T)>=4 for remaining5 unproved; no Q=3/H<θ; rank40 symmetric nonexistence unproved
**Prior art:** n/a
**Receipts:** .../c7-t-w3/outputs/p6_refine_rank40.log; .../c7-t-w1/outputs/sym_rank_scan_converged_summary.json; .../c7-t-w3/outputs/p6_fast_rem.log

## P6-PODT-EXTENDED — NUMERICAL FALSE POSITIVES (refined down); screen complete 594, no Q=3

**Pod:** Pod T phase6 c7-t-w4 extended D4-failure screen + flag refinement  
**Claim:** Full 594-candidate extended screen and all provisional flags refined; any real D4 failure/Q=3 candidate?

**Checks:**
- `full_screen`: extend_screen_full.json: num_candidates594, num_flagged57 (rms>1e-11 with 2 low-budget starts) all algebraic prod_linear/poly_ijk on size7 blocking supports (nnz14,offdiag7, mod ranks all7).
- `refinement`: refine_all.json 55 entries: all refined best_rms dropped; max best_rms 2.2022256011127802e-08 (most ≤1e-12; e.g. alg_77_0 6.6e-17, alg_p3_28 1.9e-15, alg_p3_16_prod_linear 2.17e-10); refine_outliers alg_77_29_poly_ijk→2.849e-16. No confirmed D4 failure; flags are LS basin/budget artifacts. 2 flags not in refine_all? 57 flagged vs55 refined; no evidence.
- `enum_blocking7`: incomplete (p3 count≥475 before stop), no claim.
- `Q3`: no Q(T)=3 witness anywhere; numeric D4 residuals~1e-16 diagnostics only.

**Exact checks/outcomes:**
- 594 candidates,57 provisional flags; refine_all55 all dropped to ≤2.20e-8, outlier2.85e-16 → false alarms; no confirmed D4 failure
- no Q=3 candidate; no new hard candidate confirmed; screen no all-T extension

**Verdict:** NUMERICAL FALSE POSITIVES (refined down); screen complete 594, no Q=3
**Proof gaps:** no proof all algebraic families solvable; residual>1e-11 threshold heuristic; no all-T beyond≤6
**Prior art:** none
**Receipts:** .../c7-t-w4/outputs/extend_screen_full.json; .../c7-t-w4/outputs/refine_all.json; .../c7-t-w4/outputs/refine_outliers.json

## P6-PODT-F2SLICE — VALID F2-ONLY STRUCTURAL RESULT; not usable as complex Q~ seal

**Pod:** Pod T phase6 c7-t-w5 F2 slice strata evidence  
**Claim:** All 16384 F2 7x7 matrices with diagonal1 and offdiag support only cycle edges have rank≥4 ⇒ all-T Q≥4 over F2 for size21 slice strata rel(0,±1).

**Checks:**
- `evidence`: F2_slice_strata_evidence.json: num_matrices16384, rank_distribution {4:49,5:2226,6:9235,7:4874}, min_rank4, example_min_bits2457. Exhaustive enumeration consistent with count 16384=2^14.
- `scope`: F2-only finite-field statement. It does NOT imply complex/real plain subrank Q(T)>=4 or H(T)>=4; no field-lift theorem. Root PHASE5_RESULTS says 'over F2'; treat as F2 structural observation, not Θ(C7)/H seal.
- `logic`: For T=sum_x e_x⊗3 w_x with w_x supported in N[x] and T(x,x,x)≠0, rows w_x over F2 form diag1 cycle-support matrix rank≥4; four independent rows give F2 maps to D4 ⇒ Q_{F2}(T)>=4 on those strata.

**Exact checks/outcomes:**
- exhaustive 16384 ranks min4; valid F2-only statement
- no complex/real consequence; earlier Pod V flagged reported-unverified; w5 supplies evidence, valid F2-only

**Verdict:** VALID F2-ONLY STRUCTURAL RESULT; not usable as complex Q~ seal
**Proof gaps:** no lift from F2 to C/R; no all-T over C; no Theta consequence
**Prior art:** n/a; finite field
**Receipts:** .../c7-t-w5/outputs/F2_slice_strata_evidence.json

## P6-PODE-BOUNDARY — VALID COUNTEREXAMPLE at boundary s=u1,n=3 to TRMI(1/8) & RENYI(3/2); scope boundary only; no complete Θ proof

**Pod:** Pod E phase6 boundary counterexample (c7-e-w1/w2/w5) + my independent verification  
**Claim:** At s=u1,n=3, p=uniform on H={x0+2x1+3x2=0 mod7} (|H|49) is certified-global minimizer Wp=θ^-3 1 and violates TRMI(1/8) and RENYI(3/2); boundary only s=u1, no s>u1 counterexample yet.

**Checks:**
- `exact`: My independent Q(u), u^3=2u^2+u-1, u=u1=1/(2cos(pi/7))≈0.554958: for every x∈F7^3, Σ_{y∈H}u^{a(x,y)}/49 = θ^{-3} exactly; m_rep=(-1/49)+(2/49)u+(4/49)u^2; H size49 distinct; m float0.02738429342151753; numeric Wp residual1.04e-17. θ^{-1}=(1+2u)/7.
- `global minimizer`: W1(s=u1)=I+u1 Adj(C7): eigenvalues min≈7.2e-17=0, max2.109916 ⇒ PSD; W=W1^{⊗3} PSD. Quadratic p^T W p on simplex, Wp=m1 for all states + p≥0 satisfies KKT ⇒ global minimizer.
- `TRMI`: H=ln49=3.8918202981106265; Δ=(H+ln m)/3=0.09801154512348405; Iq=3.147748615734456; nΔ/Iq=0.09341109194701237 <1/8=0.125 ⇒ 8Δ<Iq/n TRMI fails (margin -.0315889).
- `RENYI`: Et=p^T(W1^{1.5})^{⊗3}p=0.023292227337195992; D32=3.2740858587354964; 8nΔ/D32=0.7184530841448684<1 ⇒ RENI(3/2) fails (8Δ<D32/n).
- `collision floor`: qx=(p·p)/m=0.7452506789629328 > θ^{-3/8}=0.6378046665213725; Δ=0.098011545 < lnθ/8=0.1499077359475; H=3.89182 < (9/8)3lnθ=4.04750887.
- `scope`: s=u1 boundary only (W1 singular PSD min eig0); for s>u1 W1 indefinite; no s>u1 counterexample claimed; does not by itself give strict Θ(C7) upper or complete proof; corrects any all-stationary/all-s proof assuming TRMI.

**Exact checks/outcomes:**
- my independent exact Q(u) check all343 states Wp=θ^-3 1 true; KKT/PSD global-minimizer verified
- TRMI ratio .093411<.125 fail; RENI32 .71845<1 fail; qx/Δ/H floors fail; numbers match w2 receipt 71_face_counterexample_exact.txt and w1 JSON
- valid at s=u1,n=3 only; no s>u1 counterexample yet

**Verdict:** VALID COUNTEREXAMPLE at boundary s=u1,n=3 to TRMI(1/8) & RENYI(3/2); scope boundary only; no complete Θ proof
**Proof gaps:** no s>u1 counterexample; no all-n statement; counterexample does not produce strict Θ(C7) bound; global optimality relies on PSD+KKT (valid)
**Prior art:** entropy programme Pod E carried; new phase6
**Receipts:** outputs/pod_e_boundary_counterexample_verify.txt; outputs/pod_e_boundary_counterexample_verify.json; runs/phase6/pod_v_verify/c7-v-w2/outputs/71_face_counterexample_exact.txt

## P6-SPOT-GP-QH-H3 — SPOT CHECK: carried results unchanged; top-k conjecture numerically supported (not proved); no new complete proof

**Pod:** Phase6 spot checks Pod A G_p/topk, Pod L alpha, Pod S H3  
**Claim:** Spot-check carried/new G_p claims, alpha(Q_H^2), H3; top-k product conjecture numeric tests; no new complete proof.

**Checks:**
- `G_p`: Carried phase5 proof B(p)=2^{p-1}(5+2^p) (not independently reproved here); phase4 block-identity lemma proof valid; p*=.1238182048518635; no subtheta matrix; p<p* open; G_p>=H_f open. Pod A phase6 top-k product conjecture tests: w1 product_d2/d3 minP=1.0 (best identity/perturbed), w2 general d1/d2 min logprod0 product1, lead real/complex d2 min P_top7=1.0 below1 false; w3 families d2-4 done no violation reported; no counterexample found; conjecture open (numeric only).
- `alpha_QH2`: Carried [21,22] (phase4 exact chain); Pod L phase5 tested75 Aut orbits size22 lifts UNSAT but orbit enumeration incomplete ⇒ not proof alpha=21; no 22-set; phase6 L not independently audited here.
- `H3`: Carried: prior C≤5/4 claim not rigorous (rho2(Q)≤4.0066 numeric SDP residual not exact PSD); exact disjunction rho2(Q)≥4.09878 OR H3 C≤5/4 fails; exact universal C≥5/4 from C5²; if rho2(Q)=4 C≥21/16=1.3125; numerical C≥1.30820; size-dependent bound proved; universal finite H3 open. Not independently audited in phase6.

**Exact checks/outcomes:**
- G_p topk tests no violation; minP=1; not proof; no subtheta G_p matrix; p<.1238 open
- alpha[21,22] carried; 75-orbit test partial not proof α=21; 22-set none
- H3 C≤5/4 not rigorous; exact disjunction; universal H3 open; no new proof

**Verdict:** SPOT CHECK: carried results unchanged; top-k conjecture numerically supported (not proved); no new complete proof
**Proof gaps:** top-k product conjecture open; G_p p<p* open; alpha exact open; H3 open
**Prior art:** carried Pod A/L/S programme
**Receipts:** .../c7-a-w1/outputs/01_product_d2.log; .../c7-a-w1/outputs/01_product_d3.log; .../lead/outputs/topk_product_search_d2.json

## P6-PRIOR-ART-HYGIENE — PRIOR_ART + HYGIENE/ERRATA

**Pod:** c7-v-w5 prior-art + hygiene  
**Claim:** Prior art/novelty and documentation/hygiene checks for phase6 Pod T + Pod E.

**Checks:**
- `prior`: Q~ programme prior W1-TENSOR-03/stage11; tensor subrank/slice rank/flattening entropy classical; Q_H quotient prior cycle18 S18.1; F2/rho2 prior Lasserre2; VBP prior external; TRMI/EOI entropy programme prior Pod E phases0-5 (no external TRMI counterexample found in archive; prior stationary-class theorem from phase5). No prior symmetric Krawczyk40 seals for these hard tensors found.
- `hygiene`: w3 early README/submission stale re E77_0 etc (p6 JSON updated later); w5 README finalized before E77_24 discovered (says remaining6 incl E77_24 pending); need update ledger: remaining5 E77_6,13,16,28,F567 after w1 E77_24 audit; w1 earlier own E77_0 Krawczyk negative superseded by corrected audit on w3 point (w5 notes w1 log buggy/superseded); many ResourceWarnings unclosed files from workers; lead stray rank64_E77_17.npy from phase5 was removed per phase6 brief (report); no new .npy from lead at poll? phase6 no rank64 npy new; Pod T root docs absent at final poll (only brief) maybe later; w4 full screen complete, enum incomplete; F2 slice described as reported-unverified in brief but w5 evidence now supplied (F2 only).

**Exact checks/outcomes:**
- Q~ prior art carried; no prior exact seals for remaining hard tensors
- stale docs: w5 README remaining6 before E77_24; w3 README early; update remaining5
- phase6 root docs not present at final poll (only brief); lead sym automation output; no complete proof

**Verdict:** PRIOR_ART + HYGIENE/ERRATA
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase6.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete proof; corridor unchanged. Pod T phase6: E77_0,E77_10,E77_11,E77_24 newly sealed Q(T)>=4 by exact symmetric Krawczyk40 (w5+w1 exact-rational audits for 0,10,11; w1 exact audit for 24, w5 pending at poll); E77_10 also explicit rational symmetric M,M,C verified exact. Remaining certificate-less hard set now 5: E77_6,E77_13,E77_16,E77_28,F567_O34_allones \u2014 symmetric rank40 exact points not found (best high residuals 1e-6..1e-5; converged sym ranks \u226439), numeric only; no Q(T)=3 witness, no Q~<theta/H<theta. w4 full 594 extended screen:57 provisional flags all refined down (55\u2192\u22642.2e-8, outlier2.85e-16) => false alarms, no Q=3. F2 slice: valid F2-only Q_F2>=4 on size21 strata; no C/R/H implication. Pod E boundary counterexample independently verified at s=u1,n=3: exact Wp=theta^-3 1 in Q(u) all343, W1 PSD with zero eig \u21d2 KKT global minimizer, TRMI ratio .093411<1/8 fails, RENI32 .71845<1 fails, qx/\u0394/H floors fail; s=u1 boundary only, no s>u1 counterexample yet; no strict Theta(C7) bound. G_p block lemma proof valid; B(p) carried p*=.1238182; top-k product conjecture numerically no violation (minP=1) but open. alpha(Q_H^2)[21,22] carried; H3 prior C\u22645/4 not rigorous, universal H3 open. No new all-T beyond \u22646 offdiag; no complete proof.",
 "key_findings": [
  "4 new symmetric Krawczyk40 seals E77_0,10,11,24 (margins ~1e-10; exact rank40; w5+w1 exact audits for first3, w1 for24; w5 pending24)",
  "E77_10 explicit symmetric rational M,M,C exact D4 independently verified; mode-swap symmetry supports all8 E77 + F567; 64\u219240 equations",
  "remaining5 numeric only E77_6,13,16,28,F567; w3 refine best high residuals 8.8e-6,8.4e-7,1e-5,2.1e-5; w1 converged sym maxrank39",
  "w4 full screen594 57 flags; refine55 all dropped \u22642.2e-8, outlier2.85e-16; no confirmed Q=3/D4 failure",
  "F2 slice exhaustive16384 minrank4 valid F2-only, no complex/H implication",
  "Pod E boundary counterexample verified exact Wp, KKT PSD global min, TRMI/RENI fail at s=u1,n=3 only",
  "G_p block lemma valid; B(p) carried; top-k product tests no violation minP1; alpha[21,22], H3 disjunction carried",
  "remaining hard no Q=3/no Q~<theta/no H<theta/no all-T beyond\u22646; root Pod T phase6 only brief at poll; w5 README stale remaining6 before E77_24; update remaining5"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase6.txt",
  "outputs/w2_symmetric_E77_10_verify.txt",
  "outputs/pod_e_boundary_counterexample_verify.txt",
  "outputs/pod_e_boundary_counterexample_verify.json"
 ]
}
```
