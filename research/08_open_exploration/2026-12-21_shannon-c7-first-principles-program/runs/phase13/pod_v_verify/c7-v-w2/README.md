# c7-v-w2 — Phase 13 audit: Pod L m=4 α closures; Pod S m=5/higher θ-tight quotient screening

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-111; tree-6be26c8968d658d3). **Scope:** only `runs/phase13/pod_v_verify/c7-v-w2/`; targets read-only `runs/phase13/pod_l_lower/` and `runs/phase13/pod_s_spectral/`. **Status:** FINAL. Roots audited: Pod L PHASE13_RESULTS/LEDGER/BLOCKER/POD_REPORT/ROSTER + w1–w5; Pod S PHASE13_RESULTS/LEDGER/POD_REPORT/README + w1–w5. No Pod E dir in phase13.

## Bottom line

**No complete proof of Θ(C7); corridor unchanged `3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954`; no finite-only Θ claim.** Pod L closes m=4 quotient α by direct MILPs/no-16 certificates **without α(C7^4)=108**: five exact values + one interval {14,15}; Pod S finds 12/14 m=5 orbits θ-tight to target numerically but α lower only28–38 far below θ57.42, exact α/Θ-tightness open; screening negative. **Authority only `108≤α(C7^4)≤112` (Lean upper114); 108 is not exact and never used as upper.** Initial lead α343/all-vertex and w1 α0/empty MILP outputs were model-build bugs, caught and not used.

## 1. m=4 α direct exact closures (Pod L; my receipts 134 etc.)
| H | deg | Phase12 | Phase13 | certificate |
|---|---:|---|---|---|
| (1,1,1,3) |78| [15,16] | **15 exact** | w1 no-16 feasibility Σfree≥15 kInfeasible 148.4s nodes5629 hasxFalse (264 free,8640 edges) + verified15-set w1/w5 (0 conflicts; my receipt134) |
| (1,1,1,2) |72| [15,16] | **15 exact** | w1 no-16 kInfeasible 244.9s nodes26301 hasxFalse (270 free,8280 edges) + verified15-set |
| (0,1,2,3) |80| [14,16] | **14 exact** | w3 HiGHS max-MIS kOptimal inc14=ub14 gap0 128.3s +14-set (my receipt) |
| (1,1,2,2) |76| [14,16] | **14 exact** | w3 kOptimal inc14=ub14 gap0 347.4s; w1 no16 kInfeasible85.2s nodes4649 also α≤15 |
| (0,1,1,3) |74| [14,16] | **14 exact** | w4 MILP kOptimal inc14 witness_valid 120.3s (non-tight θ16.576864) |
| (0,1,1,2) |68| [14,16] | **14≤α≤15** | lower14 w4/w5 verified; w1 no16 kInfeasible149.0s nodes32594 ⇒α≤15; w4 kTimeLimit dual bound −14 also α≤15; no15 witness; exact14 vs15 open |

No16 in all six: w1 no16 for {1113,1112,1122,0112}; w3 kOptimal14 for {0123,1122}; w4 kOptimal14 for {0113}; overlaps. Outside six: **α(1,1,2,3)=15 exact** retained from phase12 w3 own MILP kOptimal78.3s; α(0,0,1,2) non-tight=10 prior. Correct lift bound from α(C7^4)≤112 gives m≤16 only; Phase12 upper15 via invalid exact108 retracted (`P12-CORR-ALPHA108`). Lifts: 15-set→105 words rate `105^{1/4}=3.201085873`; 14-set→98 words rate `3.146346284`, both below3.2588407547; no Θ movement; finite values do not prove Θ(Q_H)=θ(Q_H).

**Invalid solver artifacts refused:** lead initial `alpha_milp.py` wrong addRows starts (length2E vs E+1) produced kOptimal size343 set all vertices bad_pairs13377; w2 marked INVALID. w1 initial `alpha_exact_phase13.py` addVars domains [−1,0] produced kOptimal alpha0 empty; invalid. w1 invalid files removed; lead output overwritten by fixed run as kTimeLimit size14 bad_pairs0 lower-only; log retains old trace. No invalid value in final exact claims. w5 `bb_lower` is actual incumbent lower not upper; B&B timed out no upper proof. w4 deg68 kTimeLimit not exact.

## 2. m=4 θ numeric and mislabel
θ=3.317667207394096; θ^4/7=17.307456172184565 (my receipt132). w2 numeric HiGHS LP: six Lovasz-tight: (0123),(1112),(1113),(0112),(1122),(1123) θ≈17.307456172; non-tight (0012)deg62 θ11.006915699, (0113)deg74 θ16.576864043. Schrijver θ′: deg68 17.180196128<θ; deg74 15.367024989<θ (so deg68 not θ′-tight). **w5 README table mislabels θ′ as θ for (0112)17.180196 and (0113)15.367025; use w2 θ.** θ values numerical LP not exact algebraic; no θ′ m5 obtained.

## 3. m=5 independent-line quotient screening (Pod S; my receipts 131/133)
F7^5 projective lines2801: bad121, admissible2680; signed-coordinate-permutation orbits14 sizes[40,80,80,80,120,120,160,160,160,160,240,320,480,480] (my independent receipt131 matches; m4 total400=40bad+360admissible,8 orbits sizes[24,32,32,32,48,48,48,96]). Quotients 2401 vertices, degrees188–242. Numeric theta all14 w2: target θ^5/7=57.420379785867276; **12 θ-tight numerically** (within1e-8; max dev1.5e−9); **non-tight only R00(00012) θ36.517283269184=θ³ and R05(00113) θ54.996518237044**. θ′ m5 not obtained (open). w5 independently checked only9/14 theta (consistent with w2); other5 worker-only. α lower w3 ILS all14 **independently verified by me receipt133**: sizes [28,37,37,36,38,36,37,36,38,36,36,37,37,37], all 0 conflicts. α upper=floorθ: R00 36, R05 54, others57. Lower ratios .627–.767; best R00 .7668 non-tight; tight reps .627–.662. Exact α open all14; no lift bound (no authoritative α(C7^5) upper used); no candidate certified α/θ near1; no Θ(Q_H)=θ proof; screening negative finite.

## 4. Lift equality & structured 2D (Pod S w4)
General H≤F7^m dim d, |H|=7^d, H∩D_m={0}: α^H(C7^{mn})=|H|^n α(Q_H^n), Θ(C7)^m≥|H|Θ(Q_H); proof via preimage/descent works even π not injective. θ(Q_H)≤θ^m/|H|; if θ(Q_H)=θ^m/|H| and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ(C7); one-way only; contrapositive. m5 target θ^5/7; m6,d2 target θ^6/49=27.214530150. **H3⊕H3** basis(1,2,3,0,0,0),(0,0,0,1,2,3): Q=Q3⊠Q3, θ=target, α=21 exact from phase9 α(Q3²)=21, ratio21/27.21453=.7716; theta-tightness open. H2⊕H4 θ17.307<target; K49⊠C7² ratio.9085 but θ11.0069 far below target27.2145, cannot trigger equality. No promising 2D found. Phase9 finite theorem α(Q_H²)=21 stands; no all-n proof.

## 5. Root docs audit / doc issues
Pod L root accurate on direct exact values, no108 input, retraction; Pod S root honest numerical/no proof/no exact α. Fixes: (a) Pod L no16 coverage sentence 'four w1 + two w3' omits w4 kOptimal14 covering (0113) and double-counts overlap1122; use w1{1113,1112,1122,0112}+w3{0123,1122}+w4{0113}. (b) w5 README θ′ mislabel as above. (c) w4 docstring 'two theta-tight' wrong for deg74. (d) w2 phase13_summary per_graph_MILP_snapshot stale intermediate deg74 −15.512/not certified and deg68 upper16; superseded w4 deg74 exact14 and w1 deg68 upper15. (e) root says invalid outputs removed; lead JSON overwritten valid lower non-upper, log retains old trace; no invalid value cited. (f) w5 `bb_lower` incumbent lower naming. (g) Pod S θ numerical; w5 partial9/14, w3 witnesses/w4 not audited by w5; I verified witnesses; 'certified α/θ' uses numeric θ and floorθ upper. No proof overclaim; no complete proof of Θ(C7); no corridor movement.

## Receipts
`scripts/60_entropy_indep.py` carried; `scripts/140_build_submission_p13.py` → `submission.json` (7 entries: VALID×1, VALID_FRAGMENT×5, PRIOR_ART×1; 8 doc issues); carried 03/04/poll. Outputs: `131_line_orbits_check.txt` (m4/m5 line counts/orbits), `132_theta_constants_check.txt` (θ targets/m5 values), `133_m5_witness_check.txt` (all14 m5 independent sets verified), `134_m4_alpha_witness_check.txt` (w1 15-sets and w4 deg74 witness verified), `phase13_poll.log`, `pod_l_snapshot_final.json`, `pod_s_snapshot_final.json`.
All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
