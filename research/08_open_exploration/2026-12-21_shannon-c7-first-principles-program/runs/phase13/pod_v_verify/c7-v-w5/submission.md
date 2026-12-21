# c7-v-w5 Phase-13 submission — m4 alpha closures, m5 theta-tight screening, alpha(C7^4) record, hygiene

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Phase13 m4 alpha closures: exact alpha15 for(1,1,2,3) (phase12 w3 kOptimal15 78.3s,witness verified w2/w5; no108 used); exact alpha14 for(0,1,2,3) (phase13 w3 kOptimal14 128.3s); exact alpha14 for non-tight(0,1,1,3)deg74 (phase13 w4 kOptimal14 120.3s); exact alpha10 for non-tight(0,0,1,2) (phase12 w4). Remaining theta-tight not exact: (1,1,1,3)15<=alpha<=16,(1,1,1,2)15<=alpha<=16,(1,1,2,2)14<=alpha<=16,(0,1,1,2)14<=alpha<=16; upper16 via7m<=alpha(C7^4)<=112, bare theta17; no16-set. INVALID artifacts: Pod L lead first alpha_1113 kOptimal343 bad_pairs13377 due HiGHS duplicate edge matrix error/MIP0 rows; Pod L w1 alpha_1113.json stale kOptimal alpha0 witness[] due variable bounds[-1,0]; both not alpha closure; lead later corrected kTimeLimit size14 valid. w2 verified all available witnesses True. alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); 108 NEVER upper; phase12 stale upper15 via108 retracted; corrected upper16 via112. m5: 2801 lines,121 bad,2680 admissible,14 orbits; theta target theta^5/7=57.42037978586719; all14 numeric LP:12 theta-tight within~2.6e-11 incl (00123,11112,11113,00112,01112,01113,11122,11133,01122,11123,01123,11223), 2 non-tight (00012 theta36.517283269,00113 theta54.996518237); theta-tightness Θ(Q_H)=θ(Q_H) OPEN all12; numerical LP not exact cert; m5 alpha ILS lower only (R00 28,R01/R02 37 etc) far below57; no theta-tightness proof/counterexample; lifts105/98 below carried lower3.258840745. n2 B&B LB1/16 correction retracted; correct0; Phase11 LB.0908519569864053 valid; n2 global open. alpha(Q_H²)=21 carried; theta(Q),Theta(C7) open; no Pod T phase13. Hygiene binary .npz/.npy/.bin outputs flagged; roots absent at poll. No complete proof.


## P13-M4-ALPHA-CLOSURES — VALID PARTIAL exact m4 alpha closures (4 of8 exact); remaining4 OPEN brackets; INVALID artifacts flagged; no alphaQH2/theta proof

**Pod:** Pod L phase12/13 w1-w5, Pod V w2/w3 + my audit  
**Claim:** Phase13 m4 alpha closures: exact alpha values for 8 independent-line quotient graphs Q_H (343 vertices); verify claims, alpha(C7^4) misuse, oracle/witness and upper bounds.

**Checks:**
- `exact_closures`: VALID exact integer MILP optima not using alpha(C7^4)=108: (1,1,2,3) deg80 alpha=15 via phase12 Pod L w3 HiGHS kOptimal incumbent15 upper15.000000000000036(gap0)78.3s; witness15 independent verified by w2/w5; (0,1,2,3) deg80 theta-tight alpha=14 via phase13 Pod L w3 kOptimal incumbent14 upper14.0 gap0 128.3s; (0,1,1,3) deg74 non-tight alpha=14 via phase13 Pod L w4 kOptimal alpha14 valid witness120.3s; (0,0,1,2) deg62 non-tight alpha=10 via phase12 w4 kOptimal1.3s. Integer objective upper15.000000000000036 implies <=15.
- `remaining`: Four theta-tight not exact: (1,1,1,3)deg78 lower15 (phase13 w5 recovered15; w1 ILS15 verified w2), upper16; (1,1,1,2)deg72 lower15, upper16; (1,1,2,2)deg76 lower14, upper16; (0,1,1,2)deg68 lower14, upper16. Upper16 from lift 7m<=alpha(C7^4)<=112; bare theta upper17. No16-set found. w4 deg68/deg74 phase13 logs intermediate (deg68 BestBound~-16.03 =>alpha<=16; deg74 solved exact14 not15); phase13 root not present at poll; no exact for the four.
- `lifts`: 15-set lifts to105-word code in C7^4 rate3.201085873; 14-set lifts98 rate3.146346284; both below carried lower3.258840754745; no corridor movement/no alpha(Q_H²)/theta equality proof.
- `INVALID_artifacts`: Pod L lead phase13 alpha_1_1_1_3.json first run: HighsModelStatus.kOptimal size343 all vertices bad_pairs13377=all edges, time0; log shows HiGHS ERROR duplicate sparse matrix entries for index50 -> MIP has0 rows/0 nonzeros, presolve empty Optimal -343. INVALID model bug (edges duplicated because S includes both s and -s); later corrected rerun kTimeLimit25.1s size14 valid. Pod L w1 alpha_1113.json (mtime17:01:58) stale kOptimal alpha0 witness[], variables added with lower=-ones,upper=zeros (bounds[-1,0] instead of[0,1]) -> bogus; w2 phase13_summary flags lead invalid; w1 invalid alpha0 should be ignored. Do not cite either as alpha closure. w2 witness verification ALL VERIFIED True; w3 MILP kOptimal15 exact.

**Exact checks/outcomes:**
- exact:1123=15,0123=14,0113=14,0012=10 (own MILPs; witnesses verified; no108 upper)
- remaining four theta-tight brackets [15,16]x2,[14,16]x2; no exact; no16 set
- lead first alpha1113 kOptimal343 and w1 alpha0 are INVALID artifacts; corrected lead kTimeLimit14; w1 stale

**Verdict:** VALID PARTIAL exact m4 alpha closures (4 of8 exact); remaining4 OPEN brackets; INVALID artifacts flagged; no alphaQH2/theta proof
**Proof gaps:** four tight alpha values unknown; upper16 relies alpha(C7^4)<=112; theta-tightness open; no corridor movement
**Prior art:** Pod L phase12/13; HiGHS exact MILP
**Receipts:** .../phase12/pod_l_lower/members/c7-l-w3/outputs/alpha_quotients.json; .../phase13/pod_l_lower/members/c7-l-w3/outputs/alpha_quotients.json; .../phase13/pod_l_lower/members/c7-l-w4/outputs/deg74_result.json; .../phase13/pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json

## P13-ALPHA-C7-4-RECORD — VALID CORRECTION: alpha(C7^4) alpha in[108,112]; no exact108; upper16 corrected; stale108-upper OVERCLAIM rejected

**Pod:** carried Phase12 correction + my audit  
**Claim:** alpha(C7^4) record and any upper use.

**Checks:**
- `record`: authority ONLY 108<=alpha(C7^4)<=112 (Lean upper114); 108 is LOWER bound, NOT exact and NEVER upper. Phase12 P12-CORR-ALPHA108 retracted Pod L claims using alpha(C7^4)=108 exact to get alpha(Q_H)<=15 for all tight quotients; phase12 README/submission lines still contain 'alpha(C7^4)=108 exact =>upper15' etc stale/OVERCLAIM; phase13 synthesis only (1,1,2,3) exact15 survives from own MILP.
- `correct_upper`: From7m<=alpha(C7^4)<=112 => m<=16 (integer). Bare theta gives floor17.307=>17. Exact values above don't use108. Any alpha108 upper claim is OVERCLAIM/refuted.

**Exact checks/outcomes:**
- 108 lower only;112 upper;Lean114; 7m<=112 =>m<=16
- stale phase12 lines using108 as exact must be ignored/retracted

**Verdict:** VALID CORRECTION: alpha(C7^4) alpha in[108,112]; no exact108; upper16 corrected; stale108-upper OVERCLAIM rejected
**Proof gaps:** no exact alpha(C7^4); no improvement to corridor; no theta proof
**Prior art:** Phase12 synthesis/P12-CORR-ALPHA108
**Receipts:** .../phase12/pod_l_lower/members/c7-l-w2/... PHASE12? see phase13 summary; .../phase13/pod_l_lower/members/c7-l-w2/outputs/phase13_summary.json

## P13-M5-THETA-SCREEN — PARTIAL/NUMERIC SCREENING: 12 of14 m5 orbits theta-tight numerically; no theta-tightness proof/counterexample; no alpha closure; OPEN

**Pod:** Pod S w1/w2/w3/w5 lead + my audit  
**Claim:** Phase13 m5/higher theta-tight independent-line quotient screening: how many m5 orbits theta-tight? any theta-tightness proof/counterexample, alpha closures or new lifts?

**Checks:**
- `orbits`: Pod S lead m5_line_orbits.json: 2801 lines, bad121, admissible2680, n_orbits14 (sizes40,80,80,80,120,120,160,160,160,160,240,320,480,480; reps list).
- `theta`: Pod S w2 01_theta_m5.json all14 reps computed numerically (HiGHS LP): target theta(C7)^5/7=57.42037978586719. 12 theta-tight within tolerance ~1e-11..2.6e-11: (0,0,1,2,3)deg242 theta57.42037978586704;(1,1,1,1,2)226 57.42037978586734;(1,1,1,1,3)240 57.42037978740365(diff1.5e-9);(0,0,1,1,2)206 57.42037978586736;(0,1,1,1,2)218 57.42037978586725;(0,1,1,1,3)236 57.42037978586708;(1,1,1,2,2)234 57.42037978586762;(1,1,1,3,3)238 57.42037978589298;(0,1,1,2,2)230 57.42037978586695;(1,1,1,2,3)242 57.42037978585702;(0,1,1,2,3)238? 57.42037978586746;(1,1,2,2,3)242 57.42037978586750. 2 non-tight: (0,0,0,1,2)deg188 theta36.51728326918375 diff-20.9031; (0,0,1,1,3)deg224 theta54.99651823704445 diff-2.42386.
- `alpha`: No m5 alpha exact claims/certificates at poll. Pod S w3 m5 ILS lower: R00 alpha_lower28, R01/R02 alpha_lower37 etc (independent_check true), far below theta57; w3 S4_R*.npz spectral matrices and ind_*.npy binary outputs; w4 structured 2d/m6 lift only partial (m6 H3+H3 theta target27.214; m6 H4dim2+zero2 alpha_lower10 etc), no theta-tight quotient proof. Pod S w5 m5 cert only first orbit began (25.9s) at poll.
- `scope`: theta values numerical LP, not exact rational certificates; theta-tightness Θ(Q_H)=theta(Q_H) remains OPEN for all12 tight m5 quotients; one-way implication if any one is tight then Θ(C7)=θ(C7), not converse/proof; no m5 alpha/alphaQH2; lifts of ILS sets7m sizes e.g.259? rates far below carried lower, no corridor movement.

**Exact checks/outcomes:**
- 14 orbits; theta target57.42038; 12 tight numeric,2 non-tight (36.5173,54.9965)
- no theta-tightness proof; no m5 exact alpha; only ILS lower far below; numerical LP

**Verdict:** PARTIAL/NUMERIC SCREENING: 12 of14 m5 orbits theta-tight numerically; no theta-tightness proof/counterexample; no alpha closure; OPEN
**Proof gaps:** theta numerical not interval-certified; theta-tightness open; m5 alpha unknown; no Θ(C7) movement
**Prior art:** Pod S phase13; wildcard m5 screening
**Receipts:** .../pod_s_spectral/lead/outputs/m5_line_orbits.json; .../pod_s_spectral/w2_m5_theta/outputs/01_theta_m5.json; .../pod_s_spectral/w3_m5_alpha/outputs/02_ils_m5.json

## P13-N2-BNB-CORRECTION — VALID CORRECTION/RETRACTION; no n2 global certificate; no counterexample

**Pod:** Phase12 synthesis/Pod V correction + my audit  
**Claim:** Carried correction of Phase12 n=2 rational interval B&B lower bound.

**Checks:**
- `correction`: Phase12 report LB1/16 from box B&B was INVALID: aggregated maximum seen box bound instead of minimum over open leaves; correct certified LB from that run is 0. Phase11 rigorous lower m2(s)>=.0908519569864053 remains valid separately. n2 global still open; K1 brackets .09108036..candidate etc gaps8.26e-5/.000311/.000492; exact KKT local certs valid; no counterexample.

**Exact checks/outcomes:**
- LB1/16 retracted; correct0 from that run; Phase11 rational LB.090851957 valid; n2 global open

**Verdict:** VALID CORRECTION/RETRACTION; no n2 global certificate; no counterexample
**Proof gaps:** n2 global optimality open; no certificate; no new phase13 n2 closure
**Prior art:** Phase11/12 Pod A/V
**Receipts:** .../PHASE12_SYNTHESIS.md

## P13-CARRIED-ALPHA-THETA — VALID CARRIED FINITE THEOREM; no asymptotic Theta claim

**Pod:** carried Phase9 alpha=21; no Pod T phase13  
**Claim:** carried alpha(Q_H²)=21 and Theta(C7) status.

**Checks:**
- `alpha`: alpha(Q_H²)=21 exact finite carried Phase9 (my independent binary normalized MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20 no22-set. No Phase13 claim changes alpha(Q_H²).
- `theta`: theta(Q_H)=5.216754752740535 open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; carried lower3.258840745 upper3.317667207 unchanged. New m4 lifts15->105 rate3.201085873,14->98 rate3.146346284 below carried lower.
- `podT`: No Pod T phase13 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alpha=21 carried; no new alpha claim
- Theta(Q),Theta(C7) open; no corridor movement
- no Pod T

**Verdict:** VALID CARRIED FINITE THEOREM; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7

## P13-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: m4/m5 line quotient theta-tight graphs wildcard computational internal; Lovasz/Schrijver theta classical; exact MIS HiGHS internal; alpha(C7^4) record authoritative 108<=alpha<=112 Lean114; no new external prior hit found.
- `hygiene`: INVALID artifacts: Pod L lead first phase13 alpha_1113 kOptimal343 bad_pairs13377 due HiGHS duplicate sparse matrix error MIP0 rows; corrected later kTimeLimit14. Pod L w1 alpha_1113.json stale kOptimal alpha0 witness[] due variables bounds[-1,0]; invalid; w2 flags lead invalid. Pod S w3 wrote S4_R*.npz and ind_*.npy binary outputs phase13; Pod S w4 wrote npy; Pod L w4 compiled maxclique binary/scratch; binary hygiene flags. Stale phase12 README/submission using alpha(C7^4)=108 upper15 OVERCLAIM; corrected only1123 exact15; upper16 via112. Pod L w1 orbit numbering/theta mislabels earlier phase12 corrected. Pod E/A/L/S phase13 root docs absent at final poll? (only Phase13 dirs files); no Pod T. No pycache from me.

**Exact checks/outcomes:**
- prior classical/internal
- hygiene flags: lead/w1 invalid alpha artifacts; .npz/.npy/.bin binaries; stale108-upper; roots absent at poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase13.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Phase13 m4 alpha closures: exact alpha15 for(1,1,2,3) (phase12 w3 kOptimal15 78.3s,witness verified w2/w5; no108 used); exact alpha14 for(0,1,2,3) (phase13 w3 kOptimal14 128.3s); exact alpha14 for non-tight(0,1,1,3)deg74 (phase13 w4 kOptimal14 120.3s); exact alpha10 for non-tight(0,0,1,2) (phase12 w4). Remaining theta-tight not exact: (1,1,1,3)15<=alpha<=16,(1,1,1,2)15<=alpha<=16,(1,1,2,2)14<=alpha<=16,(0,1,1,2)14<=alpha<=16; upper16 via7m<=alpha(C7^4)<=112, bare theta17; no16-set. INVALID artifacts: Pod L lead first alpha_1113 kOptimal343 bad_pairs13377 due HiGHS duplicate edge matrix error/MIP0 rows; Pod L w1 alpha_1113.json stale kOptimal alpha0 witness[] due variable bounds[-1,0]; both not alpha closure; lead later corrected kTimeLimit size14 valid. w2 verified all available witnesses True. alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); 108 NEVER upper; phase12 stale upper15 via108 retracted; corrected upper16 via112. m5: 2801 lines,121 bad,2680 admissible,14 orbits; theta target theta^5/7=57.42037978586719; all14 numeric LP:12 theta-tight within~2.6e-11 incl (00123,11112,11113,00112,01112,01113,11122,11133,01122,11123,01123,11223), 2 non-tight (00012 theta36.517283269,00113 theta54.996518237); theta-tightness \u0398(Q_H)=\u03b8(Q_H) OPEN all12; numerical LP not exact cert; m5 alpha ILS lower only (R00 28,R01/R02 37 etc) far below57; no theta-tightness proof/counterexample; lifts105/98 below carried lower3.258840745. n2 B&B LB1/16 correction retracted; correct0; Phase11 LB.0908519569864053 valid; n2 global open. alpha(Q_H\u00b2)=21 carried; theta(Q),Theta(C7) open; no Pod T phase13. Hygiene binary .npz/.npy/.bin outputs flagged; roots absent at poll. No complete proof.",
 "key_findings": [
  "m4 exact closures:15(1123),14(0123),14(0113 non-tight),10(0012 non-tight); four remaining brackets[15,16]x2,[14,16]x2",
  "INVALID lead alpha1113 kOptimal343 and w1 alpha0 artifacts flagged; lead corrected kTimeLimit14; w2 witnesses verified",
  "alpha(C7^4) only[108,112] Lean114; never108 upper; corrected upper16 via112; stale108-upper OVERCLAIM",
  "m5 14 orbits; 12 theta-tight numeric,2 non-tight; theta-tightness open; no m5 alpha exact",
  "n2 B&B LB1/16 retracted correct0; Phase11 LB valid; n2 open",
  "alpha(Q_H\u00b2)=21 carried; theta(Q),Theta(C7) open; no Pod T; binaries flagged"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase13.txt"
 ]
}
```

## POST-AUDIT ADDENDUM 17:17 ET — P13-POST-NO16-0112 — VALID independent no16 confirmation; alpha(0112) in {14,15}

scripts/audit_no16_0112.py rebuilt quotient from scratch: S size68, symmetric/regular True; allowed274 edges8094 expected True; w5 14-set witness len14 independently reverified pairwise independent True; rerun HiGHS kInfeasible,time180.45s,nodes32594,has_x false,primal0,dual0; model rows8095 cols274. Receipts outputs/audit_no16_0112.json/.log. At poll w1 no16 JSONs also: 1112 kInfeasible244.89s/nodes26301/allow270/edges8280; 1113 kInfeasible148.37s/nodes5629/allow264/edges8640; 1122 kInfeasible85.17s/nodes4649/allow266/edges8434. I read receipts but did NOT independently rerun those three. If valid with verified lower sets: 1112=15 exact (15-set verified),1113=15 exact (15-set verified),1122∈{14,15},0112∈{14,15}. Combined current exact m4:1123=15,1112=15*,1113=15*,0123=14,0113=14,0012=10; open1122,0112 both{14,15}; *1112/1113 pending my independent no16 rerun but receipts kInfeasible. No theta-tightness/Theta proof.

Verdict: VALID independently confirmed no16_0112; alpha(0112) in{14,15}; other no16 receipts conditionally close1112/1113 exact15 and narrow1122/0112 to{14,15} pending my independent reruns. Receipts: outputs/audit_no16_0112.json; outputs/audit_no16_0112.log; scripts/audit_no16_0112.py; .../phase13/pod_l_lower/members/c7-l-w1/outputs/no16_0112.json; .../phase13/pod_l_lower/members/c7-l-w1/outputs/infeas_0112.txt.
