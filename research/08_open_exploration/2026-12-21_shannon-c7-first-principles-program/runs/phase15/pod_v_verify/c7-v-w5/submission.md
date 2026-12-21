# c7-v-w5 Phase-15 submission — support-size Sgap REFUTED as lower bound; valid Rphi/R2 carried unproved; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Phase15 support-size derivation H(Y|X)>=H(Y|X,a)>=E[L(a)], L(a)=log C(n,a)+a ln2, is INVALID/OVERCLAIM: fixed (X,a) support size C(n,a)2^a gives H(Y|X,a)<=E L(a) (entropy maximized by uniform, upper bound), not lower; conditioning H(Y|X)>=H(Y|X,a) cannot yield >=EL. General counterexample n=3,X constant,a uniform{0,1,2},Y deterministic distinct given a: H(Y|X)=ln3=1.0986122887 < EL=(0+ln6+ln12)/3=1.4255553730 by.3269430843. Actual tested q H×H n6 u1: q_a{0:.5553985745,3:.3797042089,6:.0648972166}, EL=2.1969647949, EH=H(Y|X)=1.4881433648<EL, target=.9000740940, actual gap=.5880692707, Sgap=EL−target=1.2968907009>gap by+.7088214301; so even H(Y|X)>=EL and Sgap<=gap are FALSE at an actual Phase14 candidate. Root Pod E initial PHASE15_RESULTS overclaimed Sgap lower bound; corrected17:34:49 to empirical diagnostic only/retract all bound wording; my independent checks confirm. Sgap numerical values positive on tested known points min p1 n1 .0244143935 (H u1 .07969927; S62 .34361177; S65-original .35872441;p* .38322823) are empirical only, not a valid lower bound; heuristic Sgap>=κμ (κ=ln(2u1)=.1042845748) algebra valid for heuristic but gives no EH/gap conclusion. Uniform Λ lower missing: min known .129620369 p* n3 s=.6, face min .194034 n2/n4,.207394 n3; no Λ→0 face found; s=1 codes can μ=0. Valid Phase14 lower bounds unaffected: Rphi=ΣEφ(C_i)−target≥? valid since φ min entropy by definition; positive tested min+.15249066; R2 valid positive min+.08125121; unproved uniformly; 1−C fails at H−.037884. No negative Rphi/R2/true gap counterexample. alpha(C7^4) only[108,112] Lean114 never108 upper; alpha(Q_H²)=21 carried; m4 exact state; theta open; no Pod T. Hygiene: root initial overclaim retracted; w4 stale S65-search vs original; Pod V w1 audit H×H false support bound; no complete proof.


## P15-SUPPORT-BOUND — REFUTED/OVERCLAIM: support-size H(Y|X)>=EL is invalid (direction upper vs lower); explicit general and actual H×H counterexamples; Sgap not lower bound; root corrected17:34:49 to empirical diagnostic

**Pod:** Pod E root/lead/w1-w5 + Pod V w1/w2 + my independent audit  
**Claim:** Phase15 support-size sequential-entropy proof: H(Y|X)>=H(Y|X,a)>=E[L(a)], L(a)=log C(n,a)+a ln2, Sgap=E L−μln(1/s), Sgap>=κμ; claim Sgap positive uniform/proof or counterexample.

**Checks:**
- `invalid_proof`: Support size gives UPPER bound H(Y|X,a)<=E L(a) (uniform maximizes entropy), not lower; H(Y|X)>=H(Y|X,a) does not yield >=EL. General entropy counterexample (lead/w1/Pod V w2 and my independent output): n=3,X constant,a uniform{0,1,2},Y deterministic distinct given a: H(Y|X)=ln3=1.0986122887; L(0)=0,L(1)=ln6=1.7917594692,L(2)=ln12=2.4849066498; EL=1.4255553730 >H by.3269430843. My outputs/support_bound_counterexample_check.txt.
- `actual_q_counterexample`: Pod V w1 audit outputs/support_bound_phase15_audit.txt and my independent check: actual tested q H×H n6 u1 has q_a={0:.5553985745,3:.3797042089,6:.0648972166}; EL=2.1969647949; EH=H(Y|X)=1.4881433648<EL; target=.9000740940; actual H−L gap=.5880692707; Sgap=EL−target=1.2968907009>gap by+.7088214301 (Sgap≤gap FALSE; H≥EL FALSE). Thus invalid even on an actual Phase14 candidate q; Sgap is NOT a lower bound on H−L nor EH. Earlier root §0 derivation/claim and any wording 'bound' OVERCLAIM; root updated17:34:49 retracts to empirical diagnostic only; my urgent message to lead confirms.
- `diagnostics`: Sgap positive at all tested actual q values: w1 support_bound 28 rows min p1 n1 u1 .0244143935; w4 23 rows min same; w2 80 points any_Sgap_le0 False; BranchA s=.6 .04192639,uniform n1 .05485864,H u1 .07969927,Hdef s=.6 .16500610,S62 .34361177,S65-original .35872441,p* .38322823; H×H positive Sgap1.29689 but exceeds actual gap. κ=ln2−ln(1/u1)=ln(2u1)=.1042845748; heuristic Sgap>=κμ algebra valid but only for heuristic; no conclusion on EH. Λ min known .129620369 at p* n3 s=.6; face n1 .234113,n2 .194034,n3 .207394,n4 .194034; no Λ→0 face found; no uniform lower bound; s=1 codes can μ=0.
- `scope`: Root of support route dead: derivation invalid and actual H×H counterexample violates support bound; Sgap positivity empirical only, no proof/gap/TRMI. Not a counterexample to true entropy gap or Rphi/R2 (those are valid lower bounds by φ min-definition); no negative Rphi/R2 found. Uniform Λ lower bound missing; no complete proof.

**Exact checks/outcomes:**
- general counterexample ln3=1.098612<EL1.425555; H(Y|X,a)<=EL upper not lower
- actual HxH n6 u1 EH1.488143<EL2.196965; Sgap1.296891>actual gap.588069; support bound false on actual q
- root retracted to heuristic; all positive Sgap values diagnostic only; no proof

**Verdict:** REFUTED/OVERCLAIM: support-size H(Y|X)>=EL is invalid (direction upper vs lower); explicit general and actual H×H counterexamples; Sgap not lower bound; root corrected17:34:49 to empirical diagnostic
**Proof gaps:** no valid support-derived lower bound; Λ uniform lower missing; Rphi/R2 uniform unproved; true gap open
**Prior art:** chain rule/entropy support max standard; wildcard support-size idea Phase15
**Receipts:** outputs/support_bound_counterexample_check.txt; outputs/support_bound_probe.txt; .../pod_v_verify/c7-v-w1/outputs/support_bound_phase15_audit.txt; .../pod_v_verify/c7-v-w2/outputs/172_support_bound_counterexample.txt

## P15-CARRIED-RPHI-R2 — VALID CARRIED LOWER BOUNDS (Phase14); positivity numerical, no uniform proof

**Pod:** Phase14 valid bounds + my audit  
**Claim:** Valid entropy lower bounds Rphi/R2 and true gap remain.

**Checks:**
- `validity`: φ(C)=min Shannon entropy over 7-symbol distributions with collision C; hence for actual q_i, H(q_i)>=φ(C_i) by definition, and H−L=Σ E H(q_i)−target>=Rphi=Σ Eφ(C_i)−target; R2=Σ E[-ln C_i]−target valid via φ(C)>=−ln C. This is unlike support-size EL which is max entropy not min. Phase14 values positive all tested: Rphi min+.15249066 H n3 u1 (Ephi.60252771,target.45003705); R2 min+.08125121 H u1; 1−C proxy negative−.037884 at H so unproved; Rphi positive 76+21 points; product additive. No Rphi≤0/R2≤0/no true collision counterexample. Uniform c>0 remains unproved; no TRMI proof.

**Exact checks/outcomes:**
- Rphi/R2 valid lower bounds by φ definition; positive all tested min+.15249/+.08125
- no uniform c>0 proof; no counterexample to true gap; Rphi/R2 positivity not support-derived

**Verdict:** VALID CARRIED LOWER BOUNDS (Phase14); positivity numerical, no uniform proof
**Proof gaps:** uniform Rphi/R2≥c n unproved; Sgap route dead; true gap open
**Prior art:** Phase14 Pod E/V
**Receipts:** .../phase14/pod_e_entropy/PHASE14_RESULTS.md; .../phase14/pod_v_verify/c7-v-w5/README.md

## P15-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); 108 NEVER upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent binary normalized MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112 confirmed<=15); theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `podT`: No Pod T phase15 dir; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
- no Pod T; no complete proof

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no complete proof
**Prior art:** Phase9/13 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE14_SYNTHESIS.md

## P15-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Sequential chain-rule conditional entropy and entropy support-size maximum standard information theory; this Phase15 support-size lower-bound direction invalid; Rphi/R2 Phase14 valid unproved; Q_H² etc carried; no new external prior hit found.
- `hygiene`: Pod E root initial PHASE15_RESULTS claimed Sgap lower bound/proof route H(Y|X)>=EL; w1 audit found invalid direction; Pod V w2 counterexample; my independent confirmation general ln3<EL and actual HxH EH1.488<EL2.197/gap.588<Sgap1.297; root updated17:34:49 to empirical-only correction/retraction. Any earlier citation claiming H−L>=Sgap/TRMI via support bound must be retracted. w4 S65-search stale wrong support weights .35282904 vs S65-original .35872441; root distinguishes/use original; min Sgap p1 unaffected. Pod V w1 initial support audit pilot then expanded H×H false; final audit flags. Phase15 present dirs Pod E/V; no Pod S/A/T dirs at poll; Pod E root present, Pod E w3 files absent at poll; no pycache from me.

**Exact checks/outcomes:**
- prior standard; Phase15 direction error + actual HxH counterexample flagged; roots/w4 stale S65 notes
- no proof; no corridor movement

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase15.txt

## Summary JSON
```json
{
 "n_candidates": 4,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207 and Theta(C7) open. Phase15 support-size derivation H(Y|X)>=H(Y|X,a)>=E[L(a)], L(a)=log C(n,a)+a ln2, is INVALID/OVERCLAIM: fixed (X,a) support size C(n,a)2^a gives H(Y|X,a)<=E L(a) (entropy maximized by uniform, upper bound), not lower; conditioning H(Y|X)>=H(Y|X,a) cannot yield >=EL. General counterexample n=3,X constant,a uniform{0,1,2},Y deterministic distinct given a: H(Y|X)=ln3=1.0986122887 < EL=(0+ln6+ln12)/3=1.4255553730 by.3269430843. Actual tested q H\u00d7H n6 u1: q_a{0:.5553985745,3:.3797042089,6:.0648972166}, EL=2.1969647949, EH=H(Y|X)=1.4881433648<EL, target=.9000740940, actual gap=.5880692707, Sgap=EL\u2212target=1.2968907009>gap by+.7088214301; so even H(Y|X)>=EL and Sgap<=gap are FALSE at an actual Phase14 candidate. Root Pod E initial PHASE15_RESULTS overclaimed Sgap lower bound; corrected17:34:49 to empirical diagnostic only/retract all bound wording; my independent checks confirm. Sgap numerical values positive on tested known points min p1 n1 .0244143935 (H u1 .07969927; S62 .34361177; S65-original .35872441;p* .38322823) are empirical only, not a valid lower bound; heuristic Sgap>=\u03ba\u03bc (\u03ba=ln(2u1)=.1042845748) algebra valid for heuristic but gives no EH/gap conclusion. Uniform \u039b lower missing: min known .129620369 p* n3 s=.6, face min .194034 n2/n4,.207394 n3; no \u039b\u21920 face found; s=1 codes can \u03bc=0. Valid Phase14 lower bounds unaffected: Rphi=\u03a3E\u03c6(C_i)\u2212target\u2265? valid since \u03c6 min entropy by definition; positive tested min+.15249066; R2 valid positive min+.08125121; unproved uniformly; 1\u2212C fails at H\u2212.037884. No negative Rphi/R2/true gap counterexample. alpha(C7^4) only[108,112] Lean114 never108 upper; alpha(Q_H\u00b2)=21 carried; m4 exact state; theta open; no Pod T. Hygiene: root initial overclaim retracted; w4 stale S65-search vs original; Pod V w1 audit H\u00d7H false support bound; no complete proof.",
 "key_findings": [
  "support-size bound invalid direction; general counterexample ln3<EL; actual HxH n6 u1 EH1.4881<EL2.1970 and Sgap1.2969>gap.5881",
  "root initial overclaim corrected to empirical diagnostic; Sgap values positive only heuristic, not lower bound; heuristic \u03ba\u03bc no EH conclusion",
  "valid Rphi/R2 positive unproved; no Rphi\u22640 counterexample; min \u039b.12962 p* no uniform lower",
  "alpha(C7^4) only[108,112] never108 upper; alpha(Q_H\u00b2)=21 carried; theta open; no Pod T",
  "hygiene root retraction; w4 S65 discrepancy; w1 HxH failure"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/support_bound_counterexample_check.txt",
  "outputs/support_bound_probe.txt",
  "outputs/prior_art_phase15.txt"
 ]
}
```
