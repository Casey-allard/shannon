# c7-v-w5 Phase-29 submission — n12 4D hitting P12 crystals; no R2/Rphi≤0 (n12 minima R2+.05270254,Rphi+.61607142); R_J/Rfull negative only relaxations; H−L1.17613854; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n12 4D K≤F7^12 hitting{3,4}: Ksize2401 nonzero2400,K∩D12=0,Kperp5764801 exact P12 u1 minimizer W^{⊗12}p=θ^-12 1; H−L=8ln7−12lnθ=1.17613854148181 positive. Direct sums additive: K6⊕K6 R2.380506946052,Rphi.657640101119,RJ.211297533798,Rfull−.130694001636; K*⊕K* R2.061494215950,Rphi.656389156946,RJ−.040796239919,Rfull+.096342222157; K6⊕K* R2.221000581001,Rphi.657014629032,RJ.085250646940,Rfull−.017175889740; n9best⊕line R2.087541969856,Rphi.668922237743; K*+line+line R2.193249530152,Rphi.633175904380. All R2/Rphi positive. Pod E w2 updated712 planes supersedes root/early132: any_R2≤0 False,any_Rphi≤0 False,any_RJ≤0 True,any_Rfull≤0 True; minR2.061494215950=K*⊕K*; minRphi.616071422755 greedy_334 (Hcube123,Ea3.540783115212,Cfull.114456592833,Rfull+.082524858096,RJ+.218101080934,R2.278943577140); minRfull−.274558079785 greedy_66 (Hcube171,Ea4.277573002496,Cfull.105996976931,RJ+.482522570871,R2.657937525551,Rphi.982157959791). Pod E w4 shear693 evaluated/798 hits: negative_R2=[],negative_Rphi=[]; minR2+.05270254020037 at K*+K*_shear312 basis[[4,2,1,4,3,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,4,3,1,3,0,2]],D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,R2+.052702540200,Rphi+.655616628668; minRphi+.617144435353 at K6+line+line_shear123,R2.333537474830,Rfull+.210673533256. Pod S w2 shear best .08754197 no lower; Pod S w5 early passfalse pending w2/w4,core direct sums verified. Combined n12 minima R2+.05270254020037,Rphi+.616071422755 both positive; n12 worse than n9 .006290758767/.429682791149,no crossing. n12 R_J/Rfull negative only relaxations; actual H−L positive. No R2/Rphi≤0;coverage nonexhaustive;float64 no cert;no uniform proof;noΘ. Root E stale/partial vs updated files. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;root S absent.


## P29-N12-DIRECT-TRIE — VALID TRIE/IDENTITIES: all n12 direct sums R2/Rphi positive; hitting/P12/additivity verified; no certificate/global proof

**Pod:** Pod E w1/w3/w4/w5,Pod S w1/w4/w5,Pod V w1/w4 + my audit  
**Claim:** n12 4D hitting K, exact P12 membership, D-trie, direct-sum R2/Rphi.

**Checks:**
- `values`: K size2401 nonzero2400 hitting,K∩{0,±1,±2}^12=0,Kperp5764801,W^{⊗12}p=θ^-12 1 exact P12 u1 minimizer; D=Kperp∩{0,±1}^12,W_d=u1^wt/Z row K_x(x+d)=W_d/Z; H−L=8ln7−12lnθ=1.17613854148181>0. Direct sums: K6⊕K6 D169,Ea4.024574377979,target2.369921355298,Cfull.106540790938,Rfull−.130694001636,RJ.211297533798,R2.380506946052,Rphi.657640101119. K*⊕K* D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,RJ−.040796239919,R2.061494215950,Rphi.656389156946. K6⊕K* D143,Ea3.782678746595,target2.227478063479,Cfull.109667504868,Rfull−.017175889740,RJ.085250646940,R2.221000581001,Rphi.657014629032. n9best⊕line D117,R2.087541969856,Rphi.668922237743,RJ.060428640989,Rfull.084426996. K*+line+line D99,R2.193249530152,Rphi.633175904380,RJ.142104302218,Rfull.210673533256. Additivity matches≤1e−14. Pod V w4 audit direct,Pod V w1 n12_own_E_audit,Pod E w1/w3/w4,Pod S w5 core agree.
- `scope`: float64 numeric; hitting exact enumerated; all direct sums R2/Rphi positive; R_J/Rfull negative at some; no cert/global proof.

**Exact checks/outcomes:**
- K2401 nonzero2400 hitting,K∩D12=0,Kperp5764801 exact P12 W^{⊗12}p=θ^-12 1; D-trie additive
- K6⊕K6 R2.380506946052,Rphi.657640101119; K*⊕K* .061494215950,.656389156946; K6⊕K* .221000581001,.657014629032; n9best⊕line .087541969856,.668922237743; K*+line+line .193249530152,.633175904380
- H−L1.17613854148181 positive; float64 only

**Verdict:** VALID TRIE/IDENTITIES: all n12 direct sums R2/Rphi positive; hitting/P12/additivity verified; no certificate/global proof
**Proof gaps:** float64 only; direct sums only; R_J/Rfull positivity fails; no Θ
**Prior art:** Fourier/trie DP/hitting standard
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/trie12.json; .../pod_v_verify/c7-v-w4/outputs/audit_n12_direct.out; .../pod_v_verify/c7-v-w1/outputs/n12_own_E_audit.json

## P29-N12-SEARCH-NO-R2-PHI — VALID NUMERIC/NEGATIVE: no R2≤0/Rphi≤0 in tested n12 planes/shears; minima R2+.05270254,Rphi+.61607142 positive; no counterexample; open uniform proof

**Pod:** Pod E w2/w4/w5,Pod S w2/w4/w5,Pod V + my audit  
**Claim:** Search n12 4D hitting K for R2≤0/Rphi≤0; minima/coverage.

**Checks:**
- `w2`: Pod E w2 updated712 planes/704 greedy attempts supersedes earlier132/root headline: any_R2≤0 False,any_Rphi≤0 False,any_RJ≤0 True,any_Rfull≤0 True. minR2=.06149421594990212 at K*⊕K* (Hcube121,Ea3.540783115212,Cfull.112885980272,Rfull+.096342222157,RJ−.040796239919,Rphi.656389156946). minRphi=.616071422755 at greedy_334 (Hcube123,Ea3.540783115212,Cfull.114456592833,Rfull+.082524858096,RJ+.218101080934,R2.278943577140). minRfull=−.274558079785 at greedy_66 (Hcube171,Ea4.277573002496,Cfull.105996976931,RJ+.482522570871,R2.657937525551,Rphi.982157959791).
- `w4_shear`: Pod E w4 shear693 evaluated/798 hits: negative_R2=[],negative_Rphi=[]. minR2=+.05270254020037 at K*+K*_shear312 basis[[4,2,1,4,3,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,4,3,1,3,0,2]],D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,R2+.052702540200,Rphi+.655616628668. minRphi=+.617144435353 at K6+line+line_shear123 basis[[1,1,2,4,6,1,0,0,0,0,0,0],[5,3,2,1,5,0,0,0,0,0,0,0],[0,0,0,0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],D99,Ea3.298887483828,target1.942591479842,Cfull.116104455676,Rfull+.210673533256,R2.333537474830,Rphi+.617144435353.
- `other`: Pod E w4 random14 hitting R2~.297–.737,Rphi~.7355–1.0426 positive; Rfull negative many. Pod S w2 n9best+line shears bestR2.087541969856/Rphi.668922237744 no improvement. Pod S w5 early passfalse pending w2/w4,core direct sums verified. Combined n12 tested minima R2+.05270254020037,Rphi+.616071422755 both positive; n12 worse than n9 minima .006290758767/.429682791149,no crossing. 712 w2+~14 random+693 shear evaluations; nonexhaustive; noR2≤0/Rphi≤0;float64 no exact cert.

**Exact checks/outcomes:**
- w2 updated712 planes any_R2≤0 false,any_Rphi≤0 false; minR2.061494215950,minRphi.616071422755,minRfull−.274558079785
- w4 shear693/798 hits minR2+.05270254020037 positive,minRphi+.617144435353 positive,negative_R2/Rphi empty; random14 positive
- combined n12 minima R2+.05270254020037,Rphi+.616071422755 positive; n12 worse n9 .00629/.42968; nonexhaustive/no proof

**Verdict:** VALID NUMERIC/NEGATIVE: no R2≤0/Rphi≤0 in tested n12 planes/shears; minima R2+.05270254,Rphi+.61607142 positive; no counterexample; open uniform proof
**Proof gaps:** coverage nonexhaustive;float64 no cert;n12>n9 minima;no Θ
**Prior art:** n12 hitting/trie DP standard
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json; .../pod_e_entropy/members/c7-e-w4/outputs/shear_search.json; .../pod_s_spectral/w2_n12_shears/outputs/02_n12_shear_search.json

## P29-N12-NEG-RELAX — VALID NEGATIVE RECORDS: n12 R_J/Rfull negative on tested P12 crystals; R2/Rphi positive at all; no counterexample to R2/Rphi/Θ

**Pod:** Pod E w2/w4,Pod S w3/w5 + my audit  
**Claim:** n12 negative R_J/Rfull records and scope.

**Checks:**
- `negatives`: n12 R_J negative at K*⊕K* −.040796239919 (Rfull+.096342222157,R2+.061494215950,Rphi+.656389156946). n12 Rfull negative min−.274558079785 at greedy_66 (RJ+.482522570871,R2+.657937525551,Rphi+.982157959791); K6⊕K6−.130694001636 (RJ.211297533798,R2.380506946052,Rphi.657640101119); K6⊕K*−.017175889740 (RJ.085250646940,R2.221000581001,Rphi.657014629032); many random/shear Rfull negative. At all negative points R2/Rphi positive; H−L1.17613854148181>0; only those relaxations fail; noR2/Rphi≤0;noΘ.
- `scope`: n12 R_J/Rfull positivity dead at tested crystals; R2/Rphi survive; actual H−L positive; no counterexample to R2/Rphi/Θ.

**Exact checks/outcomes:**
- RJ neg K*⊕K*−.040796239919;Rfull min−.274558079785 greedy66;K6⊕K6−.130694,K6⊕K*−.017176
- At negative points R2/Rphi positive,H−L1.17613854148181 positive
- Only R_J/Rfull relaxations fail; noR2/Rphi≤0

**Verdict:** VALID NEGATIVE RECORDS: n12 R_J/Rfull negative on tested P12 crystals; R2/Rphi positive at all; no counterexample to R2/Rphi/Θ
**Proof gaps:** only R_J/Rfull relaxations fail;R2/Rphi uniform proof open;nonexhaustive;float64
**Prior art:** Rényi/collision/phi relaxations standard
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json; .../pod_e_entropy/members/c7-e-w4/outputs/shear_search.json

## P29-N12-THEORY — VALID THEORY: n12 Kperp crystals exact P12 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull positivity fails; noΘ

**Pod:** Pod E w3/w4/w5,Pod S w3/w5 + my audit  
**Claim:** 4D hitting K≤F7^12 theory, exact P12 minimizer, bounds failing, Θ relation.

**Checks:**
- `theory`: K≤F7^12 dim4 hitting{3,4} ↔ PG(3,7)400 projective points/2400 nonzero all hit; K∩{0,±1,±2}^12={0}; K⊂A12 zero-mode union; uniform p Kperp Fourier K⊂A12,W^{⊗12}p=θ^-12 1 all vertices ⇒ exact P12 u1 minimizer,energyθ^-12,support7^8=5764801,H(p)=8ln7,L=12lnθ,H−L=8ln7−12lnθ=1.17613854148181>0. D-trie D=Kperp∩{0,±1}^12,W_d=u1^wt/Z;R2=ΣE[−lnC]−target,Rphi=ΣEφ(C)−target.
- `meaning`: Tested direct/shear/random R2/Rphi positive; n12 minima R2+.05270254,Rphi+.61607142 positive. R_J/Rfull negative only kill relaxations; actual H−L positive; no counterexample to R2/Rphi/Θ. Uniform R2/Rphi positivity unproved; no all-n proof;noΘ;no invalid support-E L.

**Exact checks/outcomes:**
- hitting K⊂A12,K∩D12=0⇒uniform Kperp exact P12 W^{⊗12}p=θ^-12 1;H−L1.17613854148181
- tested R2/Rphi positive;min+.05270254/.61607142;R_J/Rfull negative only relaxations
- no counterexample to R2/Rphi/Θ;no uniform proof

**Verdict:** VALID THEORY: n12 Kperp crystals exact P12 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull positivity fails; noΘ
**Proof gaps:** no uniform R2/Rphi proof;nonexhaustive;n12 not improve n9;noΘ
**Prior art:** Fourier/hitting/PG(3,7)/trie standard
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_n12_theory/README.md

## P29-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4), alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114);NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6/P9/P12;R2/Rphi positive tested incl n12;actual H−L positive.H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested;R_J/Rfull fail only relaxations;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no uniform R2/Rphi proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE28_SYNTHESIS.md

## P29-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting subspaces/PG(3,7),D-trie prefix DP,Rényi/collision/phi convex envelope standard; internal Phase29; no new external prior hit.
- `hygiene`: Root E18:16:48 stale/partial: says w2 132 planes/minRphi.633176; actual w2 JSON updated712 planes,minRphi+.616071422755 greedy_334; w4 shear in progress at root write omitted: final693 shears/798 hits minR2+.05270254020037 positive,minRphi+.617144435353,negative_R2/Rphi empty. Combined n12 minima R2+.05270254020037(w4),Rphi+.616071422755(w2), both positive; root E .061494/.633176 superseded higher values still positive. Pod S w5 early passfalse pending w1/w2/w4; core direct sums verified. Pod S w2 shear best .08754197 no improvement. No R2/Rphi≤0;n12 no crossing below n9 .00629/.42968. Searches nonexhaustive;float64 no interval/rational cert;binary npys prior flagged;no npy from me. Root S absent poll;no Pod T;no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal;root E stale count/minRphi,omits w4 shear;current w2 712/minRphi.61607142,w4 minR2.05270254 positive
- Pod S w5 early passfalse;no R2/Rphi≤0;n12>n9 minima;no uniform proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase29.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n12 4D K\u2264F7^12 hitting{3,4}: Ksize2401 nonzero2400,K\u2229D12=0,Kperp5764801 exact P12 u1 minimizer W^{\u229712}p=\u03b8^-12 1; H\u2212L=8ln7\u221212ln\u03b8=1.17613854148181 positive. Direct sums additive: K6\u2295K6 R2.380506946052,Rphi.657640101119,RJ.211297533798,Rfull\u2212.130694001636; K*\u2295K* R2.061494215950,Rphi.656389156946,RJ\u2212.040796239919,Rfull+.096342222157; K6\u2295K* R2.221000581001,Rphi.657014629032,RJ.085250646940,Rfull\u2212.017175889740; n9best\u2295line R2.087541969856,Rphi.668922237743; K*+line+line R2.193249530152,Rphi.633175904380. All R2/Rphi positive. Pod E w2 updated712 planes supersedes root/early132: any_R2\u22640 False,any_Rphi\u22640 False,any_RJ\u22640 True,any_Rfull\u22640 True; minR2.061494215950=K*\u2295K*; minRphi.616071422755 greedy_334 (Hcube123,Ea3.540783115212,Cfull.114456592833,Rfull+.082524858096,RJ+.218101080934,R2.278943577140); minRfull\u2212.274558079785 greedy_66 (Hcube171,Ea4.277573002496,Cfull.105996976931,RJ+.482522570871,R2.657937525551,Rphi.982157959791). Pod E w4 shear693 evaluated/798 hits: negative_R2=[],negative_Rphi=[]; minR2+.05270254020037 at K*+K*_shear312 basis[[4,2,1,4,3,0,0,0,0,0,0,0],[4,3,1,1,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,4,2,1,4,3,0],[0,0,0,0,0,0,4,3,1,3,0,2]],D121,Ea3.540783115212,target2.085034771661,Cfull.112885980272,Rfull+.096342222157,R2+.052702540200,Rphi+.655616628668; minRphi+.617144435353 at K6+line+line_shear123,R2.333537474830,Rfull+.210673533256. Pod S w2 shear best .08754197 no lower; Pod S w5 early passfalse pending w2/w4,core direct sums verified. Combined n12 minima R2+.05270254020037,Rphi+.616071422755 both positive; n12 worse than n9 .006290758767/.429682791149,no crossing. n12 R_J/Rfull negative only relaxations; actual H\u2212L positive. No R2/Rphi\u22640;coverage nonexhaustive;float64 no cert;no uniform proof;no\u0398. Root E stale/partial vs updated files. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;root S absent.",
 "key_findings": [
  "n12 direct sums additive;R2/Rphi positive;H\u2212L1.17613854148181",
  "w2 updated712 planes no R2/Rphi\u22640;minR2.061494215950,minRphi.616071422755;minRfull\u2212.274558079785;any_RJ/Rfull\u22640 true",
  "w4 shear693/798 hits minR2+.05270254020037,minRphi+.617144435353 positive;negative_R2/Rphi empty;combined n12 minima R2+.05270254,Rphi+.61607142 positive",
  "n12 worse than n9 .00629/.42968;R_J/Rfull negative only relaxations;no R2/Rphi\u22640;nonexhaustive/float64",
  "root E stale;alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase29.txt"
 ]
}
```
