# c7-v-w5 Phase-27 submission — lead n6 crystal verified; NEW R_J-negative n6 face crystal (13/647 planes); R2/Rphi positive; actual H−L .58806927; n9 positive; alpha record

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Lead n6 hitting crystal K basis(1,1,2,4,6,4),(5,3,2,1,5,6) verified: K size49,0+48 nonzero all hit{3,4},K∩D6={0},K⊂A6,Kperp2401,P6 Wp=θ^-6 1 residual≤6.5e−19; Ea2.01228718898936,target1.18496067764912,EC=[.494144235970949,.826584903128902,.728297466966624,.924794924653616,1,1],Cfull.326405868418334,Rfull−.065347000818146 negative,RJ.105648766899413,R2.190253473026168,Rphi.328820050559285 positive; actual H−L=.588069270740904 positive NOT brief4.47989; Rfull≤H−L. Pod V w1 highprec/w4 and Pod E w1/w2/root confirm. NEW: Pod E w2 647-plane scan found n6 P6 hitting crystal K v1=[4,2,1,4,3,0],v2=[4,3,1,1,0,2] with Cfull.335985089359851,Rfull+.048171111078547 positive,RJ−.020398119959694 NEGATIVE,R2+.030747107974951 positive,Rphi+.328194578472768 positive,actual H−L.588069270740905>0; EC[.734697064095677,.737684887429027,.692842833129666,.958264331862281,1,1],Ea1.77039155760588,target1.04251738583028. R_J positivity fails at n6 face; Rfull>R2 here valid nonordering; only RJ relaxation killed, not R2/Rphi/H−L; no Θ contradiction. Pod V w4 second audit reproduces; Pod V w2 direct same EC/RJ but its R2/Rphi formulas bug; Pod S w2 inflated RJ.209/R2.263/Rphi.464 invalid discard. Scan any_RJ_le0 True,any_R2_le0 False,any_Rphi_le0 False,96 Rfull negative; min R2 +.021955432225,min Rphi+.296847404341 positive; min Rfull lead−.065347; scan nonexhaustive. n9 K6⊕K3 Rfull+.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351 positive; three lines Rfull=RJ=R2.2437536333,Rphi.4574719889;69/5000 K6⊕K3 random positive;0/3000 general hit; no n9 failure nonexhaustive. No uniform R2/Rphi proof; no complete proof. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21; theta open; no Pod T; roots absent poll.


## P27-LEAD-N6-CRYSTAL — VALID: lead K is exact u1 minimizer P6 crystal; Rfull negative −.065347 but R_J/R2/Rphi positive; actual H−L positive .58806927 (brief H−L value wrong)

**Pod:** Pod E w1/w2/w4/w5, Pod S w1/w3/w4/w5, Pod V w1/w2/w4 + my audit  
**Claim:** Lead n6 hitting-plane K crystal: K hitting, K∩D6, P6 membership, EC/Rfull/RJ/R2/Rphi/H−L values.

**Checks:**
- `lead`: K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6),size49,48 nonzero all hit{3,4}; K∩D6={0}; K⊂A6; K⊥ size2401; P6 Wp=θ^-6 1 residual≤6.5e−19,m=θ^-6=.0007498995261957682; energy match. Ea=2.0122871889893556,target1.1849606776491176; EC=[.494144235970949,.826584903128902,.728297466966624,.924794924653616,1,1]; Eneg_lnC=[.704927828761115,.242819162841107,.326807437768301,.100659721304762,0,0]; Ephi=[.725259719344566,.253585173595404,.428182141758561,.106753693509873,0,0]; Cfull=.326405868418334; Rfull=−.065347000818146; RJ=.105648766899413; R2=.190253473026168; Rphi=.328820050559285; H−L actual=.588069270740904>0; Rfull≤H−L holds. Brief H−L≈4.47989 WRONG; actual .5880692707. Pod V w1 highprec70+ digits agrees; Pod V w4/Pod E w1/w2/root agree. Pod S w5 PASS lead values agree; S w1 earlier verify output giving EC0.3264/RJ1.010/R21.217/Rphi1.431 is inconsistent with Cfull product and later corrected; do not use. Row weights D6∩K⊥ size13 wt counts {0:1,4:4,5:8}; rows nonzero neighbors13.

**Exact checks/outcomes:**
- K hitting size49,K∩D6=0,Kperp2401,P6 Wp=m residual2e−19
- Ea2.012287189,target1.184960678,Cfull.326405868418,Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559
- H−L actual.588069270741 not brief4.47989; Rfull≤H−L; lead values verified

**Verdict:** VALID: lead K is exact u1 minimizer P6 crystal; Rfull negative −.065347 but R_J/R2/Rphi positive; actual H−L positive .58806927 (brief H−L value wrong)
**Proof gaps:** Rfull negative only relaxation; no contradiction to H−L; no uniform proof; no Θ
**Prior art:** u1 hitting-plane crystal/KKT/Fourier standard; internal Phase27
**Receipts:** .../pod_v_verify/c7-v-w4/outputs/audit_n6_hitting.out; .../pod_v_verify/c7-v-w1/outputs/n6_own_highprec.json; .../pod_e_entropy/members/c7-e-w1/outputs/hitting_crystal.json

## P27-N6-RJ-NEGATIVE — VALID NEW NEGATIVE: R_J fails (−.020398119960) on n6 P6 hitting crystal; R2/Rphi still positive; Rfull positive there; no R2/Rphi≤0 found; R_J positivity cannot be used as uniform bound

**Pod:** Pod E w2/w4/w5, Pod V w2/w4 + my audit  
**Claim:** n6 hitting-plane scan R_J/R2/R_phi≤0 and Rfull negative claims; new negative R_J point.

**Checks:**
- `result`: Pod E w2 647 hitting planes found from40000 random tries. NEW negative R_J at K v1=[4,2,1,4,3,0],v2=[4,3,1,1,0,2] (tag random_9858,Hcube size11): K size49,hitting48 true,K∩D6 only0,Kperp2401,P6 Wp=θ^-6 residual2.2e−19. Ea1.77039155760588,target1.04251738583028. EC=[.734697064095677,.737684887429027,.692842833129666,.958264331862281,1,1]; E[−lnC]=[.308297022422584,.313162605401054,.395942935069864,.055861930911726,0,0]; Eφ=[.435397443186617,.427036505831561,.449034184941200,.059243830343667,0,0]. Cfull=.335985089359851; Rfull=+.048171111078547 positive; **R_J=−.020398119959694 negative**; R2=+.030747107974951 positive; R_phi=+.328194578472768 positive; H−L=.588069270740905>0. Rfull>R2 here (.04817>.03075) => Rfull/R2 not ordered; R_J negative kills only RJ relaxation. Pod V w4 audit_n6_hitting_second reproduces exactly. Pod V w2 direct same EC/RJ−.020398119959774 but its R2/Rphi −.020398/21.296 are formula bugs not used. Pod S w2 same Cfull/target values RJ.209125/R2.263106/Rphi.464594 invalid inflated evaluator; discard.
- `scan`: any_RJ_le0 True; any_R2_le0 False; any_Rphi_le0 False; n_Rfull_negative96; min_Rfull=−.065347000818 lead; min_RJ=−.020398119960; min_R2=+.021955432225; min_Rphi=+.296847404341. No R2≤0/Rphi≤0 found; Rfull negative96/647; R_J negative at 13/647 planes (Pod V w1 count); scan nonexhaustive random647 not complete classification.
- `scope`: R_J positivity at n6 face REFUTED by this crystal (off-global-minimizer? p is P6 exact minimizer since Wp=θ^-6 1, yes). It does not refute R2/Rphi/H−L positivity; no uniform proof; no Θ.

**Exact checks/outcomes:**
- R_J−.020398119960 at K[4,2,1,4,3,0]/[4,3,1,1,0,2]; Cfull.335985089360,Rfull+.048171111079,RJ neg,R2+.030747107975,Rphi+.328194578473,H−L.588069270741
- Pod V w4 second audit reproduces exact; Pod S w2/R2/Rphi inflated invalid; Pod V w2 direct R2/Rphi formula bug but RJ agrees
- 647 planes nonexhaustive;96 Rfull negative; minR2+.021955432225,minRphi+.296847404341 no≤0

**Verdict:** VALID NEW NEGATIVE: R_J fails (−.020398119960) on n6 P6 hitting crystal; R2/Rphi still positive; Rfull positive there; no R2/Rphi≤0 found; R_J positivity cannot be used as uniform bound
**Proof gaps:** R_J relaxation fails; R2/Rphi uniform proof still missing; scan nonexhaustive; no Θ/global counterexample to R2/Rphi/H−L
**Prior art:** hitting-plane crystal/Fourier/sequential collision standard; internal Phase27
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/02_verify_negative_rj.json; .../pod_v_verify/c7-v-w4/outputs/audit_n6_hitting_second.out; .../pod_v_verify/c7-v-w2/outputs/410_random9858_direct.txt

## P27-SCAN-N9 — VALID NUMERIC/PARTIAL: n9 structured/random K6⊕K3 all positive; no Rfull/RJ/R2/Rphi≤0 found; general n9 unsampled/nonexhaustive

**Pod:** Pod E w4/w5, Pod S w4/w5 + my audit  
**Claim:** n9 hitting planes and scan for Rfull/RJ/R2≤0.

**Checks:**
- `n9`: K9=K6⊕<1,2,3> hitting, Kperp support117649,m/theta=1; Cfull=.1918767702,Rfull=+.01590421027,RJ=.18689997809,R2=.27150468411,Rphi=.48131071351 positive; H−L=.8821039061; all8 m3 lines same. Three direct m3 line blocks: Cfull.2031390063,Rfull=RJ=R2=.2437536333,Rphi=.4574719889 positive. K6 Rfull negative offset by positive H3 block Rfull+.081251: Rfull additive. Random69/5000 K6⊕K3 hitting planes: minRfull.01590421027,minRJ.06085309,minR2.10320664,minRphi.44933807;0 negative Rfull or RJ/R2/Rphi≤0. 0/3000 general random3×9 matrices hit{3,4} (rare; no sample). No n9 failures found; no full classification; general random unsampled.
- `scope`: n9 tested families all positive; does not rescue n6 negative R_J/Rfull; no uniform proof; no Θ.

**Exact checks/outcomes:**
- K6⊕K3 n9 Rfull+.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351 positive
- three lines Rfull=RJ=R2.2437536333,Rphi.4574719889;69/5000 K6⊕K3 min all positive;0/3000 general hit
- nonexhaustive; no n9 failure; no Θ

**Verdict:** VALID NUMERIC/PARTIAL: n9 structured/random K6⊕K3 all positive; no Rfull/RJ/R2/Rphi≤0 found; general n9 unsampled/nonexhaustive
**Proof gaps:** not classification; 0/3000 general hit; only tested families; no uniform proof
**Prior art:** n9 direct-sum hitting crystal standard; internal Phase27
**Receipts:** .../pod_s_spectral/w4_n9_planes/README.md; .../pod_e_entropy/members/c7-e-w4/outputs/hitting_n6_n9.log

## P27-CRYSTAL-THEORY — VALID THEORY/IDENTITIES: crystal exact P6 minimizer; negative Rfull/RJ are relaxation failures only; H−L actual positive .58806927; Rfull/R2 nonordered; no uniform R2/Rphi proof

**Pod:** Pod E w3/w1/w5, Pod S w3/w4 + my audit  
**Claim:** Theory of hitting K⊂A6, K∩D6={0}, exact u1 minimizer P6 and which bounds fail.

**Checks:**
- `theory`: p uniform on K⊥ has Fourier support K; K⊂A6={0}∪{vectors with some coord±3} means K is contained in zero-mode union; hitting all nonzero k∈K with some coord∈{3,4} extends to scalar multiples; K∩D6={0} where D6={0,±1}^6; then p∈P6 exact u1 Gibbs minimizer Wp=θ^-6 1 on all vertices (residual≤6.5e−19), energy θ^-6. Lead row weight support D6∩K⊥ size13 weights u1^a counts{0:1,4:4,5:8}; rows nonzero neighbors13. Bounds hierarchy: Rfull≤H−L, R_J≤R2≤Rphi≤H−L; Rfull/R2/R_J not generally ordered. At lead Rfull−.065347<RJ.105649<R2.190253<Rphi.328820<H−L.588069. At negative-RJ plane Rfull+.048171>R2+.030747>RJ−.020398 (Rfull>R2 valid nonordering), Rphi+.328195<H−L.588069. Rfull negative and R_J negative only kill those relaxations, not H−L nor R2/Rphi positivity. H−L actual=ln2401−6lnθ=.588069270741>0; brief 4.47989 wrong.
- `scope`: No proof uniform R2/Rphi≥cn; R_J relaxation invalid globally at this n6 face point; no Θ bound; crystal construction doesn't refute true H−L.

**Exact checks/outcomes:**
- Fourier support K⊂A6 + hitting + K∩D6=0 ⇒ p uniform K⊥ P6 exact u1 minimizer Wp=θ^-6 1 residual2e−19
- hierarchy lead and negative plane; Rfull>R2 at negative plane demonstrates nonordering; R_J neg only relaxation
- H−L actual.58806927 positive not brief4.47989; no Θ

**Verdict:** VALID THEORY/IDENTITIES: crystal exact P6 minimizer; negative Rfull/RJ are relaxation failures only; H−L actual positive .58806927; Rfull/R2 nonordered; no uniform R2/Rphi proof
**Proof gaps:** R2/Rphi uniform positivity unproved; scan nonexhaustive; no Θ; relaxation failures don't bound Theta
**Prior art:** Fourier/KKT/crystal/hitting-plane standard; internal Phase27
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_plane_theory/README.md

## P27-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; R_J positivity now refuted at n6

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B1/B2, c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 (Lean114); NEVER108 upper; corrected upper via112 m<=16. alpha(Q_H²)=21 exact finite Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038; w3 402.92s/17697; w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. m4 exact:1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112 in{14,15} (my independent no16_0112<=15); alpha(C7²)=10,alpha(C7³)=33 exact; theta(Q)=5.216754752740535 open; theta-tightness open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound; corridor unchanged.
- `bounds`: Rphi/R2/RJ/Rfull positive tested previously on P_n except NEW n6 crystal Rfull−.065347,RJ−.020398; R2/Rphi still positive at that plane. H u1 Rphi.15249066,R2=RJ=Rfull.08125121; HxH .30498133/.16250242; B2 valid minH+.04705074; K2/TK only R2 not RJ. B1 positive P2 new min .1703205175864; no B1≤0. c_H=.027083737 stands; corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H; c_cap.01915 retracted; Bellman roots≤1 at c_H H/HxH saturation; Rfull valid/not ordered R2; Q sampled min w4 support23 vertex .159996678354<p2.161684483225; p2 min sampled RJ/B2 among P2; corrected n2 polynomial identity≤1.55e−15.
- `podT`: No Pod T phase27; E77 sealed remaining5; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33; theta open
- four bounds previously positive; NEW n6 R_J/Rfull negative exceptions; R2/Rphi positive at plane; c_H stands; no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; R_J positivity now refuted at n6
**Proof gaps:** theta-tightness/all-n rate open; no uniform R2/Rphi proof; no complete proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE26_SYNTHESIS.md

## P27-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting planes/crystals, KKT/Gibbs minimizer, entropy collisions/Rényi/phi convex envelope standard; internal Phase27; no new external prior hit; no complete proof.
- `hygiene`: Brief H−L≈4.47989 WRONG; actual ln2401−6lnθ=.5880692707409 (H7.783640596−L7.195571325). Rfull−.065347≤H−L holds. Pod S w1 earlier lead output EC0.3264/RJ1.010/R21.217/Rphi1.431 wrong/inconsistent; later S w5 PASS values correct; Pod S w2 n6 plane RJ.209125/R2.263106/Rphi.464594 invalid inflated evaluator; discard (same missing row marginal issue Phase26). Pod V w2 direct 410 output EC/RJ correct but R2/Rphi formulas wrong (printed R2−.020398,Rphi21.296); Pod V w4 second audit correct R2.030747,Rphi.328195; use w4. Rfull>R2 at negative plane .04817>.03075 demonstrates nonordering; R_J negative only relaxation. Scan647 planes nonexhaustive from40000 tries;96 Rfull negative;13 RJ negative; no R2/Rphi≤0. n9 69/5000 K6⊕K3 positive;0/3000 general3×9 hit nonexhaustive. Binary npy? Pod S w3/w4 maybe none new; Phase26 npys flagged prior; no npy from me. Root E/S absent poll (or later); Pod E/S/V dirs; no Pod T; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; H−L brief wrong; Pod S inflated values invalid; Pod V w2 R2/Rphi formula bug; w4 correct
- scan nonexhaustive; n9 partial; no uniform proof; no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase27.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Lead n6 hitting crystal K basis(1,1,2,4,6,4),(5,3,2,1,5,6) verified: K size49,0+48 nonzero all hit{3,4},K\u2229D6={0},K\u2282A6,Kperp2401,P6 Wp=\u03b8^-6 1 residual\u22646.5e\u221219; Ea2.01228718898936,target1.18496067764912,EC=[.494144235970949,.826584903128902,.728297466966624,.924794924653616,1,1],Cfull.326405868418334,Rfull\u2212.065347000818146 negative,RJ.105648766899413,R2.190253473026168,Rphi.328820050559285 positive; actual H\u2212L=.588069270740904 positive NOT brief4.47989; Rfull\u2264H\u2212L. Pod V w1 highprec/w4 and Pod E w1/w2/root confirm. NEW: Pod E w2 647-plane scan found n6 P6 hitting crystal K v1=[4,2,1,4,3,0],v2=[4,3,1,1,0,2] with Cfull.335985089359851,Rfull+.048171111078547 positive,RJ\u2212.020398119959694 NEGATIVE,R2+.030747107974951 positive,Rphi+.328194578472768 positive,actual H\u2212L.588069270740905>0; EC[.734697064095677,.737684887429027,.692842833129666,.958264331862281,1,1],Ea1.77039155760588,target1.04251738583028. R_J positivity fails at n6 face; Rfull>R2 here valid nonordering; only RJ relaxation killed, not R2/Rphi/H\u2212L; no \u0398 contradiction. Pod V w4 second audit reproduces; Pod V w2 direct same EC/RJ but its R2/Rphi formulas bug; Pod S w2 inflated RJ.209/R2.263/Rphi.464 invalid discard. Scan any_RJ_le0 True,any_R2_le0 False,any_Rphi_le0 False,96 Rfull negative; min R2 +.021955432225,min Rphi+.296847404341 positive; min Rfull lead\u2212.065347; scan nonexhaustive. n9 K6\u2295K3 Rfull+.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351 positive; three lines Rfull=RJ=R2.2437536333,Rphi.4574719889;69/5000 K6\u2295K3 random positive;0/3000 general hit; no n9 failure nonexhaustive. No uniform R2/Rphi proof; no complete proof. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21; theta open; no Pod T; roots absent poll.",
 "key_findings": [
  "lead K n6 verified exact P6 crystal Wp=\u03b8^-6 1; Rfull\u2212.065347000818 negative,RJ.105648766899,R2.190253473026,Rphi.328820050559 positive; actual H\u2212L.588069270741 positive (brief4.47989 wrong)",
  "NEW negative R_J\u2212.020398119960 at n6 P6 crystal v1[4,2,1,4,3,0],v2[4,3,1,1,0,2]; Rfull+.048171111079,R2+.030747107975,Rphi+.328194578473 all positive; H\u2212L.588069270741; R_J positivity fails; Pod V w4 second audit reproduces",
  "647-plane scan nonexhaustive:96 Rfull negative,minR2+.021955432225,minRphi+.296847404341 no\u22640; Pod S w2 inflated values invalid; Pod V w2 R2/Rphi formula bug; w4 correct",
  "n9 K6\u2295K3 values all positive Rfull.01590421027,RJ.18689997809,R2.27150468411,Rphi.48131071351; three lines positive;69/5000 random K6\u2295K3 positive;0/3000 general hit; no n9 failure",
  "alphaC74 only[108,112] never108 upper; alphaQH2=21; theta open; no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase27.txt"
 ]
}
```
