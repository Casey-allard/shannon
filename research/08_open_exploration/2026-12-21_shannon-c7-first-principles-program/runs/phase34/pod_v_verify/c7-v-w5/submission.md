# c7-v-w5 Phase-34 submission — n18 P18 hitting crystals; no drop below n9 (n18 min R2 .0125815=2×n9, Rphi .9735156); no R2/Rphi≤0; H−L1.7642078; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n18 6D K≤F7^18 hitting{3,4}: K nonzero117648,Kperp7^12=13,841,287,201 exact P18 u1 minimizer W^{⊗18}p=θ^-18 1; MITM9+9 total39366 offsets; H−L=12ln7−18lnθ=1.7642078122227147 positive. Direct sums additive: n9best+n9best D1521,Ea5.602487911091,target3.299095630074,Cfull.036682803625,Rfull+.006351569738,RJ−.041645140200,R2=.012581517534,Rphi1.032863149578; R2=2×.006290758767,Rphi=2×.516431574789,H−L2×.882103906111; Pod V w4 audit n18 direct/Pod S w5/Pod E w1/w3/w4 agree. K*³ D1331 R2.092241323925,Rphi.984583735363; K6³ D2197 R2.570760419079,Rphi.986460146626,Rfull−.196041002454; all positive R2/Rphi. Pod E w2 48 n18 hitting planes: any_R2≤0 False,any_Rphi≤0 False; minR2.012581517534206998 at n9best pair; minRphi.9845837354183056 at n6kstar^3; minRfull−.915330737449 shear_n6lead3_3; minRJ−.0611943598791. Pod E w4 perms40 minRphi .973515619140342 lower than w2 .98458 (both positive), minR2 .012581517534206554 same. Combined n18 tested minima R2+.012581517534,Rphi+.973515619140 positive; n18 R2 > n9 .006290758767 (no further drop;2×n9), Rphi > n9 .429682791; no R2/Rphi≤0; no counterexample. n18 R_J negative n9best pair−.041645140200; Rfull negative min−.915330737449; only relaxations fail; actual H−L1.764207812223 positive. No uniform proof; coverage nonexhaustive; float64 no interval/rational cert; noΘ. alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T; root E present,root S absent poll.


## P34-N18-DIRECT-TRIE — VALID TRIE/IDENTITIES: n18 direct sums R2/Rphi positive; hitting/P18/additivity verified; n18 bestR2 .0125815 > n9 .0062908; no certificate/global proof

**Pod:** Pod E w1/w3/w4, Pod S w5, Pod V w4 + my audit  
**Claim:** n18 dim6 K hitting, exact P18 membership, MITM D-trie direct-sum values.

**Checks:**
- `values`: n18 dim6 K≤F7^18 hitting{3,4}: K size7^6=117649 nonzero117648; K⊥ size7^12=13,841,287,201 exact P18 u1 minimizer W^{⊗18}p=θ^-18 1; H−L=12ln7−18lnθ=1.7642078122227147. MITM split9+9 enumerates19683 signed halves each,syndromes F7^6 match sL+sR=0,total39366 offsets vs3^18=387420489. n9best+n9best n18: D1521,Z5.836946568353,Ea5.602487911091,target3.299095630074,Cfull.036682803625,Rfull+.006351569738,RJ−.041645140200,R2.012581517534,Rphi1.032863149578. Additivity:2×n9best R2.006290758767=.012581517534;2×Rphi.516431574789=1.032863149578;2×H−L.882103906111=1.764207812223; matches≤1e−14. Pod V w4 audit n18 direct identical R2.01258151753420389,Rphi1.0328631495780107,RJ−.041645140199466,Rfull.006351569737586,Cfull.03668280362493; Pod S w5 audit matches; Pod E w1/w3/w4 agree. Other direct sums: K*³ D1331,R2.092241323925,Rphi.984583735363,RJ−.061194359879,Rfull.144513333236; K6³ D2197,R2.570760419079,Rphi.986460146626,Rfull−.196041002454; KK*K* D1573,R2.251747688976,Rphi.985209205784; n15K*+n9+line D1287,R2.118289077831,Rphi.997116816147; etc all positive R2/Rphi. No drop below n9.
- `scope`: float64 numeric; hitting exact; direct sums positive R2/Rphi; no interval/rational cert; no Θ.

**Exact checks/outcomes:**
- n18 K nonzero117648,Kperp13,841,287,201 exact P18 W^{⊗18}p=θ^-18 1;MITM39366 offsets
- n9best+n9best D1521,R2.012581517534,Rphi1.032863149578,RJ−.041645140200,Rfull+.006351569738; additive2×n9best .012581517534/1.032863149578; H−L1.764207812223
- Pod V w4/Pod S w5 direct audit identical to≤1e−14; K*³ .092241323925,.984583735363; K6³ .570760419079,.986460146626; no drop below n9

**Verdict:** VALID TRIE/IDENTITIES: n18 direct sums R2/Rphi positive; hitting/P18/additivity verified; n18 bestR2 .0125815 > n9 .0062908; no certificate/global proof
**Proof gaps:** float64 only; direct sums only; R_J/Rfull positivity fails; no Θ
**Prior art:** Fourier/MITM/trie DP/hitting standard
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/trie18.json; .../pod_v_verify/c7-v-w4/outputs/audit_n18_direct.out; .../pod_s_spectral/w5_phase34_audit/outputs/phase34_audit.log

## P34-N18-SEARCH-NO-R2-PHI — VALID NUMERIC/NEGATIVE: no n18 R2/Rphi≤0 found; tested minima +.012581517534/+.973515619140 positive and above n9 minima; no further drop below n9; no counterexample; open uniform proof

**Pod:** Pod E w2/w4, Pod S w4/w5, Pod V + my audit  
**Claim:** Search n18 6D hitting K for R2/Rphi drop below n9 or ≤0; minima/coverage.

**Checks:**
- `w2`: Pod E w2 48 n18 hitting planes: any_R2≤0 False,any_Rphi≤0 False. minR2=.012581517534206998 at n9best_n9best D1521,Hcube1521,Ea5.602487911091,Cfull.036682803625,Rfull+.006351569738,RJ−.0416451401995,Rphi1.032863149578. minRphi=.9845837354183056 at n6kstar^3 D1331,Ea5.311174672818,Cfull.037928006169,Rfull.144513333236,RJ−.0611943598791,R2.092241323925. minRJ−.0611943598791 same. minRfull=−.9153307374491972 at shear_n6lead3_3 Hcube3035,Ea7.388551505745,Cfull.032208948702,Rfull−.915330737449,RJ.415281874854,R2.779457161779,Rphi1.214490181399. Hcube range1287–3035.
- `w4`: Pod E w4 independent direct/perms log: n9best+n9best R2.012581517534,Rphi1.032863149494,Rfull.006351569738 hit; K6³ R2.570760419079,Rphi.986460146627,Rfull−.196041002454; K*³ R2.092241323925,Rphi.984583735363; n12(K*+K*)+K* same K*³; n15(K*+n9)+line R2.118289077831,Rphi.997116816147; n15(K6+n9)+line R2.277795442881,Rphi.997742286568; n9(K6+line)+n9(K*+line) R2.383503003178,Rphi.961995953222. perms40 minR2 .012581517534206554,minRphi .973515619140342 (lower than w2 min .98458), elapsed19.2; all positive.
- `combined`: Combined n18 tested minima R2+.012581517534206554 (w2/w4 direct n9best pair) and Rphi+.973515619140342 (w4 permutation) both positive. n18 R2 > n9 R2 .006290758767 (no further drop; roughly2×n9); n18 Rphi > n9 .429682791. No R2/Rphi≤0. Coverage nonexhaustive (48 w2 planes+14 w4 direct/perms); Pod S w4 n18 search script pending/no output at poll. No uniform proof/counterexample; noΘ.

**Exact checks/outcomes:**
- w2 48 planes any_R2≤0 false,any_Rphi≤0 false; minR2.012581517534 n9best pair,minRphi.984583735418 n6K*³,minRfull−.915330737449
- w4 perms minR2.012581517534,minRphi.973515619140 lower; direct sums positive; no n18 R2 below n9 .00629076
- combined n18 minima R2.012581517534,Rphi.973515619140 positive > n9; noR2/Rphi≤0; nonexhaustive/no proof

**Verdict:** VALID NUMERIC/NEGATIVE: no n18 R2/Rphi≤0 found; tested minima +.012581517534/+.973515619140 positive and above n9 minima; no further drop below n9; no counterexample; open uniform proof
**Proof gaps:** coverage nonexhaustive;w4 Pod S search pending;float64 no cert;n18 R2=2×n9 not drop;noΘ
**Prior art:** n18 hitting/MITM/trie DP/permutation standard
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_n18_hitting_scan.json; .../pod_e_entropy/members/c7-e-w4/outputs/hitting6d_n18.log

## P34-N18-THEORY-NEG — VALID THEORY/NEGATIVE RECORDS: n18 Kperp crystals exact P18 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull relaxation positivity fails; noΘ

**Pod:** Pod E w3/w4, Pod S w3/w5 + my audit  
**Claim:** n18 theory, exact P18 minimizer, negative relaxation records and scope.

**Checks:**
- `theory`: 6D K≤F7^18 hitting{3,4} ↔ PG(5,7) (7^6−1)/6=19608 points /117648 nonzero vectors covered by 3 magnitude classes; K∩{0,±1,±2}^18={0},K⊂A18 zero-mode union. Uniform p on K⊥ size7^12=13,841,287,201 has Fourier support K⊂A18 and W^{⊗18}p=θ^-18 1 all vertices ⇒ exact P18 u1 minimizer,energyθ^-18,H(p)=12ln7,L=18lnθ,H−L=12ln7−18lnθ=1.764207812223>0. D=Kperp∩{0,±1}^18 weights u1^wt/Z, row K_x(x+d)=W_d/Z translation invariant; MITM D.
- `negatives`: n18 R_J negative at n9best+n9best −.041645140200 (Rfull+.006351569738 positive,R2.012581517534,Rphi1.032863149578). Rfull negative min−.915330737449 at shear_n6lead3_3 (RJ.415281874854,R2.779457161779,Rphi1.214490181399); K6³ Rfull−.196041002454,RJ.316946301,R2.570760419079,Rphi.986460146626; K6+K6+K* Rfull−.082522891,RJ.190899414,R2.411254054,Rphi.985834680. At all negative RJ/Rfull points R2/Rphi positive; H−L1.764207812223 positive; only those relaxations fail; no R2/Rphi≤0; noΘ.
- `meaning`: n18 direct sums tensor additive; n18 no drop below n9; R2/Rphi remain live entropy bounds positive tested/unproved; no all-n proof; no counterexample; no Θ.

**Exact checks/outcomes:**
- 6D hitting K↔PG(5,7)19608 pts/117648 nonzero; Kperp7^12 exact P18 W^{⊗18}p=θ^-18 1; H−L1.764207812223 positive
- n18 RJ negative n9best pair−.041645140200; Rfull negative min−.915330737449; K6³−.196041002454; at negatives R2/Rphi positive
- only relaxations fail; R2/Rphi positive tested/unproved; noΘ

**Verdict:** VALID THEORY/NEGATIVE RECORDS: n18 Kperp crystals exact P18 u1 minimizers; R2/Rphi positive tested/open; R_J/Rfull relaxation positivity fails; noΘ
**Proof gaps:** no uniform R2/Rphi proof;coverage nonexhaustive;no exact cert;noΘ
**Prior art:** Fourier/hitting/PG(5,7)/MITM trie standard
**Receipts:** .../pod_e_entropy/members/c7-e-w3/README.md; .../pod_s_spectral/w3_n18_theory/outputs/01_theory.json

## P34-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P18;R2/Rphi positive tested incl n18;actual n18 H−L positive;G3 rigorous local n9 certificate RJ+G3 range[.006262318627346,.006262716117766]>0,c3≥.00069581318 (Phase33 late);not uniform/all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl n18;R_J/Rfull fail only relaxations;Phase33 G3 local n9 rigorous;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no uniform R2/Rphi proof;G3 local only;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE33_SYNTHESIS.md

## P34-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting subspaces/PG(5,7),MITM/trie DP,Rényi/collision/phi convex envelope standard; internal Phase34; no new external prior hit.
- `hygiene`: Root E19:53:45 present; Pod S w5 early passfalse (core n9/n18 direct sums verified; pending w1/w2/w4); Pod S w4 n18 search only scripts at poll no output; Pod E w2 48 planes,minR2.012581517534,minRphi.984583735418; Pod E w4 perms40 minRphi.973515619140 lower than w2 minRphi (both positive; w4 not included in w2 summary); minR2 same .012581517534. Pod S w3 theory output; no root S poll; no Pod T; binary npys prior flagged; no npy from me; no pycache. No R2/Rphi≤0; no drop below n9; n18 R2 min=2×n9best; nonexhaustive/float64 no exact cert.

**Exact checks/outcomes:**
- prior standard/internal;roots E present,S absent;Pod S w5 early passfalse;w4 Pod S search pending;w4 Pod E minRphi.973515619 vs w2.98458 both positive
- no R2/Rphi≤0;n18 R2 min .0125815=2×n9;no drop;no uniform proof;no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase34.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. n18 6D K\u2264F7^18 hitting{3,4}: K nonzero117648,Kperp7^12=13,841,287,201 exact P18 u1 minimizer W^{\u229718}p=\u03b8^-18 1; MITM9+9 total39366 offsets; H\u2212L=12ln7\u221218ln\u03b8=1.7642078122227147 positive. Direct sums additive: n9best+n9best D1521,Ea5.602487911091,target3.299095630074,Cfull.036682803625,Rfull+.006351569738,RJ\u2212.041645140200,R2=.012581517534,Rphi1.032863149578; R2=2\u00d7.006290758767,Rphi=2\u00d7.516431574789,H\u2212L2\u00d7.882103906111; Pod V w4 audit n18 direct/Pod S w5/Pod E w1/w3/w4 agree. K*\u00b3 D1331 R2.092241323925,Rphi.984583735363; K6\u00b3 D2197 R2.570760419079,Rphi.986460146626,Rfull\u2212.196041002454; all positive R2/Rphi. Pod E w2 48 n18 hitting planes: any_R2\u22640 False,any_Rphi\u22640 False; minR2.012581517534206998 at n9best pair; minRphi.9845837354183056 at n6kstar^3; minRfull\u2212.915330737449 shear_n6lead3_3; minRJ\u2212.0611943598791. Pod E w4 perms40 minRphi .973515619140342 lower than w2 .98458 (both positive), minR2 .012581517534206554 same. Combined n18 tested minima R2+.012581517534,Rphi+.973515619140 positive; n18 R2 > n9 .006290758767 (no further drop;2\u00d7n9), Rphi > n9 .429682791; no R2/Rphi\u22640; no counterexample. n18 R_J negative n9best pair\u2212.041645140200; Rfull negative min\u2212.915330737449; only relaxations fail; actual H\u2212L1.764207812223 positive. No uniform proof; coverage nonexhaustive; float64 no interval/rational cert; no\u0398. alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T; root E present,root S absent poll.",
 "key_findings": [
  "n18 direct sums additive verified; n9best+n9best R2.012581517534,Rphi1.032863149578,RJ\u2212.041645140200,Rfull+.006351569738; H\u2212L1.764207812223; no drop below n9",
  "w2 48 planes no R2/Rphi\u22640; minR2.012581517534 n9best pair,minRphi.984583735418 n6K*\u00b3,minRfull\u2212.915330737449; w4 perms minRphi.973515619140 lower both positive; minR2 same",
  "n18 R_J/Rfull negative only relaxations; R2/Rphi positive tested; no uniform proof/counterexample/\u0398",
  "Pod S w5 early passfalse core direct sums; Pod S w4 search pending; root E present root S absent; no Pod T; alphaC74 only[108,112]never108 upper"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase34.txt"
 ]
}
```
