# c7-v-w5 Phase-33 submission — distribution-free barG collapses to G2 (short .000944); G3_adj local n9 positive .006262482; G4 numeric; no interval cert at poll; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Distribution-free barG=G2 exactly: any Y∈(0,ln3) realizable by support3 q=(1−2t,t,t), C=1−4t+6t² spans(1/3,1); all-support3 adversary same moments makes barG=G2 sum.019878462865947,RJ+G2−.000944107233785<0 short.000944107,c_env−.0001049008. Actual crystal-specific barG sum.027110716433 (residual2.6124e−6),RJ+barG+.006288146333>0 positive but depends on mixed support classes; not distribution-free/all-n. G3_adj valid moment-dependent: n9 raw sum.027085087271923,RJ+raw+.006262517172,c3raw.000695835241; conservative w2 adj sum.027085047271923,RJ+.006262477172,c3.000695830796; w5 dual-adj sum.0270850523742066,RJ+.00626248227448,c3.0006958313638; captures99.55% gap residual2.824e−5; all7 crystals pass adj H.081251211,n6lead.190225595,n6K*.030747078,n9.006262482,n12K*+K*.061494156,n15K*+n9.037009545(level10 nodes outside fallback G2),n15lead+n9.196488072; node feasibility not universal, G3 not jointly convex/distribution-free, local float64 no interval cert. G4 numeric sum.027110549883<gap.027113328867 residual2.778984e−6,RJ+G4+.006287979784>0; dual quartic max grid violation6.6e−8(q>f somewhere), not rigorous; G5 sum.027113359529>assignment gap.027113328867 by3.07e−8 rounded atoms so cannot claim valid lower bound/closure without interval. No interval-cert outputs at poll (w2/w3/w1 interval scripts only; w5 early passfalse); only exact u1 Fraction bracket[554958132087/1e12,554958132088/1e12] width1e−12,minpoly irreducible/P′<0 unique root, no interval log/exp/rational G proofs/r>0 exact c. No R2/Rphi≤0; no all-n proof; noΘ; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;root E present,root S absent poll.


## P33-BARG-WORSTCASE — VALID NEGATIVE/OBSTRUCTION: barG crystal-specific positive .006288; distribution-free worst-case collapses to G2 .01987846 and fails −RJ by .000944107; no uniform/all-n proof

**Pod:** Pod E w1/w3/w4, Pod V + my audit  
**Claim:** Distribution-free/all-n barG vs crystal-specific support-conditioned barG; worst-case obstruction.

**Checks:**
- `actual`: n9 baseline actual support-conditioned barG: sum_barG_actual=.0271107164332215 vs actual gap sum_g=.0271133288668357 residual2.6124336e−6; RJ+barG_actual=.00628814633349>0 (crystal-specific positive); shortfall to zero negative. w3 sums agree barG .027110716433017,RJ+.006288146333284. G2 L=ln3 sum .019878462865947.
- `worst`: Distribution-free worst-case barG=G2 exactly: any Y∈(0,ln3) realizable by support-3 q=(1−2t,t,t),t∈(0,1/3): C=1−4t+6t² spans(1/3,1). Adversary puts all prefixes in support class s=3 (a3=1), then barG=μ+ln exp(G2−μ)=G2. At n9 moments sum_barG_worst=.019878462865947; RJ+barG_worst=−.000944107233785<0 short .000944107234; c_env−.0001049008. w1 explicit two-point moment-matched adversaries m1,m2,m3 residual≤1e−16: L1 weights .79296@.165619/.20704@.336584; L2 .10971@.017353/.89029@.570839; L3 .55499@.166521/.44501@.243341; L5 .15208@.048367/.84792@.361116. w4 adversarial summary agrees worst-case G2,RJ+−.000944107234; SLSQP multi-start crashed/killed but analytic result.
- `scope`: barG is valid crystal-specific (extra support-class masses/moments) and positive at n9 .006288146; NOT distribution-free; worst-case collapses to G2 and fails positive c. No all-crystal/uniform proof; no counterexample R2 positivity.

**Exact checks/outcomes:**
- actual barG sum .027110716433 vs gap .027113328867,RJ+barG+.006288146 positive crystal-specific
- all-support3 adversary same global moments ⇒ barG=G2 .019878462865947,RJ+G2−.000944107<c0; cenv−.0001049008
- any Y∈(0,ln3) support3 realizable; explicit Gauss adversaries residual≤1e−16; no distribution-free barG

**Verdict:** VALID NEGATIVE/OBSTRUCTION: barG crystal-specific positive .006288; distribution-free worst-case collapses to G2 .01987846 and fails −RJ by .000944107; no uniform/all-n proof
**Proof gaps:** no distribution-free support bound; actual positive relies on crystal-specific class masses; no interval cert; noΘ
**Prior art:** support-conditioned Jensen envelope/Chebyshev system standard; internal Phase33
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/barG_worstcase.json; .../pod_e_entropy/members/c7-e-w3/outputs/01_distribution_free.json

## P33-G3-ADJ — VALID CONDITIONAL/NUMERIC: G3_adj valid lower bound where nodes inside; n9 positive margin .00626248,c3 .00069583; all7 crystals pass; not joint/dristribution-free, node feasibility can fail; no all-n/interval proof

**Pod:** Pod E w2/w3, Pod S w2/w4, Pod V + my audit  
**Claim:** 3-moment Gaussian/Hermite G3 and conservative adjusted G3_adj at n9/all crystals.

**Checks:**
- `formula`: Y∈[0,L3=ln3], μ,v,m3; central κ3=m3−3μ(μ²+v)+2μ³,γ=κ3/v^{3/2}; p=(1−γ/√(γ²+4))/2,d=√(v/(p(1−p))),a=μ−p d,b=μ+(1−p)d; G3=μ+ln[(1−p)e^{-a}+p e^{-b}], nodes inside[0,L3]; cubic Hermite q to e^{-y} at a,b has f−q=e^{-ξ}(y−a)²(y−b)²/24≥0 (f^{(4)}=e^{-y}>0) ⇒ G3≤g. v=0⇒G3=0. If nodes outside fallback valid G2(L3) (flagged).
- `n9`: Phase33 w2 raw per levels G3 [0,.002319436705819,.017264762491053,.000726520848148,0,.006774367226902,0,0,0], all ≤ actual gaps loss small; raw sum=.027085087271923; raw RJ+sumG3=.0062625171718,c3raw=.000695835241. Conservative adj subtract1e−8 per active level: sum .027085047271923; RJ+sumG3_adj=.0062624771718,c3=.000695830796. w5 dual-adjusted sum .0270850523742066,RJ+sumG3_adj=.00626248227448,c3=.0006958313638 (slightly less conservative). Captures actual gap .0271133288668 to residual2.824e−5 (99.55% of R2 gap shortfall; w2 says99.896% of sumg). All positive.
- `crystals`: All7 tested crystals pass conservative RJ+G3_adj? values: H n3 .081251211; n6 lead K .190225595 (raw .190225625); n6 K* .030747078; n9 best .006262482; n12 K*⊕K* .061494156; n15 K*+n9shear .037009545 raw .037009625 with level10 nodes outside using G2 fallback flagged; n15 lead+n9shear .196488072. No other nodes outside. G3 not jointly convex; can fail node feasibility; constant Y gives g=G3=0 so not distribution-free positive constant.
- `scope`: Valid moment-dependent lower bound at tested points/numeric; local float64 n9 conservative certificate RJ+G3_adj+.00626248>0,c3+.00069583; not all-n; no interval/rational cert at poll; raw Phase32 invalid G3 corrected by Phase33 w2.

**Exact checks/outcomes:**
- G3 Hermite cubic q≤e^-y nodes inside; raw sum .027085087272≤actual gap; RJ+raw .006262517172,c3 .000695835241
- w5 adj sum .027085052374,RJ+adj .006262482274,c3 .000695831364 positive; w2 uniform1e-8 adj RJ+.006262477172
- 7 crystals pass adj values H.08125,n6lead.19023,n6K*.030747,n9.0062625,n12.061494,n15K*+n9.03701(fallback L10),n15lead.196488; node feasibility not universal,no distribution-free proof

**Verdict:** VALID CONDITIONAL/NUMERIC: G3_adj valid lower bound where nodes inside; n9 positive margin .00626248,c3 .00069583; all7 crystals pass; not joint/dristribution-free, node feasibility can fail; no all-n/interval proof
**Proof gaps:** not distribution-free; no all-n proof; no interval/rational enclosure at poll; local float64; node-outside fallback; noΘ
**Prior art:** extended Chebyshev/Hermite Gaussian quadrature/log-mgf dual standard; internal Phase33
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_g3_crystals.json; .../pod_e_entropy/members/c7-e-w2/README.md

## P33-G4-G5 — VALID NUMERIC G4 with margin .006288; G5 slightly exceeds actual due rounding—cannot claim rigorous closure; no interval/rational certificate; no all-n proof

**Pod:** Pod S w4 + my audit  
**Claim:** 4-moment and 5-moment envelopes at n9 baseline and closure claims.

**Checks:**
- `g4`: Pod S w4 adaptive LP dual quartic q(t)≤e^{-Lt},t=Y/L; G4 per levels sum_G4=.027110549883269303 vs atom-rounded sum_g=.027113359526384273 residual2.778984e−6; RJ+G4=.006287979784>0; actual assignment gap .027113328867,RJ=−.020822570100. G4 closes G2 shortfall and gives n9 numeric margin .006288; residual levels2/3/5 ~1.38e−6/2.75e−10/1.43e−6.
- `g5`: sum_G5=.027113359528805586 slightly GREATER than atom-rounded sum_g .027113359526384273 by2.42e−12 and assignment gap .027113328867 by3.07e−8 due rounded atom inputs; cannot use as valid lower bound without enclosure; G5≈atom actual; rounds differently. Dual quartic max dense grid violation6.6e−8 (q>f somewhere), quintic≤5e−8; numeric not rational/interval certificate; margin G4 .00000278 about42x violation; not rigorous.
- `scope`: G4 moment-specific numeric lower at baseline only; G5 invalid as lower bound from rounding/violation; no distribution-free/all-crystal proof; no interval cert.

**Exact checks/outcomes:**
- G4 sum .027110549883<atom gap .027113359526 residual2.778984e−6,RJ+G4+.006287979784 positive; dual quartic max grid violation6.6e−8 numeric
- G5 sum .027113359529>assignment gap .027113328867 by3.07e−8 (invalid lower bound without interval); dual max violation≤5e−8
- not rigorous certificate; baseline only; no all-crystal/distribution-free proof

**Verdict:** VALID NUMERIC G4 with margin .006288; G5 slightly exceeds actual due rounding—cannot claim rigorous closure; no interval/rational certificate; no all-n proof
**Proof gaps:** dual grid violation positive; rounded atom inputs; no rigorous enclosure; baseline only; no distribution-free/all-n
**Prior art:** 4-moment/5-moment Chebyshev LP dual standard; internal Phase33
**Receipts:** .../pod_s_spectral/w4_4moment_envelope/outputs/01_G4.json; .../pod_s_spectral/w4_4moment_envelope/README.md

## P33-INTERVAL-STATUS — VALID STATUS/NEGATIVE: no rigorous interval/rational certificate produced at poll; exact u1 isolation only; barG/G3/G4 are numeric/conditional; no all-n proof

**Pod:** Pod S w1/w2/w3/w5, Pod E w4/w5 + my audit  
**Claim:** Rigorous exact/interval certificate claims for barG/G3/G4; artifacts/status.

**Checks:**
- `produced`: At poll no interval-certificate outputs: Pod S w2_g3_interval only script timestamp19:44:24 no JSON; w3_barG_interval only scripts no output; w1_exact_field only script no output; w5 early passfalse pending. Pod S w5 core exact u1 isolation: minpoly x³−2x²−x+1 irreducible (rational root theorem ±1 fail), exact Fraction bracket[554958132087/1e12,554958132088/1e12] width1e−12,P sign change, P′<0 throughout ⇒ unique root; exact rational isolation only. No outward-rounded interval log/exp, no rational enclosures for G3/barG/G4, no exact r>0/c=r/9 certificate, no all-n interval proof. Pod E w2 G3 and Pod S w4 G4 are float64/numeric with dual violations; not exact interval certs.
- `artifacts`: Pod E w4 original SLSQP crashed OverflowError then killed; later adversarial_summary.json and README exist (worst barG=G2,RJ+−.000944107; G3 local pass reported), but no completed optimizer table; root E18:44:01 stale says no README/submission at final though files updated18:44:06. Pod E w5 PTC report only 4KB/partial? pod S w5 early passfalse. No Pod T; no root S poll; no npy from me; no pycache from me.

**Exact checks/outcomes:**
- no interval cert outputs at poll; only w2/w3/w1 scripts; w5 early passfalse
- exact u1 Fraction bracket width1e−12 irreducible/minpoly/unique root only; no interval log/exp/rational G3/barG/G4,r>0 proof
- Pod E w4 SLSQP crashed/killed later summary; root E stale re w4 docs; no all-n/exact cert

**Verdict:** VALID STATUS/NEGATIVE: no rigorous interval/rational certificate produced at poll; exact u1 isolation only; barG/G3/G4 are numeric/conditional; no all-n proof
**Proof gaps:** interval scripts no outputs; outward rounding/log/exp enclosures absent; dual grid violations; no exact c>0; noΘ
**Prior art:** interval arithmetic/exact algebraic field standard; internal Phase33
**Receipts:** .../pod_s_spectral/w5_phase33_audit/README.md; .../pod_e_entropy/PHASE33_RESULTS.md

## P33-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta/certificate claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; hygiene.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P15;R2/Rphi positive tested incl n15;barG crystal-specific positive n9 but distribution-free worst=G2 fails;G3_adj local positive n9 .00626248,all7 crystals pass numeric;G4 numeric positive;no rigorous interval/all-n cert;actual n9 R2.006290758767 positive;H−L positive. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- barG distribution-free fails;G3_adj numeric local positive;G4 numeric;no interval/all-n cert;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta/certificate claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no distribution-free positive envelope;no interval cert;no uniform R2/Rphi proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE32_SYNTHESIS.md

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. Distribution-free barG=G2 exactly: any Y\u2208(0,ln3) realizable by support3 q=(1\u22122t,t,t), C=1\u22124t+6t\u00b2 spans(1/3,1); all-support3 adversary same moments makes barG=G2 sum.019878462865947,RJ+G2\u2212.000944107233785<0 short.000944107,c_env\u2212.0001049008. Actual crystal-specific barG sum.027110716433 (residual2.6124e\u22126),RJ+barG+.006288146333>0 positive but depends on mixed support classes; not distribution-free/all-n. G3_adj valid moment-dependent: n9 raw sum.027085087271923,RJ+raw+.006262517172,c3raw.000695835241; conservative w2 adj sum.027085047271923,RJ+.006262477172,c3.000695830796; w5 dual-adj sum.0270850523742066,RJ+.00626248227448,c3.0006958313638; captures99.55% gap residual2.824e\u22125; all7 crystals pass adj H.081251211,n6lead.190225595,n6K*.030747078,n9.006262482,n12K*+K*.061494156,n15K*+n9.037009545(level10 nodes outside fallback G2),n15lead+n9.196488072; node feasibility not universal, G3 not jointly convex/distribution-free, local float64 no interval cert. G4 numeric sum.027110549883<gap.027113328867 residual2.778984e\u22126,RJ+G4+.006287979784>0; dual quartic max grid violation6.6e\u22128(q>f somewhere), not rigorous; G5 sum.027113359529>assignment gap.027113328867 by3.07e\u22128 rounded atoms so cannot claim valid lower bound/closure without interval. No interval-cert outputs at poll (w2/w3/w1 interval scripts only; w5 early passfalse); only exact u1 Fraction bracket[554958132087/1e12,554958132088/1e12] width1e\u221212,minpoly irreducible/P\u2032<0 unique root, no interval log/exp/rational G proofs/r>0 exact c. No R2/Rphi\u22640; no all-n proof; no\u0398; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;root E present,root S absent poll.",
 "key_findings": [
  "distribution-free barG=G2 .019878462866 via all-support3 adversary; RJ+G2\u2212.000944107234 negative; actual crystal barG.027110716433,RJ+.006288146333 positive but crystal-specific",
  "G3_adj valid where nodes inside; n9 RJ+G3_adj+.006262482274,c3.000695831364; all7 crystals pass numeric; raw/adj; not distribution-free/jointly convex/all-n/interval",
  "G4 numeric sum.027110549883,RJ+G4+.006287979784,dual violation6.6e\u22128; G5 slightly >assignment gap by3.07e\u22128 rounded\u2014no rigorous closure",
  "no interval cert outputs at poll; exact u1 Fraction bracket only; w5 early passfalse; no exact c>0/rational enclosures",
  "no R2/Rphi\u22640; no all-n proof; alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase33.txt"
 ]
}
```
