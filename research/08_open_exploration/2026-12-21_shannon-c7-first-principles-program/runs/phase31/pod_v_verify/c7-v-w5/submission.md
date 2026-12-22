# c7-v-w5 Phase-31 submission — H-periodic coset simplex: vertices tied baseline, no pairwise mixture lowers R2/Rphi; envelope fails positive c; w5 G artifact; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. H-periodic p_q(x)=q(Kx)/|H| on n9 best K is exact P9 u1 minimizer for every q∈Δ343 (Fourier support K⊂A9). All343 vertices q=δ_s tied baseline R2.006290758767102833,Rphi.516431574789006,RJ−.020822570099733,Rfull.003175784868794; uniform q R2=Rphi6.332394697064 far higher. Correct quotient row law q(s+Kd)W_d/Z0 averaging per X-syndrome; single-trie only s=0/uniform; corrected mixture g49 t.5 R2.954975817,Rphi1.361423108. Pod E w2 scanned all342 pairwise coset mixtures,t grid21+Brent,19494 evals: any_R2≤0 False,any_Rphi≤0 False; all minima t=0 vertex baseline R2.006290758767,Rphi.516431574789; maxima R2 1.001204752 at g(3,5,6),t.5,Rphi1.361423108 at g(1,0,0),t.5; no mixture lowers below vertex; pairwise Rphi min .516431575 > global n9 best .429682791 other plane. Full343-simplex optimizer w4 output absent/pending at poll; no full-simplex counterexample. Collision/log-collision envelope: Y=−lnC∈[0,L=ln7=1.945910149], mu=E[Y],var(Y); correct sharp G values sum .0156185374521389 (w2/w3/my independent; level1 .001449770685); actual gap sum .0271133288668353,RJ−.020822570099732,R2.006290758767. sumG≥−RJ FAILS margin−.005204032647593; sumG≥−RJ+R2 FAILS margin−.011494791414696; c_env=(sumG+RJ)/9=−.000578225849733 negative; no positive c certified. POD S w5 G values sum .0250961881338 and positive lower bound .0042736 are WRONG artifacts; w1 Yidist EC>1 erroneous. Flattening gap to .017078442202 raises R2 to .125286164; no R2 lower than baseline. No R2/Rphi≤0; no uniform c proof; noΘ; alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper; alpha(Q_H²)=21; theta open; no Pod T; roots absent poll.


## P31-QUOTIENT-VERTICES — VALID THEORY/QUOTIENT CORRECTION: p_q exact P9 minimizers for all q; quotient row law per-s average; all343 vertices tied baseline; uniform far higher; no negative by vertices

**Pod:** Pod E w1/w2/w3/w5, Pod V + my audit  
**Claim:** H-periodic p_q=H-periodic cosets, exact P9 membership, quotient trie reduction, all343 vertex values.

**Checks:**
- `theory`: K rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; H=Kperp size7^6=117649, cosets343 syndrome Kx. p_q(x)=q(Kx)/|H| has Fourier support⊂K⊂A9 (K hitting{3,4}) ⇒ W^{⊗9}p_q=θ^-9 1, p_q∈P9 exact u1 minimizer for every q∈Δ343. D9 box size3^9=19683; syndrome weight W(t)=Σ_{Kd=t}W_d equal Z0=2.41597735261586=|H|θ^-9 all343 t; offset counts per syndrome39–65. Correct row law at X-syndrome s: P(Y=x+d|s)=q(s+Kd)W_d/Z0; X syndrome~q(s); expected collision at level i =Σ_s q(s) row-trie collision at s. Single trie with q(Kd)W_d/Z0 valid only s=0/uniform/translation-invariant; general mixtures need average of per-s tries. H(q) actual H−L=H(q)+6ln7−9lnθ≥.882103906111.
- `vertices`: q=δ_s all343 cosets translates identical: R2=.006290758767102833,Rphi=.516431574789006,RJ=−.020822570099733,Rfull=.0031757848687939; w1 corrected quotient_trie vertices R2_min=max=.006290758767,Rphi_min=max=.516431574789,RJ_min=max=−.020822570100,Rfull_min=max=.003175785; factor |H|θ^-9=828.68023194724. Uniform q=1/343 gives uniform F7^9: R2=Rphi=6.332394697064=9*.70359941,RJ=6.332394697064,Rfull=6.332394697064,H−L=6.719834353277. Mixture example g49,t.5 corrected: R2.9549758168,Rphi1.3614231077,RJ.847056339,Rfull.750891792,target2.054444382,Ea3.488834852; earlier buggy single-result R2 1.06413/Rphi1.39110 wrong; corrected w1 true equals per-s average and matches single for this mixture.
- `scope`: quotient reduction correction; vertices tied baseline; no negative by vertices/uniform; no proof full simplex positive.

**Exact checks/outcomes:**
- Fourier K⊂A9 gives p_q∈P9 exact for all q; W(t)=Z0 constant all343; rows q(s+Kd)W/Z0 need per-s average
- all343 vertices identical baseline R2.006290758767,Rphi.516431574789,RJ−.020822570100,Rfull.003175785; uniform q R2=Rphi6.332394697
- correct row law/single-trie only s=0/uniform; corrected mixture g49,t.5 R2.954975817,Rphi1.361423108; no negative here

**Verdict:** VALID THEORY/QUOTIENT CORRECTION: p_q exact P9 minimizers for all q; quotient row law per-s average; all343 vertices tied baseline; uniform far higher; no negative by vertices
**Proof gaps:** row-law single-trie invalid general q; no full-simplex proof; no negative found; no Θ
**Prior art:** Fourier support/Gibbs/quotient trie standard; internal Phase31
**Receipts:** .../pod_e_entropy/members/c7-e-w1/outputs/quotient_trie.json; .../pod_e_entropy/members/c7-e-w3/README.md

## P31-COSET-MIXTURES — VALID NEGATIVE/NUMERIC: pairwise coset mixtures do not lower R2/Rphi below vertex baseline; no R2≤0/Rphi≤0; global n9 Rphi .429682791 unchanged; open proof

**Pod:** Pod E w2/w3, Pod V + my audit  
**Claim:** Scan all342 pairwise coset mixtures q=(1−t)δ0+tδg over t and optimize R2/Rphi; any ≤0?

**Checks:**
- `scan`: Pod E w2 scanned all342 g, t grid[0,.05,...,1] + bounded Brent per g for R2 and Rphi, eval_count19494. any_R2_le0 False, any_Rphi_le0 False. g_minima: R2_min=.006290758767103277 at t=0; Rphi_min=.516431574789006 at t=0 (same for all listed g); RJ_at_R2min−.020822570099734,Rfull_at_R2min.003175784869. maxima R2=1.001204752295 at g=(3,5,6),t=.5; Rphi=1.361423107694 at g=(1,0,0),t=.5. Mixtures increase R2/Rphi above common vertex baseline in tested scan; no interior lowering below endpoint. Pairwise Rphi baseline .516431575 > global n9 known min .429682791 other plane; no new global n9 Rphi lower.
- `scope`: 332? no all342 g; t grid+Brent; no full343-simplex optimizer output yet (w4 log empty at poll; script syntax error earlier); no R2≤0/Rphi≤0 counterexample; no concavity proof; no uniform c proof; noΘ.

**Exact checks/outcomes:**
- 342 g,t grid+Brent19494 evals; any_R2≤0 false,any_Rphi≤0 false
- all minima t=0 baseline R2.006290758767,Rphi.516431574789,RJ−.020822570100; maxima R2 1.001204752,Rphi1.361423108 at t.5
- no mixture lowers below vertex; no negative counterexample; no full-simplex evidence yet

**Verdict:** VALID NEGATIVE/NUMERIC: pairwise coset mixtures do not lower R2/Rphi below vertex baseline; no R2≤0/Rphi≤0; global n9 Rphi .429682791 unchanged; open proof
**Proof gaps:** pairwise only; full343-simplex optimizer absent/pending; no concavity proof; no uniform c; noΘ
**Prior art:** coset mixture/trie optimization standard; internal Phase31
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_coset_mixture_scan.json

## P31-ENVELOPE — VALID ENVELOPE FORMULA/BASELINE + CORRECTION: G sharp lower bound sum .0156185; fails to cover −RJ by .005204; no positive c certified; Pod S w5 G values/positive lower bound are wrong

**Pod:** Pod S w2/w3/w4/w5, Pod V + my audit  
**Claim:** Collision/log-collision variance envelope G(mu,var), baseline values, claimed ΣG lower bounds/positive c.

**Checks:**
- `formula`: Y_i=−ln C_i∈[0,L],L=ln7=1.9459101490553; baseline EC=[.650216816902,.819798773254,.610892988374,.818746807189,1,.735823056298,1,1,1]; mu=E[Y]=[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0]; var(Y)=[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0] (NOT Var(C_i), which w4 reports [0,.00291124,.017149738,.000967942,0,.008539103,...]). L=1.945910149. Sharp bounded-variable gap envelope: G(mu,v)=mu+ln[p_a e^{-a}+p_L e^{-L}], a=mu−v/(L−mu)=mu−v/d,p_L=v/(d²+v),p_a=1−p_L; equivalently ln[(d²e^{v/d}+v e^{-d})/(d²+v)], d=L−mu. G≥0, sharp two-point extremizer {a,L}, and G≤actual Jensen gap E[−lnC]−(−lnEC) at each level.
- `values`: Correct w2/w3 G per levels: [0,.001449770685000,.009806298212570,.000440203380366,0,.003922265174203,0,0,0]; sumG=.0156185374521389. Actual gaps per level [0,.002319436706,.017281463891,.000726528389,0,.006785899881,0,0,0]; sum actual gaps=.0271133288668353 = R2−RJ. sum_mu=1.655838573803912,target1.649547815036809,R2=.006290758767103,RJ=−.020822570099732. My independent computation level1 G=.001449770685000102 matches w2/w3. Tests: sumG≥−RJ FALSE margin sumG+RJ=−.005204032647593; sumG≥−RJ+R2 FALSE margin−.011494791414696; c_env=(sumG+RJ)/9=−.000578225849733 NEGATIVE; max c certified by envelope is negative; no positive c n lower bound.
- `w5_error`: POD S w5 audit reports G=[0,.002123825677,.016489193508,.000643562377,0,.005839606572,...],sumG=.02509618813379 and ΣG≥−RJ passes with margin+.004273618; these G values are WRONG/inconsistent with the formula (my independent and w2/w3 give .00144977 etc); its lower bound RJ+sumG=+.004273618 positive is an artifact. w5 itself flags w1_Yidist EC>1 outputs erroneous; w1 not used.
- `scope`: Envelope G is valid lower bound on actual Jensen gap, but at baseline sumG=.0156185 does NOT cover −RJ=.0208226; c_env negative; no positive uniform c proof; no counterexample to R2 positivity.

**Exact checks/outcomes:**
- Y=−lnC∈[0,L]; G formula equals μ+ln M two-point; correct G sum .015618537452, actual gap sum .027113328867
- sumG≥−RJ fails margin−.005204032648; sumG≥−RJ+R2 fails margin−.011494791415; c_env−.00057822585 negative
- w5 G sum .025096188134 wrong artifact; w1 Yidist EC>1 erroneous; Var(C) vs Var(Y) distinct

**Verdict:** VALID ENVELOPE FORMULA/BASELINE + CORRECTION: G sharp lower bound sum .0156185; fails to cover −RJ by .005204; no positive c certified; Pod S w5 G values/positive lower bound are wrong
**Proof gaps:** envelope only yields negative max c at baseline; no positive c n bound; w5 artifact; no proof; noΘ
**Prior art:** bounded-variable log-MGF/Jensen envelope standard; internal Phase31
**Receipts:** .../pod_s_spectral/w2_envelope/outputs/02_envelope_baseline.json; .../pod_s_spectral/w3_envelope_theory/outputs/01_envelope.json; .../pod_s_spectral/w5_phase31_audit/README.md

## P31-FLATTENING — VALID NEGATIVE/NUMERIC: flattening gap sum can reduce to .0170784 but R2 rises to .125286; no R2 lower than .006290758767; no Rphi lower; no counterexample

**Pod:** Pod S w4 + my audit  
**Claim:** Flattening Jensen gaps at n9 baseline; whether lower gap sum lowers R2/Rphi or finds counterexample.

**Checks:**
- `results`: Baseline gap_sum=.027113328867. Best gap candidate shear φ[[1,5],[3,3],[4,1]] on base v1,v2,h3: A=33,E=2.534639521,target1.492554433,Cfull.197507888,Rfull.129422322; EC[.665230240,.835271315,.617637758,1,1,1,.587847183,1,1], gaps[0,.002328932,.014749511,0,0,0,0,0,0] sum=.017078442202 (reduction .010035), but R2=.125286163881, RJ=.108207721679,Rphi=.483797849567. R2 much higher than baseline .006290758767; lowering gap not lowering R2. Searches162 single-entry edits41 hitting minR2 unchanged;5000 random permutations+3000 gap swaps;1000 random shear+2500 shear gap SA;2500 full gap SA; no R2 improvement, no negative; known Rphi perm R2.261294197,RJ.169364809,Rphi.464045191,gap.091929389. Global n9 best Rphi .429682791 other K not in this search; no new lower.
- `scope`: gap minimization does not lower R2; no counterexample R2/Rphi≤0; search nonexhaustive; noΘ.

**Exact checks/outcomes:**
- best gap .017078442202 lower than baseline .027113328867 but R2 rises .125286164,RJ.108207722; no R2 improvement
- 162 edits,5000 perms,3000 swaps,1000 shear+2500 gap SA,2500 full SA no R2 lower; known Rphi .464045 for perm not global .429682791
- no R2/Rphi≤0; no counterexample; noΘ

**Verdict:** VALID NEGATIVE/NUMERIC: flattening gap sum can reduce to .0170784 but R2 rises to .125286; no R2 lower than .006290758767; no Rphi lower; no counterexample
**Proof gaps:** search nonexhaustive; no proof positivity; gap reduction not sufficient; noΘ
**Prior art:** Jensen gap/flattening SA standard; internal Phase31
**Receipts:** .../pod_s_spectral/w4_flattening/README.md; .../pod_s_spectral/w4_flattening/outputs/01_flattening.json

## P31-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P15;R2/Rphi positive tested incl n15;current coset envelope fails to certify positive c;actual H−L positive.H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H=.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested;envelope c_env negative;R_J/Rfull fail only relaxations;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;envelope no positive c;no uniform R2/Rphi proof
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE30_SYNTHESIS.md

## P31-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier support/hitting/quotient trie, H-periodic cosets, bounded-variable log-mgf envelope/Jensen, row/order optimization standard; internal Phase31; no new external prior hit.
- `hygiene`: Pod E w1 earlier buggy single-trie/vertex range R2.00629-.645,Rphi.4845-.8451 corrected to all343 identical baseline .006290758767/.516431574789; use updated quotient_trie. Pod S w5 G values/sum wrong (artifact) vs w2/w3/independent correct .0156185; w5 flagged w1_Yidist erroneous EC>1 not used. w4 Var(C_i) differs from w2 var(Y_i)=Var(−lnC); envelope uses var(Y). Pod E w4 full-simplex optimizer log empty at poll, earlier syntax error; w2 pairwise scan only; no full simplex result/counterexample yet. Pod S w4 flattening total tested counts inconsistent narrative (11542 vs listed sum) but qualitative no R2 lower confirmed by phase30 strong search. Root E/S absent poll; no Pod T; binary npys prior flagged; no npy from me; no pycache from me.

**Exact checks/outcomes:**
- prior standard/internal; w1 corrected quotient; w5 G wrong; w4 optimizer pending; Var(C) vs Var(Y); no R2/Rphi≤0
- no positive c envelope; no proof; no complete counterexample; noΘ; no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase31.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. H-periodic p_q(x)=q(Kx)/|H| on n9 best K is exact P9 u1 minimizer for every q\u2208\u0394343 (Fourier support K\u2282A9). All343 vertices q=\u03b4_s tied baseline R2.006290758767102833,Rphi.516431574789006,RJ\u2212.020822570099733,Rfull.003175784868794; uniform q R2=Rphi6.332394697064 far higher. Correct quotient row law q(s+Kd)W_d/Z0 averaging per X-syndrome; single-trie only s=0/uniform; corrected mixture g49 t.5 R2.954975817,Rphi1.361423108. Pod E w2 scanned all342 pairwise coset mixtures,t grid21+Brent,19494 evals: any_R2\u22640 False,any_Rphi\u22640 False; all minima t=0 vertex baseline R2.006290758767,Rphi.516431574789; maxima R2 1.001204752 at g(3,5,6),t.5,Rphi1.361423108 at g(1,0,0),t.5; no mixture lowers below vertex; pairwise Rphi min .516431575 > global n9 best .429682791 other plane. Full343-simplex optimizer w4 output absent/pending at poll; no full-simplex counterexample. Collision/log-collision envelope: Y=\u2212lnC\u2208[0,L=ln7=1.945910149], mu=E[Y],var(Y); correct sharp G values sum .0156185374521389 (w2/w3/my independent; level1 .001449770685); actual gap sum .0271133288668353,RJ\u2212.020822570099732,R2.006290758767. sumG\u2265\u2212RJ FAILS margin\u2212.005204032647593; sumG\u2265\u2212RJ+R2 FAILS margin\u2212.011494791414696; c_env=(sumG+RJ)/9=\u2212.000578225849733 negative; no positive c certified. POD S w5 G values sum .0250961881338 and positive lower bound .0042736 are WRONG artifacts; w1 Yidist EC>1 erroneous. Flattening gap to .017078442202 raises R2 to .125286164; no R2 lower than baseline. No R2/Rphi\u22640; no uniform c proof; no\u0398; alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper; alpha(Q_H\u00b2)=21; theta open; no Pod T; roots absent poll.",
 "key_findings": [
  "p_q H-periodic exact P9 for all q;343 vertices all tied baseline R2.006290758767,Rphi.516431574789; uniform q R2=Rphi6.332394697; row law per-s average correction",
  "w2 all342 pairwise coset mixtures+opt19494 evals: no R2/Rphi\u22640; all minima t=0 baseline; maxima R2 1.001204752/Rphi1.361423108; no lowering below vertex; full simplex w4 pending/absent",
  "envelope correct G sum .015618537452<\u2212RJ .020822570100; fails positive c by .005204; c_env\u2212.00057822585 negative; w5 G .025096188134/positive .0042736 wrong artifact; Var(C) vs Var(Y)",
  "flattening gap .0170784 raises R2 .125286164; no R2 lower; no R2/Rphi\u22640; no uniform proof/\u0398",
  "alphaC74 only[108,112]never108 upper;no Pod T"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase31.txt"
 ]
}
```
