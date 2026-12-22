# PHASE101_VERIFICATION — Pod V FINAL AUDIT: n21 rank1 gap FULLY CLOSED (global Pmax≤.52604748427<p* and full gain); n24/n30 OPEN; Fourier proof rejected off-model; no counterexample; recurrence-only NOT Theta

**Campaign:**2026-12-21_shannon-c7-first-principles-program · Phase101 · Goal round99 · Pod V lead c7-pod-v. Writes runs/phase101/pod_v_verify only.

## 0. HEADLINE

- **PROVEN for B=n21 — global Pmax bound:**independent lead audit and rerun of PodE w1 complete BnB proves **max_{ℓ∈W*}P(ℓ(y)=±1)≤0.5260474842698235753<p*** by margin5.753102e−8. Complete tree:11,951,440 nodes,10,244,089 pruned,0 leaves,minPrunedAcc .34627434183638106>theta_true;input all3,860 pairs independently validated against raw D21. **This fully closes the n21 rank1 gap.**
- **ALSO PROVEN for B=n21 — full gain:**independent forced exhaustive enumeration gives all3^13 basis choices→2539→291 survivors,mincost .946602015266923>target .946584634992052 by1.738e−5. Both results agree;the BnB global Pmax bound already suffices together with loss terms.
- **STILL OPEN for B=n24new,n30new:**no rigorous global P1 or gain bound;only sparse-support exhaustive/random search evidence.
- **No actual counterexample ℓ with p_+>p* or gain beat found anywhere.**
- **PodE w3’s universal Fourier theorem REJECTED/withdrawn**:Lee u^{|x|} weight over full W is not the signed-D_B subset law.
- Baselineγ21,p*,finite closure/current records unchanged. Recurrence-only diagnostics,not −lnα/capacity/Θ.

## 1. Rejected proof: Fourier universality is off-model

PodE w3 `01_fourier_bound.py` defines single-coordinate
\phi_s=\sum_{x∈F7}u^{|x|}e^{2πisx/7}=1+2\sum_{x=1}^3u^x\cos(2πsx/7)
and Fourier-inverts over full F7-linear W=span(D_B),dim13/14/19,size7^d.

Actual D_B is only the signed-ternary support rows with entries−1,0,1:N=7721,22755,355543,p_B(y)=u^{wt_Hamming(y)}/Z. It is **not closed under F7 scalar multiplication** and is not all W. W contains ±2/±3 multiples and other vectors outside D_B;their weights under u^{|x|} do not match original Hamming weights. F(3a)/Z over W therefore is not the Fourier transform of the original D_B law and gives no bound on its p_+.

Correction from w4 audit:the actual full-F7 product Hamming kernel u^{1[x≠0]} has Fourier φ(0)=1+6u≈4.329749 and φ(s)=1−u≈.445042 for every s≠0. It is positive definite on the whole F7^n product law,but that product law is not the signed-ternary D_B subset measure. Neither w3’s Lee-weight values nor w5’s alternate cos list is the right transform for the original D_B subset. The rejection stands on wrong support/weight;w3 receipt constants also vary inconsistently.

PodE root explicitly labels the theorem INAPPLICABLE and WITHDRAWN as Phase101 proof. PodV w5,w4,w3 and lead independently agree. This rejects the proof,not the numerical inequality (which remains open).

## 2. Audited weights, pairs and gain formula

u=.5549581320873712;pair counts3860/11377/177771,totals7721/22755/355543;Z=7.83219221816107049…/10.509473441956600183…/18.92239902041132303…;q=2u^wt/Z sums to1−1/Z. p_c=P(ℓ=c),p_+=p1+p6,p2=p2+p5,p3=p3+p4.

\[G_A=\delta_Ap_+-\mathrm{loss}_{2,A}p_2-\mathrm{loss}_{3,A}p_3,\qquad p_{
m eff}=G_A/\delta_A.\]

- Outer n21:δ=.000595336259903839;loss2=.07895234525637385(132.618δ);loss3=.12407636167606295(208.414δ).
- Outer n12:δ=.0035518952554371;loss2=.095527431604666;loss3=.12033793581885. Outer n12 cannot beatγ21 even ideally (Rmin/12=.046294699>γ21),so only n21 relevant.

Note:coordinate-like maps give small positive G≈.0002958 but p_eff≈.49685<p*,so a proof needs the stronger G≤δp* (or p_+ bound plus losses),not just G≤0. Other functionals with p2>0 can have negative G.

## 3. Search evidence only — no actual counterexample

|B|best found p_+|p2/p3|gain/cost finding|status|
|---|---|---|---|
|n21|.4968534945908336|p2=p3=0|G21≈.00029579490119<p*δ;rate.04507628644>γ21 but below p* fixed-point threshold|search only|
|n24new|.49845663482408276|p2≈.0632865452,p3=0|G21≈−.00469987186;loss outweighs gain;effective p−7.89|search only|
|n30new|.5101904411334426|fine search found ambient coordinate e22;full cost.946594075299>target|G21≈.000303735<p*δ;effective p≈.510190<p*|search only|

No found ℓ has p_+>p*=.5260475418008436;margins≥.015857 for reproducible best values. Some search implementations missed n30 ambient coordinate e22 and reported lower .4803/.49685 etc;not counterexamples. Phase99 heuristic n21 .5251337<p* was mentioned but its full p2/p3 were not independently recovered;not a verified candidate.

Coverage for n24new/n30new is finite/exhaustive only for sparse supports and random SA/hillclimb/ILS for dense functionals;PodE root PARTIAL/OPEN,PodS root exact proof not closed. **For n21,however,the lead completed and independently recomputed the rigorous forced enumeration below.** PodV w4’s earlier low-row partial is superseded;PodE w5/w1 FFT issues are not used.

**INDEPENDENT LEAD AUDIT/RERUN OF PodE w1 COMPLETE n21 BnB — global Pmax strict bound:**PodE w1 `06_bnb_n21.json` reports complete BnB. Lead independently validated the entire exported input (`audit_pods_bnb_input_n21.py`):3,860 pair rows distinct;λ set equals z@Binv and z recovered from λ@B;ambient ±Y plus zero matches all7,721 raw D21 rows;weight histogram equals raw nonzero counts/2;q formulas match and sum to1−1/Z.Validation result sha256`ebbaebfc03e2a78bd839e0b84d14f019be9217436bf7e92aa5ed835604489307`. Lead then compiled identical-hash reviewed source and **independently reran** at high-precision u,Z,true theta:json sha256`e953dc2d9f8ff9b6eda712925f8ad7eedb91b387b3141c0654a956bddc46657d`:nodes**11,951,440**,pruned**10,244,089**,leaves0,badleaf0,foundfalse,stoppedfalse,complete true,minPrunedAcc`.34627434183638106`,slack over theta_true`5.753102e−8`,33.241s. Algorithm audit:projective t∈F7^13 enumerated up to sign;at depth k pair residues determined and monotone bad q accumulated;prune acc≥theta sound. Every branch reaches bad mass≥minPrunedAcc. Floating error≪1e−12 vs slack5.75e−8. Therefore `p_+≤1−1/Z−.34627434183638106=0.52604748426982357531799…=p*−5.753101994e−8<p*`. **Global max P(ℓ=±1) for n21 is strictly below p*;n21 rank1 gap fully closed.** n24new/n30new BnB partial only,remain OPEN. This strengthens the full-gain forced enumeration below and independently confirms its implication.

**RIGOROUS n21 PROOF COMPLETED AND INDEPENDENTLY RECOMPUTED:**for n21 any ℓ beating target needs Pbad=p2+p3<Pbad_max=δ(1−p*)/(δ+loss2)=.003547068606640794. Any wt≤7 row mapped outside{0,±1} puts its ± pair into bad residues,contributing≥2u^7/Z=.00413969358419>Pbad_max;so all85 rows wt≤7 must map into{0,±1}. Lead script `audit_w1_n21_rank1_cert.py` independently built W coordinates from raw D21 and a verified full-rank weight-profile basis,then enumerated all3^13 basis assignments in{0,±1}:2539 survive wt≤6 constraints,291 survive wt≤7 constraints. Full cost/distribution of all291 gives minimum cost `.946602015266923` at coordinate e10,above target `.946584634992052` by`1.7380275e−5`;max p+ among survivors=.4968534945908336<p*. Every other ℓ violates a low-weight row,Pbad>threshold,cannot beat. Conclusion:**for B=n21 no rank1 ℓ beats target** (G/δ<p*). This is not a global P1max proof for high-Pbad maps;n24new/n30new remain OPEN. Lead result sha256`34d3b27920d6272318a2722535ba4d03ce39ce07dd85cede22c43ca0e9ab687d`. w1 reported same n21 conclusion with its own ordering/counts16389→765→39;lead did not reuse those counts and independently enumerated from raw D. w4’s low-row partial superseded.

**No actual ℓ counterexample,no new K/RREF/rank/D/hit/Decimal candidate,no record propagation,no rate improvement.**

## 4. Worker finals / ledger

**Live ledger:18 counted entries,0 solution claims.** Classes `{'VALID_FRAGMENT': 12, 'OPEN': 2, 'PRIOR_ART': 1, 'PROVED_FRAGMENT': 2, 'OTHER': 1}`. Lead6(original4+independent n21 full-gain enumeration+independent n21 BnB audit/rerun)+w1 raw0 narrative/receipts+w2 final3+w3 actual0(reported relay9 files absent poll)+w4 final5+w5 final4 =18 counted.

- **c7-v-w1**:raw_count=0,live=0,submission_sha256=386b974ac7a5a1c8578dccf3d934e61e87a76338eab6bff2f0d6ed419bc5182d,README_sha256=2c8468945d099ce70800c98924c0d4da764b713620e09553e43bcff19ac34486. FINAL raw0 narrative/receipts;194entries/files190hashed,manifest10154b79…,selftest/claimauditPASS. Independently reports n21 rigorous full-gain no-improvement;lead re-enumerated from raw D with different basis/counts. n24/n30 OPEN;w3 Fourier rejected;no candidate.
- **c7-v-w2**:raw_count=3,live=3,submission_sha256=2a52ab5198c3a344de8f32cc902ddcdc67b31e65ccee3d26e13acc5b6a650b4d,README_sha256=8d4933ad5aa09ac43731edb8a7a3858fbe6daf674eb57339d04ce0dd56ab61de. FINAL actual3 entries. submission sha2562a52ab5198c3a344de8f32cc902ddcdc67b31e65ccee3d26e13acc5b6a650b4d;README8d4933ad5aa09ac43731edb8a7a3858fbe6daf674eb57339d04ce0dd56ab61de. Independent coordinate-ascent+ILS search only,no rigorous P1/G bound/no counterexample. Best found n21.4968534945908336(G positive small);n24.49845663482408276 withp2.0632865452,Gnegative;n30.4992834214894599 withp2.0444,p3.051525,Gnegative—above PodE-root search max.480326 but below PodS ambient-coordinate .51019044;all<p*. Z/pair weights verified;Fourier proof rejected.
- **c7-v-w3**:raw_count=0,live=0,submission_sha256=None,README_sha256=None. Reported FINAL relay/theory9 entries hashfe775546…/README d017570e…;files absent shared-filesystem poll,count0. Relay-only,confirms off-model Fourier rejection,no independent actual P1 certificate/counterexample.
- **c7-v-w4**:raw_count=5,live=5,submission_sha256=0e80ce3f151d96b27825ca338059058ee0cbc4dd19ffec32bbc772ee0b6253e4,README_sha256=52ca23e42c8bf39801e0ab03cd57f3e0f25872efc80652df5d006ba52a2d9889. FINAL actual5 entries;verifies D/W/Z/gains;rejects w3 Fourier and corrects w5 alternate formula to actual full-F7 Hamming φ0=1+6u,φs=1−u. n21 low-row partial only;global n24/n30 open;no counterexample.
- **c7-v-w5**:raw_count=4,live=4,submission_sha256=158d610c0014c981835b0a45b5b0608cca74db79eea0e19e7d0652498909b382,README_sha256=6b04300bbb78c608f4096f71af4e778e6eb33e17a170aac65f78f497a73ce42f. FINAL actual4 entries. submission12,813bytes sha256158d610c0014c981835b0a45b5b0608cca74db79eea0e19e7d0652498909b382;README6b04300bbb78c608f4096f71af4e778e6eb33e17a170aac65f78f497a73ce42f. Independent weights/pairs/Z/gain audit;rejects w3 Fourier off-model;no valid rigorous P1/G bound/no counterexample;search-only maxima below p*;honest open.

## 5. Open status

Exact D_B-specific P1 or G bound over all ℓ∈W* remains OPEN;no counterexample. Baseline unchanged;recurrence-only NOT−lnα/capacity/Θ;no global proof/noTheta;Rφ positive sole live positive relaxation unproved;R₂ positivity dead finite;corridor unchanged `3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954`;α(C7⁴)=108 never upper authority108–112 Lean114;n2 global OPEN.