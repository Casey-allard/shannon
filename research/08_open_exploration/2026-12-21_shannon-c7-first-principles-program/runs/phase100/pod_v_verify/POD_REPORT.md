# POD_REPORT — Pod V Phase100 FINAL: literal ambient H_B refuted;restricted hyperplane certificate;effective rank≤1 OPEN

Mixed result: literal ambient H_B=max_{a∉rowspaceK}P_B(a·y=0)≤H_thr is FALSE (=1 all3 B) via support-annihilator witnesses (D_B span W ranks13/14/19 strictly below kerK dims14/16/20). Corrected restricted certificate for nonzero functionals on W is rigorous:outside mass>Bmax=.00499564577779 all B,proving no-go for hyperplane case U(W)⊄span(t*) outer A=n21;A=n12 impossible ideal. Remaining U(W)⊆span(t*) effective rank≤1 gap OPEN;P1max best values belowp* search-only. No actual map/rate counterexample or new record. Baselineγ21 unchanged;recurrence-only NOT−lnα/Θ.

## P100-CAL-01 — VALID_FRAGMENT

Pinned pod_v_harness/check_pod_l_constants/check_msquad47 exit0 stderr empty;calibration copied. No corridor movement.

## P100-LITERAL-HB-FALSE-SUPPORT-ANNIHILATOR-COUNTEREXAMPLES — VALID_FRAGMENT

**PHASE100 COUNTEREXAMPLES TO LITERAL AMBIENT H_B CLAIM — H_B=1 for all three B;not a rate counterexample.** The brief's literal H_B=max_{a∉rowspace(K_B)}P_B(a·y=0)≤H_thr is FALSE. D_B support spans W=span_F7(D_B) strictly smaller than V=kerK_B:rank K_B7/8/10 but W rank **13/14/19** for B=n21,n24new,n30new,while dimV14/16/20;deficiencies1/2/1. Hence there exists a∈F7^{nB} not in rowspace(K_B) but vanishing on every y∈D_B,giving P0=1>H_thr. Exact witnesses verified D_B·a=0 all rows,rank(K_B∪{a})>rankK_B: n21 a=`[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`;n24new a=`[6,1,0,…,0]` length24;n30new a=`[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]`. PodV w1/w5 independently;w5 audited D unique/kernelzero/witness dot0/non-rowspace. These witnesses are degenerate on support and do NOT themselves produce rate gains or rank2 maps;they refute only unqualified ambient H_B statement. Any theorem must restrict ℓ nonzero on W=span(D_B),or handle U(W)⊆span(t*)/annihilator separately. PodS w4's `.909081` is observed residual max over nonzero functionals on W,not proven global ambient Hmax;PodS root opening 'general linear rank≥2' must be read with effective rank condition (see gap entry).

## P100-RESTRICTED-HYPERPLANE-CERTIFICATE-CLOSES-UW-NOT-IN-SPAN-CASE — VALID_FRAGMENT

**PHASE100 RIGOROUS RESTRICTED HYPERPLANE CERTIFICATE AND OUTER-A n21 HYPERPLANE NO-GO FRAGMENT.** For ℓ nonzero on W=span(D_B), every such witness has outside mass O=Pr(ℓ(y)≠0)>Bmax=`δ(1−p*)/(δ+μ)=.004995645777792601` for B=n21,n24new,n30new. Equivalent restricted zero mass H_W<1−Bmax=`0.9950043542222073`;this is weaker than brief H_thr≈.98946 (NOT proven) but sharper direct gain budget suffices. Certificates:w2 independent Decimal/FLINT-like forced-weight+residual enumeration;PodS w1/w4 independent branch certificates,w3 crosscheck;PodV w5 independent logic/span audit. n21:forced weights0,3,4,5,6 robust,forced span rank11/residual dim2,all48 residual functionals enumerated,min outside `.09091898002647505>Bmax`. n24new:forced weights0,3,4,5,6,residual dim2,48 enumerated,min outside `.09091898002647505>Bmax`. n30new:forced weights0,3,4,5;weight6 group30 mass≈.00154378 allows≤3 misses;branches146;w1 evaluates348342 nonzero/projective58057 functionals,48 nonzero/8 projective survive weight7 budget;observed min outside `.09091898002647508>Bmax`;w2 independent branch certificate finds zero candidates outside≤Bmax,rigorous true. No single simple basis bound was enough;branch/residual enumeration is the certificate. **Consequence for effective hyperplane case:**if U(W)⊄span(t*) (i.e. U(W) not contained in low-coset line),choose β with β(t*)=0 and a=β∘U nonzero onW (dual functional vanishing on span(t*));event a·y≠0 implies Uy∉span(t*),so target is outside 0,±t* and carries loss≥μ;let O=Pr(a·y≠0). Pr(Uy∈±t*)≤1−O,drop≤δ(1−O)−μO<δp* once O>Bmax. Certificate excludes this entire hyperplane case for ANY rank U with U(W)⊄span(t*),outer A=n21. Outer A=n12 is worse even ideally:Rmin12/12=.04629469875>γ21. **Therefore any improving map must have U(W)⊆span(t*),an effective rank≤1 scalar functional on W.** Finite recurrence arithmetic only;not−lnα/capacity/Θ;no global all-map claim.

## P100-GAP-EFFECTIVE-RANK-LE1-UW-IN-SPAN-NOT-CLOSED — VALID_FRAGMENT

**PHASE100 OPEN GAP — ambient/effective rank mismatch and effective rank≤1 maps U(W)⊆span(t*).** `rank U≥2` or even `rank(U|_V)≥2` for V=kerK_B does NOT imply rank(U|_W)≥2 because W=spanD may be strict subset V. Block K rank=rA+rB regardless U;U may act large on complement/degenerate directions while vanishing on D. The restricted hyperplane certificate applies only when U(W)⊄span(t*). Remaining case U(W)⊆span(t*):U acts on D as ℓ(y)t* for one scalar linear ℓ:W→F7 (or0),even if ambient rank huge. Gain then depends on P(ℓ(y)=±1) and losses for ℓ(y)∈{±2,±3},not on outside-nonzero alone (outside includes ±1 good). Need rigorous bound P(ℓ=±1)≤p* or direct expected gain≤0;not proved. PodS/PodV w2 P1max searches:max_v Pr(v·y∈±1) best n21 .4968534945908336,n24new .49845663482408276,n30new .5101904411334426(all<p*=.5260475418) but n30 only369 stochastic evals,n21/n24 finite SA/dense;search-only necessary-condition evidence,not rigorous exhaustive P1max proof. No actual U,ℓ,target,candidate K/RREF/rank/D/hit/Decimal,rate counterexample or p>p* found. Thus full theorem for all ambient rank≥2 maps NOT proved;correctly scope restricted certificate to U(W)⊄span(t*).

## P100-OPEN-NO-ACTUAL-RATE-COUNTEREXAMPLE-CORRECTED-BOUND-FRAGMENT — OPEN

**PHASE100 OPEN STATUS — literal hyperplane claim refuted for degenerate ambient functionals;corrected restricted certificate rigorous for hyperplane case;effective rank≤1 gap remains;no verified rate/record improvement or actual map counterexample.** Baselineγ21=.045075458809145327895…,p*=.5260475418008435153,δ21=.000595336259903839,μ=.05588606702368182;Rφ recurrence arithmetic rates only,NOT−lnα/capacity/Θ. Phase99 baseline current finite records unchanged. No verified map raising effective p>p*;no new K/rank/D/hit/Decimal candidate. **Open:**P(ℓ=±1)≤p*/gain bound arbitraryℓ∈W* effective rank1;nonlinear maps;global GL/code/all-n proof;Rφ positive sole live positive relaxation unproved≤0;R₂ positivity dead finite;noTheta;corridor unchanged3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954;α(C7⁴)=108 never upper authority108–112 Lean114;α(Q_H²)=21;n2 global OPEN;no PodT;EOH out of scope.

## P100-RIGOROUS-HYPERPLANE-MASS-CERTIFICATE-N21-N24NEW-N30NEW-ALL-NONZERO-FUNCTIONALS-ON-SPAN-D — VALID_FRAGMENT

Phase100 rigorous hyperplane certificate: B=n21,n24new,n30new every nonzero functional on W=span(D_B) has outside mass>Bmax=.004995645777776628... Exact F7 forced-weight/subspace enumeration: n21 spanrank13 residual dim2 all48 min outside .09091898; n24 spanrank14 residual dim2 all48 min .09091898; n30 spanrank19, forced0..5 rank9, w6 rank16, 5 pair rank-drops+140 triples covered, residual dim3+5*4 enumerated low-weight pruning zero survivors <=Bmax. No counterexample; rigorous finite certificate. Dec180 weights. Does NOT establish H<=Hthr(.98946/.93184) nor rank<=1; only B>Bmax no rate<gamma21 for rank>=2 W-maps.

## P100-RANK-GE2-NO-RATE-IMPROVEMENT-CORRECT-HYPOTHESIS-RANK-ON-SPAN-W-NOT-V-NOR-AMBIENT — VALID_FRAGMENT

Correct theorem: W=span(D_B) (dim13/14/19) strictly inside V=kerK_B (dim14/16/20); hidden annihilators vanish on D_B so naive H over V or a not rowspace is1; beta must use W. Hypothesis rank(U|_W)>=2 (not ambient/rank on V). Then a=beta o U nonzero on W => outside-line mass B>Bmax by certificate => E≤δ(1-B)-μB<δp* => n21 block rate>γ21; n12 trivial R12min/12=.0462947>γ21. Rank on W0 trivial; rank1 arbitrary scalar functional not covered, search negative only. Finite recurrence only no Theta.

## P100-THEORY-ALERT-AUDIT-W3-RANK-CONDITION-AND-ELECTIVE-RANK1-GAP — VALID_FRAGMENT

Theory alert audit: ambient rank insufficient; even rank on V insufficient because W=span(D_B) strict inside V; need rank(U|_W)>=2. Actual dims W13/14/19,V14/16/20; hidden annihilators; naive H over V=1; Hmax .909081 search/partial; certificate only outside>Bmax. rank on W<=1 not covered; rank0 trivial, rank1 arbitrary functional finite-search negative only. No overclaim.

## P100-PRIOR-NO-SOLUTION-THETA — PRIOR_ART

No Theta solution; finite recurrence-only Phase100 hyperplane certificate B>Bmax all3 B; rank>=2 on W no rate<γ21; n12 ideal >γ21; rank<=1 gap open finite negative; Hthr/Hmax not proved; Rφ not −lnα/noTheta; R2 dead finite; alpha108 never upper; n2 OPEN.

## P100-LITERAL-HB-COUNTEREXAMPLES-AND-CORRECTED-DOMAIN — VALID_FRAGMENT

Literal H_B=max_{a notin rowspace K_B} P_B(a.y=0)=1 for B=n21,n24new,n30new: D_B is sign-symmetric kernel support spanning strict W=span D of codim kernel: n21 rank13<kerdim14 (deficiency1), n24new rank14<16(def2), n30new rank19<20(def1). Independent witnesses a vanish on all D, not rowspace K, P0=1. Thus literal H_B>threshold counterexamples exist but are degenerate (a=0 on W), not rate counterexamples; correct theorem must restrict to a nonzero on W or handle U(W)⊆span(t*).

## P100-HYPERPLANE-NONZERO-W-CERTIFICATE-PROVEN-NO-BEAT — OTHER

For B=n21,n24new,n30new, every nonzero linear functional a on W=span D_B has outside mass P(a.y!=0)>Bmax=.004995645777792601 (H=P0<.9950043542222073). Independent PodS w1/w4 certificates: n21,n24 forced low weights0,3,4,5,6 robust and residual dim2 all48 nonzero functionals enumerated min outside .09091898>Bmax; n30 forced0,3,4,5 + weight6 support≤3 branch enumeration146 branches, projective functionals58057 (w1 nonzero348342=6× projective), min outside .09091898>Bmax. Our independent checks verify spans/witnesses, weights normalization/sign pairs and exact thresholds; proof audits logically valid. For outer A=n21, if U(W)⊄span(t*), choose β annihilating t* with a=βU nonzero on W; event a!=0 implies target Uy∉span(t*) hence bad loss≥μ21=.055886067; gain≤δ(1−O)−μO<δp* when O>Bmax=δ(1−p*)/(δ+μ). Thus no improvement in this nonzero-W hyperplane case for any rank U. Outer n12 cannot beatγ21 even ideal Rmin12/12=.0462947>γ21.

## P100-RANK-RESTRICTION-GAP-RANK1-FUNCTIONALS-HONEST-OPEN — OPEN

Remaining case U(W)⊆span(tA) (includes rank(U|_W)≤1 even ambient rank≥2): then Uy=ℓ(y)t* for arbitrary linear ℓ:W→F7 and expected gain δ*Pr(ℓ=±1)−losses on ℓ∉{0,±1}; hyperplane outside-nonzero bound does NOT cover because ℓ=±1 is good (only ℓ≠0). Need separate proof P(ℓ∉{0,±1})>Bmax or P(ℓ=±1)≤p*. Search evidence P1max n21 .49685349,n24 .49845663,n30 .51019044 <p* margins .0292,.0276,.0159, rank2/3 searches negative, but no rigorous upper bound for arbitrary ℓ; open gap. No verified actual U/K/rate counterexample found.

## P100-BASELINE-GAMMA21-HOLDS-THEORY-HYGIENE — OPEN

No verified improvement/counterexample to γ21; proven fragment hyperplane case only; rank1 gap open; baseline γ21=.045075458809145327895...,p*=.5260475418008435 recurrence-only unchanged; no new record/propagation.

## Worker counts
Lead5+w1 raw0+w2 actual0(substantive cert)+w3 actual0(relay absent)+w4 actual0(no final)+w5 final4=9 entries,0claims.

Recurrence-only NOT−lnα/capacity/Θ;finite no global proof/noTheta;Rφ positive sole live positive relaxation unproved;R₂ positivity dead finite;corridor unchanged3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954;α(C7⁴)=108 never upper authority108–112 Lean114;n2 OPEN.