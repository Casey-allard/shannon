# c7-v-w5 Phase-11 submission — CE positivity REFUTED, n=2 KKT/local certificates vs global gap, alpha carried

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. MAIN Phase11 result: CE RHS positivity target is REFUTED, not a proof: at u1 uniform p=1/7^n is exact global minimizer; my independent check n2 CE RHS=-.086832451 (Σp h_bin .532707 vs nΛln .619539), n3=-.590250355, HxH n6=-.213077538, p1^4=-.022906638; actual H−L positive (n2 1.493297,n3 2.239945). CE inequality itself valid but too weak; h1 variant fails more. True entropy gap H>=L_n+c n / H>=17/16L / collision/PZ remains UNPROVED no certified-global counterexample; all28 window candidates actual c>0 min.0980115451 u1 H n3; exponential collision qx<=e^{-cn} route isolated open. n2 global: exact rational KKT/local candidates at s=.56/.58/.60 m=.0911629981345412/.0922653877108960/.09325707016762995, m2<m1² exact; my corrected Fraction solve residual0,p exact,dual slacks>0; tangent Hessian strict positive eigmin .124271/.109744/.096265; Pod V w4 same; w1 residual_max~.18 and tangent eig~1e−16 fields are bugs (index/projection), root corrected. DNN lower .0908519722822; K1 lower .091080363083/.091954596054/.092765172912(.60 exact rational); gaps 8.2635e−5/3.1079e−4/4.9190e−4; K1 .56/.58 and DNN numeric not interval-certified; global optimality NOT certified; no better minimizer/counterexample found (both .56 nonproduct; translation average worse; M20 negative eigenvalues). alpha(Q_H^2)=21 carried exact finite; no Pod L phase11; Theta(Q)>=sqrt21 etc finite, theta(Q)=5.216754752740535 open; no asympt Theta(C7). No Pod T phase11. Hygiene: Pod A w1 residual/eig bug caught; Pod E w4 M_counterexamples crash hbin0; Pod S log contradictory note; Pod A/S roots matched; Pod E root absent at poll.


## P11-CE-POSITIVITY-REFUTED — REFUTED TARGET (CE RHS positivity for all global minimizers); CE lower bound valid but insufficient

**Pod:** Pod E w2/w3/w4/w5, Pod S w1/w4/w5, Pod A w3 + my independent verification  
**Claim:** Prove Σ_x p_x h_bin(p_x/m_n) >= nΛ_n ln(1/s)+c n for all window global minimizers (CE RHS positivity), some c>0; or find counterexample.

**Checks:**
- `CE_identity`: H−L_n=H(Y|X)−nΛ_n ln(1/s) >= Σ p_x h_bin(p_x/m_n)−nΛ_n ln(1/s) valid for global minimizers (q marginals=p, atom q(x|x)=p_x/m=t_x, entropy of distribution with atom t >=h_bin(t)). h must be binary; h1=-t ln t variant fails even at u1 H (-.23090754).
- `counterexample`: At u1, uniform p=1/7^n is in face P_n (Fourier support{0}) hence exact global minimizer, m=θ^-n, t=(θ/7)^n, Λ=2u1/(1+2u1)=.52604754180084, nΛln(1/u1)=.30976972621937 n. My independent check outputs/ce_counterexample_check.txt: n1 CE RHS+.382019891; n2 Σp h_bin=.5327070013, target=.6195394524, RHS=-.08683245115; n3 Σp h_bin=.3390588234,target=.9293091787,RHS=-.59025035525; actual H−L positive n2=1.4932965230,n3=2.2399447844. H×H n6: h_bin(t=.5553985745)=.6869965560, nΛln=.9000740940, CE RHS=-.2130775380, actual H−L=.5880692707. Uniform n→CE→−∞. Pod E w2 uniform n1..n8 negative for n>=2; also p1^4 u1 CE=-.022906638 negative exact rational global minimizer. Pod S root/w5 coset n3 witness min CE−.555359714 with actual gap2.15743>0; n3 max-atom vertex CE−.0111313, random LP vertices negative; Pod A w3 uniform n2/n3 same values, correctly calls CE not uniformly positive.
- `scope`: CE inequality itself valid; RHS positivity FALSE for known exact global minimizers; CE alone cannot prove any c>0/entropy gap/collision. Actual H−L is POSITIVE at uniform and all counterexamples (not refutation of entropy gap). Any claim 'all known candidates CE positive' or CE positivity for all global minimizers is REFUTED/OVERCLAIM; Phase10 only checked tightest H,+ .11745586. Pod S root/w5 log note contradictory 'CE RHS positive' for coset but witness/root correctly negative.

**Exact checks/outcomes:**
- my independent uniform n2 CE−.086832451,n3−.590250355,HxH n6−.213077538 verified; actual H−L positive
- CE positivity target REFUTED; CE inequality valid but weak; h1 variant worse
- Pod A/E/S all converge; no path from CE positivity

**Verdict:** REFUTED TARGET (CE RHS positivity for all global minimizers); CE lower bound valid but insufficient
**Proof gaps:** CE does not prove true entropy gap H−L>=c n; actual gap remains OPEN no counterexample
**Prior art:** Gibbs/conditional entropy standard
**Receipts:** outputs/ce_counterexample_check.txt; .../pod_e_entropy/members/c7-e-w3/outputs/02_binary_bound_refutation.json; .../pod_s_spectral/PHASE11_RESULTS.md

## P11-TRUE-ENTROPY-GAP-OPEN — OPEN: true entropy gap/collision/PZ unproved, no certified-global counterexample

**Pod:** Pod E/S/A phase11 root/workers  
**Claim:** True entropy gap H(p)>=L_n+c n (c>0) or H>=17/16L, collision/PZ condition for all window global minimizers: any proof/certified counterexample?

**Checks:**
- `status`: No proof of any positive uniform c/beta, H>=17/16L, collision/PZ; no certified-global counterexample. All28 known window candidates actual c>0 min .0980115451 at u1 H n3; CE refutation does not touch true gap. Pod A root: CE positivity false at uniform but H−L positive; H>=H2=L_n+ln(1/q_x); any exponential collision decay qx<=e^{-cn} proves gap; missing lemma isolated qx<=e^{-cn}. Pod S root: no proof/no counterexample; Gibbs kernel spectral gap uniform .198062, no quantitative bound; n3 random/maxatom/coset all actual gaps positive. Pod E w2/w3/w4/w5: CE positivity false; uniform n1..n8; p1^4 negative CE; no true gap violation; all actual H−L positive. No new collision counterexample; n=3 H equality H=ln49=2ln7, c=.0980115; n2 candidates c positive .18-.22.

**Exact checks/outcomes:**
- no proof any positive c/beta; no certified-global counterexample; all known actual gaps c>0
- CE positivity refuted does not refute true gap; collision/H2/PZ unproved
- Theta(C7) open corridor unchanged

**Verdict:** OPEN: true entropy gap/collision/PZ unproved, no certified-global counterexample
**Proof gaps:** any all-n positive c/beta; global minimizer certification; nonlinear collision/entropy proof; s>u1
**Prior art:** entropy programme phases0-10
**Receipts:** .../pod_s_spectral/PHASE11_RESULTS.md; .../pod_a_algebraic/PHASE11_RESULTS.md

## P11-N2-GLOBAL-CERT — CONDITIONAL: exact rational KKT/local-min certificates VALID; global optimality OPEN; no counterexample

**Pod:** Pod A w1/w2/w4/w5, Pod V w4/w1 + my independent exact/tangent verification  
**Claim:** n=2 global minimizer claims: exact rational KKT candidates at s=.56/.58/.60, m2<m1^2, DNN/K1 brackets, KKT/SOS, any global certificate or counterexample?

**Checks:**
- `exact_candidates`: Pod A w1 JSON exact p/m; my independent corrected Fraction check outputs/n2_kkt_resolve.txt: s=14/25 support21 m=13190812676266797/144694809804295625=.0911629981345412; 29/50 support20 m=60526034141811/655999347571844=.0922653877108960; 3/5 support20 m=143104/1534511=.09325707016762995. Re-solving M_SS p=μ1,sum1 gives exact residual0 and p identical JSON; dual slacks min .0003798391/.0032741909/.0066937285>0. Exact m2<m1^2 at .56/.58/.60: diffs 7.4261198e-5/.0004763089/.0009493802; u1 tie m2=θ^-2 product & nonproduct.
- `local_SOS`: My independent tangent Hessian on sum-zero support basis outputs/n2_tangent_hessian_check.txt: eig min .1242714823/.1097439414/.0962645351, 2nd .143945/.140529/.097504, max2.52076/2.52532/2.59304 => strict positive definite on sum-zero; strict local minima (no zero modes). Pod V w4 proper eig same; w1 JSON tangent_eig_min ~1.8e-16 is projection artifact (they project QHQ but keep extra zero direction); root uses corrected strict values.
- `BUG_FLAG`: Pod A w1 JSON residual_max ~.18/.16/.18 is BOGUS: script computes Mp with index i=0..m-1 instead of support[i]; I initially replicated same indexing error; corrected independent solve and Pod V w4 actual_support_KKT_residual_max=0. Do not cite w1 residual field; exact p/m and dual slacks valid; root reports zero correctly.
- `global_lower`: DNN lower .0908519722822 (all s; SCS floating; Pod A w4 table); K1 copositive lower .091080363083(.56), .091954596054(.58), .092765172912(.60; exact rational at .60). Gaps candidate−K1: 8.263505e-5(.56),3.107916e-4(.58),4.918973e-4(.60). K1 closes~73% DNN→candidate gap at .56; K1 at .56/.58 and DNN are numeric SDP not interval-certified. K1 strongest known lower; global optimality NOT proved.
- `search`: Pod A w1 multistart 260 projected-gradient starts x300 iters .56/.58/.60: best .56 .09118998 above candidate; .58/.60 matches; w1/w4/support search no better; Pod A w5 n2 certify/support search no better. Candidate nonproduct, breaks translation symmetry; translation average .09172244898(.56)>candidate+.00055945; M=W⊗W has20 negative eigenvalues s>u1, DNN/PSD not tight; B&B coarse weak; no adaptive global cert.
- `claim_scope`: Valid exact rational KKT/local-min certificates + exact energy comparisons; global optimality OPEN (gaps); no certified counterexample to candidate being global; no proof any positive entropy gap from n2.

**Exact checks/outcomes:**
- my corrected exact solve residual0,p exact,dual slacks>0; tangent Hessian strict positive .124/.110/.096
- DNN .090851972 < K1 .091080/.091955/.092765 < candidate; global gaps 8.26e-5/.000311/.000492; no cert
- w1 residual_max/tangent eig min bogus fields flagged; root corrected

**Verdict:** CONDITIONAL: exact rational KKT/local-min certificates VALID; global optimality OPEN; no counterexample
**Proof gaps:** global certificate n2 not achieved; DNN numeric; K1 .56/.58 numeric; no K2/interval B&B; entropy gap all-n open
**Prior art:** n2 StQP prior phases9/10; DNN/K1 copositive
**Receipts:** outputs/n2_kkt_resolve.txt; outputs/n2_tangent_hessian_check.txt; .../pod_v_verify/c7-v-w4/outputs/audit_n2_kkt.out; .../pod_a_algebraic/PHASE11_RESULTS.md

## P11-CE-STRUCTURE-AND-H1 — VALID IDENTITIES/OBSTRUCTIONS; no new proof; CE insufficient

**Pod:** Pod E/S/A  
**Claim:** CE/Gibbs identities, h binary vs h1 ambiguity, kernel/t-parametrization; any new valid inequality besides CE?

**Checks:**
- `identities`: At u1 t=p/m, Wt=1, Σt=θ^n; q marginals=p; H−L=m H_normal(t); H(Y|X)=H−L+nΛln(1/u1); CE binary valid. h1=-tln t variant fails at u1 H -.23090754 and 24 fails; main target must be binary h. Uniform kernel K=(θ/7)^nW^⊗n eigenvalues1,.801938x2,.356896x2,0x2; spectral gap .198062; simple spectral-gap/entropy-decay gives no quantitative lower bound; off-diagonal conditional mass carries most entropy at uniform (H(Y|X)=3.1694 vs diagonal bound .3391). Pod A w3 H>=H2 and exponential collision qx<=e^{-cn} equivalent route; Rényi row bound dominated by H2; no new entropy inequality beyond CE/H2.

**Exact checks/outcomes:**
- binary CE valid; h1 fails; uniform kernel gap .198 no proof; exponential collision route isolated open

**Verdict:** VALID IDENTITIES/OBSTRUCTIONS; no new proof; CE insufficient
**Proof gaps:** need full conditional entropy/K or new mechanism; no all-n proof
**Prior art:** information theory phase10-11
**Receipts:** .../pod_s_spectral/PHASE11_RESULTS.md; .../pod_a_algebraic/agents/c7-a-w3/README.md

## P11-CARRIED-ALPHA-AND-THETA — VALID CARRIED FINITE THEOREM; no asymptotic Theta claim

**Pod:** Phase9 alpha=21 carried; no Pod L phase11 dir  
**Claim:** carried alpha(Q_H^2)=21 and theta(Q)/Theta(C7) status.

**Checks:**
- `alpha`: alpha(Q_H^2)=21 exact finite carried Phase9 (my independent normalized binary MILP kInfeasible204.55s/nodes18038, w3 402.92s/17697,w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible). No Pod L phase11 dir; no new22-set/alpha claim. alpha(G')=20.
- `theta`: Finite only: Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; theta(Q)=5.216754752740535 and theta-tightness open; no all-n theta-rate; no Theta(C7) bound.
- `podT`: No Pod T phase11 dir; carried tensor E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alpha=21 carried; no new claim
- theta(Q),Theta(C7) open; no asympt Theta
- no Pod T/L phase11

**Verdict:** VALID CARRIED FINITE THEOREM; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open
**Prior art:** Phase9 alpha proof
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7

## P11-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Entropy/CE/Gibbs/PZ/collision programme internal Pod E/S/A phases5-11; information-theoretic decomposition standard; Alon–Füredi/Jamison–Brouwer–Schrijver classical; n2 copositive K1/DNN internal Pod A phase10/11; no new external prior hit found.
- `hygiene`: Pod A w1 residual_max fields bogus due index bug (initially replicated by me, corrected independently; Pod V w4 caught; actual residual0); w1 tangent_eig_min~1e-16 projection artifact vs correct strict .124/.110/.096 (my check matches Pod V w4); root PHASE11_RESULTS uses corrected zero/strict. Pod E w4 M_counterexamples.py crashed on hbin(0) due t=1 atoms (log error); counterexamples independently produced by w3/M_table, Pod S w1/w4/w5, Pod A w3; do not cite w4 M_counterexamples run as successful. Pod S w5 ce_audit.log note 'CE RHS positive' for coset contradictory to min negative/witness; root PHASE11_RESULTS correctly negative. Pod A root16:31, Pod S root16:31; Pod E root PHASE11_RESULTS absent at final poll (worker reports w1-w5 present, Phase11 brief); no Pod T/L phase11 dirs; no pycache from me.

**Exact checks/outcomes:**
- prior internal/classical
- hygiene: w1 residual/eig fields bug; w4 M_counterexamples crash; S log note contradiction; roots A/S matched E root absent at poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase11.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. MAIN Phase11 result: CE RHS positivity target is REFUTED, not a proof: at u1 uniform p=1/7^n is exact global minimizer; my independent check n2 CE RHS=-.086832451 (\u03a3p h_bin .532707 vs n\u039bln .619539), n3=-.590250355, HxH n6=-.213077538, p1^4=-.022906638; actual H\u2212L positive (n2 1.493297,n3 2.239945). CE inequality itself valid but too weak; h1 variant fails more. True entropy gap H>=L_n+c n / H>=17/16L / collision/PZ remains UNPROVED no certified-global counterexample; all28 window candidates actual c>0 min.0980115451 u1 H n3; exponential collision qx<=e^{-cn} route isolated open. n2 global: exact rational KKT/local candidates at s=.56/.58/.60 m=.0911629981345412/.0922653877108960/.09325707016762995, m2<m1\u00b2 exact; my corrected Fraction solve residual0,p exact,dual slacks>0; tangent Hessian strict positive eigmin .124271/.109744/.096265; Pod V w4 same; w1 residual_max~.18 and tangent eig~1e\u221216 fields are bugs (index/projection), root corrected. DNN lower .0908519722822; K1 lower .091080363083/.091954596054/.092765172912(.60 exact rational); gaps 8.2635e\u22125/3.1079e\u22124/4.9190e\u22124; K1 .56/.58 and DNN numeric not interval-certified; global optimality NOT certified; no better minimizer/counterexample found (both .56 nonproduct; translation average worse; M20 negative eigenvalues). alpha(Q_H^2)=21 carried exact finite; no Pod L phase11; Theta(Q)>=sqrt21 etc finite, theta(Q)=5.216754752740535 open; no asympt Theta(C7). No Pod T phase11. Hygiene: Pod A w1 residual/eig bug caught; Pod E w4 M_counterexamples crash hbin0; Pod S log contradictory note; Pod A/S roots matched; Pod E root absent at poll.",
 "key_findings": [
  "CE positivity REFUTED at uniform n>=2/p1^4/coset/n3 vertices; CE inequality valid but weak; actual H\u2212L positive",
  "True entropy gap/collision/PZ still unproved no certified counterexample; exponential collision route open",
  "n2 exact rational KKT local candidates verified; DNN/K1 brackets leave global gaps 8.26e\u22125/.000311/.000492; global open",
  "Pod A w1 residual/tangent eig fields bug corrected; root uses true zero/strict; Pod V w4/my check agree",
  "alpha(Q_H^2)=21 carried finite; theta(Q),Theta(C7) open; no Pod T/L phase11"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/ce_counterexample_check.txt",
  "outputs/n2_kkt_resolve.txt",
  "outputs/n2_tangent_hessian_check.txt",
  "outputs/prior_art_phase11.txt"
 ]
}
```

## ADDENDUM 16:34 ET — Pod E root confirms CE refutation + cap-aware phi_s bound insufficient

Pod E PHASE11_RESULTS appeared 16:32. For row K_x diagonal r_x=p_x/m, offdiag atom r_y W_xy<=W_xy<=s (s>1/2). Min entropy with one atom r and others<=s is phi_s(r)=h_bin(r) if r>=1−s else −rlnr−slns−(1−r−s)ln(1−r−s). Valid; phi_s>=h_bin. At uniform u1 r=(θ/7)^n→0, phi_s(r)→h_bin(s)=.687 bounded while nΛln(1/s)=.3097697n grows; Psi=Σp phi_s(r)−nΛln(1/s): n1+.382020,n2+.376014,n3+.002639,n4−.394651,n5−.768574,n6−1.118733,n7−1.452226,n8−1.775378→−∞. H⊗H n6 Psi=−.213078. So even cap-aware bound not uniformly positive; not a proof. Repairs some points: p1^4+.290171,H⊗p1²+.061524,H n3+.117456,S62+.274159,p*+.267864 etc; 36 rows 29 positive/7 nonpositive. M_bin=H−L−Δ, Δ=Σ p_x(1−r_x)H(w_x)>=0 off-diagonal entropy; H−L≥CE drops Δ. Uniform n2 H(Y|X)=2.112835 vs Σp h_bin=.532707 Δ=1.580128; uniform n3 Δ=2.830194; H×H n6 Δ=.801147; H Δ=.176579; p* .287269; S62 .171199. Proof needs full H(K_x)/offdiag neighbor structure, not diagonal/cap alone. Verdict: VALID FRAGMENT/OBSTRUCTION: cap-aware phi_s improves CE at some points but still negative at uniform n>=4, H×H; no proof. No true-gap/TRMI counterexample; no complete proof.
