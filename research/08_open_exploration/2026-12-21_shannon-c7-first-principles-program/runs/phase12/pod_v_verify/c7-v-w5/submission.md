# c7-v-w5 Phase-12 submission — wildcard audit: Fourier-width REFUTED, Gibbs upper-bound, m=4 quotient, n2 B&B, alpha carried

**No complete proof of Theta(C7); corridor unchanged.** NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. MAIN Phase12 wildcard Fourier-width lemma/quartic lower inequality REFUTED for all n>=1: p1 n1 H2(q)=.78615230>.64863672; p2 n2 1.80688767>1.29727343 (my independent DFT probe outputs/fourier_width_probe.txt confirms p2,H,uniform); p1^3 n3 2.35845689>ln7; p1⊗p2 2.59303997>ln7; tensor powers p1^⊗n fail every n; n3 LP vertices fail (Pod E w4 70 unique maxH2q2.9821,quartic ratio.3548; Pod A w3 explicit R=.4246,H2q2.8025,support125; Pod V w3 audit; Pod E root16:52 confirms). Rényi-2 uncertainty still holds and true collision bound passes/unrefuted; quartic lower false; route dead. Pod A w3 stale JSON note initially contradicted its own n_R_below1=120; corrected to REFUTED; cite counterexample. Gibbs variational dual: D_f=E_p f+lnZ>=H is UPPER bound, cannot certify lower floor; minimizing local U gives best upper-envelope; local best n3≈4.573>ln49=3.89182, pH D=ln343=5.83773, n2 best3.00189>floor; full12 tight only at sparse p2(.56) D=H2.826457; no D<target/no counterexample/no proof; Pod A w1 README corrects STATUS phrasing. m=4 quotient: actual8 orbits not5, six theta-tight equal17.307456172184565; non-tight theta11.0069157,16.5768640 (w1 15.367 mislabel); Pod S w3/Pod L w5 analyzed only5 missing tight[0,1,1,2]. Exact alpha only non-tight type0=10 kOptimal; tight types MILP time-limited incumbents14/15 no exact; no alpha(Q_H²)>=300 result/no theta-tight proof. New indep15 lifts105 in C7^4 rate3.201085873<carried lower3.258840745, new finite lower but no corridor movement. n2 interval B&B rational monotone LB1/16=.0625 after60 nodes far below candidate .09116/.09227/.09326; exact KKT upper candidates valid, K1 brackets gaps8.26e-5/.000311/.000492, global n2 open/no certificate. alpha(Q_H²)=21 carried exact finite; theta(Q)=5.216754752740535 and Theta(C7) open; no Pod T phase12. Hygiene flags: Pod A w3 stale note corrected; Pod E root .396850 typo; Pod L w1 orbit5 theta mislabel; Pod S w3 .npy binaries/Pod L .bin scratch; no complete proof.


## P12-FOURIER-WIDTH-REFUTED — REFUTED wildcard Fourier-width/quartic lower lemma for all n>=1 via p1^⊗n,p2,p1^3,p1⊗p2,LP vertices; true collision bound still OPEN

**Pod:** Pod E root/w1-w5, Pod A w3, Pod V w3 + my independent DFT check  
**Claim:** Wildcard Fourier-width lemma: for p∈P_n at u1, H2(q)<= (n/3)ln7 (qξ=|p̂|²/||p̂||²); equivalently lower quartic Σ|p̂|⁴>=7^{5n/3}||p||⁴; would imply collision ||p||²<=7^{-2n/3}.

**Checks:**
- `false_at_all_n`: p1 n1 exact global minimizer at u1: H2(q)=.78615230 > n/3 ln7=.64863672 excess+.1375, Σq²=.455594, H2(p)=1.465983, collision norm².230851<=.273276 passes. p2 n2 nonlinear vertex support21: H2(q)=1.80688767>1.29727343 excess+.5096, Σq²=.164164, H2(p)=2.761876, norm².063173<=.074680 passes. p1^3 n3 H2(q)=2.35845689>ln7=1.94591015 excess+.4125, H2(p)=4.397948,norm².0123026<=1/49=.020408 passes. p1⊗p2 n3 H2(q)=2.59303997>ln7 excess+.6471,H2(p)=4.227859,norm².0145836<=.020408. Tensor p1^⊗n: q tensor product, H2(q)=n*.78615230>n*.64863672 for every n; collision passes; p2^⊗m even larger per coord. Hyperplane H n3 q uniform7 H2(q)=ln7 equality; uniform q=δ0 H2(q)=0; H×H n6 equality; K^⊥ n4/n5 H2q=ln7<target.
- `n3_LP`: Pod E w2 136 points:56 cosets pass equality,80 random LP vertices all fail maxH2q2.923128; Pod E w4 70 unique LP vertices all fail maxH2q2.98210298, min quartic ratio .3548029; Pod A w3 120 random LP vertices all R<1 min.3722 max.4973; explicit phase12_counterexample.json R=.424600,H2q=2.80251772,H2p=4.39515891,H2p+H2q=7.1977>=ln3435.83773,constraint residual5.3e-12; my independent DFT outputs/fourier_width_probe.txt: p2 H2q1.806887669 vs target1.297273433, HxH/hyperplane q uniform7 ln7 equality, uniform0.
- `scope`: Fourier-width/quartic lower inequality FALSE for all n>=1; route to collision/entropy floor dead. Rényi-2 uncertainty H2(p)+H2(q)>=nln7 still holds (verified all rows); true collision bound remains open/unrefuted. POD E root16:52 confirms; my independent p2/H check agrees. Flawed direction: hyperplane equality and uniform pass do not rescue; generic LP vertices fail.
- `hygiene`: Pod A w3 stale phase12_fourier_width.json note initially said 'no counterexample/R>=1' while its own data n_R_below_1=120 and phase12_counterexample.json R=.4246; script/notes later corrected at16:51:22 to REFUTED; cite updated/counterexample not stale note. Pod E root p1 collision target typo .396850 vs correct .273276; collision true. My phase12_key file outputs/fourier_width_probe.txt.

**Exact checks/outcomes:**
- independent p2 H2q1.80688767>1.29727343; p1 etc from Pod E/root; LP vertices fail; tensor all n
- Rényi uncertainty holds, collision passes; lower quartic false; wildcard route REFUTED
- no counterexample to true collision/entropy gap

**Verdict:** REFUTED wildcard Fourier-width/quartic lower lemma for all n>=1 via p1^⊗n,p2,p1^3,p1⊗p2,LP vertices; true collision bound still OPEN
**Proof gaps:** collision/entropy gap unproved; no alternative Fourier-width proof; no Θ movement
**Prior art:** Fourier uncertainty classical; wildcard proposal only
**Receipts:** outputs/fourier_width_probe.txt; .../pod_e_entropy/PHASE12_RESULTS.md; .../pod_a_algebraic/agents/c7-a-w3/outputs/phase12_counterexample.json

## P12-GIBBS-VARIATIONAL-DUAL — VALID NEGATIVE/OBSTRUCTION: Gibbs variational dual cannot certify entropy floor; local potentials far from tight (best n3~4.57>3.89); no counterexample found

**Pod:** Pod A w1/w5/w4 + my direction audit  
**Claim:** Wildcard Gibbs variational dual with local 1/2-body potentials for u1 entropy floor: can it prove H>=floor or find counterexample?

**Checks:**
- `direction`: D_f(p)=E_p f+ln Z_f=H(p)+KL(p||q_f)>=H(p): Gibbs gives UPPER bound on entropy, never lower. For fixed f, min_{p∈P_n} D_f(p)=U_min(f)>=min_{P_n}H(p); minimizing U_min over local f is best upper-envelope; if U_min<target then the LP minimizer is a counterexample (H<=D<target). If local minimum >=target gives NO lower-bound certificate; maximizing U_min invalid (just worse upper bound). Pod A w1 README states this correctly; Pod A STATUS earlier phrasing 'inf U=ln49 squeeze minH=ln49' is misleading/wrong as a lower certificate.
- `numbers`: Pod A w1: n3 alternating local-dual best U_min≈4.5732(full12),4.5829(ti1),4.6227(ti12),4.7107(ti2), all strictly above ln49=3.891820298; at known pH every local class including full non-translation-invariant gives D_local(pH)=ln343=5.83773045 gap ln7=1.94591; f=0 optimal numerically; no D<ln49. n2 best U_min≈3.00189(full12)-4.58(ti1), above floor2.594546865; at p2(.56,H2.82645729),full12 reaches D=H to1.3e-15 while ti classes gaps~1.03-1.06; p1^3 n3 D=H4.582913, p2⊗p1 D=H4.354095, both >ln49. No explicit D<target; no counterexample; no lower-bound certificate.

**Exact checks/outcomes:**
- Gibbs direction is upper bound; local best >ln49 at n3, >floor n2; no D<target
- w1 README corrects STATUS/wildcard misinterpretation; no proof/no counterexample

**Verdict:** VALID NEGATIVE/OBSTRUCTION: Gibbs variational dual cannot certify entropy floor; local potentials far from tight (best n3~4.57>3.89); no counterexample found
**Proof gaps:** local/nonlocal potentials needed; no lower-bound Gibbs inequality; floor open
**Prior art:** Gibbs variational principle standard
**Receipts:** .../pod_a_algebraic/agents/c7-a-w1/README.md; .../pod_a_algebraic/agents/c7-a-w1/outputs/02_local_dual_known_points.log

## P12-M4-QUOTIENT — VALID PARTIAL: quotient theta values/orbits verified; new finite lift105 rate3.201 finite below carried lower; exact alpha tight quotients/alphaQH2 and theta tightness OPEN; wildcard five-orbit count corrected

**Pod:** Pod L w1-w5, Pod S w3/w5, Pod V w3 + my orbit/rate audit  
**Claim:** Wildcard m=4 theta-tight independent-line quotients Q_H=C7^⊠4/H: five orbit types theta=theta^4/7; exact alpha five; alpha(Q_H^2)>=300; new finite lower bounds/theta tightness.

**Checks:**
- `orbits`: My/Pod L/Vw3 counts: lines400, independent360, hit lines40; signed perm group384; orbits under B4 signed perms8 (not five). Sizes [24,32,32,32,48,48,48,96]. Theta: 6 theta-tight equal theta(C7)^4/7=17.307456172184565: [0,1,1,2] deg68, [0,1,2,3] deg80, [1,1,1,2] deg72, [1,1,1,3] deg78, [1,1,2,2] deg76, [1,1,2,3] deg80; non-tight [0,0,1,2] theta11.0069156990, [0,1,1,3] theta16.5768640430. Pod L w1 orbit5 reported15.367024989 is mislabel (theta' vs theta); w2/Vw3/Pod S w5 agree16.5768640. Wildcard five types wrong; Pod S w3 analyzed only5 A-E ([0,1,2,3],[1,1,1,2],[1,1,1,3],[1,1,2,2],[1,1,2,3]) missing theta-tight [0,1,1,2] and 2 non-tight; Pod L w5 search also only those5 missing sixth tight.
- `alpha`: Pod L w4 exact alpha=10 non-tight type0 [0,0,1,2] deg62 HiGHS kOptimal1.3s witness valid. Tight/non-tight exact alpha not completed: Pod S w3 A_0123 time limit60s incumbent14 dual_bound19 mip_gap.357 independent valid; Pod L w3 [1,1,2,3] time limit120s incumbent15 dual bound-18 gap.2 solution15 valid; Pod L w4 type[0,1,1,2] time limit31.6s incumbent14 upper_obj14.0? valid witness14; Pod L w1 alpha_q4_type0 progress only. No exact alpha for six theta-tight types; no α(Q_H²)≥300 or Theta(Q_H)=theta proof.
- `finitelower`: Pod L w5 m4_search: independent sets size15 verified in H=[1,1,1,2] (S72) and H=[1,1,2,3] (S80); lifts size105 in C7^4 verified (15*7 kernel H), rate 105^(1/4)=3.2010858729436795; other tested A/B/D size14 lifts98 rate3.1463462836; Pod L w1 ILS independently found15 in multiple types. This is a new finite C7 lower bound but BELOW carried lower3.2588407547461085; no corridor improvement, no all-n theta proof. Pod L w5 only tested5 of6 tight types (missed [0,1,1,2]); no α(Q_H²) computation produced.

**Exact checks/outcomes:**
- 8 orbits not5; 6 theta-tight exact values; missing tight type in Pod S/L w5 analyses
- exact alpha only non-tight type0=10; tight alpha MILP time-limited14/15 no exact
- new lift105 rate3.201085873<carried3.25884; no alphaQH2>=300; no theta tightness proof

**Verdict:** VALID PARTIAL: quotient theta values/orbits verified; new finite lift105 rate3.201 finite below carried lower; exact alpha tight quotients/alphaQH2 and theta tightness OPEN; wildcard five-orbit count corrected
**Proof gaps:** alpha six tight quotients unknown; no exact theta-tight proof; no Θ(C7) movement
**Prior art:** wildcard computational proposal; Pod L phase12
**Receipts:** outputs/... none; see receipts; .../pod_l_lower/members/c7-l-w5/outputs/m4_search.json; .../pod_l_lower/members/c7-l-w5/outputs/m4_witness_best.json; .../pod_s_spectral/w5_phase12_audit/outputs/m4_cert.log

## P12-N2-INTERVAL-BNB — VALID NEGATIVE: naive rational box B&B insufficient; n2 global exact certificate NOT attained; OPEN

**Pod:** Pod A w2/w5 + my read  
**Claim:** Wildcard proof-carrying interval branch-and-bound for exact n2 global optimum/max norm; claims/certificates?

**Checks:**
- `method`: Pod A w2 exact rational KKT upper candidates .0911629981345412/.0922653877108960/.09325707016762995 and rigorous rational monotone box lower bound: entrywise nonnegative A=W_s⊗W_s; on box [l,u], d=p−l∈[0,w], q>=l^T A l+2 min_{0<=d<=w,sum d=R}(Al)^T d exact fractional knapsack; Fraction arithmetic proof-carrying.
- `results`: Budget60 nodes/s: certified LB=1/16=.0625 for all .56/.58/.60; open boxes61; gaps .028663/.029765/.030757 to candidates; ~1.1s each; naive box needs shrink all49 coords before useful; impractically large tree exponential active dim; no global certificate. Pod A w5 repro_bnb likely reproduces; no better bound. Brackets: K1 lower .09108036/.09195460/.092765173 <= m2 <= exact candidates, gaps 8.26e-5/.000311/.000492; K1 .56/.58/DNN numeric not interval-certified; global n2 OPEN. No counterexample.

**Exact checks/outcomes:**
- rigorous LB only.0625 after60 nodes; far below candidate; no cert
- exact KKT upper candidates valid; K1 brackets small gaps but global open; no counterexample

**Verdict:** VALID NEGATIVE: naive rational box B&B insufficient; n2 global exact certificate NOT attained; OPEN
**Proof gaps:** tight interval αBB/K2 needed; no global n2 certificate; no proof
**Prior art:** Pod A phase11/12
**Receipts:** .../pod_a_algebraic/agents/c7-a-w2/README.md; .../pod_a_algebraic/agents/c7-a-w5/outputs/repro_w2_bnb.log

## P12-CARRIED-ALPHA-THETA — VALID CARRIED FINITE THEOREM; no asymptotic Theta claim

**Pod:** carried Phase9 alpha=21 + Phase12 finite lower; no Pod T/L alpha claim  
**Claim:** carried alpha(Q_H^2)=21, theta(Q),Theta(C7) status.

**Checks:**
- `alpha`: alpha(Q_H^2)=21 exact finite carried Phase9 (my independent binary MILP kInfeasible204.55s/nodes18038,w3 402.92s/17697,w1 247.42s/18038; max-a kOptimal a3; fixedW a1-3 all kInfeasible); alpha(G')=20,no22-set. No Phase12 claim changes alpha(Q_H^2).
- `theta`: theta(Q_H)=5.216754752740535 open; finite Theta(Q)>=sqrt21=4.582575695,lift1029 rate3.1773805237,alpha(Q^3)>=84,alpha(Q^4)>=441,delta2=.2283533875; no all-n theta rate; no Theta(C7) bound.
- `lower`: Phase12 lift105 rate3.201085873 < carried lower3.2588407547461085; corridor unchanged upper3.317667207. No Pod T phase12; carried E77_0,10,11,24 sealed remaining5 numeric; no Q=3/Q~<theta.

**Exact checks/outcomes:**
- alpha=21 carried finite; no new alpha claim
- theta(Q),Theta(C7) open; finite lower3.201 below carried3.25884
- no Pod T

**Verdict:** VALID CARRIED FINITE THEOREM; no asymptotic Theta claim
**Proof gaps:** theta-tightness/all-n rate open; no corridor movement
**Prior art:** Phase9 alpha
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7

## P12-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier-width/Rényi uncertainty proposal wildcard only; quartic lower new proposed route refuted; Gibbs variational principle classical (upper bound); m=4 line quotients/new theta-tight graphs from wildcard computational; n2 rational box B&B standard. No new external prior hit found; finite lift105 internal.
- `hygiene`: Pod A w3 stale phase12_fourier_width.json initially note 'no counterexample/R>=1' while data n_R_below_1=120 and phase12_counterexample.json R=.4246; script/notes overwritten corrected16:51:22 to REFUTED; cite updated/counterexample. Pod A STATUS Gibbs phrasing 'inf_f U=ln49 squeeze' misleading; w1 README corrects Gibbs is upper bound and local best>ln49 gives no lower cert/counterexample. Pod E root p1 collision target writes .396850 instead of correct.273276; claim true. Pod L w1 orbit5 theta15.367 mislabel vs w2/Vw3/Pod S w5 16.576864. Wildcard five line orbit types inaccurate (actual8 orbits6 theta-tight); Pod S w3 and Pod L w5 alpha/search analyzed only5 missing tight[0,1,1,2]. Pod S w3 wrote .npy binary outputs A_*.npy/ind_*.npy in phase12 deliverables; Pod L compiled binaries aut_d4.bin/qgraph_m4.bin in members (scratch) — binary hygiene flags; no .npy from me. Pod E root PHASE12_RESULTS16:52 present; Pod A/L/S roots maybe later at poll; Pod A/S/L workers present; no Pod T phase12 dir; no pycache from me.

**Exact checks/outcomes:**
- prior classical/internal
- hygiene flags listed; stale Pod A w3 note corrected; Gibbs direction corrected; orbit count/tight types corrected
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase12.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete proof of Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. MAIN Phase12 wildcard Fourier-width lemma/quartic lower inequality REFUTED for all n>=1: p1 n1 H2(q)=.78615230>.64863672; p2 n2 1.80688767>1.29727343 (my independent DFT probe outputs/fourier_width_probe.txt confirms p2,H,uniform); p1^3 n3 2.35845689>ln7; p1\u2297p2 2.59303997>ln7; tensor powers p1^\u2297n fail every n; n3 LP vertices fail (Pod E w4 70 unique maxH2q2.9821,quartic ratio.3548; Pod A w3 explicit R=.4246,H2q2.8025,support125; Pod V w3 audit; Pod E root16:52 confirms). R\u00e9nyi-2 uncertainty still holds and true collision bound passes/unrefuted; quartic lower false; route dead. Pod A w3 stale JSON note initially contradicted its own n_R_below1=120; corrected to REFUTED; cite counterexample. Gibbs variational dual: D_f=E_p f+lnZ>=H is UPPER bound, cannot certify lower floor; minimizing local U gives best upper-envelope; local best n3\u22484.573>ln49=3.89182, pH D=ln343=5.83773, n2 best3.00189>floor; full12 tight only at sparse p2(.56) D=H2.826457; no D<target/no counterexample/no proof; Pod A w1 README corrects STATUS phrasing. m=4 quotient: actual8 orbits not5, six theta-tight equal17.307456172184565; non-tight theta11.0069157,16.5768640 (w1 15.367 mislabel); Pod S w3/Pod L w5 analyzed only5 missing tight[0,1,1,2]. Exact alpha only non-tight type0=10 kOptimal; tight types MILP time-limited incumbents14/15 no exact; no alpha(Q_H\u00b2)>=300 result/no theta-tight proof. New indep15 lifts105 in C7^4 rate3.201085873<carried lower3.258840745, new finite lower but no corridor movement. n2 interval B&B rational monotone LB1/16=.0625 after60 nodes far below candidate .09116/.09227/.09326; exact KKT upper candidates valid, K1 brackets gaps8.26e-5/.000311/.000492, global n2 open/no certificate. alpha(Q_H\u00b2)=21 carried exact finite; theta(Q)=5.216754752740535 and Theta(C7) open; no Pod T phase12. Hygiene flags: Pod A w3 stale note corrected; Pod E root .396850 typo; Pod L w1 orbit5 theta mislabel; Pod S w3 .npy binaries/Pod L .bin scratch; no complete proof.",
 "key_findings": [
  "Fourier-width/quartic lower lemma REFUTED all n via p1^\u2297n,p2,p1^3,p1\u2297p2,LP vertices; R\u00e9nyi uncertainty holds; collision remains open",
  "Gibbs variational dual is upper bound cannot prove floor; local best>ln49, no counterexample",
  "m=4 actual8 orbits/6 theta-tight not5; exact alpha tight types incomplete; new lift105 rate3.201<carried3.25884; no theta tightness proof",
  "n2 interval monotone B&B LB1/16 too weak; K1 gaps8.26e-5/.000311/.000492; global open",
  "alpha(Q_H\u00b2)=21 carried; theta(Q),Theta(C7) open; no Pod T",
  "hygiene: Pod A w3 stale note/corrected; Pod E typo; Pod L w1 theta mislabel; Pod S .npy"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/fourier_width_probe.txt",
  "outputs/prior_art_phase12.txt"
 ]
}
```
