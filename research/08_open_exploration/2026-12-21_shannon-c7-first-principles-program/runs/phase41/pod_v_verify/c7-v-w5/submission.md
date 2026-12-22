# c7-v-w5 Phase-41 submission — P6 matrix/rank/feasibility verified; NO HiGHS LP vertices sampled (w4 not run/w1,w2 no outputs); known n6 crystals are vertices conditional proof; no R2/Rphi≤0/drop; value/ordering flags; alpha record

**No complete proof or R2/Rphi counterexample for Theta(C7); corridor unchanged.** NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P6 full n6 face verified: vars7^6=117649; W(u1) rank5 eigen [2.1099162641747427,1.6920214716300959,.753020396282533,~0,0,.7530203962825327,1.6920214716300959]; W^{⊗6} rank5^6=15625,affine dim102024,BFS support≤15625; sum p=1 implied; RHS theta^-6=.0007498995261957689. Full W tensor nnz85,766,121~0.686GB; reduced A=R^{⊗6} shape(15625,117649),nnz11,390,625 full row rank structural; uniform/K*/leadK feasible residuals~e−18..e−19. Pod E w5 independent verified; no LP vertices sampled. NO HiGHS random-objective LP vertex was solved/sampled by any worker at poll: Pod E w4 setup explicitly full sampling NOT run (85.8M nnz~0.686GB,no wall/memory before deadline,no vertices/no R2/Rphi at vertices); Pod E w1/w2 output dirs empty at w5 audit, scripts only; Pod S w5 early passfalse; Pod S w1 LP_setup scripts only; Pod S w4 local n6 coset/random q scans tested336/56 bestR2 baseline .02195543222542029 (orbit5 R2min),Rphimin_scan baseline R2.17195478995/Rphi.296847404341,Kstar baseline .03074710797495; no lower; no LP vertices. Thus no vertex optimality/status/support/residual data,no new vertex R2/Rphi,no drop below n6 min .021955432225/.296847404346,no R2/Rphi≤0,no counterexample,no proof. Known n6 crystals ARE vertices of full P6 (Pod S w3): W6 zero eigen frequencies coordinates±3;P6={0,±1,±2}^6 excludes±3⇒λ≠0 onP6; all7 n6 hitting orbit reps checked K+P6=F7^6 (cosets_hit2401/2401); q supported H=Kperp with W6q=0 ⇒ qhat invariant under K; every nonzero K-coset intersects P6⇒qhat=0 on all nonzero cosets and0; q=0; W6 restricted H injective⇒uniform crystal support2401 extreme point/full P6 vertex. Conditional on7-orbit exhaustiveness/numeric K+P6; plausible valid. Generic vertex support15625 vs crystal2401 degenerate; random objective mostly generic; no vertex R2/Rphi samples/minimization proof. Value/order flags: lead baseline .030747107975/.296847404346 MIXES K* R2 .030747107975,Rphi.328194578473,RJ−.02039811996,D11 with different-orbit Rphi-min .296847404346; n6 R2min orbit .021955432225 Rphi reported .312163109 (Pod S w3 ordering) vs .327422050 (Phase34/Pod E),pod S w4 orbit5 baseline .327422050; n6 Rphi-min R2 reported .047651994 (w3) vs .17195478995 (w4 ordering) — order-dependent; lead K6 RJ−.0208225701 (Pod S w3) conflicts earlier Pod E lead RJ+.1056487669—flag. n21 min R2.050201623218/Rphi1.011856245252;n9 .006290758767/.429682791149 unchanged. No proof/noΘ;alpha(C7^4) only108≤alpha≤112 Lean114 never108 upper;alpha(Q_H²)=21;theta open;no Pod T;roots E/S absent poll;no pycache phase41.


## P41-P6-MATRIX-FEASIBILITY — VALID MATRIX/FEASIBILITY: P6 dims/rank/reduced A/feasibility independently verified; no vertices/optimization evidence yet; no drop/counterexample

**Pod:** Pod E w3/w4/w5, Pod S w3, Pod V + my audit  
**Claim:** P6 full n6 face matrix/rank/feasibility: variables, constraints, known crystal feasibility, reduced A.

**Checks:**
- `dimensions`: P6: variables7^6=117649; W(u1) single eigen [2.1099162641747427,1.6920214716300959,0.753020396282533,~1.11e−16,0,0.7530203962825327,1.6920214716300959], rank5 (zero eigen at k_i∈{3,4}); W^{⊗6} constraints117649 rank5^6=15625; affine dim117649−15625=102024; BFS support≤rank15625. W tensor full nnz85,766,121~0.686GB CSR; reduced A=R^{⊗6} shape(15625,117649),nnz15,625*3^6=11,390,625, structural full row rank15625; equivalent W=S R,S1=1; RHS theta^-6=.0007498995261957689. Sum p=1 implied: 1^T W6 p=(7/theta)^6 sum p=theta^-6 7^6=(7/theta)^6.
- `feasibility`: Uniform p=1/117649 feasible maxerr6.29e−18; K* support2401 maxerr7.59e−19; lead K6 support2401 maxerr7.59e−19 (W6 residual6.51e−19,l2~1.8e−16). Pod E w5 independent reduced A rank/nnz/rowsum/RHS/uniform/crystals verified; Pod E w3/w4 same; Pod S w3 P6 dims. No LP run.
- `scope`: Exact float64 feasibility/rank/structural equivalence; no sampled LP vertices/performance claims; no R2/Rphi new values; no drop/counterexample; no all-n proof; noΘ.

**Exact checks/outcomes:**
- vars117649,rankA15625=5^6,affine dim102024,BFS support≤15625;W1 eigen rank5;sum p=1 implied
- Wtnnz85,766,121~0.686GB;reduced A=R^{⊗6}15625x117649 nnz11,390,625 full row rank;RHS theta^-6=.0007498995261957689
- uniform/K*/leadK feasible residuals~e−18..e−19;Pod E w5/Pod S w3 agree;no LP vertices sampled

**Verdict:** VALID MATRIX/FEASIBILITY: P6 dims/rank/reduced A/feasibility independently verified; no vertices/optimization evidence yet; no drop/counterexample
**Proof gaps:** no LP solve/vertices;no R2/Rphi new;no all-n proof;noΘ
**Prior art:** Fourier/projector P6 face/tensor rank standard; internal Phase41
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase41_report.txt; .../pod_e_entropy/members/c7-e-w4/outputs/P6_setup.json

## P41-P6-VERTEX-THEORY — VALID CONDITIONAL THEORY: known n6 crystals are vertices of full P6 via K+P6 and injectivity argument; generic vertices support15625; values/ordering discrepancies flagged; no LP samples/drop/counterexample

**Pod:** Pod S w3, Pod V + my audit  
**Claim:** Known n6 crystals are vertices of full P6; vertex proof via K+P6=F7^6; generic vertex support15625.

**Checks:**
- `proof`: p uniform on H=K⊥,support2401. Any q supported H with W6 q=0: Fourier qhat invariant under K (since q supported K⊥,qhat constant on K-cosets). Zero eigen frequencies of W6 are coordinates each∈{3,4}=±3; P6={0,±1,±2}^6 size15625 excludes ±3 so λ(k)≠0 on P6. Pod S w3 checked all7 n6 hitting orbit reps: K+P6=F7^6 (cosets_hit_P6=2401/2401 each); every nonzero K-coset intersects P6, so qhat=0 at a nonzero frequency in every nonzero coset and constant ⇒ qhat=0 on all nonzero cosets; qhat(0)=sum q=0. Hence q=0, W6 restricted to H columns injective ⇒ crystal support2401 is a vertex/extreme point of full P6. GL2/coordinate signs/perms preserve; exhaustiveness of7 orbit reps from Phase27 (numeric check conditional on that).
- `support`: Known crystals support2401<<15625 are highly degenerate vertices (115248 active zeros vs generic102024). Generic random-objective vertex a.s. has support15625 (basic bound). Normal cone conditions for crystal: exists y=W6λ with y_j=c_j on H,c_j≤y_j off H; crystal optimal if c in narrow normal cone cut by115248 inequalities; solid angle tiny/possibly positive; random objectives mostly generic high-support vertices, not proof R2/Rphi higher.
- `values_flag`: Known n6 values: K* R2.0307471079749511,Rphi.328194578473,RJ−.02039811996,D11; lead K6 R2.190253473026168,Rphi.328820050559286,RJ−.02082257009973 (w3 Pod S later lists lead RJ−.0208225701; earlier Pod E lead RJ+.10564877 conflict—flag); n6 R2 min .021955432225 (orbit5); n6 Rphi min .296847404346 (orbit1 different orbit/ordering). Lead baseline .030747107975/.296847404346 MIXES K* R2 with different-orbit Rphi-min, not one crystal. Pod S w3 says n6 R2-min ordering Rphi .312163109 vs earlier Phase34/Pod E .327422050; Rphi order-dependent different orderings, flag. Pod S w4 specific Rphimin_scan baseline R2.17195478995,Rphi.296847404341; it says n6 R2min baseline orbit5 R2.021955432225,Rphi.327422050. Pod S w3 says global Rphi min R2 .047651994 at that point; flag ordering differences.
- `scope`: Vertex proof/conditional computational check valid plausibly; no LP random vertices sampled; known crystals are vertices but R2/Rphi nonlinear not minimized automatically at vertices; no drop/counterexample/proof; noΘ.

**Exact checks/outcomes:**
- W6 zero eigen ±3 coords;P6 excludes±3 λ≠0;all7 orbit reps K+P6=F7^6 cosets2401/2401;qhat invariant K + vanish ⇒q=0;crystals support2401 vertices full P6
- generic vertex support15625 vs crystal2401 degenerate;normal cone narrow;random objective mostly generic;no vertex R2/Rphi samples
- n6 values: K* .030747107975/.328194578473/RJ−.02039811996; R2min .021955432225; Rphimin .296847404346 different orbit; lead baseline mixes; Rphi ordering conflicts .312163109 vs .327422050 flagged

**Verdict:** VALID CONDITIONAL THEORY: known n6 crystals are vertices of full P6 via K+P6 and injectivity argument; generic vertices support15625; values/ordering discrepancies flagged; no LP samples/drop/counterexample
**Proof gaps:** vertex proof conditional on orbit exhaustiveness/K+P6 numeric; no LP vertices; no R2/Rphi min proof; order dependence unresolved; noΘ
**Prior art:** Fourier support/injectivity/normal cone vertex theory standard; internal Phase41
**Receipts:** .../pod_s_spectral/w3_P6_theory/outputs/01_P6_theory.json; .../pod_s_spectral/w5_phase41_audit/README.md

## P41-NO-LP-VERTICES — VALID NEGATIVE/STATUS: no random-objective LP vertices sampled at poll (w4 setup only full W not run;w1/w2 no outputs); no vertex R2/Rphi/drop/counterexample; local n6 scans no lower; no proof

**Pod:** Pod E w1/w2/w4/w5, Pod S w1/w2/w4/w5, Pod V + my audit  
**Claim:** Random-objective HiGHS LP vertex sampling of full P6 and resulting R2/Rphi claims/drop.

**Checks:**
- `podE`: Pod E w4 P6_setup: full W tensor nnz85,766,121 (~0.686GB CSR stores),117649 constraints/vars; lp_status explicitly 'FULL HiGHS random-objective vertex sampling NOT run: ... no wall-time/memory available before deadline. No vertices sampled; no R2/Rphi at vertices'. Pod E w5 audit: w1/w2 output dirs empty at audit; only w3 theory,w4 setup delivered. Pod E w1 p6_lp.py script,w2 01_p6_lp_probe.py script no outputs poll.
- `podS`: Pod S w5 early pass:false audit_complete:false; no Phase41 worker outputs at its run. Pod S w1 LP_setup only scripts face_lib/face_setup no LP output; Pod S w2 no outputs visible; Pod S w4 local n6 coset/random q scans: orbit5_R2min tested336/random56 bestR2 baseline .02195543222542029; Rphimin_scan tested336/random56 bestR2 .17195478995,Rphi.296847404358? baseline .296847404341; Kstar tested336 bestR2 baseline .03074710797495; no lower than n6 minima; no LP vertices. Pod S w3 theory only vertex proof/no random sample.
- `scope`: No random-objective LP vertex (HiGHS) was solved/sampled by any worker at poll; no vertex optimality/status/support/residual data, no new vertex R2/Rphi; no drop below n6 min .021955432225/.296847404346; no R2/Rphi≤0; no counterexample; no proof. Local n6 coset/random scans also no lower. Known n6/n9/n21 minima unchanged; noΘ.

**Exact checks/outcomes:**
- w4 full W6 LP not run (85.8M nnz~0.686GB,no wall/mem);w1/w2 dirs empty at w5 audit;scripts only
- no HiGHS vertex status/objective/support/residual/R2/Rphi data delivered;Pod S w1 scripts only;w5 early passfalse
- Pod S w4 local coset scans336/56 baseline no lower;no R2/Rphi≤0;no vertex sampling/no drop/counterexample

**Verdict:** VALID NEGATIVE/STATUS: no random-objective LP vertices sampled at poll (w4 setup only full W not run;w1/w2 no outputs); no vertex R2/Rphi/drop/counterexample; local n6 scans no lower; no proof
**Proof gaps:** LP not run;no vertices/status;Pod S pending;no all-n;noΘ
**Prior art:** HiGHS/random-objective LP vertex sampling planned but not executed; internal Phase41
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/P6_setup.json; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase41_report.txt; .../pod_s_spectral/w4_local_mixtures/outputs/01_n6_coset.json

## P41-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `bounds`: R_J/Rfull positivity refuted P6–P21;R2/Rphi positive tested n6/n9/n21 incl general G; n6 R2 min .021955432225,n6 Rphi min .296847404346 different orbits/orderings; n21 best R2.050201623218,Rphi1.011856245252;n9 bestR2.006290758767,global Rphi.429682791149 unchanged; no LP vertices sampled; Phase33 G3 local rigorous n9 interval RJ+G3∈[.006262318627346,.006262716117766]>0,c3≥.00069581318 not uniform. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2/Rphi positive tested incl n6/n21/G;n6/n9/n21 minima unchanged;no LP vertices;G3 local rigorous only;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; no asymptotic Theta claim; no complete proof
**Proof gaps:** theta-tightness/all-n rate open;no LP vertex evidence;no uniform R2/Rphi proof;noΘ
**Prior art:** Phase9/13 alpha/entropy
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE40_SYNTHESIS.md

## P41-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: Fourier face P6/projector tensor/rank/nonnegative LP,HigHS vertex normal cones,Chebyshev/collision R2/Rphi standard;internal Phase41;no external prior hit.
- `hygiene`: Root E/S absent poll. No pycache phase41 at poll;no npy from me;no Pod T. w5 audit full P6 W6 85,766,121 nnz~0.686GB CSR,117649 constraints/vars; w4 setup says full HiGHS not run no wall/mem before deadline; w1/w2 outputs empty at w5 audit, scripts only. Pod S w5 early passfalse; Pod S w1 LP_setup scripts only;Pod S w4 local scans baseline;Pod S w3 vertex theory. Value/ordering flags: lead baseline .030747107975/.296847404346 mixes K* R2 with different-orbit Rphi-min; n6 R2-min orbit Rphi reported .312163109 (Pod S w3 ordering) vs .327422050 (Phase34/Pod E ordering) vs Pod S w4 Rphimin_scan baseline R2.17195478995,Rphi.296847404341; these are order-dependent/orbit-specific, cannot pair minima as one crystal. Pod S w3 lead K6 RJ listed−.0208225701 conflicts earlier Pod E lead RJ+.1056487669 — flag. n6 Rphi-min R2 reported .047651994 (w3) vs .17195478995 (w4 ordering) — order-dependent; flag. No new LP values.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w4 LP not run;w1/w2 no outputs;w5 early
- n6 value pairing/order conflicts flagged;no LP vertex evidence;no drop/counterexample;no proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase41.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof and NO R2/Rphi counterexample for Theta(C7); corridor unchanged3.258840745<=Theta(C7)<=3.317667207; Theta(C7) open. P6 full n6 face verified: vars7^6=117649; W(u1) rank5 eigen [2.1099162641747427,1.6920214716300959,.753020396282533,~0,0,.7530203962825327,1.6920214716300959]; W^{\u22976} rank5^6=15625,affine dim102024,BFS support\u226415625; sum p=1 implied; RHS theta^-6=.0007498995261957689. Full W tensor nnz85,766,121~0.686GB; reduced A=R^{\u22976} shape(15625,117649),nnz11,390,625 full row rank structural; uniform/K*/leadK feasible residuals~e\u221218..e\u221219. Pod E w5 independent verified; no LP vertices sampled. NO HiGHS random-objective LP vertex was solved/sampled by any worker at poll: Pod E w4 setup explicitly full sampling NOT run (85.8M nnz~0.686GB,no wall/memory before deadline,no vertices/no R2/Rphi at vertices); Pod E w1/w2 output dirs empty at w5 audit, scripts only; Pod S w5 early passfalse; Pod S w1 LP_setup scripts only; Pod S w4 local n6 coset/random q scans tested336/56 bestR2 baseline .02195543222542029 (orbit5 R2min),Rphimin_scan baseline R2.17195478995/Rphi.296847404341,Kstar baseline .03074710797495; no lower; no LP vertices. Thus no vertex optimality/status/support/residual data,no new vertex R2/Rphi,no drop below n6 min .021955432225/.296847404346,no R2/Rphi\u22640,no counterexample,no proof. Known n6 crystals ARE vertices of full P6 (Pod S w3): W6 zero eigen frequencies coordinates\u00b13;P6={0,\u00b11,\u00b12}^6 excludes\u00b13\u21d2\u03bb\u22600 onP6; all7 n6 hitting orbit reps checked K+P6=F7^6 (cosets_hit2401/2401); q supported H=Kperp with W6q=0 \u21d2 qhat invariant under K; every nonzero K-coset intersects P6\u21d2qhat=0 on all nonzero cosets and0; q=0; W6 restricted H injective\u21d2uniform crystal support2401 extreme point/full P6 vertex. Conditional on7-orbit exhaustiveness/numeric K+P6; plausible valid. Generic vertex support15625 vs crystal2401 degenerate; random objective mostly generic; no vertex R2/Rphi samples/minimization proof. Value/order flags: lead baseline .030747107975/.296847404346 MIXES K* R2 .030747107975,Rphi.328194578473,RJ\u2212.02039811996,D11 with different-orbit Rphi-min .296847404346; n6 R2min orbit .021955432225 Rphi reported .312163109 (Pod S w3 ordering) vs .327422050 (Phase34/Pod E),pod S w4 orbit5 baseline .327422050; n6 Rphi-min R2 reported .047651994 (w3) vs .17195478995 (w4 ordering) \u2014 order-dependent; lead K6 RJ\u2212.0208225701 (Pod S w3) conflicts earlier Pod E lead RJ+.1056487669\u2014flag. n21 min R2.050201623218/Rphi1.011856245252;n9 .006290758767/.429682791149 unchanged. No proof/no\u0398;alpha(C7^4) only108\u2264alpha\u2264112 Lean114 never108 upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots E/S absent poll;no pycache phase41.",
 "key_findings": [
  "P6 matrix verified:vars117649,rank15625=5^6,affine dim102024,BFS support\u226415625;sum p implied;reduced A=R^{\u22976}15625x117649,nnz11,390,625 full row rank;uniform/K*/lead feasible~e\u221218;full W6 85.8M nnz~0.686GB",
  "NO LP vertices sampled: w4 full HiGHS not run no wall/mem;w1/w2 dirs empty at w5 audit,scripts only;Pod S w5 early passfalse;Pod S w1 scripts;no vertex status/support/residual/R2/Rphi/drop",
  "n6 crystals vertices full P6 conditional proof: W6 zero eigen \u00b13;P6 excludes\u00b13;K+P6=F7^6 all7 reps cosets2401/2401;qhat invariant K\u21d2q=0;injectivity;generic vertices support15625;no min theorem",
  "value flags: lead .030747/.296847 mixes K* R2 with other-orbit Rphi min;Rphi-min R2 .047651994(w3) vs .17195478995(w4 order);R2min Rphi .312163109(w3 order) vs .327422050(Phase34/Pod E/w4 orbit5);lead K RJ discrepancy\u2212.0208225701 vs +.1056487669",
  "Pod S w4 local coset336/56 scans no lower;n6/n9/n21 minima unchanged;no Pycache phase41;no proof/counterexample;no\u0398;alphaC74 only[108,112]never108 upper"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase41.txt"
 ]
}
```
