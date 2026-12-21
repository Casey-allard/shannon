# c7-v-w3 — Phase-22 independent adversarial audit: all8 structured P6 hyperplane margins verified positive; no Q<0; SLSQP negatives infeasible; no Theta proof

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-136`.
**Write scope:** `runs/phase22/pod_v_verify/c7-v-w3/` only (phase0–21 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** Phase22 dirs pod_s_spectral,pod_e_entropy,pod_v_verify; pod_l_lower ABSENT. Pod S root PHASE22_RESULTS/README absent at close—worker outputs/READMEs only. Pod E R_J work not audited here.

## Structured P6 hyperplanes — 8 patterns independently verified positive
p_K uniform K^⊥ in P6 iff every nonzero multiple of k hits {±3}; line coords cover magnitude classes1,2,3; 8 patterns. My independent direct D6 enumeration (729 vectors) reproduces w4 C,T,Rfull,L to<1e−11; all Z=12.6035613368:
(0,1,1,4) C.019247093,T1.768964281,R2.181430984,L.087658387;
(0,1,2,3) .017977561,1.842299693,2.176331242,L.017458537;
(0,1,3,2) .018173055,1.821950651,2.185864634,L.037324736;
(0,2,2,2)p_outer .017538289,1.858618357,2.184750498,L.002224811(min/tie H);
(1,1,1,3) .020429621,1.735528686,2.155240712,L.118173304;
(1,1,2,2) .019403867,1.812894476,2.129388435,L.043340982;
(2,1,1,2) .022734471,1.673486140,2.110386811,L.174523201;
(3,1,1,1)product .028116585,1.379346226,2.192049443,L.455370065.
All L>0; min p_outer .002224811 tie H; worst other .0174585. w2 19608 lines→29 signed orbits→8 allowed, all positive. Q(H) w4C0=.00222473747/w3C0=.00222476113>0. Finite family only/no global proof.

## Broader searches — no feasible Q<0/below H
- w1 134 LP vertices min L=.002224737470 at H support49,max.556906,min support49;100 mixtures minH;60 H rays min.002429727(t1e−4)>H; SLSQP best H .002224737436 pmin−1.12e−13 tolerance; strict feasible vertices≥.002224737470.
- SLSQP giant negative runs vertex0/5/8/9/mix4 L−5.96e26,−7.09e31,−2.46e14,−4.43e12,−6282 have status4/8,pmin hugely negative (−126,712,102;−4,671,790,183;−4619.5;−1200;−2.29) and huge entries—infeasible filtered, negative_found False; not counterexamples.
- w2 ray H×H→p_outer t.001..1 L .150687,.151492,.154239,.088448,.002224811 positive;780 products all positive minL .039891621 uniform×uniform.
- w2 K mixtures: pK L.0174585,Rfull2.1763312,RJ2.1476924; mix.1 L.1741663,Rfull.2560529,RJ.3996142; mix.5 L.1315284,Rfull1.1361333,RJ1.4341577 positive.
- w3 56 coset vectors min/maxQ .002224761133 H-like;n6 products .150591719;40 random LP support125 minQ .405652633;5 reweighted minQ .380595123;200 mixtures minQ .05629744>H; known all positive. No Q<0/below H; samples only/no global proof/SOS cert.

## R_J limited
Only w2 K mixtures R_J: pK 2.1476924,mix.1 .3996142,mix.5 1.4341577 positive; no negative/proof in Pod S; Pod E not audited.

## Deliverables
- `submission.json` —3 candidates,5 errata.
- `submission.md` — full report.
- `scripts/` — audit_p22_receipts.py, build_submission.py, inherited receipts.
- `outputs/` — audit_p22_receipts.{json,out}, phase22_pods_poll.log.

**Bottom line:** All8 structured P6 hyperplane patterns independently verified by direct D6 enumeration; all C,T,Rfull,L positive; p_outer .002224811 tie H. w1/w2/w3 multistart/rays/products/extremes no feasible Q<0/below H; giant negative SLSQP values are infeasible status4/8 outliers filtered. R_J limited values positive only. Pod S root absent close; Pod L absent; no global proof/SOS/counterexample; no Θ(C7) proof; corridor unchanged.
