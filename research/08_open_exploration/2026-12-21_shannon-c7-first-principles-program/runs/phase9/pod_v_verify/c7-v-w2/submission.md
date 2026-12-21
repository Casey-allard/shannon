# c7-v-w2 — Phase 9 submission: Pod E entropy-floor new mechanisms audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-95; tree-6be26c8968d658d3). **Target:** `runs/phase9/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No proof of entropy-gap `H(p)≥(17/16)L_n`, collision/norm/H2 forms, `H≥(2/3)n ln7`, or ANY positive linear gap `H≥L_n+c n` (c>0) for all window global minimizers; no certified-global counterexample; no unconditional Θ(C7) bound; corridor unchanged.** Root PHASE9_RESULTS/LEDGER/BLOCKER/POD_REPORT honestly say UNPROVED/no counterexample; one repeated p1 E2-threshold arithmetic error must be fixed.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P9-ENTROPY-GAP-AND-POSITIVE-C-UNPROVED | no proof H≥17/16L, H2/collision/norm, H≥2/3 nln7, any H≥L_n+c n c>0; no counterexample | **CONDITIONAL/OPEN** |
| P9-SECOND-MOMENT-PZ-MECHANISM | qx≤1−μ²/E2 passes 16/16 with actual E2; sufficient E2 lemma unproved; p1 threshold .054809 bug | **VALID_FRAGMENT** |
| P9-VERTEX-RANK-AND-SUPPORT-CORRECTION | vertex rank criterion numeric; H≤lnT invalidates support-count route; cap-defect; box kernel lower norm only | **VALID_FRAGMENT** |
| P9-CANDIDATE-C-TABLE-AND-SEARCHES | 28 window candidates c>0 min .0980115451; H-support only uniform; vertex lists incomplete; no violation | **VALID_FRAGMENT/negative** |
| P9-PRIOR-AND-GLOBAL-STATUS | phase7 conditional bounds/linear K⊥/phase6 refutations/phase8 reductions; K1 gap .000491897; global open | **PRIOR_ART** |
| P9-ROOT-DOCS-AUDIT | root honest unproved/no counterexample; p1 exception claim is w1 bisection bug | **VALID_FRAGMENT** |

## 2. Verified details
- **Support route correction:** H≤lnT; T≥7^{2n/3} yields upper not lower entropy bound. p1 H1.527638<ln5=1.609438; p2 2.846534<ln21=3.044522; only uniform H n3 H=ln49. T=49+cap p_x≤m allows H≈3.607123<(2/3)3ln7=3.891820. Weight/entropy control essential.
- **Vertex criterion:** P_n ⇔ Fourier vanishes B^n\{0}, |B|=5; vertex iff rank(E_S)=T ⇔ rank(V_S)=T−1 with unique positive nullvector, T≤5^n. Numeric SVD verified p1(T5), nonlinear p2(T21,rankE21/V20), p1⊗p2(T105), p1^3(T125), H(T49,rankE49/V48); uniform rank-deficient. Box identity `<p,K_B^{⊗n}p>=1`, K_B PSD max eig5^n gives only lower norm bound ||p||²≥5^{-n}.
- **Second-moment:** PZ qx=Pr(a=0)≤1−μ²/E2; trivial E2≤nμ recovers 1−Λ (fails target at n3 s=.56,.58,.6,S62,S65; 11/16 pass). Actual E2: PZ/LP pass 16/16 (H .74525; Hdef .69832; S62 .75880/.75543; S65 .74845/.74504; p* .74713/.71570; S20 .77863/.75330; p1 .76589; p2 .72860/.69534; p1⊗p2 .60121/.55208; n4 p2⊗p2 .63750/.59649). Sufficient E2≤E²/(1−m^{1/16}) (PZ) or LP E2_max unproved; no universal improved E2/Var bound; Var/univ=1 at H/Hdef; PZ strong floor passes13/16 fails p*,S62,S65 as bound.
- **p1 threshold bug:** w1 second_moment_thresholds p1 E2_threshold=.054809 < actual .234113; wrong. n=1 a∈{0,1} ⇒ a²=a ⇒ E2=E=nE=.234113; correct E2_max=.234113 (E²/(1−target)=.759>actual); PZ qx=.765887≤.927786. No exception; root/LEDGER P2/BLOCKER §2 sentences “p1 u1 exception” wrong. All other tested points actual E2 below thresholds.
- **Candidates/search:** w4 28 window candidates c=Δ>0 min .0980115451 at u1 H/H×H; next Hdef non-global .11969069; S62 .13967877; S65 .14999845; p* .16279020; n2 S20/n4 S20² .18153518; outside s=.95 .069888612,s=.70 .070726858,s=1 0. Thresholds c(β)=βlnθ: 1/16 .074953867,.03125 .037476934,.05 .059963094,.005 .005996309,.09 .107933569,β0 .098011545,1/8 .149907735. S62 c=.139679<.149908 yet ratio .127298>1/8 (sufficient not necessary). H-support rank49/nullity0 only uniform. n2 FISTA best m .0908673→.09325707 margins positive; u1 mixtures no violation; w2 vertex enumeration 825 n2/470 n3 misses p2/H nonexhaustive; w5 PASS 5/5.
- **Prior:** conditional Θ bounds unchanged; linear K⊥ k≤n/3 ratio≥.081726557, direct sums .093411; phase6 u1 global counterexample ratio .093411<1/8, all-KKT/SOCS refuted; phase5 stationary theorem; K1 gap .000491897; p*,n2 s<1,n4 open; no unconditional Θ; EOH out of scope.

Deliverables: README.md, submission.json, submission.md, scripts/60,95+carried, outputs/pod_e_poll.log, pod_e_snapshot_final.json. All runs pinned.
