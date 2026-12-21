# c7-v-w2 — Phase 20 submission: c_cap retracted; finite Bellman LP equals harmonic target; no uniform proof/SOS cert

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-131; tree-6be26c8968d658d3). **Target:** `runs/phase20/pod_e_entropy/` (Pod A absent). **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Phase-20 c_cap=.01914983 was spurious (w2 double-counted p_y): corrected mixture C_full=.199885639488,target=1.206808258269,R_full=.403201620267,R_full/6=.0672002700>c_H=.027083737, R_rep=.502365052926; roots at cH A=.711868/B=.786078; **c_cap retracted; cH restored; H/H×H remain tightest tested per-coordinate**. Finite-DAG Bellman equivalence valid: W_A/W_B harmonic, V=W/ρ^{n−i} gives TV=ρ³V exact, root=Eproduct/ρ^n=exp(−R+nc); min root over super-solutions terminal≥1=harmonic; normalized root≤1 iff R≥cn; arbitrary-V LP equivalent target. w1 LP current roots=harmonic all≤1 at cH; H/H×H=1; no strict V/ρ, no p-independent low-degree V, no actual SOS/Handelman/poly cert; no cycle/negative; no uniform proof; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P20-CCAP-SPURIOUS-MIXTURE-CORRECTED | ccap .01914983/Rfull .114899 wrong from double p_y; correct .4032016203/.06720027>cH; ccap retracted | **REFUTED** spurious cap; corrected |
| P20-FINITE-DAG-BELLMAN-EQUIVALENCE-VALID | W harmonic, scaled V exact, min root=harmonic, root≤1 iff R≥cn; LP→harmonic; no SOS/Handelman cert | **VALID** equivalence/LP |
| P20-LP-POTENTIAL-NUMERICS-POSITIVE | cH roots all≤1, H/H×H=1, Hdef .918,p1 .837,p2 .819/.813,p1⊗p2 .686/.681,S62 .859/.852,S65 .843/.837,p* .863/.855,mixture .712/.786; V=1 pointwise fails | **VALID_FRAGMENT** per-point |
| P20-NO-UNIFORM-CONTRACTION-SOS-CERT-OPEN | no uniform R_full/Rrep≥cH n; no strict V/ρ; no SOS/Handelman cert; no cycle/negative; conditional only | **CONDITIONAL/OPEN** |
| P20-ROOT-DOCS-AUDIT-ARTIFACTS | roots corrected honest; residual stale w2 01 mix=H1,H1/cap_old and w1 initial LP sign bug overwritten; circular rhetorical; no SOS cert | **VALID_FRAGMENT** |
| P20-PRIOR-NO-SOLUTION-THETA | prior phase19/18/16/15/14/CE/Fourier/alpha/K1 unchanged; no Θ proof | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt241: mixture p=.8H×H+.2H2×H2 support4753,overlap49; m=.0007498995262,pWp same; μ=2.0493885101,Λ=.3415647517,target=1.2068082583; **C_full=.199885639488,R_full=.403201620267,Rfull/6=.0672002700>cH=.027083737**; Rfull−6cH=.240699; roots at cH B=.7860780446,A=.7118681048. Pure H×H Cfull .3455643103. Bug formula Cbug=.26667962529,Rbug=.11489898806 matches old w2 exactly.
- w5 corrected report: true_R_full .403201620267,true_c_cap .06720027,lead_c_cap_retracted .01914983; corrected mixture rootB .786078,rootA .711868; w2 02 R_rep .502365052926; rootH root1; w3/w4 corrected. λ-grid endpoints .16250242 min; interior .26063433/.40320162/.56579822/.70302832/.75822127; no lower cap.
- Equivalence: W_A/W_B harmonic; V=W/ρ^{n−i} ⇒TV=ρ³V; terminal1; root product/ρ^n; super-solution iteration Eproduct·Vterm≤ρ^n Vroot; root≤1⇒R≥cn; min root=harmonic; arbitrary-V LP equivalent target. Current w1 bellman_lp LP min roots harmonic diff≤6e−15 slack≤2.2e−15; roots at cH: H/HxH 1; Hdef .918173; uniform .131395; p1 .837013;p1² .700590;p2 .819230/.813225;S20 .861070/.855459;p1³ .586403;p1⊗p2 .685706/.680680;S62 .859173/.851871;S65 .843443/.836747;p* .863316/.854621;p2² .671137/.661335;S20² .741442/.731810;p1⁴ .490826;corrected mixture .711868/.786078. w5 PASS4/4.
- Nonconstant VA(x)=M0/ρ³,VB=Cx/ρ³; ranges H[1,1],Hdef[.91817,.91817],p1³[.07954,1.64022],p1⊗p2 A[.13215,1.35870]/B[.12406,1.35545],S62 A[.31998,1.40364]/B[.27252,1.40364],S65 A[.26852,1.41870]/B[.24466,1.41870],p* A[.16255,1.32299]/B[.14732,1.32299]. Individual V>1 while weighted root≤1; V=1 fails pointwise p1⁴/p1⁶ future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022; harmonic V equality.
- No strict V/ρ; no SOS/Handelman/polynomial cert; no polynomial duality proof; "circular" rhetorical/equivalent not logical circularity. No uniform proof; no cycle/negative; corrected all R_full/R_rep positive; H/H×H root1 saturation cH natural cap; c>cH makes H root>1. Conditional only uniform R_full/Rrep≥cH n⇒H−L≥cH n⇒TRMI(cH/lnθ)>0⇒conditional Θ<θ via phase7; β=.022583; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root corrected honest; residual old w2 01 output/script buggy (TM=Tmat(H1,H1,.8), ccap_old .0191498317, mix mislabeled H×H), corrected 02 supersedes; w1 initial LP sign bug min_root0 overwritten current harmonic; R_rep mixture via w2 not independently recomputed; rounded cH root1.000000009 rounding only; Pod A absent/Pod S empty. Prior phase19 V=1 false/canonical; phase18 R_full valid/RJ valid positive tested min H .08125121; phase16 E Z identity false actual Rrep positive tested; phase15 support refuted global H×H; phase14 Rφ/R2; CE/FW refuted; finite alpha closures; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/240,250+carried, outputs/241 receipt,poll log,pod_e snapshot. All runs pinned.
