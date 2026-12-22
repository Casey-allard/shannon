# c7-v-w2 — Phase 28 submission: n9 scan no R2/Rφ≤0; R_J/Rfull negative; D-trie minima verified; only R2/Rφ live targets

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-154; tree-6be26c8968d658d3). **Target:** `runs/phase28/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** w2 n9 scan 5064 hitting 3D subspaces: R2≤0 0,Rφ≤0 0; R_J≤0 5 (min −.000315682 greedy3113); R_full≤0 3604 (min −.077177145 greedy1); min R2 +.01686774718, min Rφ +.43268273728. My D-trie receipt500 reproduces greedy3113/430/1: greedy3113 R2 .01686774718,Rφ .519132699,R_J−.000315682,Rfull .003175785; greedy430 R2 .187077158,Rφ .432682737; greedy1 R2 .424640251,Rφ .68041499,R_J .309302,Rfull−.077177145; H−L=.882103906>0. D-trie valid; w1 direct sums positive; w3 24 indecomp/w4 12 positive; only R2/Rφ live; no R2/Rφ≤0; no uniform R2/Rφ proof; no H−L/TRMI counterexample; conditional only. w5 audit missing recorded honestly.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P28-W2-N9-MINIMUM-PLANES-INDEPENDENT-DTRIE | receipt500 reproduces greedy3113/430/1 minima; R2/Rφ positive,RJ/Rfull negative; H−L .882103906 | **VALID_FRAGMENT** |
| P28-N9-SCAN-5064-NO-R2-RPHI-NEGATIVE | 5064 scan: R2≤0 0,Rφ≤0 0,RJ≤0 5,Rfull≤0 3604; minR2 .01686774718,minRφ .432682737; finite | **VALID_FRAGMENT** |
| P28-DTRIE-THEORY-DIRECT-SUMS-VALID | D-trie translation invariance; w1 n6 K/K*+n9 direct sums positive; w3 24,w4 12 positive; H−L .882103906 | **VALID** |
| P28-R2-RPHI-ONLY-LIVE-TARGETS-CONDITIONAL | R_J/Rfull positivity dead P6/n9; R2/Rφ tested positive; no R2/Rφ≤0; no uniform proof/no H−L counterexample; conditional | **CONDITIONAL/OPEN** |
| P28-ROOT-DOCS-AUDIT-W5-MISSING | root honest; w5 missing recorded; wording 'u1 minimizer' nuance; finite nonexhaustive; receipt500 verifies minima | **VALID_FRAGMENT** |
| P28-PRIOR-NO-SOLUTION-THETA | phase27/26/25/24/23/22/21/20 etc prior unchanged; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt500 greedy_3113: hit true,D39,Z2.41597735261586,Ea2.80124395554572,target1.64954781503681,EC [.553639862,.817306367,.703422309,.832792290,1,.725074309,1,1,1],R_J−.000315681992689,R2 .016867747179987,Rφ .519132699344814,H−L .882103906111357. greedy430 R2 .187077158211,Rφ .432682737283,RJ .1378547386,Rfull .001273647007. greedy1 R2 .4246402506,Rφ .6804149899,RJ .3093023658,Rfull−.077177144824.
- w2 rows 5064: R2<=0 0,Rφ<=0 0,RJ<=0 5,Rfull<=0 3604; minR2 .01686774718,minRφ .43268273728,minRJ−.000315681993,minRfull−.077177144824. w1 trie_dp direct sums K6+L3 R2 .271504684115,Rφ .481310713513,RJ .18689998; K*+L3 .111998319064/.480685241426/.06085309; L3³ .243753633266/.457471988861; H−L .882103906111. w3 24 indecomp minR2 .15440066,minRφ .47068344,no violations; w4 12 planes R2 .2326–.4104,Rφ .5771–.6986 positive.
- D-trie: D=K⊥∩{0,±1}^n,W_d=u^wt,Z=sum,row K_x(x+d)=W_d/Z independent x; trie computes exact R2/Rφ/RJ/Rfull; uniform K⊥ P9 exact via hitting K⊂A9. R_J/Rfull positivity dead P6 (phase27) and n9 here; valid hierarchy preserved; H−L positive n9 .882103906,n6 .58806927; R2/Rφ positive tested only; no R2/Rφ≤0; no uniform R2/Rφ proof; no H−L/TRMI counterexample; conditional only β≈.02258; no unconditional Θ; K1 .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root honest; w5 outputs/scripts only README/submission/PTC missing recorded honestly; no independent w5 audit; receipt500 verifies min planes. Wording "u1 minimizer"=P9 KKT/face fixed point, not global min of R2/Rφ (R_J negative at greedy3113). Prior phase27 R_J/Rfull refuted P6, R2/Rφ positive; phase26 universal superadditivity false/arbitrary off-face R_J negative/w2 invalid; phase25 slicing false; phase24 B1 etc; phase23 exact p2; phase22 B2/K2; phase21 numeric Handelman; phase20 cH; alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/500/510+carried, outputs/500 receipt,poll log,pod_e snapshot. All runs pinned.
