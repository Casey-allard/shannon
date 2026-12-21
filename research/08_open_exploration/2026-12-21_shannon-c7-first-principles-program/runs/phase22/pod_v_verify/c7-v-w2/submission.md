# c7-v-w2 — Phase 22 submission: B2 valid mean-Taylor; variance K2 false for R_J; no negative R_J; no uniform proof

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-136; tree-6be26c8968d658d3). **Target:** `runs/phase22/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** New valid mean-Taylor **B2=Σ[z_i+z_i²/2]−target≤R_J**, z_i=1−E C_i, min H `.0470507426`, positive all tested; receipt280. **Variance K2=B2+½ΣVar(C_i)=T2^mom is valid for R2 only, NOT≤R_J**; exceeds R_J at p1 `.220217>.2049999`, p2 `.265648>.234697`, S62 `.250644>.210745`, p* `.301609>.252734`, etc (9/14 stored rows; 13/19 w5). No `R_J≤0`/below-H found; wider searches finite/nonexhaustive; min H `.0812512111`. w3 pointwise B2 fails deterministic-adjacent prefixes; no global KKT/potential proof; no counterexample; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P22-B2-VALID-MEAN-TAYLOR | B2=Σ[z+z²/2]−target≤R_J valid mean-only; min H .047050743; positive all tested; no uniform proof | **VALID** inequality |
| P22-VARIANCE-K2-NOT-RJ | K2=B2+½ΣVar=T2^mom valid R2 only; exceeds R_J p1/p2/S62/p*/etc; proposed R_J≥K2 FALSE | **REFUTED** variance-for-R_J claim |
| P22-NO-RJ-NEGATIVE-WIDER-SEARCH | w1 n1/n2/n3/products, w2 449 pts incl LP/deformed/n6 nonproduct, w4/w5 positive; min H; no negative/below-H; finite | **VALID_FRAGMENT** negative coverage |
| P22-ANALYTIC-OBSTRUCTION | pointwise B2 fails deterministic-adjacent; h(p)<0 p>.75187; H levels2,3; no KKT/potential; prefix sums empirical | **VALID_FRAGMENT** obstruction |
| P22-NO-UNIFORM-PROOF | no uniform R_J/B2≥cn; no global KKT/potential; no counterexample; conditional only | **CONDITIONAL/OPEN** |
| P22-ROOT-DOCS-AUDIT | root honest corrected; residual w5 boilerplate contradiction, w4 p1^6 R2 artifact, H unique T1 wording, JSON offset | **VALID_FRAGMENT** |
| P22-PRIOR-NO-SOLUTION-THETA | prior phase21 Handelman numeric only; cH stands; prior retractions/alpha/K1 unchanged | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt280: B2 min H .047050742587; H×H .094101485,Hdef .113497399,p1 .194528442,p2 .226114669,S62 .204982353,S65 .225525684,p* .249404615,S20 .189770421,p1³ .583585325,p1⊗p2 .420643111,uniform n1 .530124693,n3 1.590374078; B2≤RJ all checked. Linear T1 H −.037884,H×H −.075768; passes Hdef .004528,S62 .168173,p* .219403,p2 .181092,S20 .163242,uniform .981709; H quadratic mean-curvature .08495 flips. K2>RJ: p1 .220216874>.204999903;p2 .265648492>.234696531;p1² .440433749>.409999807;p1³ .660650623>.614999710;p1⊗p2 .485865366>.439696435;S62 .250643832>.210744610;S65 .273428018>.232441664;p* .301608929>.252733911;S20 .227882558>.193388709 (9/14 stored; w5 13/19 incl BranchA,p1⁴,p2²,p1²⊗p2). K2≤RJ only H/Hdef/uniforms/H×H.
- Wider: w1 current n2 p2 .2346965315 17 starts (verified best_p sum1,min0,Wp dev4.2e−16; transient old .094618 overwritten); n1 .2049999034;n3 H .0812512111; products H×H .16250242,p1⁴ .81999961,p2² .46939306,S20² .38677742,p1²⊗p2 .64469634,H³ .24375363,p1⁵1.02499952,p1⁶1.22999942,p2³.70408959,p1²⊗p2².87939287,H⊗p1 .28625111,H⊗p2 .31594774. w2 449 points any_R_J_le_0=false below_H=false min H; n6 nonproduct λ=.8 RJ .51496632 (/n.08582772),λ=.5 .74813596; other s Hdef .090034/.108056/.126851/.146385/.166621; n3 grid .431768/.280415/.252734; n2 grid min .19217031 at .6. w4 16 B2 positive; w5 19 independent positive.
- Analytic: h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s<0 p>.75187,h(1)=−.58886; H levels2,3 target .150012 each paid level1 z=.412153 term .497063 vs total target .450037; prefix sums .347,.197,.047 empirical; no KKT/coverage/support≤3 relation; missing global B2≥E[a]ln1/s+cn; no proof/counterexample.
- Conditional: R_J≥cn or B2≥cn⇒B2≤R_J≤H−L⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; H c=.027083737⇒β=.022583; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root corrected honest: B2 valid min H .04705; variance K2 only R2 not RJ (>RJ13/19); no negative/below H; w1 n2 p2 current; no uniform proof/no counterexample; conditional only; corridor unchanged; w5 PASS5/5. Residual: w5 boilerplate lines still contradict critical conclusion (says RJ_K≤RJ all rows, variance essential); w4 p1^6 R2 artifact1.2299994204=R_J should 1.5837781572 (K10≥1.58184; footnote doesn't explain; root doesn't use R2 p1^6; B2/RJ correct); root item4 H unique T1 negative vs H×H −.075768; JSON level index i=1,2 paid by i=0 vs actual2,3 paid by1; brief's variance inequality false corrected. Prior phase21 Handelman numeric only; phase20 Bellman equivalence/cH stands after ccap retraction; phase19 V=1 false; phase18 Rful valid/RJ valid; phase16 identity false actual Rrep positive; phase15 support refuted; phase14; CE/FW; finite alpha; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/290+carried, outputs/280 receipt,poll log,pod_e snapshot. All runs pinned.
