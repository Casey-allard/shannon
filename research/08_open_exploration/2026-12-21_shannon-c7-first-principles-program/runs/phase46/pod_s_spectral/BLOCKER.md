# Pod S — Phase 46 BLOCKER/HEADLINE (task-207, tree-6be26c8968d658d3)

# NUMERICAL R2<0 COUNTEREXAMPLE AT n12 — independently CONFIRMED by w2,w1,lead,w5.
**Witness K12 (4×12 over F7):**
```
[[4,5,0,5,2,1,0,3,4,4,0,1],
 [5,3,4,5,5,6,0,3,1,2,0,5],
 [0,0,0,0,0,0,0,2,3,2,0,1],
 [0,0,0,0,0,0,3,0,0,1,2,5]]
```
Derived from Phase45 D171 record by coordinate swap columns6↔11. rank4;
hitting all2400 nonzero bad0; D=K⊥∩{0,±1}^12 size171,Z3.241831803464918;
Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863438;
EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,
.814984285,.814480015,1,1,1,1]; Elog2.339236165694; **R2=−.09165432488814851
(w2; direct3^12 enumeration −.0916543248881605; lead −.0916543248881605;
w1 −.09165432488815961; w5 −.09165432488815961).** Rphi=.63118416676578>0;
RJ=−.15422032613440972; Rfull=−.20070418698672654. **R2≤0 relaxation
refuted numerically at n12; Rphi remains positive; H−L12=1.17613854148181>0
remains positive. R2 negativity arises from EC levels .814984/.814480 whose
−ln C contributions lie below target (Elog2.339236<target2.430890).**
w5 semi-audit final **pass:true,audit_complete:true**: independently confirmed
rank4/hitting2400/D171/R2/Rphi/RJ/Rfull/H−L12 positive. Float64 only; no
exact rational/interval certificate; finite-n numerical counterexample does
not alter certified corridor; no finite-only Θ claim.

**Other negative points:** w1 exhaustive single edits288/82 valid from D171:
best R2 edit[3,7]=5 (row3 col8 0→5) → R2−.01231490227476506,Rphi.658238108061,
RJ−.053207557049,Rfull−.096185111771,D149,Ea3.931516899692,target2.315123286149;
w4 independently revalidated −.012314902274765505. w4 random3000 perms+2500
swap hillclimb: best R2 **−.025739337031672527** at perm
[0,1,3,4,9,11,6,7,8,5,10,2],Rphi.6134937233564277,RJ−.09247457572033069,
D171; dense D12 revalidation; K rows [[4,5,5,2,4,0,1,3,4,1,0,0],
[5,3,5,5,2,0,5,3,1,6,0,4],[0,0,0,0,2,0,1,2,3,0,0,0],
[0,0,0,0,1,3,5,0,0,0,2,0]]. w2 swap search132 evals negative at swap6↔11;
best Rphi from swap search .5957880380859777 at K with R2.08227631644,D171;
w4 best Rphi permutation .592597002804; both still above known n12 best Rphi
.573899143626. **No Rphi≤0; no drop below Rphi target .573899 found.**

**Coverage/open:** other K9 bestgap mutations×all343 shears not fully scanned
(w2 focused D171 local moves where negative appeared); w1 local hillclimb03
maybe pending; direct shear scan w4 all343 plain K9-shaped shears best R2
.019390791170 (D171 record's extra row3 edit outside plain shear family);
w1/w2/w3/w4 docs present; w3 independently confirmed secondary negative R2−.0123149022747651 via own direct3^12+p36.stats. Numerical negative R2 counterexample
requires exact/high-precision confirmation; no all-n proof; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only Θ.
