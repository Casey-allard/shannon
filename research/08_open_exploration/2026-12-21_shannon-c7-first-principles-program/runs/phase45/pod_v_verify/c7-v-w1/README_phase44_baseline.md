# c7-v-w1 — Phase-44 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 44 (goal round 43), shared
task-202, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase44/pod_v_verify/c7-v-w1/`; phase0–43 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase43_baseline.md`, `submission_phase43_baseline.md`; phase43 hash
baseline `outputs/phase43_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no non-product R2 equal/lower
violation of the semigroup predictions found.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114).

**Verified finite facts:** known n12/n15/n18/n21 **R2 minima are literal
tensor products** of n6 R2-min a=.021955432225420513 and n9best
b=.006290758767103277: 2a=.043910864450841025, a+b=.028246190992523346,
2b=.012581517534205666, 2a+b=.05020162321794386, matching saved known R2 to
~e−13. Flattening rank1, MI0, product residual0, support rectangle equality,
rankK sums verified independently (E w5 PTC PASS). Product Rphi additive
values .6548441003899672,.8438536249839899,1.0328631495780125,
1.1712756751789735 — **but prior tested global Rphi minima at same n are
lower non-product/sheared crystals .573899143626,.726389806580,
.909595504277,1.011856245252** (all positive, far above n9/n3 minima).
**n9 best b is indecomposable/sheared, not product a+h; n3 H/n6 K*/n9
baseline indecomposable over all bipartitions; larger-n minimizers can be
new entangled atoms; tensor factorization is sufficient not necessary for
optimality. No KKT/block-factorization proof.** No non-product violation;
no all-n proof.

Own `scripts/audit_semigroup_phase44.py` → `outputs/semigroup_phase44_audit.json`.

## 1. Definitions / formulas

- Literal tensor product across cut A|B for uniform p on H=K⊥ iff support H
  is rectangle H_A×H_B iff K=K_A⊕K_B block diagonal. Reshape p to M
  (7^{|A|}×7^{|B|}); product iff rank M=1 (one nonzero singular value), MI
  =H(p_A)+H(p_B)−H(p)=0, product residual max|M−m_A⊗m_B|=0, support indicator
  rectangle. General uniform coset: I=(rankK_A+rankK_B−dimK)ln7≥0; equality
  iff K direct sum of its projections under partition.
- For literal product with contiguous blocks: sequential C_i concatenate;
  R2=ΣE[−lnC_i]−target, Rphi=ΣEφ(C_i)−target, RJ=Σ−lnE[C_i]−target,
  Rfull=−lnCfull−target, Ea=ΣEa_i, target=Ea ln1/u, Cfull=Cfull,A*Cfull,B,
  H−L additive. R2/Rphi/RJ/C_i order-dependent; factor induced order matters
  (n12 order-min K*² vs canonical K*²). Tensor additivity is for the chosen
  tensor product/partition, not a theorem all minimizers factor.
- **Contiguous prefix splits can mislead:** known n12 order-min K*² product
  partition is noncontiguous in saved order (E w2 block0 positions
  [3,5,6,7,8,11],block1 [0,1,2,4,9,10]); contiguous prefix splits there
  look non-product, but correct noncontiguous partition rank1/MI0. Alternative
  contiguous n6min² product achieves same R2 2a. Not a non-product violation.

## 2. Semigroup values verified (E w5 independent PTC PASS)

a=n6 R2min .021955432225420513,Rphi .3274220501949836; b=n9best
.006290758767103277,Rphi .5164315747890067. Predictions R2: n12 2a
**.043910864450841025**, n15 a+b **.028246190992523346**, n18 2b
**.012581517534205666**, n21 2a+b **.05020162321794386**. Rphi sums:
**.6548441003899672,.8438536249839899,1.0328631495780125,1.1712756751789735**.

E w5 constructions: n12 blocks[6,6],rankK4=sum4,top sv .00041649312786339=
1/2401,other sv0,MI0,resid0,support rectangle true,R2 .043910864450841025
(known .043910864451,diff1.59e−13),Rphi .6548441003899672; n15 blocks
[6,9],rankK5=sum2+3,top sv5.94990182662e−05=1/16807,others0,MI0,resid0,
R2 .028246190992523346(diff4.77e−13),Rphi .8438536249839899; n18 blocks
[9,9],rankK6=sum3+3,top sv8.49985975231e−06=1/117649,others0,MI0,resid0,
R2 .012581517534205666(diff2.06e−13),Rphi1.0328631495780125; n21 blocks
[6,6,9],rankK7=sum2+2+3,top sv1.21426567890e−06=1/823543,others0,MI0,resid0,
R2 .05020162321794386(diff5.61e−14),Rphi1.1712756751789735. E w5 status PASS
checks semigroup.direct_sums_flattening/audit inventory/audit member claims
all true.

Pod S w1 validation Kstar⊕Kstar order-min perm
[6,9,7,0,8,3,4,5,2,11,10,1]: R2 .04391086445084058,Rphi .6548441003899672,
RJ .00535476391235834,Rfull .09634222216; canonical block order R2
.061494215949904,Rphi .65638916,RJ−.04079624. Order effect genuine; n12
bestR2 equals 2a with per-block order-min K* orbit (same n6 R2min orbit).

**Rphi caveat:** product Rphi additive values match factor sums for these
literal products, but prior tested global Rphi minima at same n are lower
non-product/sheared crystals: n12 .573899143626,n15 .726389806580,n18
.909595504277,n21 1.011856245252 (all positive/far above n9 .429682791149 and
n3 H .152490662). Semigroup matches known R2 minima and product Rphi; it
does NOT predict global Rphi minima.

## 3. Indecomposability / shear lesson / proof status

Pod S w3: n3 H (dimK1), n6 K* (dimK2), n9 baseline (dimK3) indecomposable
over all coordinate bipartitions. Block MI: n3 H 1|2 ln7; n6 Kstar3|3 2ln7;
n9baseline6|3 2ln7,1|8 ln7. n12 K*²,n15 K*×K9,n18 K9²,n21 n12×n9 have MI0
for stated block partitions. **n9 b comes from sheared K6base+L, not product
of n6 and H:** n9 split base R2 .04403495, split with H .125286, a+h=.103206,
shear best b=.006290758767 — new entangled atom far below product components.
Once b treated as atom, products match semigroup. E w3 KKT: **no proof
optimality forces product**; P_n linear face has many non-product vertices/
minimizers (n9 shear,H n3,random); nonlinear R2/Rphi derivatives involve all
prefix conditionals and do not decouple unless p product; no block-
factorization theorem; non-product equal/lower candidate not excluded.
Missing proof: block-factorization/KKT rigidity.

## 4. Non-product searches — no violation/counterexample

- **Pod S w2 n15:** direct base D429 R2 .028246190992527342,Rphi
  .8438536249769721,RJ−.0323914854431,Rfull.0513468959473. **ALL2401 rank-1
  shears s∈F7^4 of n12bestR2** tested14.2s,D363–699: best R2
  .12261103992859734 at s[2,5,0,0] (Rphi .844578598402,RJ.056401997389,
  Rfull.038621795066,D429); best Rphi .8062623936032183 at s[6,4,0,5]
  (R2 .213208662111,RJ.144281900355,Rfull−.128665893434,D513); best Rfull
  −.330750390475 at s[3,6,4,1],D699. Direct coordinate single-swap scan106:
  bestR2 identity .028246190992527342,bestRphi .7962926500708414 at perm
  [0,1,11,3,4,5,6,7,8,9,10,2,12,13,14] with R2 .245204613428.
  no_drop_below_semigroup True,no_nonpositive True; witnesses rank5 hitting
  bad0. No R2 below a+b; best shear Rphi .80626 <.84385 product Rphi but >
  prior n15 bestRphi .7263898; no new minimum; no R2/Rphi≤0. Coverage:
  family(a) ALL2401, order swaps106, family(b) block triangular offdiagonal
  twists not attempted,(c) other direct variants not,(d) only swaps,0 mixtures.
- **Pod S w1 n12 shears:** 343 probes each: n9bestR2 scan bestR2
  .04967530089528038 at s[0,1,3] (Rphi .656772267922,RJ−.001812738626,
  Rfull−.1084159555,D117–169),bestRphi .616756646360 at s[1,6,6];
  n9bestRphi scan bestR2 .278329658 at s[1,4,5],bestRphi .582173454103 at
  s[0,0,0]; n9orbit6split bestR2 .352755895 at s[0,0,0],bestRphi .625667455
  at s[0,0,2]. No R2 below 2a .043910864451; Rphi .582173454 > prior n12
  bestRphi .573899143626; no ≤0. No non-product violation.
- **Pod S w4 n18 twist:**341 twists around n18 n6³-like baseline D1331,R2
  .06586629667626376,Rphi .982266150584949,RJ−.00621415143106141,Rfull
  .14451333323564075; bestR2 and bestRphi both baseline; lower_direct_n18
  False,negative False. Baseline above n18 product min 2b .012581517534; no
  non-product drop below baseline or 2b; no negative.
- **Pod S w4 n21 twist:**5 records around n21 product basis D4719,R2
  .05020162321795407,Rphi1.1712756751789914,RJ−.015467806187726,Rfull
  .099518007025888; best_R2 and best_Rphi both meta=baseline with phi zeros.
  **lower_direct_n21 True is a rounding/flag artifact:** best is exactly the
  direct product baseline and differs from rounded known .050201623218 by
  ~4.6e−14; NOT a non-product improvement/counterexample. negative False.
- No non-product R2 equal/lower violation found; known n12/n15/n18/n21 R2
  minima all literal products; no R2/Rphi≤0.

## 5. Verdict / carried

Verified finite tensor-factorization/semigroup matches for R2 minima and
product Rphi; no proof all minimizers factor; no non-product violation/
counterexample; no R2/Rphi≤0; semigroup Rphi additive but global Rphi minima
are lower non-product values positive/far above n9/n3 minima; n21 lower flag
is rounding artifact; no all-n proof; no Θ bound; corridor unchanged.

Carried: no R2≤0/Rφ≤0 counterexample; n9 global R2+.006290758767,Rφ
+.429682791149; n15 bestR2 .028246190992524234 (product a+b), bestRφ
+.726389806580 (non-product); n15 E w2 R2neg0 min+.037037866742,Rφneg0
min+.808879819899,RJneg2,Rfullneg263; n12 bestR2 .043910864451 (product 2a),
bestRφ .573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0; n18 exact P18
K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L1.7642078122227147;
E w2 n18 minR2+.012581517534207 n9best²(product),minRφ+.984583735418306
n6K*³; synthesis Pod S split n18 Rφ min+.909595504277 (non-product),
R2.364658131. n21 exact P21 own-verified three baselines K823543/all823542
hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453,m=θ^-21,H−L2.058242447593166;
overall n21 minR2+.0502016232179465 product(n12bestR2⊕n9bestR2),minRφ
+1.0118562452519209 non-product(n9rphi2_line). Phase43 P5 structural
product vertices verified (min H×p2 R2 .392719957157/Rφ .584176013899; p1^5
1.319815131/1.63978466); invalid w1 product_vertex/npy artifact discarded
(A-resid .0137,m .04405 vs θ^-5); no P5 LP vertex; PodS w4 1360 lines best
R2 1.286922578/Rφ1.486162931; no drop. Phase42 P4 vertices corrected saved
gaussian/sparse R2 .948095/.904328,Rφ1.160974/1.118162; E w4 raw .215/.412
falsified missing u in D1; no P5 vertex. Phase41 P6 formulation verified no
P6 LP vertex; known n6 values corrected; Phase40 general n21 local
improvements vs seed only; Phase39 covering expected uncovered703.0674689;
Phase38 M≥3 mixtures positive/far above n9; phase33 late rigorous G3 interval
cert n9 baseline R2≥.006262318627345616>0 local only; Phase32–26 findings
carried; α(C7⁴)=108 never upper; no new proof/new Θ bound; corridor unchanged.

## Receipts

`outputs/selftest_phase44.json`, `outputs/phase44_claim_audit.json`,
`outputs/semigroup_phase44_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.
