# c7-v-w5 (Phase 44) — direct-sum semigroup 2a,a+b,2b,2a+b verified (rank1/MI0); atoms n3H/n6K*/n9 indecomposable; n9 sheared b not product; nonproduct shears/twists/perms no R₂ violation/equal-R₂ (some Rφ improve vs naive product but not global best); no R₂/Rφ≤0; no product-forcing proof; no proof/Θ; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase44.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Direct-sum semigroup verified — literal tensor products rank1/MI0

- a=n6 R₂-min `.021955432225420513` (K rows v1=(2,5,5,1,0,4),
  v2=(4,1,5,5,6,1),D11); b=n9best `.006290758767102833` (D39).
- Block K=⊕K_i ⇒ K⊥=∏K_i⊥, uniform p=⊗uniform; verified values:
  - **n12 2a**, block[6,6], rankK4, K⊥ size2401²=5,764,801:
    **R₂=.043910864450841025, Rφ=.6548441003899672** (diff1.6e−13).
  - **n15 a+b**, block[6,9], rankK5, K⊥ size282,475,249:
    **R₂=.028246190992523346, Rφ=.8438536249839899** (diff4.8e−13).
  - **n18 2b**, block[9,9], rankK6, K⊥ size13,841,287,201:
    **R₂=.012581517534205666, Rφ=1.0328631495780125** (diff2.1e−13).
  - **n21 2a+b**, block[6,6,9], rankK7, K⊥ size678,223,072,849:
    **R₂=.05020162321794386, Rφ=1.1712756751789735** (diff5.6e−14).
  - Each: support rectangle true, flattening rank1, other singular values0,
    MI0.0, product residual maxabs0.0. Pod E w5 independent confirmed.
  - **n12 brief "best Rφ .573899143626" is a different nonproduct orbit,
    not this product Rφ .654844100390;** flag.
  - Semigroup matches are by literal construction/order optimization—
    existence/additivity, **not proof of global optimality or that all
    minimizers factor**.

## 1. MI/flattening theory and atoms

- Pod S w3: uniform H=K⊥ coset; **I(A;B)=(rankK_A+rankK_B−dimK)ln7≥0**;
  product iff I=0 iff K block diagonal under partition.
- n3 H indecomposable MI=ln7; n6 K* indecomposable MI=2ln7; n9 baseline
  indecomposable MI=2ln7 (6+3), ln7 (1+8); direct sums n12/n15/n18/n21 MI0.
- R₂/Rφ/R_J tensor-additive, R₂ order-dependent. n9 split base order
  R₂.044034952792; product with H .125286163881; sheared best
  b=.006290758767; product n6min×H ≈.103206—**n9 b is sheared entangled
  atom, not product of n6min and H**. n12 K* canonical² R₂.061494215950
  vs order-min 2a .043910864451.
- Pod E w3 n3 examples: p1×p2 rank1 MI−8.9e−16,support rect true,size105;
  p1³ rank1 MI0,size125; H rank7 MIln7,support rect false,size49. w3
  initially IndentationError in w5 run, later fixed/output valid; w5 stale.

## 2. Non-product shears/twists/perms — no R₂ violation

- **Pod S w1 n12 shears:** n9bestR₂ base best R₂ `.049675300895` at
  s[0,1,3], Rφ.656772267922, R_J−.001812738626, Rfull−.108415955499; best
  Rφ `.616756646360` at s[1,6,6]. n9bestRφ base best R₂ `.278329658040`,
  Rφ `.582173454103`. All R₂ > 2a `.04391086445`; shears lower Rφ vs
  product `.654844100390` (to `.58217`) but **not below known n12 best
  `.573899143626`**; no R₂ violation. Validation Kstar+Kstar D121 order
  R₂.043910864450841,Rφ.654844100389967.
- **Pod S w2 n15:** direct product D429 R₂=.028246190992527342,
  Rφ=.8438536249769721; direct perms106 best R₂ same `.028246190992527342`
  (identity), best Rφ `.7962926500708414` at perm
  [0,1,11,3,4,5,6,7,8,9,10,2,12,13,14] (R₂.245204613428); shear2000 best
  R₂=.12261103992859734 at s(2,5,0,0),D429; best Rφ=.8062623936032183 at
  s(6,4,0,5),D513. **No R₂ below a+b**; best Rφ .79629 above global n15
  best .72638980658; no R₂ violation.
- **Pod S w4 n18 twists341 tested (17.85s):** baseline A_size1331,Z
  5.836946568353,Cfull.037928006169,R₂=.06586629667626376,
  Rφ=.982266150584949; best R₂ and best Rφ same baseline;
  `lower_direct_n18=False`, `negative=False`. No R₂ below 2b
  `.012581517534`; Rφ .982266 below direct product1.032863 but above known
  n18 best `.973515619`; no R₂ violation.
- **No R₂/Rφ≤0; no nonproduct R₂ violation; no equal-R₂ nonproduct found;
  no product-forcing KKT/global optimality proof; no Θ.**

## 3. Status/hygiene/carried

- **Status:** Pod S w1/w2/w3/w4 valid partial; Pod E w3 theory now output;
  Pod E w5 PASS covers only its own direct-sum/flattening+inventory; at run
  w3 IndentationError (stale now fixed); Pod E w4 flattening log 0 bytes,
  no output; Pod E w1/w2 no outputs; Pod S w5 early passfalse; roots E/S
  absent poll; no pycache phase44; no npy from me; no Pod T.
- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested
  n3/n4/n6/n9/n12/n15/n18/n21; direct semigroup n12 .04391086445,Rφ
  .654844100390; n15 .028246190993/.843853624984; n18 .012581517534/
  1.032863149578; n21 .050201623218/1.171275675179; n6 a .021955432225;
  n9 b .006290758767; no nonproduct R₂ violation. n5 product H×p2
  .392719957/.584176014; n4 valid vertices far above n3/n9; n9 global
  Rφ .429682791149 and n21 min Rφ1.011856245252 unchanged. Phase33 G3
  local rigorous n9 interval `R_J+G3∈[.006262318627346,.006262716117766]>0`,
  c3≥.00069581318 not uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121;
  B2 valid min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** semigroup matches construction not optimality proof; n12 Rφ
  orbit flag; w3 initial crash fixed/w5 stale; w4/w1/w2 missing. No
  complete proof; no corridor movement.
