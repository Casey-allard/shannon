# c7-v-w5 (Phase 63) — tensor products of newest n12 D153v2 verified; **NEW additive records n15 `.7115789432432664` (rank5,D459), n18 `.855935684630974` (rank6 corrected,D1683), n21 `.988771071438747` (rank7,D6273), n24 best n12² `1.118176560579232` (rank8,D23409)**. Beats old n15/n18/n21 records; all positive and still above n9 `.429682791149` as absolute. Factors independently recomputed; K6 rank2 (not3) → n18 rank6 (not7), n24 rank8 (not10/12); brief rounded n18 `.855935684636` differs5.03e−12 from exact `.855935684630974`. Shears/twists/swaps no lower; finite products no global/all-n proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **6 candidates**): `README.md`, `submission.json`,
`submission.md`, `scripts/build_submission.py`, `scripts/verify_tensor_factors.py`,
`outputs/prior_art_phase63.txt`, `outputs/independent_tensor_factors_additive.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Factor identities — independently recomputed

- K12 D153v2: rank4,D153,Rφ.5590882802896169,R₂.33406636697896674,
  R_J.25179456745263495,Rfull−.1444046802902026.
- **K6 Rφ-min rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`: rank2 (not3),D11**,
  Rφ.29684740434135803,R₂.17195478994956304,R_J.14589101945006422,
  Rfull.04817111107854677,Ea1.7703915576058784,target1.0425173858302763,
  Cfull.33598508935985066.
- K9 C1: rank3,D41,Rφ.429682791149131,R₂.2614514876514815,
  R_J.20262957313767194,Rfull−.047144442520557606.
- Line L123: rank1,D3,Rφ.1524906629536505,R₂/R_J/Rfull.08125121108865302.
- Independent trie recompute matches Pod E w1/w2/w4 and Pod S w4 within
  rounding. **Brief rank expectations n18 rank7/n24 ranks10,12 are wrong
  because K6 has rank2: actual n18 rank6; all n24 options rank8.** D products
  exact (153×3=459,153×11=1683,153×41=6273,153²=23409 etc.).

## 1. Tensor additive records — direct-sum proof + exact values

| product | n | rank | D | Rφ | R₂ | R_J | Rfull |
|---|---:|---:|---:|---:|---:|---:|---:|
| D153v2⊗line |15|5|459|**.7115789432432664**|.4153175780676189|.33304577854128|−.06315346920155046|
| D153v2⊗K6min |18|**6**|1683|**.855935684630974**|.5060211569285289|.3976855869026912|−.09623356921165671|
| D153v2⊗K9C1 |21|7|6273|**.988771071438747**|.5955178546304474|.454424140590299|−.191549122810761|
| n12² (n24 best) |24|8|23409|**1.118176560579232**|.6681327339579317|.5035891349052539|−.28880936058040696|
| n15×n9 |24|8|18819|1.1412617343923974|.6767690657191003|.5356753516789519|−.11029791172210807|
| n12×K6² |24|8|18513|1.152783088972332|.6779759468780919|.5435766063527554|−.04806245813310994|
| K6⁴ |24|8|14641|1.1873896173654321|.6878191597982521|.5835640778002569|.19268444431418708|

- Beats old n15 `.7217439711627711` by `.0101650279195`, old n18
  `.8593655822982713` by `.0034298976673`, old n21 absolute
  `.9989360993582488` by `.0101650279195`; n24 best new `.1.118176560579232`.
- Workers match: w1 n15 `.7115789432432669`, n18 `.8559356846309787`, n21
  `.9887710714387499`; w2 `.7115789432432664/.8559356846309742/
  .9887710714387481`; w4; Pod S w4; all within few e−12 (rounding).
- **n18 brief rounded `.855935684636` is5.03e−12 high** vs exact
  `.855935684630974` (from rounded K6 Rφ .296847404346).
- **Proof:** direct sum rank additive; Kperp product⇒D product; weights
  u^{wtA+wtB} factor⇒Z target/R₂/Rφ/R_J/Rfull additive under contiguous
  block order; hitting product structural (any nonzero block hits {3,4}).
  w1 brute n15 all16806 bad0; w2 n21/n24 structural only, theorem exact;
  w1/w4/Pod S w4 direct trie additivity matches≤1e−14.
- All products positive and **still ABOVE n9 `.429682791149` as absolute**;
  no Rφ≤0/no below n9/no negative R₂/no counterexample/proof/Θ.

## 2. Variants and other searches — no lower

- Pod S w2 n15 **all2401 shears** tested12.1s: best Rφ baseline
  `.7115789432392696` at s0, no improve; best R₂ `.35210001510824895` at
  s[0,3,2,3],D569,Rφ.800108861681 positive.
- n18 **80 twists** best baseline `.8559356846330468`, no improve; factor
  alternatives K6star `.8872828587495`, K6bestR₂ `.886510330472`, two_lines
  `.864069606192`, n9bestR₂ `1.075519855078` all higher Rφ.
- n15 **105 order swaps** best Rφ baseline; best R₂ `.21567466154581`
  (perm[0,1,9,3,4,5,6,7,8,2,10,11,12,13,14],Rφ.777369924459 higher);
  interleave diff1.33e−15.
- Pod E w4 n24 best n12²; Pod E w1 direct trie; Pod S w4 independent
  products match within rounding. No non-additive lower/no Rφ≤0.

## 3. Theory/status, carried/hygiene

- **Direct-sum theorem:** rank=rA+rB; D=D_A D_B; Z=Z_A Z_B; Ea/target/
  R₂/Rφ/R_J/Rfull additive under concatenated factor orders; Cfull product.
  Hitting product exact. Order/shears/twists tested don't beat tensor
  baselines. **Finite product records only; global product/order optimality
  unproved; no all-n proof/no Θ.**
- Records: NEW n15 `.7115789432432664`, n18 `.855935684630974`, n21
  `.988771071438747`, n24 best `1.118176560579232`; n12 `.5590882802896169`;
  n9 `.429682791149` lower; n6 `.296847404346`; n3H `.152490662954`; all
  positive. R₂ positivity refuted Phase46/47 (most-negative −.098152577055
  D149); Rφ sole live relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂.
- **Hygiene:** roots absent at poll; no pycache phase63 at poll; no npy
  from me; no Pod T. Rounding flags Pod S w2 n15 diff4e−12/n18 diff2.07e−12/
  Pod S w4 n21 diff3e−11; all rounding not discrepancies. Brief rank errors
  and rounded n18 flagged. **No complete proof; no corridor movement.**
