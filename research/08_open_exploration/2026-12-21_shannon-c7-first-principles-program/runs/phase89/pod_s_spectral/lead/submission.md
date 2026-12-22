# Pod S lead submission — Phase 89 (timeline solve-phase89)

- Same five workers under runs/phase89/pod_s_spectral/. **ALL THREE ADDITIVE
  PRODUCTS VERIFY. n48=n21D7721⊕n18D2069⊕n9KoptD47 NEW additive record
  Rphi≈2.186011801045,D750,813,203,rank16,Z110.44903202719118 improves old n48
  2.1906430246775965 by≈.004631223633. n51=n21²⊕n9Kopt NEW additive improvement
  Rphi≈2.312760907553,D2,801,850,527,rank17,Z148.20386635660435 improves prior
  additive DP min2.3218677222700927 by≈.009106814717. n54=n21²⊕n12
  Rphi≈2.452883900626,D9,120,917,673,rank18,Z198.86444996311855 matches prior
  additive DP min2.4528839006258547 within~6e−13 rounding—NOT new improvement,
  existing decomposition re-verified.** w5 semi-audit final pass:true,
  audit_complete:true;all w1–w5 real docs/outputs present.
- **Factors full-kernel verified:** n9 Kopt K=[[1,4,0,5,0,6,1,3,1],
  [0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],rank3,piv[0,2,4],D47,weight hist
  [1,0,0,2,2,4,10,18,10,0],hit342bad0,Z2.4159773526158603;Rphi
  `.41896528721671098`(w1/w4 .21671067;w2 .21804116;w5 .2167102 rounding),
  R2.14275656579235101,RJ.08720945371309408,Rfull−.12452324283567855,
  Ea3.0431395869292004,target1.7919911068556502,Cfull.18872433680952677.
  **A/B/C nuance (w1):** Kopt A and w1 order-optimized B=[[1,4,0,5,0,6,1,6,4],
  [0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]] are two distinct coordinate classes
  (B_to_A exhaustive all9! not found) with identical D47,hit342bad0,weight hist
  and all record metrics; identity C=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],
  [0,0,0,0,1,4,2,4,6]] is coord-equiv to B (perm[0,2,1,3,4,5,6,7,8]) and
  pre-order Rphi.4246734368029619,R2.14209591345567207 worse. Kopt A
  independently verified record witness; source labeling caveat resolved.
  n21 current D7721 rank7 hit823542bad0,Rphi.9468978101681191(w1 .1681351),
  R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617,Ea
  7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,Z
  7.832192218161073; n18new D2069 rank6 hit117648bad0,Rphi
  .8201487036600299,R2.5210083565049737,RJ.3715502260715797,Rfull
  −.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull
  .03408358381113028,Z5.83694656835274; n12current D153 rank4 hit2400bad0,
  Rphi.5590882802896151,R2.3340663669789663,RJ.25179456745262874,Rfull
  −.1444046802902026,Ea4.029036883450887,target2.372549157898806,Cfull
  .10772813676838937,Z3.241831803464918.
- **n48 (w2 primary,w4 independent,w5):** explicit blockdiag rows K21 cols0–20,
  K18 cols21–38,K9 cols39–47;rank16,D7721×2069×47=750,813,203,Z
  110.44903202719118. w2 factors-sum verified Rphi2.1860118010494647,R2
  1.2673439294944202,RJ.8749285470766146,Rfull−.9588331092092888,
  Ea16.89823351797483,target9.950737822164012,Cfull.00012441289655768355;
  w4 independent additive Rphi2.186011801045212,R2 1.2673439294945357,RJ
  .8749285470766865,Rfull same,Ea same,target9.950737822164013,Cfull same,Z
  110.44903202719121. Expected source-exact sum2.18601180104486,R2
  1.2673439294940176,RJ.8749285470765564,Rfull−.9588331092092875,Ea
  16.89823351797483,target9.950737822164012,Cfull.00012441289655768358.
  **Improves old n48 2.1906430246775965 by≈.0046312236327(w2
  .0046312236281;w4 .00463122363238).** Equivalences n39⊕n9=n30new
  1.3658630973848302⊕n18=n21⊕n18⊕n9 all same;verified w2/w5. Direct small
  products: n18⊕n9 D97,243 full D array Rphi1.2391139908852429,R2
  .6637649222933026,RJ.4587596797837108,Rfull−.49065779007062194,Ea
  9.402983011123716,target5.537065077863116,Cfull.006432401750847484 vs
  additive1.2391139908812298 diff4.0e−12,R2 diff−4.08e−12; n21⊕n9 D362,887
  direct Rphi1.3658630973895125,R2.7463355730002048,RJ.5033783210079381,
  Rfull−.5926985619743448,Ea10.538390093780315,target6.205663851156547,
  Cfull.003650229308252951 vs additive1.3658630973862758 diff3.24e−12,R2
  diff1.08e−11; w3 direct n30 Rphi1.365863097384831,R2.746335572989044
  diff~1.5e−15; n33 M⊕n12 direct D1,181,313 Rphi1.5059860904577365,R2
  .9376453741756592,RJ.6679634347445322,Rfull−.6125799994288688 diff
  ~1.8e−15. Full n48 D750M not enumerated;hitting direct-sum factor theorem
  factors full bad0;additive metrics via factor weighted stats,Z/Cfull products,
  EC concat;no D-slicing.
- **n51 (w3 additive,w4 independent,w5):** n21²⊕n9Kopt blockdiag(n21,n21,n9),
  rank17,D7721²×47=2,801,850,527,Z148.20386635660435. w3 additive Rphi
  2.3127609075529483,R2 1.3499145801857366,RJ.9195471882968584,Rfull
  −1.0608738811130112,Ea18.03364060063143,target10.619336595457444,Cfull
  7.060124956897563e−05,gap.9628463273672117,per.045348253089273496,margin
  2.1914739105014966,Iq50.54301967112551,ratio21.853975266558496; w4
  independent Rphi2.312760907553569,R2 1.3499145801866528,RJ.9195471882971111,
  Rfull−1.0608738811130116,Ea same,target same,Cfull7.060124956897566e−05,Z
  same,D2,801,850,527,rank17;diff~6e−13 rounding. Expected .9468978101681191×2
  +.41896528721671098=2.312760907552949. **Prior additive DP min
  2.3218677222700927 ⇒ NEW improvement≈.009106814717(w4 .009106814716523637).**
  M2 ref D59,613,841,rank14,Z61.34323494222287,Rphi1.8937956203362383,R2
  1.2071580143933858,RJ.8323377345837653,Rfull−.9363506382773323,Ea
  14.990501013702227,target8.827345488601793,Cfull.0003740972190578217.
  Product/hitting theorem;D59.6M M2 and2.8B n51 not directly enumerated.
- **n54 (w3,w4,w5):** n21²⊕n12 rank18,D7721²×153=9,120,917,673,Z
  198.86444996311855. w3 additive Rphi2.452883900625854,R2
  1.5412243813723507,RJ1.084132302036413,Rfull−1.0807553185675358,Ea
  19.019537897153114,target11.1998946465006,Cfull4.0300796379335135e−05,
  gap.9116595192535031,per.045423775937515815,margin2.328322174986805,Iq
  53.56024728282254,ratio21.835622659986733; w4 independent Rphi
  2.45288390062648,R2 1.5412243813732767,RJ1.0841323020366662,Rfull
  −1.0807553185675371,Ea19.019537897153118,Cfull4.030079637933515e−05,Z
  same,D9,120,917,673,rank18. Expected .9468978101681191×2+.5590882802896151
  =2.4528839006258534. **Prior additive DP min2.4528839006258547 ⇒ computed
  matches within~6e−13 rounding,NOT new improvement;existing decomposition
  re-verified.** w5 confirms. Product/hitting theorem;D9.1B not enumerated.
- **w5 semi-audit final pass:true,audit_complete:true:** factors full-kernel
  verified w1/w2/w3/w4/w5;n9 Kopt D47,rank3,piv[0,2,4],hit342bad0,Rphi
  .4189652872167102;A/B/C resolved both optimized A/B same metrics,C worse
  pre-order;w2 real docs n48 record2.1860118010494647,D750813203,rank16;w4
  real docs independent n48/n51/n54+direct products;w3 real docs additive
  n51/n54;w1 real docs factors. No Rphi≤0;all implied additive/product theorem;
  huge D n48/n51/n54 not enumerated;no global proof;all real docs/outputs
  present (w3 saved after w5 snapshot; w5 pending note stale).
- Open: n48 NEW additive record≈2.186011801045(improves old2.1906430246775965
  by≈.004631223633);n51 NEW additive improvement≈2.312760907553(improves prior
  min2.3218677222700927 by≈.009106814717);n54 existing additive
  min≈2.452883900626 re-verified not new. Factors full-kernel;direct small
  n18⊕n9,n21⊕n9,n33 additivity checked;n48/n51/n54 product/hitting theorem
  only,full huge D not enumerated;no global optimality;no all-n proof;no
  finite-only Θ;corridor unchanged.
