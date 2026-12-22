# LEDGER (Phase 36) — Pod E, task-176

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-36 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **n21 scan w2** | 18 n21 7D hitting planes (9 bases+9 triangular shears:5 n9best²⊕line,4 K*³⊕line; MITM10+11 D3993–9591). any_R2_le_0=False,any_Rphi_le_0=False. Min R2+.050201623218 n9_n6R2min2 D4719,Rphi1.171275675,RJ−.015467806,Rfull.099518007,Ea6.342027. Min Rphi+1.011856245252 n9rphi2_line D5043,R2.604154186,RJ.486510357,Rfull−.013037674,Ea6.566824. Min RJ−.061618810019 n12K*K*⊕n9best D4719; minRfull−.987104745 shear_kstar3_line_2 D9453. No drop below n9 .006290758767/.429682791149; full greedy F7^7 cover not completed; docs present | **positive; no drop** |
| W4 | **independent direct sums w4** | 6 direct sums partial: n9best²⊕line D4563 .093832728623/1.185353812145; n12(K*K*)⊕n9best D4719 .067784974717/1.172820731408 (min R2 w4); n9best⊕K*⊕K* same; n15(K*+n9best)⊕K* same; n18⊕line same as n9best²⊕line; K*³⊕line D3993 .173492535014/1.137074398132 (min Rphi w4). Shears/twists/order/random not completed; docs present partial | **partial positive** |
| W3 | **theory/direct sums w3** | n21 7D hitting⇔PG(6,7)137257 points/823542 nonzero; coord values cover all3 classes F7*/± iff K∩{0,±1,±2}^21={0} iff42 affine hyperplanesℓ_i=±3; |K⊥|7^14=678223072849 uniform exact P21 u1; H−L2.058242447592. Direct sums positive: n9best²+line .093832729/1.185353810; n9best+2n6R2min .050201623/1.171275675 (direct min R2); n12K*K*+n9best actual .067784975/1.172820731 (w5 flags w3 mislabel .050201623; .050201623 is n9+2n6R2min); K*³+line .173492535/1.137074395; K6³+line .652011630/1.138950812; n18Rphimin+line .445909342/1.062086164; n15bestR2+n6R2min .050201623/1.171275675; n9Rphimin+2n6R2min .305362352/1.084526891; n12bestRphi+n6R2min+2line .533057726/1.206302514. Docs present; mislabel flagged | **proved/empirical** |
| B1 | **dimension/baselines** | n6 .021955/.296847; n9 .00629076/.42968279; n12 .04391086/.57389914; n15 .02824619/.72638981; n18 .01258152/.90959550; n21 direct .05020162/1.01185625. Not monotone; n9 lowest tested both; n21 all much larger; R2 fragile,Rphi robust; no uniform proof/counterexample | **no drop** |
| M1 | **Missing** | shears/twists/order/random greedy7D covers not completed; w4 direct only; w2 18 planes; w1 docs present: MITM split10+11 verified n12best+n9best/n9best²+L3/K*³+L3/K6³+L3/n12star+n9best all additive, n12best+n9best matches min R2 .050201623; coverage nonexhaustive; no exact/global cert; no uniform all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit w5** | PTC PASS3/3 docs present (n21.direct_sums_D_trie; bound.HminusL_n21; audit.phase36_member_claims). Independent direct sums: n9best²+line D4563 .093832728623/1.185353812532; K6³+line D6591 .652011630167/1.138950814632; K*³+line D3993 .173492535014/1.137074398372; n12K*K*+n9best D4719 .067784974717/1.172820731735; Hline^7 D2187 .568758477621/1.067434640676; H−L2.058242447593; rank7,m=θ^−21 err<1e−11. Audited w2 17-plane snapshot minR2.067784974717,minRphi1.011856245 any false; final w2 18 includes n9_n6R2min2 minR2.050201623; flagged w3 n12K*K*+n9best mislabel actual .067784975; w4 log only at run (docs present final root); w1 docs present final root | **audit PASS3/3** |

## Verdict

- **n21 7D hitting-plane search: no R2≤0/Rphi≤0; no drop below n9 R2
  `.006290758767`/global Rphi min `.429682791149`. Min n21 R2
  `+.050201623218` at n9+2n6R2min; min n21 Rphi `+1.011856245252` at
  2n9Rphimin+line; direct sums/shears limited coverage; dimension not
  monotone; n9 lowest tested.**
- **Missing full shears/random covers, w1 docs; no all-n proof/cert;
  R_J/R_full already refuted; no invalid support-E L; no unconditional Theta
  bound; corridor unchanged; EOH out of scope.**
