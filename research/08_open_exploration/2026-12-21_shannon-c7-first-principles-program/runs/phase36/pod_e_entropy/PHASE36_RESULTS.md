# PHASE 36 RESULTS — Pod E: n21 7D hitting-plane search; no R2/Rphi≤0 and no drop below n9; min R2 .050201623218 (n9+2 n6R2min), min Rphi 1.011856245252 (2 n9Rphimin+line)

**Program:** Shannon C7 first-principles program · **Phase:** 36 (goal round 35)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-176`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No `R2≤0` or `R_phi≤0`; no drop below n9 R2 `.006290758767` or global
   n9 Rphi min `.429682791149`.** w2 scanned **18 n21 7D hitting planes**
   (direct sums + shears; MITM split10+11 D-trie; Hcube3993–9591;
   H−L `14ln7−21lnθ=2.058242447592`). `any_R2_le_0=False`,
   `any_Rphi_le_0=False`.
2. **Min n21 R2 `+.050201623218` at n9_n6R2min2** (n9best + two n6
   R2-min-orbit blocks; D4719; Rphi `1.171275675179`; R_J `−.015467806188`;
   R_full `.099518007026`; E[a]=6.342027070757). **Min n21 Rphi
   `+1.011856245252` at n9rphi2_line** (two n9 Rphi-min blocks + line;
   D5043; R2 `.604154186392`; R_J `.486510357364`; R_full
   `−.013037673952`; E[a]=6.566823679619). Min R_J `−.061618810019` at
   n12K*K*⊕n9best D4719; min R_full `−.987104745` at
   shear_kstar3_line_2 D9453. All R2/Rphi positive.
3. **w4 independent direct sums (6, partial coverage; shears/order/random
   not completed):** n9best²⊕line D4563 R2 `.093832728623`/Rphi
   `1.185353812145`; n12(K*K*)⊕n9best D4719 R2 `.067784974717`/Rphi
   `1.172820731408` (min R2 among w4); n9best⊕K*⊕K* same; n18(n9best²)⊕line
   same as n9best²⊕line; n15(K*+n9best)⊕K* same as n12 result; K*³⊕line
   D3993 R2 `.173492535014`/Rphi `1.137074398132` (min Rphi among w4). All
   positive, additive verified. No claim global n21 minimum.
4. **w3 theory/direct sums:** n21 7D hitting K≤F7^21 ⇔ PG(6,7)
   `(7^7−1)/6=137257` points/`823542` nonzero vectors; every projective
   point's21 coordinate values cover all3 classes F7*/±; ⇔
   `K∩{0,±1,±2}^21={0}`; ⇔ **42 affine hyperplanes** `ℓ_i=±3` cover K\{0}
   (2n=42); |K⊥|=7^14=678,223,072,849 uniform exact P21 u1 minimizer.
   H-periodic q∈Δ_{7^7} all face points; triangular upper-block shears
   preserve hitting; no general n21 scan in w3. Direct sums positive
   additive: n9best²+line `.093832729`/`1.185353810`; n9best+2n6R2min `.050201623`/`1.171275675` (direct min R2); **n12K*K*+n9best actual `.067784975`/`1.172820731` (w5 flags w3 `.050201623` label wrong; .050201623 is n9+2n6R2min);**
   K*³+line `.173492535`/`1.137074395`; K6³+line `.652011630`/`1.138950812`;
   n18Rphimin+line `.445909342`/`1.062086164`; n15bestR2+n6R2min
   `.050201623`/`1.171275675`; n9Rphimin+2n6R2min `.305362352`/`1.084526891`;
   n12bestRphi+n6R2min+2line `.533057726`/`1.206302514`.
5. **Dimension not monotone:** n6 `.021955/.296847`; n9 `.00629076/.42968279`;
   n12 `.04391086/.57389914`; n15 `.02824619/.72638981`; n18
   `.01258152/.90959550`; n21 direct `.05020162/1.01185625` (min Rphi via
   two n9 Rphi-min+line). n9 lowest tested for both R2 and Rphi; n21 all
   much larger. R2 fragile/Rphi robust; no uniform proof/counterexample.

## 1. Audit / missing

w2 18-plane scan docs present (9 bases+9 triangular shears; full greedy F7^7 cover not completed); w3 theory/direct sums docs present with n12K*K*+n9best mislabel flagged by w5 (actual .067784975); w4 6 direct sums partial docs present; w5 PTC **PASS 3/3** docs present: independent direct sums incl Hline^7 R2 .568758477621/Rphi1.067434640676 D2187, H−L2.058242447593, audited w2 17-plane snapshot (final w2 18 planes includes n9_n6R2min2 minR2 .050201623) and w3/w4; **w1 MITM split10+11 verified docs present:** 59049+177147=236196 half-offsets vs3^21; D3993–6591; D-build .32–.57s,total .67–1.19s/candidate; additive≤4.2e−13: n12best+n9best D4719 R2 `.050201623217949`/Rphi `1.171275675178976` (matches w2 min); n9best²+L3 `.093832728623`/`1.185353812532`; K*³+L3 `.173492535014`/`1.137074398372`; K6³+L3 `.652011630167`/`1.138950814632`; n12star+n9best `.067784974717`/`1.172820731735`; n9rphi²⊕line Rphi `1.011856245` additive-consistent; all n21 hit823542 words. All w1–w5 docs present. **Missing:** shears/twists/order permutations/random
greedy 7D covers not completed (w4 only direct sums; w2 18 planes incl some
shears); coverage nonexhaustive; no exact/global cert; no uniform all-n
proof; no R2/Rphi counterexample. No invalid support-E L; R_J/R_full already
refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n
proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global
certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%);
p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
