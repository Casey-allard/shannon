# BLOCKER (Phase 36) — n21 7D hitting-plane search: R2/Rphi positive, no drop below n9; min R2 .050201623218 (n9+2n6R2min), min Rphi 1.011856245252 (2n9Rphimin+line)

**Task:** `task-176` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. No R2/Rphi≤0; no drop below n9

w2 scanned **18 n21 7D hitting planes** (9 bases +9 triangular shears: 5 n9best²⊕line,4 K*³⊕line; MITM split10+11 D-trie, D3993–9591, H−L `14ln7−21lnθ=2.058242447592`). `any_R2_le_0=False`, `any_Rphi_le_0=False`.
- **Min n21 R2 `+.050201623218` at n9_n6R2min2** (n9best+2 n6 R2-min-orbit blocks; D4719; Rphi `1.171275675179`; R_J `−.015467806188`; R_full `.099518007026`; E[a]=6.342027070757). **Min n21 Rphi `+1.011856245252` at n9rphi2_line** (two n9 Rphi-min blocks+line; D5043; R2 `.604154186392`; R_J `.486510357364`; R_full `−.013037673952`; E[a]=6.566823679619). Min R_J `−.061618810019` at n12K*K*⊕n9best D4719; min R_full `−.987104745` at shear_kstar3_line_2 D9453. All R2/Rphi positive.
- **No drop below n9 R2 `.006290758767` or global n9 Rphi min `.429682791149`**; n21 minima far above (R2 .0502≈8×n9; Rphi1.0119≈2.35×). Dimension not monotone; n9 lowest tested both.

## 2. Direct sums/shears (w4/w3/w5)

w4 6 direct sums partial (shears/order/random not completed): n9best²⊕line D4563 R2 `.093832728623`/Rphi `1.185353812145`; n12(K*K*)⊕n9best D4719 `.067784974717`/`1.172820731408` (min R2 among w4); n9best⊕K*⊕K* same; n15(K*+n9best)⊕K* same; n18(n9best²)⊕line same as n9best²⊕line; K*³⊕line D3993 `.173492535014`/`1.137074398132` (min Rphi among w4). All positive additive.

w3 theory/direct sums: direct min R2 `.050201623` (n9best+2n6R2min and n15bestR2+n6R2min); n9best²+line `.093832729`/`1.185353810`; **n12K*K*+n9best actual `.067784975`/`1.172820731` (w5 flags w3's `.050201623` label wrong; .050201623 is n9+2n6R2min)**; K*³+line `.173492535`/`1.137074395`; K6³+line `.652011630`/`1.138950812`; n18Rphimin+line `.445909342`/`1.062086164`; n9Rphimin+2n6R2min `.305362352`/`1.084526891`; n12bestRphi+n6R2min+2line `.533057726`/`1.206302514`. w5 independent direct sums: n9best²+line D4563 `.093832728623`/`1.185353812532`; K6³+line D6591 `.652011630167`/`1.138950814632`; K*³+line D3993 `.173492535014`/`1.137074398372`; n12K*K*+n9best D4719 `.067784974717`/`1.172820731735`; **Hline^7 D2187 `.568758477621`/`1.067434640676`**; H−L `2.058242447593`; rank7 m=θ^-21 err<1e−11.

## 3. Theory / missing / audit

w3: n21 7D hitting K≤F7^21 ⇔ PG(6,7) `(7^7−1)/6=137257` points/`823542` nonzero vectors; coord values cover all3 classes F7*/±; ⇔ K∩{0,±1,±2}^21={0}; ⇔42 affine hyperplanes `ℓ_i=±3` cover K\{0}; |K⊥|=7^14=678,223,072,849 uniform exact P21 u1 minimizer; H-periodic q∈Δ_{7^7} all face points; triangular upper-block shears preserve hitting.

Missing: shears/twists/order permutations/random greedy 7D covers not completed (w2 18 incl9 shears; w4 direct only; full greedy F7^7 cover not completed); **w1 MITM split10+11 docs present:** D3993–6591;.67–1.19s/candidate; n12best+n9best D4719 R2 `.050201623217949`/Rphi `1.171275675178976` matches w2 min; n9best²+L3 `.093832728623`/`1.185353812532`; K*³+L3 `.173492535014`/`1.137074398372`; K6³+L3 `.652011630167`/`1.138950814632`; n12star+n9best `.067784974717`/`1.172820731735`; all additive≤4.2e−13; coverage nonexhaustive; no exact/global cert; no uniform all-n proof; no R2/Rphi counterexample. w2 docs present; w3 docs present; w4 docs present (partial coverage); w5 PTC **PASS 3/3** docs present (`n21.direct_sums_D_trie`; `bound.HminusL_n21`; `audit.phase36_member_claims`), independent direct sums/H−L, audited w2 17-plane snapshot (final w2 18 includes n9_n6R2min2), flagged w3 mislabel; w4 audited from log at w5 run, docs present final root. w1 docs present final root; **all w1–w5 docs present.** No invalid support-E L; R_J/R_full already refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
