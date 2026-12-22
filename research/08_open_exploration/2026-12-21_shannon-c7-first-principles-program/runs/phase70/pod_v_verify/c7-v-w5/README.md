# c7-v-w5 (Phase 70) — **NEW n21 record `.9726393666137003` D6207** and **NEW n24 record `1.1169961080013806` D22759**, independently constructed from FINAL n18 `.8201487036600299` D2069 and fully audited. n21=n18final⊕line: rank7,pivots `[0,1,2,3,5,9,18]`, brute all823542 bad0, D6207=2069×3, R₂`.6022595675936238`, R_J`.4528014371596827`, Rfull−`.2848833361462906`. n24=n18final⊕K6min: rank8,pivots `[0,1,2,3,5,9,18,19]`, brute all5764800 bad0, D22759=2069×11, R₂`.6929631464545203`, R_J`.5174412455223178`, Rfull−`.3179634361563961`. n21 beats old `.9843323603923553` by `.011692993778655`; n24 beats old `1.1171677472000914` by `.000171639198711`; both positive above n9 `.429682791149`; R₂ positive.

**CORRECTED TRADEOFF (lower/more-negative Rfull is better):** **n21 improves Rφ, R_J slightly, Rfull (more negative −.2848833361462906 vs old −.22680386397920405), Cfull; regresses R₂ upward (+.00526933) and Ea/target upward.** **n24 improves Rφ, Cfull, D; regresses R₂ upward (+.00647621), R_J upward (+.00684783), Rfull (less negative −.3179634361563961 vs old −.32211941757830775, +.00415598 worse) and Ea/target slight upward.** Thus **Rfull improves only n21, not n24**; R_J improves only n21; R₂ regresses positive both. All workers use correct D2069 factor; w2 evaluator offsets≤8.3e−12 flagged; D exact/no overflow. Finite additive products not global/all-n proof/no counterexample/Θ; Rφ sole live relaxation unproved; R₂ positivity refuted; α record. Entry count **7**.

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p70_n21_n24.py`,
`outputs/prior_art_phase70.txt`, `outputs/independent_phase70_n21_n24.json`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache; no npy from me.

## 0. FINAL n18 D2069 factor — independent audit

Canonical RREF identity rows:
`[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],
[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],
[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]`.

My `scripts/audit_p70_n21_n24.py` → `outputs/independent_phase70_n21_n24.json`:
**rank6, pivots[0,1,2,3,5,9], brute all117648 nonzero hitting_bad0, D2069**,
hist `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,
13:412,14:414,15:262,16:104,17:24,18:2}`, Z5.836946568352741,
Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,
Rfull−.3661345472349433,H−L1.7642078122227134; **my Rφ `.8201487036600326`,
R₂ `.5210083565049728`, R_J `.3715502260713177`**. Brief final
`.8201487036600299`; lead own `.8201487036600756`; w2 factor
`.8201487036631887` diff3.16e−12 evaluator offset; w1 `.8201487036600317`;
all rounding.
- Line L123 rank1,piv[0],brute6bad0,D3,Z1.341830377654359,
  Rφ.1524906629536505,R₂/R_J/Rfull.08125121108865302,Ea.7642479631112005,
  target.4500370470057175,Cfull.5878471827791362.
- K6min rank2,piv[0,1],brute48bad0,D11,hist
  `{0:1,3:2,4:2,5:4,6:2}`,Z1.8005087623960396,Rφ.29684740434135803,
  R₂.17195478994956304,R_J.14589101945006422,Rfull.04817111107854677,
  Ea1.7703915576058784,target1.0425173858302763,Cfull.33598508935985066.

## 1. NEW n21 record `.9726393666137003` D6207 — full audit

K21 = blockdiag(n18 D2069, line): n18 rows padded3 zeros + line row
`[0^18|1,2,3]`.
- **rank_F7=7, pivots[0,1,2,3,5,9,18]; brute all7⁷−1=823542 nonzero
  codewords hitting_bad0; independent MITM factor D sets exact
  D=6207=2069×3.**
- Full product D-trie over all6207 offsets: hist `{0:1,3:4,4:4,5:12,6:20,
  7:46,8:92,9:132,10:228,11:320,12:474,13:716,14:782,15:810,16:928,
  17:852,18:526,19:208,20:48,21:4}`;
  **Z7.832192218161072,Ea7.124091387305716,target4.195111018013183,
  Cfull.02003593872238951,Rφ=.9726393666137003,R₂=.6022595675936238,
  R_J=.4528014371596827,Rfull−.2848833361462906,H−L2.0582424475931655.**
- Additive from independent factors: Rφ.972639366613683,
  R₂.6022595675936258,R_J.45280143715997073,Rfull−.2848833361462903;
  diffs Rφ1.73e−14,R₂−2.0e−15,R_J−2.88e−13,Rfull−2.8e−16. Brief predicted
  `.9726393666136804/.6022595675936267/.4528014371602317/−.2848833361462899`
  matches within~5.5e−13; lead own direct `.972639366613893/.602259567593932/
  .4528014371602964`; PodS w1 `.9726393666137012`; w2
  `.9726393666160051` diff2.3e−12 evaluator offset; w4 `.9726393666137092`.
- **Beats old n21 `.9843323603923553` by `.011692993778655` (~1.188%);
  above n9 `.429682791149` by `.542956575465`. Tradeoff vs old n21: R₂
  `.6022595675936238` HIGHER (regresses positive +.005269329581); R_J
  `.4528014371596827` slightly LOWER (improves −.001053423865);
  Rfull−.2848833361462906 MORE NEGATIVE = IMPROVES Rfull by
  .058079472167; Cfull .02003593872238951 lower/improves; Ea/target
  upward (6.9990329→7.1240914 / 4.1214688→4.1951110). No Rφ≤0/no negative
  R₂/no proof/Θ.**

## 2. NEW n24 record `1.1169961080013806` D22759 — full audit

K24 = blockdiag(n18 D2069, K6min): n18 rows padded6 zeros + K6 rows shifted18 cols.
- **rank_F7=8, pivots[0,1,2,3,5,9,18,19]; brute all7⁸−1=5764800 nonzero
  codewords hitting_bad0; independent MITM factor D sets exact
  D=22759=2069×11.**
- Full product D-trie over all22759 offsets: hist `{0:1,3:4,4:6,5:16,6:22,
  7:50,8:108,9:176,10:316,11:484,12:794,13:1264,14:1622,15:1986,16:2516,
  17:3140,18:3550,19:3212,20:2132,21:992,22:308,23:56,24:4}`;
  **Z10.509473441956604,Ea8.130234981800394,target4.7875913568377415,
  Cfull.011451575952486566,Rφ=1.1169961080013806,R₂=.6929631464545203,
  R_J=.5174412455223178,Rfull−.3179634361563961,H−L2.352277082963618.**
- Additive: Rφ1.1169961080013906,R₂.6929631464545358,R_J.5174412455213819,
  Rfull−.31796343615639655; diffs Rφ−9.99e−15,R₂−1.55e−14,R_J9.36e−13,
  Rfull4.4e−16. Brief predicted `.1.1169961080013882/.692963146454537/
  .5174412455216446/−.3179634361563961` matches within~2.6e−13; lead own
  direct `1.1169961080010014/.6929631464539563/.5174412455214403`; PodS w1
  `1.1169961080013922`; w2 `1.1169961080096842` diff8.3e−12 evaluator
  offset; w4 `1.1169961080013744`.
- **Beats old n24 `1.1171677472000914` by `.000171639198711` (~.01536%);
  above n9 `.429682791149` by `.687313316852`. Tradeoff vs old n24: R₂
  `.6929631464545203` HIGHER (regresses positive +.006476210740); R_J
  `.5174412455223178` HIGHER (regresses +.006847830808); Rfull
  −.3179634361563961 LESS NEGATIVE = REGRESSES Rfull by .004155981422
  (worse); Cfull `.011451575952486566` lower/improves; D22759 vs old23083
  improves; Ea/target slight upward. No Rφ≤0/no negative R₂/no proof/Θ.**

## 3. Correction to brief tradeoff; audit/hygiene

- **Direction correction:** lower/more-negative Rfull is better. Therefore
  **n21 Rfull IMPROVES (more negative −.28488334 vs −.22680386); n24 Rfull
  REGRESSES (less negative −.31796344 vs −.32211942).** Rfull improves only
  n21, not n24. n21 improves Rφ,R_J slightly,Rfull,Cfull; regresses R₂
  upward and Ea/target upward. n24 improves Rφ,Cfull,D; regresses R₂ upward,
  R_J upward, Rfull less negative, Ea/target slight upward. Earlier reversed
  wording withdrawn.
- **No stale factor in Phase70 outputs:** all workers/lead use correct final
  n18 D2069; no D1689/D2101/D2099 stale factor observed in products.
  Phase69 stale old-D451/D1689 witnesses are historical only; Phase68
  old-D451 products invalid as records and not used.
- **Rounding flags:** w2 factor n18 `.8201487036631887` diff3.16e−12 from
  exact; w2 n21 `.9726393666160051` diff2.3e−12; w2 n24
  `1.1169961080096842` diff8.3e−12; lead own/PodS w1/w4/our direct agree
  within~4e−13. All evaluator rounding, not discrepancy.
- **Overflow/order:** int64-safe syndrome/MITM/trie computations; D6207 and
  D22759 exact products verified; canonical RREF identity orders/pivots
  stated; no raw-key/order hidden lower. Roots E/S absent our poll00:26:10;
  no lowering-search outputs beyond tensor products at poll; finite
  products only, no natural negative proof.
- **Records after Phase70:** n15 final D563 `.6874849560509868`; n18 final
  D2069 `.8201487036600299`; n21 NEW `.9726393666137003` D6207; n24 NEW
  `1.1169961080013806` D22759; n12 `.5590882802896169`; n9 `.429682791149`
  lower absolute; all positive. R₂ positivity refuted Phase46/47
  most-negative −.098152577055 D149; new R₂ positive `.602260/.692963`.
  Rφ sole live positive relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2
  R_J/B₂; no Pod T; no pycache/npy from me. **No complete proof; no corridor
  movement.**
