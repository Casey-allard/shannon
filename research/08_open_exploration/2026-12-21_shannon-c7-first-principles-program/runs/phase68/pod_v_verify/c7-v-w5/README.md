# c7-v-w5 (Phase 68) — **NEW n21 record `.9843323603923553` D6193** and **NEW n24 record `1.1171677472000914` D23083**, independently constructed from FINAL n15 D563 canonical RREF and full-audited. n21=n15final⊕K6min: rank7,pivots `[0,1,2,5,9,15,16]`, brute all823542 bad0, D6193=563×11, R₂.5969902380129808, R_J.45385486102425965, Rfull−.22680386397920405. n24=n15final⊕n9C1: rank8,pivots `[0,1,2,5,9,15,16,21]`, brute all5764800 bad0, D23083=563×41, R₂.6864869357149237, R_J.5105934147139024, Rfull−.32211941757830775. n21 beats current `.9887710714387479` by `.00443871104639`; n24 beats current D153² `1.1181765605792338` by `.00100881337914`; both positive far above n9 `.429682791149`; R₂ positive. **STALE Pod S w1/w2/w3/w4/w5 outputs use old n15 D451 `.7000072712166161`, yielding n21 `.996854675558` D4961/n24 `1.129690062366` D18491 — valid old products but worse than current, NOT new records/target.** No Θ proof/counterexample; finite additive products not global/all-n; Rφ sole live relaxation unproved; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_n21_n24_products.py`,
`outputs/prior_art_phase68.txt`, `outputs/independent_phase68_n21_n24.json`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache; no npy from me.

## 0. Final n15 D563 canonical factors — independent audit

Canonical identity RREF:
```
[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],
 [0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],
 [0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],
 [0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],
 [0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
```
- My `scripts/audit_n21_n24_products.py` → `outputs/independent_phase68_n21_n24.json`:
  **rank5,pivots[0,1,2,5,9], brute all16806 nonzero hitting_bad0,D=563**,
  hist `{0:1,3:2,4:4,5:10,6:12,7:28,8:44,9:70,10:98,11:100,12:106,
  13:66,14:20,15:2}`, Z4.349988393135242,E[a]5.228641366336082,
  target3.078951379573974,Cfull.06056873733902423,
  Rfull−.2749749750577508,H−L1.470173176852261; my Rφ`.6874849560509904`,
  R₂.4250354480634151,R_J.30796384157476275. Lead own canonical
  `.6874849560509926`; matches. (Canonical identity RREF differs from PodE
  checkpoint ordered witness; same score/hist.)
- **K6min:** rank2,piv[0,1],brute48bad0,D11,hist `{0:1,3:2,4:2,5:4,6:2}`,
  Rφ.29684740434135803,R₂.17195478994956304,R_J.14589101945006422,
  Rfull.04817111107854677,Ea1.7703915576058784,target1.0425173858302763,
  Cfull.33598508935985066,Z1.8005087623960396,H−L.5880692707409045.
- **K9 C1:** rank3,piv[0,1,6],brute342bad0,D41,hist
  `{0:1,3:2,4:2,5:8,6:8,7:8,8:10,9:2}`,Rφ.429682791149131,
  R₂.26145148765148174,R_J.20262957313767305,Rfull−.047144442520557606,
  Ea2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208,
  Z2.4159773526158603,H−L.8821039061113567.

## 1. NEW n21 record = n15final⊕K6min — full audit

- Block diag K21 = K15 rows padded6 zeros + K6 rows shifted15 cols.
- **rank_F7=7, RREF pivots[0,1,2,5,9,15,16]; brute all7⁷−1=823542 nonzero
  codewords hitting_bad=0; independent factor-MITM D sets product exact
  D=6193=563×11.**
- Full product D-trie over all6193 offsets: hist `{0:1,3:4,4:6,5:14,6:18,
  7:40,8:80,9:134,10:226,11:312,12:470,13:634,14:784,15:946,16:940,
  17:796,18:520,19:216,20:48,21:4}`;
  **Z7.832192218161072,E[a]6.999032923941961,target4.12146876540425,
  Cfull.020350192627265375,Rφ=.9843323603923553,R₂=.5969902380129808,
  R_J=.45385486102425965,Rfull−.22680386397920405,H−L2.0582424475931655.**
  EC array saved in receipt.
- Additive from our factors: Rφ.9843323603923484,R₂.5969902380129781,
  R_J.45385486102482697,Rfull−.22680386397920405; diffs
  Rφ6.88e−15,R₂2.66e−15,R_J−5.67e−13,Rfull0. Lead own
  `.984332360392548/R₂.596990238013257/RJ.4538548610248849,D6193`; w2
  `.984332360392359`; all within~2e−13 rounding. Brief predicted
  `.984332360392345` matches rounding.
- **Beats current n21 `.9887710714387479` by `.00443871104639` (~0.449%);
  beats old `.998936099358` by `.014603738966`. Still ABOVE n9
  `.429682791149` by `.554649569243`; R₂ positive .596990; no Rφ≤0/no below
  n9/no proof/Θ.**

## 2. NEW n24 record = n15final⊕n9C1 — full audit

- Block diag K24 = K15 rows padded9 zeros + K9 rows shifted15 cols.
- **rank_F7=8, RREF pivots[0,1,2,5,9,15,16,21]; brute all7⁸−1=5764800
  nonzero codewords hitting_bad=0; independent factor-MITM D sets product
  exact D=23083=563×41.**
- Full product D-trie over all23083 offsets: hist `{0:1,3:4,4:6,5:18,6:24,
  7:48,8:98,9:164,10:306,11:472,12:778,13:1182,14:1692,15:2414,16:2984,
  17:3392,18:3340,19:2736,20:1964,21:1048,22:348,23:60,24:4}`;
  **Z10.509473441956604,E[a]8.129929224589787,target4.787411307849974,
  Cfull.011501338141271661,Rφ=1.1171677472000914,R₂=.6864869357149237,
  R_J=.5105934147139024,Rfull−.32211941757830775,H−L2.352277082963618.**
  EC array saved in receipt.
- Additive: Rφ1.1171677472001214,R₂.6864869357148968,R_J.5105934147124358,
  Rfull−.3221194175783084; diffs Rφ−3.0e−14,R₂2.69e−14,R_J1.47e−12,
  Rfull6.7e−16. Lead own `1.1171677471996695/R₂.6864869357142709/
  RJ.5105934147123783,D23083`; w2 `1.117167747200629`; all within~5e−13
  rounding. Brief predicted `1.117167747200118` matches rounding.
- **Beats current n24 D153²`1.1181765605792338` by `.00100881337914`
  (~0.0902%); beats old additive D153×K6²1.152783 etc. Still ABOVE n9
  `.429682791149` by `.687484956051`; R₂ positive .686487; no Rφ≤0/no below
  n9/no proof/Θ.**

## 3. STALE Pod S outputs — REFUTED as n21/n24 records

Pod S w1/w2/w3/w4/w5 Phase68 current outputs use **old n15 D451
`.7000072712166161`**, not final D563 `.6874849560509868`:
their factors `n15new` K rows `[[1,0,0,0,0,2,0,...]]`, D451. Their products:
- n21 = n15old(D451)⊕K6min: Rφ`.996854675558`,D4961,rank7,hit823542bad0;
- n24 = n15old(D451)⊕n9C1: Rφ`1.129690062366`,D18491,rank8,hit5764800bad0.
These are **valid old-D451 products but WORSE than current records**
(w1: n21 worse +.0080836041192, n24 worse +.0115135017865), **not new
records and not the target final-D563 products**. Correct final-D563 products
above are confirmed by lead own product recheck, PodV w1/w2 and our full
audit. w3/w5 stale factor/landscape conclusions not used.

## 4. Theory/status/carried/hygiene

- Direct-sum additivity: rank sum,D product,weights/Z/Cfull product,target/Ea
  additive,Rφ/R₂/R_J/Rfull additive under contiguous block order; hitting
  product structural. Independent full product D-tries confirm within
  ≤6.9e−15 Rφ n21/3.0e−14 n24; R_J numeric≤1.47e−12.
- **Records after Phase68:** n21 NEW `.98433236039235` rank7,D6193; n24 NEW
  `1.11716774720009` rank8,D23083; n15 final `.68748495605099` D563; n18
  `.83997561900464` D1689; n12 `.55908828028962`; n9 `.429682791149` lower
  absolute; n36 n18old² separate `1.70887367171468` NOT n24; all positive.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; new R₂
  `.596990/.686487` positive. Rφ sole live positive relaxation all-n
  unproved. α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor
  unchanged. c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex `.159996678354`;
  p2 min sampled P2 R_J/B₂; no Pod T.
- **Hygiene:** roots absent our poll; no pycache phase68 at poll; no npy from
  me; no Pod T. Rounding discrepancies ≤~1.5e−12 flagged as float/φ-trie
  rounding, not genuine differences; stale Pod S old-D451 outputs flagged.
  **No complete proof; no corridor movement.**
