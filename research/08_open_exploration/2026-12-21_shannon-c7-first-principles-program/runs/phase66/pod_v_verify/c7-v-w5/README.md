# c7-v-w5 (Phase 66) — **NEW n18 Rφ record `.85443683585734`** via n15new(`.7019461729036891`,D539)⊕line: independently rank6, brute hit117648 bad0, MITM **D1617**, R₂`.510422673847386`, R_J`.39946390534094167`, Rfull−`.10642867614778861`, H−L`1.7642078122227134`; beats old n18 `.855935684630974` by `.001498848774`, still above n9 `.429682791149` by `.424754`. **No new n21/n24 record.**

**SCOPE CORRECTION:** `n18new²` is length **n=36**, rank12, D=1617²=2,614,689, H−L=3.528415624445427 — **NOT n24 and NOT an n24 candidate**. Earlier Phase66 docs grouping it under “n24 options” were wrong; it is now excluded from all n24 tables/claims and compared separately as `P66-N36-N18NEWSQ-SEPARATE`. **n24 has ONLY TWO new options:** n15new⊕n9C1 D22099 Rφ`1.131628964052817` and n18new⊕K6min D17787 Rφ`1.1512842401986945`, both above current n24 D153²`1.1181765605792338`.

No Θ proof/counterexample; Rφ sole live relaxation unproved; R₂ positivity refuted; α record.

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables (entry count **8 candidates**, scope-corrected): `README.md`,
`submission.json`, `submission.md`, `scripts/build_submission.py` (historical
early build), `scripts/patch_n36_correction.py` (scope correction applied),
`scripts/audit_n18_n21_n24.py`, `outputs/prior_art_phase66.txt`,
`outputs/independent_phase66_products.json`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. NEW n18 record = n15new⊕line — independent full audit

K18 rows:
```
[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5,0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,2,0,1,0,0,0,0],
 [0,0,1,0,0,0,6,2,2,5,0,6,0,3,0,0,0,0],
 [0,0,0,0,1,0,0,0,0,0,5,2,3,0,0,0,0,0],
 [0,0,0,0,0,1,2,0,0,3,0,0,0,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
My `scripts/audit_n18_n21_n24.py` → `outputs/independent_phase66_products.json`:

- **rank_F7=6, pivots[0,1,2,4,5,15]; vectorized brute all117648 nonzero
  F7⁶ codewords hitting_bad=0; independent MITM D=1617.**
- weight_hist `{0:1,3:6,4:2,5:8,6:26,7:20,8:58,9:118,10:110,11:172,
  12:274,13:224,14:196,15:222,16:136,17:40,18:4}`.
- **Direct exact trie: Z5.836946568352741,E[a]5.79095590796649,
  target3.4100773858161406,Cfull.03674883664773285,Rφ=.85443683585734,
  R₂=.510422673847386,R_J=.39946390534094167,
  Rfull−.10642867614778861,H−L1.7642078122227134.**
- Additive n15new+line: Rφ.8544368358573364,R₂.5104226738473863,
  R_J.39946390534098414,Rfull−.10642867614778834,H−L1.7642078122227132.
  Direct-additive diffs Rφ3.6e−15,R₂−2.2e−16,R_J−4.2e−14,
  Rfull−2.8e−16,target4.4e−16.
- Workers Pod S w1 `.8544368358573391`; w4 `.8544368358573444`; lead own
  `.854436835857356`; lead w2 product `.8544368358573196`; Pod S w2
  `.854436835850136` diff7.2e−12 evaluator rounding.
- **Beats Phase63 n18 `.8559356846309742` by `.0014988487736342` (~0.175%);
  beats old `.859365582298` by `.004928746441`. Still ABOVE n9
  `.429682791149` by `.424754044708`; positive Rφ/R₂; no Rφ≤0/no below
  n9/no proof/Θ.**

## 1. n21 additive options — no new record

| option | rank | D | Rφ | R₂ | R_J | Rfull | H−L |
|---|---:|---:|---:|---:|---:|---:|---:|
| n15new⊕K6min |7|5929|.998793577245044|.6011262527082963|.46410371370239534|−.1395087761578946|2.058242447593165|
| n15new⊕line² |7|4851|1.0069274988109869|.5916738849360393|.48071511642963716|−.025177465059135318|2.058242447593165|
| **current n12D153v2⊕C1** |7|6273|**.9887710714387479**|.5955178546304483|.4544241405903069|−.1915491228107602|2.0582424475931647|

Both new options above current by `.010022505806296`/`.01815642737224`;
n15new⊕K6min `.998793577245` below old `.998936099358` but above current.
**No new n21 record; current `.9887710714387479` remains best tested.**
Matches lead own/w1/w4/w2 rounding.

## 2. n24 additive options — ONLY TWO new options, no new record

| option | rank | D | Rφ | R₂ | R_J | Rfull | H−L |
|---|---:|---:|---:|---:|---:|---:|---:|
| n15new⊕C1 |8|22099|1.131628964052817|.6906229504102148|.520842267390003|−.23482432975699896|2.3522770829636177|
| n18new⊕K6min |8|17787|1.1512842401986945|.6823774637969493|.5453549247910483|−.05825756506924157|2.3522770829636173|
| **current D153²** |8|23409|**1.1181765605792338**|.6681327339579335|.5035891349052699|−.2888093605804052|2.352277082963616|

- Both are genuine **n24** objects: n15new(n15)⊕K9C1(n9)=n24;
  n18new(n18)⊕K6min(n6)=n24.
- **Rank8 brute all7⁸−1=5,764,800 codewords hitting_bad0** independently
  verified in my audit for both.
- Both above current best; margins `.01345240347358`/`.03310767961946`.
  Lead own/w1/w4 additive match. **No new n24 record; current D153²
  `1.1181765605792338` remains best tested.** All positive above n9.

## 3. n18new² — SEPARATE n=36 object, NOT n24

- `n18new² = n18new(n18)⊕n18new(n18)` ⇒ **length n=36, rank12,
  D=1617²=2,614,689, H−L=2×1.7642078122227134=3.528415624445427**.
  The n24 H−L is2.352277; the different length/D/H−L confirms n18new² is
  not n24.
- Metrics from verified n18new additive: Rφ`1.70887367171468`,
  R₂`1.020845347694772`, R_J`.7989278106818833`,
  Rfull−`.21285735229557723`, H−L`3.528415624445427`; lead own
  Rφ`1.708873671714712` matches. **Structural direct-sum hitting proof
  exact; D product exact; full 7¹² brute not performed.**
- **Compared separately only; NO n24 candidate/record claim.** Positive,
  above n9; no Rφ≤0/no proof/Θ. Early grouping under “n24 options” withdrawn.

## 4. Discrepancy audit — w2 alternative artifact

Pod S w2 `alternatives.n15new_plus_n9bestRphi` reports
Rφ_eval`2.180909958987293`,R₂_eval`1.7399039453661889`,D_eval22099,
anomalous vs additive predicted `1.131628964052817`/`.6906229504102148`.
Script line75 builds `D9=kern([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],
[0,0,0,0,0,0,1,2,3]],9)`, **not** verified C1 rows
`[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`.
**2.1809 is REFUTED/artifact for the stated n15new⊕C1 option; do not use.**
Correct stated n24 option additive `1.131628964052817`,D22099 is supported
by lead own1.1316289640528188,w1 `.1.131628964053`,w4
`.1.1316289640528163` and our factor-verified additive. w2 other
alternatives `.99879357724986`/`1.0069274988087868` match additive within
~6e−12; its n15/n18 differences6–7e−12 rounding. Early Pod S w5
passFalse at23:43:00 missing outputs superseded by worker files.

## 5. Status/carried/hygiene

- **New n18 `.85443683585734` rank6,D1617**; n21 current `.9887710714387479`
  rank7,D6273; n24 current D153²`1.1181765605792338` rank8,D23409; n15 new
  `.7019461729036891` rank5,D539; n12 `.5590882802896169`; n9
  `.429682791149` lower absolute; all positive. n36 n18new² separate
  `1.70887367171468` rank12,D2614689 — NOT n24.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ
  sole live positive relaxation all-n unproved. α(C7⁴) authority only
  `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21;
  θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands;
  corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap
  retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂;
  no Pod T.
- **Hygiene:** roots absent our poll; no pycache phase66 at poll; no npy from
  me; no Pod T. Rounding ≤7.2e−12 flagged; w2 n9 alt artifact refuted;
  early w5 stale; n18new² scope correction applied (n36, not n24); rank12
  structural. **No complete proof; no corridor movement.**
